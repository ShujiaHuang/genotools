#!/usr/bin/env python3
"""Assess the NIPT cohort against the reference panel and draw the concordance
figure.

Purpose
-------
One question only: does the NIPT VCF reproduce the reference panel? The script
takes the two VCFs and a region, counts every biallelic variant of that region
from GT on both sides, and draws the two-panel quality figure that
analyze_haplotype_region.py used to write:

  a  reference versus NIPT allele frequency on log-log axes, with the Pearson R2
     of log10(AF), the y = x line and (optionally) the analysed tag set
     highlighted
  b  NIPT imputation recovery rate: reference sites binned by minor allele count
     (MAC), each bar showing how many of them the NIPT cohort calls with AC > 0

Nothing else is computed: no LD clustering, no FST, no carrier scoring. The
script reads the VCFs itself instead of a table of results, because the figure
is a statement about those two inputs alone; that also makes it usable before
any haplotype analysis has been run.

Counting rules (identical to analyze_haplotype_region.py, which is what makes a
redrawn figure comparable to the one the analysis used to write):
  * biallelic records only: one ALT, not '.', not '*', not symbolic
  * duplicates collapse on (chrom lower-cased, pos, REF, ALT), first record wins
  * AC/AN/AF are recounted from GT whenever the VCF has samples, never taken
    from INFO: after --clean-nipt-samples subsets the VCF the INFO AC/AN still
    describe the original cohort
  * sites with AN == 0 are dropped
  * contig names must match --region exactly (case-insensitive, no chr prefix
    added or removed); a ##contig mismatch is an error, a missing ##contig header
    falls back to record-by-record comparison
  * panel a needs AF > 0 on both sides, so its n is smaller than either cohort's
    variant count; panel b walks the reference sites and counts a site as
    recovered when the NIPT cohort carries it with AC > 0

Output (-o/--output): one figure file whose name you choose, e.g.
plots/pten.Concordance.pdf; a path without an extension gets .pdf.

Example
-------
python3 plot_nipt_concordance.py \
    --ref-vcf ref_panel.vcf.gz \
    --nipt-vcf nipt_imputed.vcf.gz \
    --clean-nipt-samples clean_nipt_samples.txt \
    --region chr10:87863625-87971930 \
    --tag-tsv haplotype_region.haplotype_tag_variants.tsv \
    --ref-label BIGCS \
    -o plots/nipt.concordance.pdf
"""

import argparse
import csv
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    import pysam
except ImportError as exc:  # pragma: no cover - depends on the runtime image
    sys.exit(f"[ERROR] pysam is required to read the VCFs: {exc}")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError as exc:  # pragma: no cover - depends on the runtime image
    sys.exit(f"[ERROR] matplotlib is required to draw the figure: {exc}")

VariantKey = Tuple[str, int, str, str]  # (chrom lower-cased, pos, ref, alt)

# Same palette as analyze_haplotype_region.py and plot_haplotype_region.py: the
# accent hue marks the tag set, the green the recovery bars, grey the sites that
# are not tags. Colours stay distinguishable under protanopia/deuteranopia.
COLOUR_ACCENT = "#CC6677"
COLOUR_PASS = "#228833"
COLOUR_GREY = "#BBBBBB"
COLOUR_TEXT = "#4D4D4D"

# Reference minor allele count bins of panel b, unchanged from the analysis so a
# redrawn figure and the earlier one agree bar for bar.
RECOVERY_BINS = ((1, 1, "1"), (2, 5, "2-5"), (6, 15, "6-15"),
                 (16, 30, "16-30"), (31, None, ">30"))

TAG_COLUMNS = ("chrom", "pos", "ref", "alt")


def log(message: str) -> None:
    print(f"[INFO] {message}", file=sys.stderr, flush=True)


def warn(message: str) -> None:
    print(f"[WARN] {message}", file=sys.stderr, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=("Assess the NIPT cohort against the reference panel over a "
                     "region: allele-frequency concordance and imputation recovery. "
                     "No other statistic is computed."),
        epilog=("Both VCFs are scanned region-wide and AC/AN/AF are recounted from "
                "GT, so the figure describes those two inputs alone."),
    )
    parser.add_argument("--ref-vcf", required=True, type=Path,
                        help="Reference panel VCF/BCF (phased genotypes).")
    parser.add_argument("--nipt-vcf", required=True, type=Path,
                        help="NIPT cohort VCF/BCF (imputed genotypes).")
    parser.add_argument("--region", required=True,
                        help="Region to compare, as chr:start-end (1-based inclusive).")
    parser.add_argument("--clean-nipt-samples", type=Path, default=None,
                        help="Optional one-sample-per-line list of QC-passing NIPT "
                             "samples; AC/AN are recounted after subsetting.")
    parser.add_argument("--tag-tsv", type=Path, default=None,
                        help="Optional tag table from analyze_haplotype_region.py; "
                             "its (chrom,pos,ref,alt) keys are highlighted in panel a. "
                             "Without it every shared variant is drawn the same way.")
    parser.add_argument("--ref-label", default="Reference panel",
                        help="Cohort name on the reference axes (default: "
                             "Reference panel).")
    parser.add_argument("--nipt-label", default="NIPT",
                        help="Cohort name on the NIPT axes (default: NIPT).")
    parser.add_argument("-o", "--output", required=True, type=Path,
                        help="Figure file to write; the extension picks the format "
                             "(.pdf when the name has none).")
    return parser.parse_args()


def parse_region(token: str) -> Tuple[str, int, int]:
    """Parse chr:start-end into a 1-based inclusive interval, contig verbatim."""
    text = token.strip()
    chrom, _, span = text.rpartition(":")
    start_text, _, end_text = span.partition("-")
    try:
        start = int(start_text.replace(",", ""))
        end = int(end_text.replace(",", ""))
    except ValueError:
        chrom, start, end = "", 0, 0
    if not chrom or start < 1 or end < start:
        sys.exit(f"[ERROR] --region must look like chr:start-end, got '{token}'")
    return chrom, start, end


def open_variant_file(path: Path, option: str) -> pysam.VariantFile:
    if not path.exists():
        sys.exit(f"[ERROR] {option} does not exist: {path}")
    try:
        return pysam.VariantFile(str(path))
    except (ValueError, OSError) as exc:
        sys.exit(f"[ERROR] Cannot open {option} '{path}': {exc}")


def resolve_contig(header: pysam.VariantHeader, chrom: str, source: Path) -> str:
    """Match the region contig against the VCF header, case-insensitively.

    The 'chr' prefix is never added or removed: a mismatch would read nothing and
    turn the figure into a statement about an empty region.
    """
    declared = list(header.contigs)
    for contig in declared:
        if contig.lower() == chrom.lower():
            return contig
    if not declared:
        warn(f"{source}: no ##contig lines; matching record CHROM against '{chrom}'.")
        return chrom
    visible = ", ".join(declared[:5]) + (" ..." if len(declared) > 5 else "")
    sys.exit(f"[ERROR] {source}: contig '{chrom}' is not present in the VCF header "
             f"(declared: {visible}). Use the same contig name as --region.")


def is_biallelic(rec: pysam.VariantRecord) -> bool:
    """Keep simple biallelic records; pysam returns ALT=None for ALT='.'."""
    alts = rec.alts
    if alts is None or len(alts) != 1:
        return False
    alt = alts[0]
    return bool(alt) and alt not in (".", "*") and not alt.startswith("<")


def make_key(rec: pysam.VariantRecord) -> VariantKey:
    return (rec.chrom.lower(), rec.pos, rec.ref.upper(), rec.alts[0].upper())


def region_records(vcf: pysam.VariantFile, contig: str, start: int, end: int, source: Path):
    """Yield records in a 1-based inclusive region, with a full-scan fallback.

    Indexed files are fetched directly; when no index is available the file is
    scanned once and filtered on the fly. Tabix bins are span-based, so a long
    REF starting before the region can come back from fetch(): records are always
    re-checked against the region.
    """
    target = contig.lower()

    def in_region(record: pysam.VariantRecord) -> bool:
        return record.chrom.lower() == target and start <= record.pos <= end

    try:
        iterator = vcf.fetch(contig, start - 1, end)
        first = next(iterator, None)
    except (ValueError, KeyError, OSError):
        warn(f"{source}: indexed fetch failed for {contig}:{start}-{end}; "
             f"scanning the whole file.")
        return (rec for rec in vcf if in_region(rec))
    if first is None:
        return iter(())

    def filtered():
        if in_region(first):
            yield first
        for record in iterator:
            if in_region(record):
                yield record

    return filtered()


def _first_number(value) -> float:
    if value is None:
        return 0.0
    if isinstance(value, (tuple, list)):
        return float(value[0]) if value else 0.0
    return float(value)


def gt_ac_an(rec: pysam.VariantRecord) -> Tuple[int, int]:
    """Count alternate and called alleles from GT, so sample subsets are honoured."""
    ac = 0
    an = 0
    for sample in rec.samples.values():
        gt = sample.get("GT")
        if gt is None:
            continue
        for allele in gt:
            if allele is None:
                continue
            an += 1
            if allele > 0:
                ac += 1
    return ac, an


def variant_counts(rec: pysam.VariantRecord) -> Tuple[int, int, float]:
    """Return (AC, AN, AF): from INFO only for sites-only VCFs, else from GT."""
    if len(rec.samples) == 0:
        ac = int(_first_number(rec.info.get("AC")))
        an = int(_first_number(rec.info.get("AN")))
        af = _first_number(rec.info.get("AF"))
        if an > 0 and af == 0.0 and ac > 0:
            af = ac / an
        return ac, an, af
    ac, an = gt_ac_an(rec)
    af = ac / an if an > 0 else 0.0
    return ac, an, af


def load_sample_list(path: Path) -> List[str]:
    """Read a one-ID-per-line sample list, dropping blanks, comments and repeats."""
    if not path.exists():
        sys.exit(f"[ERROR] --clean-nipt-samples does not exist: {path}")
    samples: List[str] = []
    seen = set()
    with open(path) as handle:
        for line in handle:
            sample = line.strip()
            if not sample or sample.startswith("#"):
                continue
            if sample not in seen:
                seen.add(sample)
                samples.append(sample)
    if not samples:
        sys.exit(f"[ERROR] No sample IDs found in {path}")
    return samples


@dataclass
class RegionVariant:
    """One region-wide biallelic variant with GT-derived counts."""

    key: VariantKey
    chrom: str
    pos: int
    ref: str
    alt: str
    ac: int
    an: int
    af: float


def load_region_variants(path: Path, chrom: str, start: int, end: int, label: str,
                         option: str,
                         keep_samples: Optional[Sequence[str]] = None
                         ) -> Tuple[Dict[VariantKey, RegionVariant], int]:
    """Count every biallelic variant of a region from GT."""
    vcf = open_variant_file(path, option)
    if keep_samples is not None:
        available = set(vcf.header.samples)
        keep = [sample for sample in keep_samples if sample in available]
        missing = len(keep_samples) - len(keep)
        if missing:
            warn(f"{path}: {missing:,} requested clean samples are absent from the VCF.")
        if not keep:
            vcf.close()
            sys.exit(f"[ERROR] None of the --clean-nipt-samples IDs exist in {option}.")
        vcf.subset_samples(keep)
    n_samples = len(vcf.header.samples)
    if n_samples == 0:
        vcf.close()
        sys.exit(f"[ERROR] {option} must contain samples: AC/AN are recounted from GT.")
    contig = resolve_contig(vcf.header, chrom, path)

    variants: Dict[VariantKey, RegionVariant] = {}
    for rec in region_records(vcf, contig, start, end, path):
        if not is_biallelic(rec):
            continue
        key = make_key(rec)
        if key in variants:
            continue
        ac, an, af = variant_counts(rec)
        if an == 0:
            continue
        variants[key] = RegionVariant(key=key, chrom=rec.chrom, pos=rec.pos,
                                      ref=rec.ref.upper(), alt=rec.alts[0].upper(),
                                      ac=ac, an=an, af=af)
    vcf.close()
    log(f"{label}: {n_samples:,} samples, {len(variants):,} biallelic variants in "
        f"{contig}:{start:,}-{end:,}.")
    return variants, n_samples


def read_tag_keys(path: Path) -> List[VariantKey]:
    """Read (chrom, pos, ref, alt) keys from a tag table, keeping first order."""
    if not path.exists():
        sys.exit(f"[ERROR] --tag-tsv does not exist: {path}")
    keys: List[VariantKey] = []
    seen = set()
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = [name.strip().lower() for name in (reader.fieldnames or [])]
        header = ["chrom" if name.lstrip("#") == "chrom" else name for name in header]
        missing = [name for name in TAG_COLUMNS if name not in header]
        if missing:
            sys.exit(f"[ERROR] {path}: --tag-tsv is missing column(s) "
                     f"{', '.join(missing)}")
        reader.fieldnames = header
        for line_number, row in enumerate(reader, start=2):
            chrom = (row.get("chrom") or "").strip()
            pos_text = (row.get("pos") or "").strip()
            ref = (row.get("ref") or "").strip().upper()
            alt = (row.get("alt") or "").strip().upper()
            try:
                pos = int(pos_text)
            except ValueError:
                sys.exit(f"[ERROR] {path}:{line_number}: pos is not an integer: "
                         f"'{pos_text}'")
            key = (chrom.lower(), pos, ref, alt)
            if key not in seen:
                seen.add(key)
                keys.append(key)
    if not keys:
        sys.exit(f"[ERROR] No tag variants parsed from {path}")
    return keys


@dataclass
class RecoveryBin:
    """One MAC bin of panel b."""

    label: str
    hits: int
    total: int

    @property
    def rate(self) -> float:
        return self.hits / self.total if self.total else 0.0


@dataclass
class Concordance:
    """Everything the figure and the summary log need, computed once."""

    ref_af: np.ndarray
    nipt_af: np.ndarray
    tag_mask: Optional[np.ndarray]
    r2: float
    bins: List[RecoveryBin]

    @property
    def n_shared(self) -> int:
        return int(self.ref_af.size)


def concordance(ref_variants: Dict[VariantKey, RegionVariant],
                nipt_variants: Dict[VariantKey, RegionVariant],
                tag_keys: Optional[Sequence[VariantKey]]) -> Concordance:
    """Panel a's shared set and panel b's per-MAC recovery, as the analysis defines them."""
    shared = [key for key, ref in ref_variants.items()
              if key in nipt_variants and ref.af > 0 and nipt_variants[key].af > 0]
    ref_af = np.asarray([ref_variants[key].af for key in shared], dtype=np.float64)
    nipt_af = np.asarray([nipt_variants[key].af for key in shared], dtype=np.float64)
    tag_mask: Optional[np.ndarray] = None
    if tag_keys is not None:
        tag_set = set(tag_keys)
        tag_mask = np.asarray([key in tag_set for key in shared], dtype=bool)
    r2 = _pearson_r2(np.log10(ref_af), np.log10(nipt_af)) if shared else float("nan")

    bins: List[RecoveryBin] = []
    keys = list(ref_variants)
    ref_ac = np.asarray([ref_variants[key].ac for key in keys], dtype=np.int64)
    ref_an = np.asarray([ref_variants[key].an for key in keys], dtype=np.int64)
    # Guard against AC > AN in malformed input so no site falls outside all bins.
    minor_ac = np.maximum(np.minimum(ref_ac, ref_an - ref_ac), 0)
    detected = np.asarray([key in nipt_variants and nipt_variants[key].ac > 0
                           for key in keys], dtype=bool)
    for low, high, label in RECOVERY_BINS:
        mask = minor_ac >= low
        if high is not None:
            mask &= minor_ac <= high
        bins.append(RecoveryBin(label=label, hits=int(detected[mask].sum()),
                                total=int(mask.sum())))
    return Concordance(ref_af=ref_af, nipt_af=nipt_af, tag_mask=tag_mask, r2=r2, bins=bins)


def _pearson_r2(x: np.ndarray, y: np.ndarray) -> float:
    """Coefficient of determination of a two-variable scatter."""
    if x.size < 2:
        return float("nan")
    correlation = float(np.corrcoef(x, y)[0, 1])
    return correlation * correlation


def _label_left_edge(ax, renderer):
    """Left edge (display units) of the y-axis label, or None when it has none."""
    if not ax.get_ylabel():
        return None
    return float(ax.yaxis.label.get_window_extent(renderer).x0)


def _panel_letter(ax, letter: str, left_px: float) -> None:
    """Bold, upright, lowercase panel letter above the axes' y-axis label edge."""
    letter_x = float(ax.transAxes.inverted().transform((left_px, 0.0))[0])
    ax.annotate(letter, xy=(letter_x, 1.0), xycoords="axes fraction",
                xytext=(0, 6), textcoords="offset points",
                fontsize=8, fontweight="bold", ha="left", va="bottom",
                color=COLOUR_TEXT, annotation_clip=False)


def plot_concordance(path: Path, summary: Concordance, ref_label: str,
                     nipt_label: str) -> None:
    """Draw the concordance figure: AF concordance (a) and imputation recovery (b)."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    # Double-column width for Nature Portfolio journals: 183 mm.
    figure, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 3.1))
    figure.subplots_adjust(left=0.105, right=0.985, bottom=0.205, top=0.87, wspace=0.30)

    # Panel a: the only class break drawn here is tag versus non-tag; no AF
    # threshold is shown, because panel b already bins the same sites by MAC and
    # a second cutoff would read as a different, competing threshold.
    if summary.n_shared:
        tag_mask = summary.tag_mask
        if tag_mask is None:
            ax_a.scatter(summary.ref_af, summary.nipt_af, s=13, c=COLOUR_ACCENT,
                         alpha=0.85, edgecolors="none",
                         label=f"Shared variants (n={summary.n_shared:,})")
        else:
            background = ~tag_mask
            if background.any():
                ax_a.scatter(summary.ref_af[background], summary.nipt_af[background],
                             s=13, c=COLOUR_GREY, alpha=0.75, edgecolors="none",
                             label=f"Other shared variants (n={int(background.sum()):,})")
            if tag_mask.any():
                ax_a.scatter(summary.ref_af[tag_mask], summary.nipt_af[tag_mask],
                             s=18, c=COLOUR_ACCENT, alpha=0.9, edgecolors="none",
                             zorder=3,
                             label=f"Haplotype tag variants (n={int(tag_mask.sum())})")

        lower = max(float(min(summary.ref_af.min(), summary.nipt_af.min())), 1e-6)
        upper = float(max(summary.ref_af.max(), summary.nipt_af.max()))
        ax_a.plot([lower, upper], [lower, upper], ls="--", color=COLOUR_TEXT, lw=0.9,
                  label="y = x")
        # No bounding box: the callout only sits over the sparse corner, and a
        # drawn frame reads as a figure-internal footnote.
        ax_a.text(0.03, 0.97,
                  f"Pearson R² = {summary.r2:.3f}\n"
                  f"n = {summary.n_shared:,} shared variants (AF > 0)",
                  transform=ax_a.transAxes, va="top", ha="left", fontsize=5.8)
        ax_a.set_xscale("log")
        ax_a.set_yscale("log")
        ax_a.set_xlim(lower * 0.8, upper * 1.25)
        ax_a.set_ylim(lower * 0.8, upper * 1.25)
        ax_a.legend(loc="lower right", fontsize=5.8, frameon=True)
    else:
        ax_a.text(0.5, 0.5, "No shared variants with AF > 0", ha="center", va="center",
                  transform=ax_a.transAxes)

    ax_a.set_xlabel(f"{ref_label} allele frequency (log scale)")
    ax_a.set_ylabel(f"{nipt_label} imputed allele frequency (log scale)")
    for side in ("top", "right"):
        ax_a.spines[side].set_visible(False)

    # Panel b: imputation recovery by reference minor allele count.
    positions = np.arange(len(summary.bins))
    bars = ax_b.bar(positions, np.asarray([b.rate for b in summary.bins]) * 100.0,
                    color=COLOUR_PASS, edgecolor="white", linewidth=0.7, zorder=2)
    for bar, item in zip(bars, summary.bins):
        ax_b.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 1.5,
                  f"{item.hits}/{item.total}", ha="center", va="bottom", fontsize=6.5)
    ax_b.set_xticks(positions)
    ax_b.set_xticklabels([item.label for item in summary.bins])
    ax_b.set_xlabel(f"{ref_label} minor allele count (MAC)")
    ax_b.set_ylabel(f"{nipt_label} imputation recovery rate (%)")
    # Background gridlines are on Nature's avoid list; ticks carry the values.
    for side in ("top", "right"):
        ax_b.spines[side].set_visible(False)

    # Letters go on last so each one can sit flush with its own y-axis label.
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    for axis, letter in ((ax_a, "a"), (ax_b, "b")):
        _panel_letter(axis, letter, _label_left_edge(axis, renderer))

    # Crop to the drawn content so the page has no empty margins.
    figure.savefig(path, bbox_inches="tight", pad_inches=0.02)
    plt.close(figure)


def main() -> None:
    args = parse_args()
    for label, path in (("--ref-vcf", args.ref_vcf), 
                        ("--nipt-vcf", args.nipt_vcf),
                        ("--clean-nipt-samples", args.clean_nipt_samples),
                        ("--tag-tsv", args.tag_tsv)):
        if path is not None and not path.exists():
            sys.exit(f"[ERROR] {label} does not exist: {path}")
            
    chrom, start, end = parse_region(args.region)

    clean = load_sample_list(args.clean_nipt_samples) if args.clean_nipt_samples else None
    ref_variants, _ = load_region_variants(
        args.ref_vcf, chrom, start, end, "Reference panel", "--ref-vcf")
    
    if not ref_variants:
        sys.exit(f"[ERROR] No biallelic variant found in {chrom}:{start}-{end} of "
                 f"{args.ref_vcf}; check that --region uses the same contig name as "
                 f"the VCF header.")
        
    nipt_variants, _ = load_region_variants(
        args.nipt_vcf, chrom, start, end, 
        "NIPT cohort", "--nipt-vcf",
        keep_samples=clean)
    
    if not nipt_variants:
        warn("--nipt-vcf has no biallelic variant in --region; both panels will be empty.")

    tag_keys: Optional[List[VariantKey]] = None
    if args.tag_tsv is not None:
        tag_keys = read_tag_keys(args.tag_tsv)
        in_ref = sum(1 for key in tag_keys if key in ref_variants)
        in_nipt = sum(1 for key in tag_keys if key in nipt_variants)
        log(f"Tags: {len(tag_keys)} unique key(s) from {args.tag_tsv}; "
            f"{in_ref} in the reference panel, {in_nipt} in the NIPT cohort.")
        
        if in_ref < len(tag_keys):
            warn(f"{len(tag_keys) - in_ref} tag variant(s) are absent from --ref-vcf; "
                 f"they cannot appear in the concordance panel.")

    summary = concordance(ref_variants, nipt_variants, tag_keys)
    if summary.n_shared:
        log(f"Concordance: {summary.n_shared:,} variant(s) with AF > 0 on both sides "
            f"({len(ref_variants):,} reference, {len(nipt_variants):,} NIPT); "
            f"Pearson R2 of log10(AF) = {summary.r2:.4f}.")
    else:
        warn("No variant with AF > 0 on both sides; panel a is empty.")
    for item in summary.bins:
        log(f"Recovery MAC {item.label}: {item.hits:,}/{item.total:,} "
            f"({item.rate * 100.0:.1f}%).")

    # A name with an extension is used verbatim so the caller owns it; only a
    # bare path gets .pdf appended, which keeps 'report.v2' an error instead of
    # silently becoming report.pdf.
    figure = args.output if args.output.suffix else Path(f"{args.output}.pdf")
    figure.parent.mkdir(parents=True, exist_ok=True)
    plot_concordance(figure, summary, args.ref_label, args.nipt_label)
    log(f"Wrote {figure}")


if __name__ == "__main__":
    main()