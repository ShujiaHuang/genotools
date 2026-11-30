#!/usr/bin/env python3
"""
Capture the conserved haplotype of an arbitrary genomic region from a phased
reference panel, compare its carrier frequency with a large NIPT imputation
cohort, and quantify Hudson FST against the five 1KGP super-populations.

The analysis is done in four stages:
  1) Read every biallelic variant inside --region from the phased reference panel,
     vectorise the 2N phased haplotypes into a binary matrix, compute the exact
     pairwise r2 matrix, and keep the largest connected component above
     --r2-thresh as the core haplotype tag-SNP set.
  2) Score every reference/NIPT haplotype by its tag-SNP dosage, then classify
     complete carriers (score >= 0.80) into HET/HOM and count likely ancestral
     recombinants (0.20 <= score < 0.80).
  3) Compare reference and NIPT allele frequencies, and compute the unbiased
     ratio-of-averages Hudson FST (Bhatia et al. 2013) between the East Asian
     reference panel and each 1KGP super-population. The per-variant set is the
     union of all biallelic variants seen in any input; variants missing from a
     population are filled with AC=0 and AN=2N.
  4) Write publication-ready vector figures (Figure 1: optional gene model + LD
     block + cross-cohort frequencies; Figure 2: reference/NIPT concordance +
     imputation recovery by reference MAC).

All VCF/BCF input is read with pysam.VariantFile only. Every input must use
the same contig name as --region: comparisons are case-insensitive, but the
'chr' prefix is never added or removed.

Author: Shujia Huang & Qoder
Date: 2026-11-28

Examples
--------
python analyze_haplotype_region.py \
    --ref-vcf reference_panel.phased.vcf.gz \
    --nipt-vcf nipt.imputed.vcf.gz \
    --clean-nipt-samples clean_nipt_samples.txt \
    --kgp-vcf kgp.region.vcf.gz \
    --kgp-panel kgp_panel.tsv \
    --region chr10:87863625-87971930 \
    --gene-model pten_exons.bed \
    -o haplotype_region

Outputs (all prefixed by -o/--out-prefix):
  .haplotype_tag_snps.tsv   tag-SNP coordinates, reference/NIPT/1KGP AF and mean r2
  .fst_summary.tsv          Hudson FST for the tag set and the region-wide union
  .Figure1_LD_FST.pdf         gene model, LD heatmap, cross-cohort frequencies
  .Figure2_Concordance.pdf    AF concordance and imputation recovery curves
  .Figure3_FST_Comparison.pdf cross-population Hudson FST and variant support
"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import FuncFormatter
except ImportError as exc:  # pragma: no cover - depends on the runtime image
    sys.exit(f"[ERROR] matplotlib is required to draw the figures: {exc}")

# Built-in default: PTEN (10q23.31) on GRCh38. Any other region is driven by --region.
DEFAULT_REGION = "chr10:87863625-87971930"

SUPER_POP_ORDER = ("EAS", "EUR", "AFR", "SAS", "AMR")
CORE_DOSAGE = 0.80
PARTIAL_DOSAGE = 0.20
RECOVERY_BINS = ((1, 1, "1"), (2, 5, "2-5"), (6, 15, "6-15"),
                 (16, 30, "16-30"), (31, None, ">30"))

VariantKey = Tuple[str, int, str, str]  # (chrom lower-cased, pos, ref, alt)
GeneExon = Tuple[int, int, str]        # (1-based inclusive start, end, label)


@dataclass
class VariantInfo:
    """One biallelic variant together with its cohort-level allele counts."""

    key: VariantKey
    chrom: str
    pos: int
    ref: str
    alt: str
    rsid: str
    ac: int
    an: int
    af: float


@dataclass
class CohortData:
    """Region-wide variant table of one genotype cohort."""

    label: str
    n_samples: int
    variants: Dict[VariantKey, VariantInfo]
    n_unphased: int = 0


@dataclass
class CarrierStats:
    """Sample/haplotype level carrier summary of one cohort."""

    n_haplotypes: int
    n_complete: int
    n_het: int
    n_hom: int
    n_partial: int
    n_carrier_samples: int
    hap_frequency: float
    mean_dosage: float


@dataclass
class FstResult:
    """One Hudson ratio-of-averages estimate with a leave-one-variant-out CI."""

    fst: float
    n_total: int
    n_used: int
    se: float = float("nan")
    ci_low: float = float("nan")
    ci_high: float = float("nan")


def log(message: str) -> None:
    print(f"[INFO] {message}", file=sys.stderr, flush=True)


def warn(message: str) -> None:
    print(f"[WARN] {message}", file=sys.stderr, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Capture the conserved haplotype of an arbitrary genomic region from a "
                    "phased reference panel, compare it with a large NIPT imputation cohort, "
                    "and compute Hudson FST against 1KGP super-populations.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  python analyze_haplotype_region.py \\\n"
            "      --ref-vcf reference_panel.phased.vcf.gz \\\n"
            "      --nipt-vcf nipt.imputed.vcf.gz \\\n"
            "      --clean-nipt-samples clean_nipt_samples.txt \\\n"
            "      --kgp-vcf kgp.region.vcf.gz --kgp-panel kgp_panel.tsv \\\n"
            "      --region chr10:87863625-87971930 \\\n"
            "      -o haplotype_region\n"
        ),
    )
    parser.add_argument("--ref-vcf", required=True, type=Path,
                        help="Phased multi-sample reference panel VCF/BCF (e.g. N=4,929).")
    parser.add_argument("--nipt-vcf", required=True, type=Path,
                        help="NIPT imputed multi-sample VCF/BCF (e.g. N=84,171).")
    parser.add_argument("--clean-nipt-samples", type=Path, default=None,
                        help="Optional one-sample-per-line list of QC-passing NIPT samples.")
    parser.add_argument("--kgp-vcf", type=Path, default=None,
                        help="Optional phased 1KGP VCF/BCF restricted to --region.")
    parser.add_argument("--kgp-panel", type=Path, default=None,
                        help="Optional 1KGP sample/population table with sample and super_pop columns.")
    parser.add_argument("--region", default=DEFAULT_REGION,
                        help=f"1-based inclusive target region (default: {DEFAULT_REGION}).")
    parser.add_argument("--gene-model", type=Path, default=None,
                        help="Optional BED file with exon intervals (0-based half-open) drawn "
                             "in Figure 1A; rows on other contigs are ignored.")
    parser.add_argument("--min-ac", type=int, default=20,
                        help="Minimum reference-panel allele count for candidate tag SNPs "
                             "(default: 20; also marks the imputation AF cutoff in Figure 2).")
    parser.add_argument("--max-ac", type=int, default=45,
                        help="Maximum reference-panel allele count for candidate tag SNPs (default: 45).")
    parser.add_argument("--r2-thresh", type=float, default=0.80,
                        help="Pairwise r2 threshold defining the tag-SNP graph edges (default: 0.80).")
    parser.add_argument("-o", "--out-prefix", required=True, type=Path,
                        help="Output prefix for the TSV tables and PDF figures.")

    args = parser.parse_args()
    if args.min_ac < 1:
        parser.error("--min-ac must be >= 1")
    if args.max_ac < args.min_ac:
        parser.error("--max-ac must be >= --min-ac")
    if not 0.0 <= args.r2_thresh <= 1.0:
        parser.error("--r2-thresh must be between 0 and 1")
    if (args.kgp_vcf is None) != (args.kgp_panel is None):
        parser.error("--kgp-vcf and --kgp-panel must be provided together")
    return args


def parse_region(token: str) -> Tuple[str, int, int]:
    """Parse a bcftools/samtools style 'contig:start-end' region (1-based, inclusive)."""
    match = re.match(r"^(.+?):([\d,]+)[-\u2013:]([\d,]+)$", token.strip())
    if not match:
        sys.exit(f"[ERROR] Cannot parse region '{token}'. Expected 'contig:start-end'.")
        
    chrom = match.group(1)
    start = int(match.group(2).replace(",", ""))
    end = int(match.group(3).replace(",", ""))
    if end < start:
        start, end = end, start
    if start < 1:
        sys.exit(f"[ERROR] Region start must be >= 1 (got {start} in '{token}').")
    
    return chrom, start, end


def resolve_contig(header: pysam.VariantHeader, chrom: str, source: Path) -> str:
    """Resolve the region contig against one VCF header, case-insensitively.

    The name must match a declared ##contig entry exactly apart from case; the
    'chr' prefix is never added or removed. A header without ##contig lines is
    trusted as-is and left to the record-level comparison. A mismatch is a hard
    error because it would silently analyse zero variants.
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


def open_variant_file(path: Path, label: str) -> pysam.VariantFile:
    if not path.exists():
        sys.exit(f"[ERROR] {label} file does not exist: {path}")
    try:
        return pysam.VariantFile(str(path))
    except (ValueError, OSError) as exc:
        sys.exit(f"[ERROR] Cannot open {label} '{path}': {exc}")


def region_records(vcf: pysam.VariantFile, contig: str, start: int, end: int,
                   source: Path):
    """Yield records in a 1-based inclusive region, with a full-scan fallback.

    Indexed files are fetched directly. When an index is unavailable (or the
    contig is absent from the index), the file is scanned once and filtered on
    the fly, so the script also works with plain uncompressed VCFs. Contig names
    are compared case-insensitively; a prefix mismatch means the record is not in
    the requested region.
    """
    target = contig.lower()

    def in_region(record: pysam.VariantRecord) -> bool:
        return record.chrom.lower() == target and start <= record.pos <= end

    try:
        iterator = vcf.fetch(contig, start - 1, end)
        first = next(iterator, None)
    except (ValueError, KeyError, OSError):
        warn(f"{source}: indexed fetch failed for {contig}:{start}-{end}; scanning the whole file.")
        return (rec for rec in vcf if in_region(rec))
    if first is None:
        return iter(())

    def filtered():
        # Tabix bins are span-based: a long REF starting before the region can be
        # returned by fetch(). Keep only records whose POS is inside the region.
        if in_region(first):
            yield first
        for record in iterator:
            if in_region(record):
                yield record

    return filtered()


def is_biallelic(rec: pysam.VariantRecord) -> bool:
    """Keep simple biallelic records only.

    pysam returns alts=None for a site-only record whose ALT is '.', so the
    None case must be handled before any length check.
    """
    alts = rec.alts
    if alts is None or len(alts) != 1:
        return False

    alt = alts[0]
    return bool(alt) and alt not in (".", "*") and not alt.startswith("<")


def make_key(rec: pysam.VariantRecord) -> VariantKey:
    return (rec.chrom.lower(), rec.pos, rec.ref.upper(), rec.alts[0].upper())


def _first_number(value) -> float:
    if value is None:
        return 0.0
    if isinstance(value, (tuple, list)):
        return float(value[0]) if value else 0.0
    return float(value)


def gt_ac_an(rec: pysam.VariantRecord) -> Tuple[int, int]:
    """Count alternate alleles and called alleles from GT (subset-aware)."""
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
    """Return (AC, AN, AF), using INFO for sites-only VCFs and GT otherwise."""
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


def make_variant_info(rec: pysam.VariantRecord, ac: int, an: int, af: float) -> VariantInfo:
    return VariantInfo(
        key=make_key(rec),
        chrom=rec.chrom,
        pos=rec.pos,
        ref=rec.ref,
        alt=rec.alts[0],
        rsid=rec.id if rec.id else ".",
        ac=ac,
        an=an,
        af=af,
    )


def haplotype_row(rec: pysam.VariantRecord, n_samples: int) -> Tuple[np.ndarray, int]:
    """Encode gt[0]/gt[1] of every sample as a 0/1 haplotype row.

    Missing alleles are encoded as reference (0), matching the usual convention
    for a high-completion phased panel. The number of unphased genotypes is
    returned so the caller can warn about input quality.
    """
    row = np.zeros(2 * n_samples, dtype=np.int8)
    n_unphased = 0
    for index, sample in enumerate(rec.samples.values()):
        gt = sample.get("GT")
        if gt is None:
            continue
        if not sample.phased:
            n_unphased += 1
        if gt[0] is not None and gt[0] > 0:
            row[2 * index] = 1
        if len(gt) > 1 and gt[1] is not None and gt[1] > 0:
            row[2 * index + 1] = 1
    return row, n_unphased


def load_ref_panel(path: Path, chrom: str, start: int, end: int,
                   min_ac: int, max_ac: int) -> Tuple[CohortData, List[VariantInfo], np.ndarray]:
    """Read the reference panel and return candidates plus their haplotype matrix."""
    vcf = open_variant_file(path, "reference VCF")
    n_samples = len(vcf.header.samples)
    if n_samples == 0:
        sys.exit("[ERROR] --ref-vcf must contain samples (phased genotypes).")
        
    contig = resolve_contig(vcf.header, chrom, path)

    variants: Dict[VariantKey, VariantInfo] = {}
    candidate_infos: List[VariantInfo] = []
    candidate_rows: List[np.ndarray] = []
    n_unphased = 0
    for rec in region_records(vcf, contig, start, end, path):
        if not is_biallelic(rec):
            continue
        key = make_key(rec)
        if key in variants:
            continue
        ac, an, af = variant_counts(rec)
        if an == 0:
            continue
        info = make_variant_info(rec, ac, an, af)
        variants[key] = info
        if min_ac <= ac <= max_ac:
            row, unphased = haplotype_row(rec, n_samples)
            n_unphased += unphased
            candidate_infos.append(info)
            candidate_rows.append(row)
    vcf.close()

    if not variants:
        sys.exit(f"[ERROR] No biallelic variants found in {contig}:{start}-{end} of "
                 f"{path}; check that --region uses the same contig name as the VCF header.")

    matrix = (np.vstack(candidate_rows) if candidate_rows
              else np.zeros((0, 2 * n_samples), dtype=np.int8))
    cohort = CohortData("reference", n_samples, variants, n_unphased)
    log(f"Reference panel: {n_samples:,} samples, {len(variants):,} biallelic variants in "
        f"{contig}:{start}-{end}; {len(candidate_infos):,} candidates with "
        f"{min_ac} <= AC <= {max_ac}.")
    if n_unphased:
        warn(f"Reference panel: {n_unphased:,} candidate genotypes are unphased; "
             f"their allele order is taken as stored in the VCF.")
    return cohort, candidate_infos, matrix


def pairwise_r2(haplotypes: np.ndarray) -> np.ndarray:
    """Exact pairwise r2 between rows of a binary (M, 2N) haplotype matrix."""
    n_variants = haplotypes.shape[0]
    if n_variants == 0:
        return np.zeros((0, 0), dtype=np.float64)
    centered = haplotypes.astype(np.float64)
    centered -= centered.mean(axis=1, keepdims=True)
    norms = np.sqrt(np.einsum("ij,ij->i", centered, centered))
    denominator = np.outer(norms, norms)
    correlation = np.zeros((n_variants, n_variants), dtype=np.float64)
    np.divide(centered @ centered.T, denominator, out=correlation, where=denominator > 0)
    correlation = np.clip(correlation, -1.0, 1.0)
    return correlation * correlation


def _component_span(component: Sequence[int], infos: Sequence[VariantInfo]) -> int:
    positions = [infos[index].pos for index in component]
    return max(positions) - min(positions) + 1 if positions else 0


def _component_is_better(component: Sequence[int], current: Sequence[int],
                         infos: Sequence[VariantInfo]) -> bool:
    if len(component) != len(current):
        return len(component) > len(current)
    span = _component_span(component, infos)
    current_span = _component_span(current, infos)
    if span != current_span:
        return span > current_span
    return (min(component) if component else sys.maxsize) < (min(current) if current else sys.maxsize)


def largest_connected_component(r2: np.ndarray, infos: Sequence[VariantInfo],
                                threshold: float) -> np.ndarray:
    """Largest r2 >= threshold connected component (deterministic tie-breaking)."""
    n_variants = r2.shape[0]
    adjacency = r2 >= threshold
    np.fill_diagonal(adjacency, False)
    visited = np.zeros(n_variants, dtype=bool)
    best: List[int] = []
    for seed in range(n_variants):
        if visited[seed]:
            continue
        stack = [seed]
        visited[seed] = True
        component: List[int] = []
        while stack:
            node = stack.pop()
            component.append(node)
            neighbours = np.flatnonzero(adjacency[node] & ~visited)
            if neighbours.size:
                visited[neighbours] = True
                stack.extend(int(value) for value in neighbours)
        component.sort()
        if _component_is_better(component, best, infos):
            best = component
    return np.asarray(best, dtype=int)


def carrier_stats(tag_haplotypes: np.ndarray) -> CarrierStats:
    """Classify sample haplotypes by their dosage over the tag-SNP set."""
    n_haplotypes = tag_haplotypes.shape[1]
    if tag_haplotypes.shape[0] == 0 or n_haplotypes == 0:
        return CarrierStats(0, 0, 0, 0, 0, 0, 0.0, 0.0)
    scores = tag_haplotypes.astype(np.float64).mean(axis=0)
    complete = scores >= CORE_DOSAGE
    partial = (scores >= PARTIAL_DOSAGE) & (scores < CORE_DOSAGE)
    pairs = scores.reshape(-1, 2)
    hom = (pairs[:, 0] >= CORE_DOSAGE) & (pairs[:, 1] >= CORE_DOSAGE)
    het = (((pairs[:, 0] >= CORE_DOSAGE) & (pairs[:, 1] < CORE_DOSAGE)) |
           ((pairs[:, 1] >= CORE_DOSAGE) & (pairs[:, 0] < CORE_DOSAGE)))
    n_hom = int(hom.sum())
    n_het = int(het.sum())
    n_complete = int(complete.sum())
    return CarrierStats(
        n_haplotypes=n_haplotypes,
        n_complete=n_complete,
        n_het=n_het,
        n_hom=n_hom,
        n_partial=int(partial.sum()),
        n_carrier_samples=n_hom + n_het,
        hap_frequency=n_complete / n_haplotypes,
        mean_dosage=float(scores.mean()),
    )


def log_carrier_stats(label: str, stats: CarrierStats, n_tags: int) -> None:
    log(f"{label}: scored {n_tags} tag SNPs; {stats.n_complete:,}/{stats.n_haplotypes:,} "
        f"haplotypes are complete carriers ({stats.n_hom:,} HOM, {stats.n_het:,} HET; "
        f"{stats.n_carrier_samples:,} carrier samples); {stats.n_partial:,} potential "
        f"recombinant haplotype(s); haplotype frequency {stats.hap_frequency * 100:.3f}%.")


def load_sample_list(path: Path) -> List[str]:
    if not path.exists():
        sys.exit(f"[ERROR] Sample list does not exist: {path}")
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


def load_gene_model(path: Path, chrom: str, start: int, end: int) -> List[GeneExon]:
    """Read exon intervals from a BED file and clip them to the target region.

    BED is 0-based half-open, so start+1 is the first 1-based base and end is the
    1-based inclusive end. Rows on other contigs are ignored, following the same
    case-insensitive, prefix-preserving contig rule as --region. The fourth BED
    column is used as the exon label; unnamed rows are numbered in file order.
    """
    exons: List[GeneExon] = []
    with open(path) as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t") if "\t" in line else line.split()
            if not fields or fields[0].lower() in ("track", "browser"):
                continue
            if len(fields) < 3:
                warn(f"{path}:{line_number}: expected at least 3 BED columns; skipped.")
                continue
            if fields[0].lower() != chrom.lower():
                continue
            try:
                exon_start = int(fields[1]) + 1
                exon_end = int(fields[2])
            except ValueError:
                warn(f"{path}:{line_number}: non-integer BED coordinates; skipped.")
                continue
            if exon_end < exon_start:
                warn(f"{path}:{line_number}: empty BED interval; skipped.")
                continue
            clipped_start = max(exon_start, start)
            clipped_end = min(exon_end, end)
            if clipped_end < clipped_start:
                continue
            label = fields[3].strip() if len(fields) > 3 and fields[3].strip() else str(len(exons) + 1)
            exons.append((clipped_start, clipped_end, label))
    if not exons:
        warn(f"{path}: no exon intervals overlap {chrom}:{start}-{end}; "
             f"the gene-model panel is omitted.")
    return exons


def load_nipt_panel(path: Path, chrom: str, start: int, end: int,
                    keep_samples: Optional[List[str]],
                    tag_keys: Sequence[VariantKey]) -> Tuple[CohortData, np.ndarray, int]:
    """Read the NIPT cohort, subset QC-passing samples and score tag-SNP haplotypes."""
    vcf = open_variant_file(path, "NIPT VCF")
    if keep_samples is not None:
        available = set(vcf.header.samples)
        keep = [sample for sample in keep_samples if sample in available]
        missing = len(keep_samples) - len(keep)
        if missing:
            warn(f"{path}: {missing:,} requested clean samples are absent from the VCF.")
        if not keep:
            vcf.close()
            sys.exit("[ERROR] None of the --clean-nipt-samples IDs exist in --nipt-vcf.")
        vcf.subset_samples(keep)
    n_samples = len(vcf.header.samples)
    if n_samples == 0:
        vcf.close()
        sys.exit("[ERROR] --nipt-vcf must contain samples (imputed genotypes).")
    contig = resolve_contig(vcf.header, chrom, path)

    tag_index = {key: index for index, key in enumerate(tag_keys)}
    tag_haplotypes = np.zeros((len(tag_keys), 2 * n_samples), dtype=np.int8)
    n_tag_found = 0
    n_unphased = 0
    variants: Dict[VariantKey, VariantInfo] = {}
    for rec in region_records(vcf, contig, start, end, path):
        if not is_biallelic(rec):
            continue
        key = make_key(rec)
        if key in variants:
            continue
        ac, an, af = variant_counts(rec)
        if an == 0:
            continue
        variants[key] = make_variant_info(rec, ac, an, af)
        tag_position = tag_index.get(key)
        if tag_position is not None:
            row, unphased = haplotype_row(rec, n_samples)
            tag_haplotypes[tag_position] = row
            n_tag_found += 1
            n_unphased += unphased
    vcf.close()

    cohort = CohortData("NIPT", n_samples, variants, n_unphased)
    log(f"NIPT cohort: {n_samples:,} samples after subsetting, {len(variants):,} biallelic "
        f"variants in {contig}:{start}-{end}; {n_tag_found}/{len(tag_keys)} tag SNPs found.")
    if n_unphased:
        warn(f"NIPT cohort: {n_unphased:,} tag-SNP genotypes are unphased; "
             f"their allele order is taken as stored in the VCF.")
    return cohort, tag_haplotypes, n_tag_found


def load_kgp_panel(path: Path) -> Dict[str, str]:
    """Read a sample -> super_population table (TSV or whitespace separated)."""
    if not path.exists():
        sys.exit(f"[ERROR] 1KGP panel file does not exist: {path}")
    mapping: Dict[str, str] = {}
    sample_column = 0
    pop_column = 1
    header_seen = False
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = re.split(r"\s+", line)
            if not header_seen:
                header_seen = True
                lower = [field.lower() for field in fields]
                if "sample" in lower and "super_pop" in lower:
                    sample_column = lower.index("sample")
                    pop_column = lower.index("super_pop")
                    continue
            if len(fields) <= max(sample_column, pop_column):
                continue
            mapping[fields[sample_column]] = fields[pop_column].upper()
    if not mapping:
        sys.exit(f"[ERROR] No sample/population rows parsed from {path}")
    return mapping


def load_kgp_cohorts(path: Path, chrom: str, start: int, end: int,
                     sample2pop: Dict[str, str]) -> Tuple[Dict[str, Dict[VariantKey, Tuple[int, int]]],
                                                          Dict[str, int], List[str]]:
    """Collect per-super-population AC/AN for every biallelic variant in the region."""
    vcf = open_variant_file(path, "1KGP VCF")
    sample_names = list(vcf.header.samples)
    observed_pops = {sample2pop[name].upper() for name in sample_names if name in sample2pop}
    pops = [pop for pop in SUPER_POP_ORDER if pop in observed_pops]
    pops.extend(sorted(observed_pops - set(pops)))
    if not pops:
        vcf.close()
        sys.exit("[ERROR] No --kgp-panel samples match the samples in --kgp-vcf.")
    pop_index = {pop: index for index, pop in enumerate(pops)}
    sample_pop = np.asarray(
        [pop_index.get(sample2pop.get(name, "").upper(), -1) for name in sample_names],
        dtype=np.int64,
    )
    n_by_pop = np.zeros(len(pops), dtype=np.int64)
    for pop_position in sample_pop:
        if pop_position >= 0:
            n_by_pop[pop_position] += 1
    called_by_pop = {pop: int(n_by_pop[index]) for index, pop in enumerate(pops)}
    sample_name_set = set(sample_names)
    n_panel_missing = sum(1 for name in sample2pop if name not in sample_name_set)
    if n_panel_missing:
        warn(f"1KGP panel: {n_panel_missing:,} panel samples are absent from the VCF.")

    contig = resolve_contig(vcf.header, chrom, path)
    counts: Dict[str, Dict[VariantKey, Tuple[int, int]]] = {pop: {} for pop in pops}
    for rec in region_records(vcf, contig, start, end, path):
        if not is_biallelic(rec):
            continue
        
        key = make_key(rec)
        ac = np.zeros(len(pops), dtype=np.int64)
        an = np.zeros(len(pops), dtype=np.int64)
        for index, sample in enumerate(rec.samples.values()):
            pop_position = int(sample_pop[index])
            if pop_position < 0:
                continue
            
            gt = sample.get("GT")
            if gt is None:
                continue
            
            for allele in gt:
                if allele is None:
                    continue
                
                an[pop_position] += 1
                if allele > 0:
                    ac[pop_position] += 1
                    
        for index, pop in enumerate(pops):
            if an[index] > 0:
                counts[pop][key] = (int(ac[index]), int(an[index]))
    vcf.close()

    if not any(counts.values()):
        sys.exit(f"[ERROR] No biallelic variants found in {contig}:{start}-{end} of "
                 f"{path}; check that --region uses the same contig name as the VCF header.")

    log("1KGP super-populations: " + ", ".join(
        f"{pop}={called_by_pop[pop]:,}" for pop in pops) + " samples.")
    
    return counts, called_by_pop, pops


def _jackknife_fst(numerator: np.ndarray, denominator: np.ndarray) -> Tuple[float, float, float]:
    """Leave-one-variant-out jackknife SE and normal-approximation 95% CI.

    Variants are assumed to be roughly independent. Strong LD among the usable
    sites (for example a tag set of perfectly linked SNPs) makes this SE a lower
    bound on the sampling error, not a calibrated interval.
    """
    length = numerator.size
    if length < 2:
        return float("nan"), float("nan"), float("nan")
    total_num = float(numerator.sum())
    total_den = float(denominator.sum())
    if total_den <= 0.0:
        return float("nan"), float("nan"), float("nan")
    leave_den = total_den - denominator
    values = np.divide(total_num - numerator, leave_den,
                       out=np.full(length, np.nan), where=leave_den > 0)
    if not np.all(np.isfinite(values)):
        return float("nan"), float("nan"), float("nan")
    mean = float(values.mean())
    se = float(np.sqrt((length - 1) / length * np.square(values - mean).sum()))
    fst = total_num / total_den
    return se, fst - 1.96 * se, fst + 1.96 * se


def hudson_fst(keys: Sequence[VariantKey],
               counts_a: Dict[VariantKey, Tuple[int, int]],
               counts_b: Dict[VariantKey, Tuple[int, int]],
               n_a: int, n_b: int) -> FstResult:
    """Vectorised Bhatia et al. (2013) ratio-of-averages Hudson FST.

    Missing variants in either population are filled with AC=0 and AN=2N. The
    terms n_a-1 / n_b-1 use allele counts (AN), following the Hudson estimator.
    """
    n_total = len(keys)
    if n_total == 0 or n_a <= 0 or n_b <= 0:
        return FstResult(float("nan"), n_total, 0)

    ac_a = np.fromiter((counts_a.get(key, (0, 2 * n_a))[0] for key in keys),
                       dtype=np.float64, count=n_total)
    an_a = np.fromiter((counts_a.get(key, (0, 2 * n_a))[1] for key in keys),
                       dtype=np.float64, count=n_total)
    ac_b = np.fromiter((counts_b.get(key, (0, 2 * n_b))[0] for key in keys),
                       dtype=np.float64, count=n_total)
    an_b = np.fromiter((counts_b.get(key, (0, 2 * n_b))[1] for key in keys),
                       dtype=np.float64, count=n_total)

    valid = (an_a >= 2) & (an_b >= 2)
    if not np.any(valid):
        return FstResult(float("nan"), n_total, 0)
    p_a = np.divide(ac_a, an_a, out=np.zeros_like(ac_a), where=valid)
    p_b = np.divide(ac_b, an_b, out=np.zeros_like(ac_b), where=valid)

    # Subtract before the where() so a site with AN=1 never divides by zero;
    # those sites are dropped below anyway, but numpy still evaluates every term.
    denom_a = np.where(an_a > 1, an_a - 1.0, 1.0)
    denom_b = np.where(an_b > 1, an_b - 1.0, 1.0)
    numerator_k = ((p_a - p_b) ** 2
                   - p_a * (1.0 - p_a) / denom_a
                   - p_b * (1.0 - p_b) / denom_b)
    denominator_k = p_a * (1.0 - p_b) + p_b * (1.0 - p_a)

    # A site fixed for the same allele in both populations has D_k = 0 and
    # contributes nothing; counting it in n_used would overstate the evidence.
    usable = valid & (denominator_k > 0.0)
    if not np.any(usable):
        return FstResult(float("nan"), n_total, 0)
    numerator = float(numerator_k[usable].sum())
    denominator = float(denominator_k[usable].sum())
    fst = numerator / denominator if denominator > 0 else float("nan")
    se, ci_low, ci_high = _jackknife_fst(numerator_k[usable], denominator_k[usable])
    return FstResult(fst, n_total, int(usable.sum()), se, ci_low, ci_high)


def mean_sem(values: Sequence[Optional[float]]) -> Tuple[float, float]:
    array = np.asarray([value for value in values
                        if value is not None and np.isfinite(value)], dtype=np.float64)
    if array.size == 0:
        return float("nan"), float("nan")
    mean = float(array.mean())
    sem = float(array.std(ddof=1) / np.sqrt(array.size)) if array.size > 1 else 0.0
    return mean, sem


def _format_float(value: float, digits: int) -> str:
    return f"{value:.{digits}f}" if value is not None and np.isfinite(value) else "NA"


def write_tag_table(path: Path, tag_infos: Sequence[VariantInfo], tag_r2: np.ndarray,
                    nipt_variants: Dict[VariantKey, VariantInfo],
                    kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]],
                    pop_columns: Sequence[str]) -> None:
    n_tags = len(tag_infos)
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        header = ["chrom", "pos", "rsid", "ref", "alt", "ref_ac", "ref_an", "ref_af",
                  "nipt_ac", "nipt_an", "nipt_af"]
        header.extend(f"af_{pop}" for pop in pop_columns)
        header.append("mean_r2_to_core")
        writer.writerow(header)

        for index, info in enumerate(tag_infos):
            if n_tags > 1:
                mean_r2 = float((tag_r2[index].sum() - tag_r2[index, index]) / (n_tags - 1))
            else:
                mean_r2 = float("nan")
            nipt = nipt_variants.get(info.key)
            row: List[object] = [info.chrom, info.pos, info.rsid, info.ref, info.alt,
                                 info.ac, info.an, _format_float(info.af, 6)]
            if nipt is None:
                row.extend(["NA", "NA", "NA"])
            else:
                row.extend([nipt.ac, nipt.an, _format_float(nipt.af, 6)])
            for pop in pop_columns:
                pair = kgp_counts.get(pop, {}).get(info.key)
                row.append(_format_float(pair[0] / pair[1], 6)
                           if pair is not None and pair[1] > 0 else "NA")
            row.append(_format_float(mean_r2, 4))
            writer.writerow(row)


def write_fst_table(path: Path, rows: Sequence[Dict[str, object]]) -> None:
    fieldnames = ["comparison", "variant_set", "n_variants_total", "n_variants_used",
                  "fst", "fst_se", "fst_ci_low", "fst_ci_high",
                  "n_ref_samples", "n_kgp_samples"]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            output = dict(row)
            for name in ("fst", "fst_se", "fst_ci_low", "fst_ci_high"):
                output[name] = _format_float(float(row[name]), 6)
            writer.writerow(output)


def _panel_gene(ax, tag_infos: Sequence[VariantInfo], exons: Sequence[GeneExon],
                region_start: int, region_end: int, chrom: str) -> None:
    """Panel A: optional gene model with tag-SNP positions."""
    ax.hlines(0.0, region_start, region_end, color="#222222", lw=1.6, zorder=2)
    if exons:
        # Short exons are invisible at 100-kb scale, so each box is widened around
        # its true centre to stay legible in the schematic.
        min_width = max((region_end - region_start + 1) * 0.006, 1.0)
        for exon_start, exon_end, label in exons:
            width = max(exon_end - exon_start + 1, min_width)
            left = (exon_start + exon_end) / 2.0 - width / 2.0
            ax.add_patch(Rectangle((left, -0.16), width, 0.32,
                                   facecolor="#1f4e79", edgecolor="none", zorder=3))
            ax.text((exon_start + exon_end) / 2.0, -0.30, label,
                    ha="center", va="top", fontsize=6.5, color="#1f4e79")
        ax.text(region_end, -0.52, "Exon boxes widened to a minimum visible width",
                ha="right", va="bottom", fontsize=5.8, color="#777777")

    positions = np.asarray([info.pos for info in tag_infos], dtype=np.float64)
    if positions.size:
        ax.vlines(positions, 0.22, 0.96, color="#c0392b", lw=1.0, zorder=2)
        ax.scatter(positions, np.full(positions.size, 0.96), s=12, c="#c0392b",
                   edgecolors="none", zorder=3)
        ax.text(region_start, 1.10, f"Tag SNPs (n={positions.size})", color="#c0392b",
                fontsize=6.5, ha="left", va="bottom")

    ax.set_xlim(region_start - 500, region_end + 500)
    # Without a gene model there is nothing below the baseline, so drop the
    # negative space that the exon boxes and their labels would otherwise need.
    ax.set_ylim(-0.62 if exons else -0.05, 1.18)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
        
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value / 1e6:.3f}"))
    ax.set_xlabel(f"{chrom} position (Mb, GRCh38)")
    span = (max(info.pos for info in tag_infos) - min(info.pos for info in tag_infos) + 1
            if tag_infos else 0)
    ax.set_title(f"A  {'Gene model and ' if exons else ''}{len(tag_infos)} captured tag SNPs "
                 f"(span {span:,} bp)", loc="left", fontsize=9, fontweight="bold")


def _panel_ld(ax, tag_infos: Sequence[VariantInfo], tag_r2: np.ndarray) -> None:
    """Panel B: lower-triangle LD r2 heatmap of the captured tag-SNP set."""
    n_tags = len(tag_infos)
    if n_tags == 0:
        ax.text(0.5, 0.5, "No tag SNPs captured", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_axis_off()
        return
    data = np.array(tag_r2, dtype=np.float64, copy=True)
    mask = np.triu(np.ones_like(data, dtype=bool), k=1) | ~np.isfinite(data)
    masked = np.ma.array(data, mask=mask)
    image = ax.imshow(masked, cmap="magma", vmin=0.0, vmax=1.0, origin="upper",
                      interpolation="nearest", aspect="equal")
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=0.046, pad=0.03)
    colorbar.set_label("Pairwise LD r²", fontsize=8)
    colorbar.ax.tick_params(labelsize=7)

    step = max(1, int(np.ceil(n_tags / 8.0)))
    ticks = list(range(0, n_tags, step))
    if ticks[-1] != n_tags - 1:
        ticks.append(n_tags - 1)
    labels = [f"{tag_infos[index].pos / 1e6:.3f}" for index in ticks]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6.5)
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xlabel("Tag SNP position (Mb)", fontsize=8)
    ax.set_ylabel("Tag SNP position (Mb)", fontsize=8)
    ax.set_title("B  Captured haplotype LD block", loc="left", fontsize=9, fontweight="bold")


def _panel_frequency(ax, n_ref: int, n_nipt: int, ref_values: Sequence[float],
                     nipt_values: Sequence[Optional[float]],
                     pops: Sequence[str], pop_values: Dict[str, Sequence[Optional[float]]],
                     pop_samples: Dict[str, int], fst_tag: Dict[str, float]) -> None:
    """Panel C: mean tag-SNP AF in the reference, NIPT and 1KGP cohorts."""
    categories = [f"Reference\n(N={n_ref:,})", f"NIPT\n(N={n_nipt:,})"]
    means: List[float] = []
    errors: List[float] = []
    ref_mean, ref_sem = mean_sem(ref_values)
    means.append(ref_mean)
    errors.append(ref_sem)
    nipt_mean, nipt_sem = mean_sem(nipt_values)
    means.append(nipt_mean)
    errors.append(nipt_sem)
    for pop in pops:
        mean, sem = mean_sem(pop_values.get(pop, ()))
        fst = fst_tag.get(pop, float("nan"))
        fst_label = f"\nFst={fst:.3f}" if np.isfinite(fst) else ""
        categories.append(f"1KGP {pop}\n(N={pop_samples.get(pop, 0):,}){fst_label}")
        means.append(mean)
        errors.append(sem)

    x_positions = np.arange(len(categories))
    palette = ["#2c7fb8", "#e6550d"] + [plt.get_cmap("tab10")(index)
                                         for index in range(2, 2 + len(pops))]
    heights = np.asarray([0.0 if not np.isfinite(value) else value * 100.0 for value in means])
    yerr = np.asarray([0.0 if not np.isfinite(value) else value * 100.0 for value in errors])
    ax.bar(x_positions, heights, yerr=yerr, capsize=2.0, color=palette[:len(categories)],
           edgecolor="white", linewidth=0.6, zorder=2)

    y_limit = max(float(np.nanmax(heights + yerr)) if len(heights) else 0.0, 0.1)
    for x_value, height, error, mean in zip(x_positions, heights, yerr, means):
        if not np.isfinite(mean):
            ax.text(x_value, 0.02 * y_limit, "NA", ha="center", va="bottom", fontsize=6.5)
            continue
        ax.text(x_value, height + error + 0.02 * y_limit, f"{mean * 100:.2f}",
                ha="center", va="bottom", fontsize=6.5)

    ax.set_xticks(x_positions)
    ax.set_xticklabels(categories, rotation=0, ha="center", fontsize=6.3)
    ax.set_ylabel("Mean tag-SNP allele frequency (%)", fontsize=8)
    ax.set_ylim(0, y_limit * 1.55)
    ax.grid(axis="y", color="#e5e5e5", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title("C  Cross-cohort frequency and Fst", loc="left",
                 fontsize=9, fontweight="bold")
    ax.text(0.0, -0.34, "Fst: Hudson ratio-of-averages vs the reference panel "
                        "(tag-SNP set).", transform=ax.transAxes,
            fontsize=6.2, color="#555555")


def plot_figure1(path: Path, tag_infos: Sequence[VariantInfo], tag_r2: np.ndarray,
                 n_ref: int, n_nipt: int, ref_values: Sequence[float],
                 nipt_values: Sequence[Optional[float]], pops: Sequence[str],
                 pop_values: Dict[str, Sequence[Optional[float]]],
                 pop_samples: Dict[str, int], fst_tag: Dict[str, float],
                 region_start: int, region_end: int, chrom: str,
                 exons: Sequence[GeneExon]) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    figure = plt.figure(figsize=(12.5, 9.8))
    grid = figure.add_gridspec(2, 2, height_ratios=(1.0, 2.35),
                               width_ratios=(1.22, 1.0), hspace=0.42, wspace=0.30)
    ax_a = figure.add_subplot(grid[0, :])
    ax_b = figure.add_subplot(grid[1, 0])
    ax_c = figure.add_subplot(grid[1, 1])

    _panel_gene(ax_a, tag_infos, exons, region_start, region_end, chrom)
    _panel_ld(ax_b, tag_infos, tag_r2)
    _panel_frequency(ax_c, n_ref, n_nipt, ref_values, nipt_values, pops,
                     pop_values, pop_samples, fst_tag)

    figure.suptitle(f"{chrom}:{region_start:,}-{region_end:,} conserved haplotype, "
                    f"LD block and cross-cohort allele frequencies", fontsize=12, y=0.98)
    figure.savefig(path, bbox_inches="tight")
    plt.close(figure)


def _pearson_r2(x: np.ndarray, y: np.ndarray) -> float:
    if x.size < 2 or y.size < 2:
        return float("nan")
    if float(np.std(x)) == 0.0 or float(np.std(y)) == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1] ** 2)


def plot_figure2(path: Path, ref_variants: Dict[VariantKey, VariantInfo],
                 nipt_variants: Dict[VariantKey, VariantInfo],
                 tag_keys: Sequence[VariantKey], n_ref: int, min_ac: float,
                 region_label: str) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    figure, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(13.0, 5.6))
    threshold_af = min_ac / (2.0 * n_ref) if n_ref > 0 else float("nan")

    # Panel A: reference versus NIPT allele frequency on log-log axes.
    shared_keys = [key for key, ref_info in ref_variants.items()
                   if key in nipt_variants and ref_info.af > 0
                   and nipt_variants[key].af > 0]
    if shared_keys:
        ref_af = np.asarray([ref_variants[key].af for key in shared_keys])
        nipt_af = np.asarray([nipt_variants[key].af for key in shared_keys])
        above = ref_af >= threshold_af
        tag_key_set = set(tag_keys)
        tag_mask = np.asarray([key in tag_key_set for key in shared_keys])
        ax_a.scatter(ref_af[~above], nipt_af[~above], s=13, c="#bdbdbd", alpha=0.75,
                     edgecolors="none", label="AF below cutoff")
        ax_a.scatter(ref_af[above], nipt_af[above], s=15, c="#3182bd", alpha=0.85,
                     edgecolors="none", label="AF at/above cutoff")
        if np.any(tag_mask):
            ax_a.scatter(ref_af[tag_mask], nipt_af[tag_mask], s=42, marker="D",
                         facecolors="none", edgecolors="#e6550d", linewidths=1.1,
                         label="Haplotype tag SNPs", zorder=5)
        lower = max(float(min(ref_af.min(), nipt_af.min())), 1e-6)
        upper = float(max(ref_af.max(), nipt_af.max()))
        ax_a.plot([lower, upper], [lower, upper], ls="--", color="black", lw=0.9,
                  label="y = x")
        r2_above = _pearson_r2(np.log10(ref_af[above]), np.log10(nipt_af[above]))
        r2_all = _pearson_r2(np.log10(ref_af), np.log10(nipt_af))
        ax_a.axvline(threshold_af, color="#e6550d", ls=":", lw=1.0)
        if np.isfinite(threshold_af):
            ax_a.text(threshold_af * 1.06, lower * 1.5,
                      f"MAC={int(min_ac)} (AF={threshold_af * 100:.3f}%)",
                      rotation=90, va="bottom", ha="left", fontsize=6.5,
                      color="#e6550d")
            
        ax_a.text(0.03, 0.97,
                  f"Pearson R² = {r2_above:.4f} (AF ≥ cutoff)\n"
                  f"Pearson R² = {r2_all:.4f} (all shared)\n"
                  f"n = {len(shared_keys):,} shared variants (AF > 0 in both)",
                  transform=ax_a.transAxes, va="top", ha="left", fontsize=6.8,
                  bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                            edgecolor="#cccccc", alpha=0.9))
        ax_a.set_xscale("log")
        ax_a.set_yscale("log")
        ax_a.set_xlim(lower * 0.8, upper * 1.25)
        ax_a.set_ylim(lower * 0.8, upper * 1.25)
    else:
        ax_a.text(0.5, 0.5, "No shared variants with AF > 0", ha="center", va="center",
                  transform=ax_a.transAxes)
    ax_a.set_xlabel("Reference panel allele frequency (log scale)")
    ax_a.set_ylabel("NIPT imputed allele frequency (log scale)")
    ax_a.set_title("A  Reference vs NIPT allele-frequency concordance", loc="left",
                   fontsize=9, fontweight="bold")
    ax_a.legend(loc="lower right", fontsize=6.3, frameon=True)

    # Panel B: imputation recovery by reference minor allele count.
    recovery_labels: List[str] = []
    recovery_rates: List[float] = []
    recovery_counts: List[Tuple[int, int]] = []
    if ref_variants:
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
            total = int(mask.sum())
            hits = int(detected[mask].sum())
            recovery_labels.append(label)
            recovery_rates.append(hits / total if total else 0.0)
            recovery_counts.append((hits, total))
    else:
        recovery_labels = [label for _, _, label in RECOVERY_BINS]
        recovery_rates = [0.0] * len(RECOVERY_BINS)
        recovery_counts = [(0, 0)] * len(RECOVERY_BINS)

    x_positions = np.arange(len(recovery_labels))
    bars = ax_b.bar(x_positions, np.asarray(recovery_rates) * 100.0,
                    color="#41ab5d", edgecolor="white", linewidth=0.7, zorder=2)
    
    for bar, (hits, total) in zip(bars, recovery_counts):
        ax_b.text(bar.get_x() + bar.get_width() / 2.0,
                  bar.get_height() + 1.5, f"{hits}/{total}",
                  ha="center", va="bottom", fontsize=6.5)
        
    ax_b.set_xticks(x_positions)
    ax_b.set_xticklabels(recovery_labels)
    ax_b.set_xlabel("Reference-panel minor allele count (MAC)")
    ax_b.set_ylabel("NIPT imputation recovery rate (%)")
    # Extra headroom keeps the overall-recovery annotation clear of the bar labels.
    ax_b.set_ylim(0.0, 118.0)
    ax_b.grid(axis="y", color="#e5e5e5", lw=0.6, zorder=0)
    ax_b.set_axisbelow(True)
    ax_b.set_title("B  Imputation recovery by reference MAC", loc="left",
                   fontsize=9, fontweight="bold")
    
    if recovery_counts and sum(total for _, total in recovery_counts) > 0:
        overall_hits = sum(hits for hits, _ in recovery_counts)
        overall_total = sum(total for _, total in recovery_counts)
        ax_b.text(0.98, 0.985,
                  f"Overall {overall_hits}/{overall_total} ({overall_hits / overall_total * 100:.1f}%)",
                  transform=ax_b.transAxes, 
                  ha="right", 
                  va="top", 
                  fontsize=6.8,
                  bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                            edgecolor="#cccccc", alpha=0.9))

    figure.suptitle(f"NIPT imputation concordance and recovery across {region_label}",
                    fontsize=12, y=1.02)
    figure.savefig(path, bbox_inches="tight")
    plt.close(figure)


def _format_fst(value: float) -> str:
    """Format an FST estimate at three decimals without a distracting negative zero."""
    text = f"{value:.3f}"
    return "0.000" if text == "-0.000" else text


def plot_fst_comparison(path: Path, pops: Sequence[str],
                        fst_rows: Sequence[Dict[str, object]],
                        pop_samples: Dict[str, int], n_ref: int) -> None:
    """Double-column Hudson FST comparison across 1KGP super-populations.

    A dumbbell plot of the tag-SNP set against the region-wide union, with 95%
    leave-one-variant-out jackknife CIs. The right text column carries the
    estimate and the usable/total variant count, so the evidence behind each
    point travels with the figure instead of a separate panel.
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    tag_colour = "#2166ac"
    region_colour = "#b2182b"

    rows_by_pop: Dict[str, Dict[str, Dict[str, object]]] = {}
    for row in fst_rows:
        comparison = str(row["comparison"])
        pop = comparison[len("REF_vs_"):] if comparison.startswith("REF_vs_") else comparison
        rows_by_pop.setdefault(pop, {})[str(row["variant_set"])] = row
    
    visible_pops = [pop for pop in pops if pop in rows_by_pop]
    if not visible_pops:
        warn(f"No FST rows for {path}; the FST comparison figure is skipped.")
        return

    def vector(variant_set: str, field: str) -> np.ndarray:
        return np.asarray([
            float(rows_by_pop[pop][variant_set][field]) for pop in visible_pops
        ], dtype=np.float64)

    tag_values = vector("haplotype_tag_snps", "fst")
    region_values = vector("region_all", "fst")
    tag_low = vector("haplotype_tag_snps", "fst_ci_low")
    tag_high = vector("haplotype_tag_snps", "fst_ci_high")
    region_low = vector("region_all", "fst_ci_low")
    region_high = vector("region_all", "fst_ci_high")
    
    finite = np.concatenate([array[np.isfinite(array)] for array in
                             (tag_values, region_values, tag_low, tag_high,
                              region_low, region_high)])
    
    if finite.size:
        low = min(0.0, float(finite.min()))
        high = max(0.0, float(finite.max()))
    else:
        low, high = -0.05, 0.05
        
    margin = max(high - low, 0.05) * 0.12

    figure = plt.figure(figsize=(7.2, 3.5))
    ax = figure.add_axes([0.12, 0.17, 0.63, 0.74])
    text_transform = ax.get_yaxis_transform()

    # y grows downwards, so y - offset sits visually above the row centre. The tag
    # marker is drawn last and the region marker is hollow, so a near-zero tag value
    # stays visible when both estimates almost coincide (EAS).
    y_positions = np.arange(len(visible_pops), dtype=np.float64)
    for y, tag_value, region_value, t_low, t_high, r_low, r_high in zip(
            y_positions, tag_values, region_values, tag_low, tag_high,
            region_low, region_high
    ):
        if np.isfinite(tag_value) and np.isfinite(region_value):
            ax.plot([tag_value, region_value], [y, y], color="#b0b0b0", lw=1.0, zorder=1)
        
        if np.isfinite(region_value):
            if np.isfinite(r_low) and np.isfinite(r_high):
                ax.errorbar([region_value], [y],
                            xerr=[[max(region_value - r_low, 0.0)],
                                  [max(r_high - region_value, 0.0)]],
                            fmt="none", ecolor=region_colour, elinewidth=0.9,
                            capsize=2.2, capthick=0.9, zorder=2)
                
            ax.scatter([region_value], [y], s=40, marker="s", facecolors="none",
                       edgecolors=region_colour, linewidths=1.2, zorder=3)
            ax.text(1.04, y + 0.17,
                    f"{_format_fst(region_value)}  "
                    f"[{_format_fst(r_low)}, {_format_fst(r_high)}]",
                    transform=text_transform, ha="left", va="center",
                    fontsize=6.0, fontfamily="DejaVu Sans Mono", color=region_colour)
        
        if np.isfinite(tag_value):
            if np.isfinite(t_low) and np.isfinite(t_high):
                ax.errorbar([tag_value], [y],
                            xerr=[[max(tag_value - t_low, 0.0)],
                                  [max(t_high - tag_value, 0.0)]],
                            fmt="none", ecolor=tag_colour, elinewidth=0.9,
                            capsize=2.2, capthick=0.9, zorder=2)
            ax.scatter([tag_value], [y], s=36, marker="o", color=tag_colour,
                       edgecolors="white", linewidths=0.8, zorder=4)
            ax.text(1.04, y - 0.17,
                    f"{_format_fst(tag_value)}  "
                    f"[{_format_fst(t_low)}, {_format_fst(t_high)}]",
                    transform=text_transform, ha="left", va="center",
                    fontsize=6.0, fontfamily="DejaVu Sans Mono", color=tag_colour)

    ax.text(1.04, -0.62, "F$_{ST}$  [95% CI]", transform=text_transform,
            ha="left", va="center", fontsize=6.0, color="#666666")
    
    ax.axvline(0.0, color="#666666", ls="--", lw=0.8, zorder=1)
    ax.set_xlim(low - margin, high + margin)
    ax.set_ylim(len(visible_pops) - 0.5, -0.75)
    ax.set_yticks(y_positions)
    ax.set_yticklabels([f"{pop} (N={pop_samples.get(pop, 0):,})"
                        for pop in visible_pops], fontsize=7.0)
    ax.set_xlabel("Hudson $F_{ST}$ (ratio of averages)", fontsize=8)
    ax.grid(axis="x", color="#e8e8e8", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
        
    ax.tick_params(axis="y", length=0, pad=2)

    handles = [Line2D([], [], marker="o", linestyle="", color=tag_colour,
                      label="Haplotype tag SNPs"),
               Line2D([], [], marker="s", linestyle="", markerfacecolor="white",
                      markeredgecolor=region_colour, label="Region-wide union")]
    ax.legend(handles=handles, loc="upper right", fontsize=6.0, frameon=False,
              handletextpad=0.4, borderaxespad=0.2)

    figure.suptitle(f"Hudson $F_{{ST}}$ of the East Asian reference panel (N={n_ref:,}) "
                    f"against 1KGP super-populations", fontsize=9, x=0.01, ha="left",
                    y=0.97)
    figure.text(0.01, 0.015,
                "F$_{ST}$: Bhatia et al. (2013) ratio of averages; error bars are 95% "
                "leave-one-variant-out jackknife CIs.\n"
                "Sites fixed for the same allele in both populations (D=0) are excluded; "
                "strong LD makes the CI a lower bound; variant counts are in fst_summary.tsv.",
                fontsize=5.8, color="#666666")
    
    figure.savefig(path, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    for label, path in (("--ref-vcf", args.ref_vcf), ("--nipt-vcf", args.nipt_vcf)):
        if not path.exists():
            sys.exit(f"[ERROR] {label} does not exist: {path}")
    if args.clean_nipt_samples is not None and not args.clean_nipt_samples.exists():
        sys.exit(f"[ERROR] --clean-nipt-samples does not exist: {args.clean_nipt_samples}")
    if args.kgp_vcf is not None and not args.kgp_vcf.exists():
        sys.exit(f"[ERROR] --kgp-vcf does not exist: {args.kgp_vcf}")
    if args.kgp_panel is not None and not args.kgp_panel.exists():
        sys.exit(f"[ERROR] --kgp-panel does not exist: {args.kgp_panel}")
    if args.gene_model is not None and not args.gene_model.exists():
        sys.exit(f"[ERROR] --gene-model does not exist: {args.gene_model}")

    chrom, region_start, region_end = parse_region(args.region)
    out_prefix = args.out_prefix
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    log(f"Target region: {args.region} -> {chrom}:{region_start}-{region_end} "
        f"(1-based, inclusive).")
    
    gene_exons: List[GeneExon] = []
    if args.gene_model is not None:
        gene_exons = load_gene_model(args.gene_model, chrom, region_start, region_end)
        log(f"Gene model: {len(gene_exons)} exon interval(s) from {args.gene_model}.")

    ref_cohort, candidate_infos, candidate_hap = load_ref_panel(
        args.ref_vcf, chrom, region_start, region_end, args.min_ac, args.max_ac
    )
    
    if not candidate_infos:
        sys.exit("[ERROR] No reference-panel variants satisfy --min-ac/--max-ac; "
                 "check the region, allele counts and the VCF sample set.")
        
    r2 = pairwise_r2(candidate_hap)
    core_indices = largest_connected_component(r2, candidate_infos, args.r2_thresh)
    if core_indices.size == 0:
        sys.exit("[ERROR] No tag-SNP connected component could be built.")
    if core_indices.size == 1:
        warn("Only one tag SNP passed --r2-thresh; the haplotype call will be based on "
             "that single site. Consider lowering --r2-thresh or widening the AC range.")

    order = sorted(range(core_indices.size),
                   key=lambda index: (candidate_infos[core_indices[index]].pos,
                                      candidate_infos[core_indices[index]].ref,
                                      candidate_infos[core_indices[index]].alt))
    
    core_indices = core_indices[np.asarray(order, dtype=int)]
    tag_infos = [candidate_infos[index] for index in core_indices]
    tag_hap_ref = candidate_hap[core_indices]
    tag_r2 = r2[np.ix_(core_indices, core_indices)]
    tag_keys = [info.key for info in tag_infos]
    tag_span = max(info.pos for info in tag_infos) - min(info.pos for info in tag_infos) + 1
    tag_af = [info.af for info in tag_infos]
    
    log(f"Captured haplotype: {len(tag_infos)} tag SNPs, span {tag_span:,} bp, "
        f"AF {min(tag_af) * 100:.3f}%-{max(tag_af) * 100:.3f}%.")
    
    stats_ref = carrier_stats(tag_hap_ref)
    log_carrier_stats("Reference panel", stats_ref, len(tag_infos))

    clean_samples = (load_sample_list(args.clean_nipt_samples)
                     if args.clean_nipt_samples is not None else None)
    
    nipt_cohort, tag_hap_nipt, n_tag_found = load_nipt_panel(
        args.nipt_vcf, chrom, region_start, region_end, clean_samples, tag_keys
    )
    if n_tag_found < len(tag_keys):
        warn(f"{len(tag_keys) - n_tag_found} tag SNP(s) are absent or fully missing "
             f"from the NIPT cohort.")
    
    # Score against the full tag set, not only the polymorphic rows: dropping a
    # monomorphic/missing site shrinks the denominator and would silently promote
    # partial haplotypes to complete carriers.
    n_monomorphic = int((tag_hap_nipt.sum(axis=1) == 0).sum())
    if n_monomorphic:
        warn(f"{n_monomorphic} NIPT tag SNP(s) are monomorphic or absent and therefore "
             f"contribute a zero dosage; NIPT carrier frequencies are conservative.")
        
    if n_tag_found == 0:
        warn("No tag SNP is present in the NIPT cohort; NIPT carrier statistics are skipped.")
        stats_nipt: Optional[CarrierStats] = None
    else:
        stats_nipt = carrier_stats(tag_hap_nipt)
        log_carrier_stats("NIPT cohort", stats_nipt, len(tag_keys))

    tag_table = Path(f"{out_prefix}.haplotype_tag_snps.tsv")
    fst_table = Path(f"{out_prefix}.fst_summary.tsv")
    figure1 = Path(f"{out_prefix}.Figure1_LD_FST.pdf")
    figure2 = Path(f"{out_prefix}.Figure2_Concordance.pdf")
    fst_figure = Path(f"{out_prefix}.Figure3_FST_Comparison.pdf")

    ref_counts = {key: (info.ac, info.an) for key, info in ref_cohort.variants.items()}
    kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]] = {}
    kgp_samples: Dict[str, int] = {}
    pops: List[str] = []
    fst_rows: List[Dict[str, object]] = []
    fst_tag: Dict[str, float] = {}
    if args.kgp_vcf is not None and args.kgp_panel is not None:
        sample2pop = load_kgp_panel(args.kgp_panel)
        kgp_counts, kgp_samples, pops = load_kgp_cohorts(
            args.kgp_vcf, chrom, region_start, region_end, sample2pop)
        
        union_keys = set(ref_cohort.variants) | set(nipt_cohort.variants)
        for pop in pops:
            union_keys |= set(kgp_counts[pop])
        
        union_keys_list = sorted(union_keys, key=lambda key: (key[1], key[2], key[3]))
        for pop in pops:
            tag_result = hudson_fst(tag_keys, ref_counts, kgp_counts[pop],
                                    ref_cohort.n_samples, kgp_samples[pop])
            region_result = hudson_fst(union_keys_list, ref_counts, kgp_counts[pop],
                                       ref_cohort.n_samples, kgp_samples[pop])
            
            fst_tag[pop] = tag_result.fst
            for variant_set, result in (("haplotype_tag_snps", tag_result), ("region_all", region_result)):
                fst_rows.append({
                    "comparison": f"REF_vs_{pop}",
                    "variant_set": variant_set,
                    "n_variants_total": result.n_total,
                    "n_variants_used": result.n_used,
                    "fst": result.fst,
                    "fst_se": result.se,
                    "fst_ci_low": result.ci_low,
                    "fst_ci_high": result.ci_high,
                    "n_ref_samples": ref_cohort.n_samples,
                    "n_kgp_samples": kgp_samples[pop],
                })
            log(f"Hudson FST REF vs {pop}: tag set {tag_result.fst:.4f} "
                f"[{tag_result.ci_low:.4f}, {tag_result.ci_high:.4f}] "
                f"({tag_result.n_used:,}/{tag_result.n_total:,} variants), region "
                f"{region_result.fst:.4f} "
                f"[{region_result.ci_low:.4f}, {region_result.ci_high:.4f}] "
                f"({region_result.n_used:,}/{region_result.n_total:,} variants).")
            
        plot_fst_comparison(fst_figure, pops, fst_rows, kgp_samples, ref_cohort.n_samples)
    else:
        warn("No 1KGP input was supplied; FST columns will be NA and Figure 1C only shows "
             "the reference and NIPT cohorts.")
        union_keys = set(ref_cohort.variants) | set(nipt_cohort.variants)

    # Keep the five super-population columns in a stable order even when the
    # 1KGP input only carries a subset; any extra panel populations are appended.
    pop_columns = list(SUPER_POP_ORDER)
    pop_columns.extend(pop for pop in pops if pop not in pop_columns)

    write_tag_table(tag_table, tag_infos, tag_r2, nipt_cohort.variants, kgp_counts, pop_columns)
    write_fst_table(fst_table, fst_rows)

    tag_af_by_pop: Dict[str, List[Optional[float]]] = {}
    for pop in pops:
        values: List[Optional[float]] = []
        for info in tag_infos:
            pair = kgp_counts.get(pop, {}).get(info.key)
            values.append(pair[0] / pair[1] if pair is not None and pair[1] > 0 else None)
        tag_af_by_pop[pop] = values

    nipt_tag_af = [nipt_cohort.variants[key].af if key in nipt_cohort.variants else None
                   for key in tag_keys]

    plot_figure1(figure1, tag_infos, tag_r2, ref_cohort.n_samples,
                 nipt_cohort.n_samples, [info.af for info in tag_infos], nipt_tag_af,
                 pops, tag_af_by_pop, kgp_samples, fst_tag, region_start, region_end, chrom,
                 gene_exons)
    plot_figure2(figure2, ref_cohort.variants, nipt_cohort.variants, tag_keys,
                 ref_cohort.n_samples, float(args.min_ac),
                 f"{chrom}:{region_start:,}-{region_end:,}")

    log(f"Wrote {tag_table}")
    log(f"Wrote {fst_table}")
    log(f"Wrote {figure1}")
    log(f"Wrote {figure2}")
    if args.kgp_vcf is not None and args.kgp_panel is not None:
        log(f"Wrote {fst_figure}")
    if stats_nipt is not None:
        log(f"Summary: reference {stats_ref.n_carrier_samples:,} carriers / "
            f"{stats_ref.n_haplotypes:,} haplotypes; NIPT "
            f"{stats_nipt.n_carrier_samples:,} carriers / {stats_nipt.n_haplotypes:,} haplotypes; "
            f"{len(union_keys):,} variants in the region-wide union.")
    else:
        log(f"Summary: reference {stats_ref.n_carrier_samples:,} carriers / "
            f"{stats_ref.n_haplotypes:,} haplotypes; NIPT carrier statistics skipped; "
            f"{len(union_keys):,} variants in the region-wide union.")


if __name__ == "__main__":
    main()