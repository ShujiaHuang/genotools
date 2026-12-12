#!/usr/bin/env python3
"""Redraw one or more haplotype blocks from analyze_haplotype_region.py output.

The analysis run writes *.haplotype_tag_variants.tsv (or the merged
*.all_haplotype_tag_variants.tsv carrying a leading block_id). This script takes
that table and draws the same publication pages without recomputing any cohort
statistic:

  block overview   a  gene model (optional --gene-model) with tag-variant positions
                      over --region when given, otherwise over the block's tag span;
                      an optional --recomb-map adds a right-hand cM/Mb track
                   b  lower-triangle pairwise LD r2 of the block (needs --ref-vcf)
                   c  mean tag-variant AF per cohort and 1KGP super-population, with
                      the tag-set FST from --fst-tsv as the third tick label line
  FST comparison   dumbbell of tag-set vs region-wide Hudson FST with the 95%
                   leave-one-variant-out jackknife CI (only with --fst-tsv)

A --fst-tsv written with --all-blocks carries a block_id column and one tag-set
row per block; panel c and the FST comparison use the plotted block's rows only,
while the region_all rows stay region-wide (their block_id reads All) and are
shared by every block.

--block-id names the block to draw and also takes a comma-separated list
(Block_01,Block_02) or 'all' for every block of the merged table, so one run can
redraw a whole study. The two tables are read once and each block then picks its
own rows, its own span, and its own gene model and map slice out of them. A
single block keeps the plain output prefix; several blocks insert their id
(<prefix>.Block_01.LD_FST.pdf) so that one block cannot overwrite the next.

Only panel b needs the reference panel, and it is read with a single indexed
vcf.fetch() over the block span, so the cost does not grow with the rest of the
VCF. Without --ref-vcf the LD panel is left blank and said so, rather than
silently falling back to a whole-file scan. Because the matrix is re-computed
here, each tag's mean r2 is compared with mean_r2_to_other_tags in the table
(MEAN_R2_TOLERANCE); a mismatch is reported as a warning that --ref-vcf is
probably not the panel that wrote the table, instead of being drawn silently.

--recomb-map draws the local recombination rate (cM/Mb) on a right-hand twin
axis of panel a, so a block that sits in a recombination cold spot can be read
off the same x-axis as its exons and tag variants. The SHAPEIT5/GLIMPSE2
*.gmap.gz ('pos chr cM') is read as it is, header or no header, and .gz is not
unpacked first. A headerless file is read in that layout only: without column
names Eagle's 'chr pos cM/Mb cM' and plink's 'chr id cM bp' are the same four
cells, so a numeric marker id would turn a cumulative cM into a rate without a
word of complaint. Every other map has to name its position and its cM/Mb or cM
column, which the HapMap, 1KGP, deCODE and Eagle/GLIMPSE2 exports do; a
cumulative-cM column gets its rate from the adjacent-point difference dcM/dMb.
The printed mean is length-weighted over the
plotted interval (trapezoid of the drawn polyline) rather than a plain average
of the map points, because how densely a map samples an interval has nothing to
do with the interval being described.

--gene-model takes a plain exon BED: column 4 labels the box and column 5, when
it reads '+' or '-', gives the transcript strand, so a stock GENCODE/RefSeq
export (chr, start, end, gene_name, strand) is drawn as it is. The exons of one
gene are joined by a thin intron line and carry small '>' / '<' arrows in the
gaps to show which way the transcript runs; a gene with a single exon, or one
whose introns are too narrow at this zoom, puts the direction on its label
instead (PTEN →, ← KLLN). Every exon of a named gene keeps its box but the name
is printed once, in the middle of the gene's own span (first exon to last), so
a multi-exon gene is not named on every box -- a 4-column file that repeats one
gene name on every exon is therefore named once too. A '.' still means 'box
only', a blank label is numbered by rank, and without a fifth column no arrows
or direction marks are drawn at all. A row that lost its strand cell while its
gene keeps one is still the same gene: it is drawn with the direction the rest
of its rows give.

The visual language is copied from analyze_haplotype_region.py: Paul Tol's
colour-blind-safe blue/red/green palette, 8-pt bold lowercase panel letters
anchored to the left edge of each y-axis label, open frames (no top/right
spines), 183-mm double-column canvas trimmed with bbox_inches="tight", and
pdf.fonttype = 42 so every label stays editable.

Outputs (prefixed by -o/--out-prefix):
  .LD_FST.pdf           gene model, LD heatmap, cross-cohort frequencies
  .FST_Comparison.pdf   cross-population FST (only with --fst-tsv)

With several blocks the same two files are written per block, with the block id
inserted before the suffix: <prefix>.Block_01.LD_FST.pdf and so on.


--ref-vcf ──► load_block_r2()  ──► r2 (K×K)
                 │                    └──► plot_block_overview(..., r2, ...) ──► _panel_ld() → 热图 + "Mean LD r²"
                 ├── n_found    → 只进 [WARN]/[ERROR] 文案
                 ├── n_unphased → 只进 [WARN] 文案
                 └── n_samples  → 只进一行 [INFO] 日志



Example
-------
python3 plot_haplotype_region.py \
    --tag-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.all_haplotype_tag_variants.tsv \
    --block-id Block_02 \
    --ref-vcf bigcsII.Combine.chr1-22X.all_parents.HighQual.vcf.gz \
    --region chr10:87863625-87971930 \
    --gene-model pten_locus_exons.bed \
    --recomb-map chr10.b38.gmap.gz \
    --cmap YlOrRd \
    --fst-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.fst_summary.tsv \
    -o plots/Block_02_custom

# Every block of the merged table in one run: plots/study.Block_01.LD_FST.pdf,
# plots/study.Block_02.LD_FST.pdf, ... (or --block-id Block_01,Block_05 for a subset)
python3 plot_haplotype_region.py \
    --tag-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.all_haplotype_tag_variants.tsv \
    --block-id all \
    --ref-vcf bigcsII.Combine.chr1-22X.all_parents.HighQual.vcf.gz \
    --gene-model pten_locus_exons.bed \
    --recomb-map chr10.b38.gmap.gz \
    --fst-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.fst_summary.tsv \
    -o plots/study
"""

import argparse
import csv
import gzip
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    import pysam
except ImportError as exc:  # pragma: no cover - depends on the runtime image
    sys.exit(f"[ERROR] pysam is required to read --ref-vcf: {exc}")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import FuncFormatter, MaxNLocator
except ImportError as exc:  # pragma: no cover - depends on the runtime image
    sys.exit(f"[ERROR] matplotlib is required to draw the figures: {exc}")

SUPER_POP_ORDER = ("EAS", "SAS", "EUR", "AMR", "AFR")

# Cohort names shown on the axes. The tag table has no cohort metadata, so these
# are the study conventions of the analysis run that produced it; change them
# here when re-plotting a different project.
REF_LABEL = "BIGCS"
NIPT_LABEL = "NIPT"

VariantKey = Tuple[str, int, str, str]  # (chrom lower-cased, pos, ref, alt)


@dataclass
class GeneExon:
    """One --gene-model exon after clipping and label de-duplication.

    start/end are 1-based inclusive. label is the text printed under the box,
    LABEL_HIDDEN when the box is drawn without one. strand is '+' / '-' / '' as
    the BED's fifth column gave it, and never guessed. gene names the group the
    row belongs to and stays '' for a blank, '.' or numbered row -- which is
    what keeps a numbered BED out of the de-duplication.
    """

    start: int
    end: int
    label: str
    strand: str = ""
    gene: str = ""


# A fourth BED column of '.' keeps the exon box but suppresses its label, so a
# block that spans several genes can name only the genes and not every exon.
LABEL_HIDDEN = "."

# Direction marks for a transcript. A strand is only ever the literal '+' or '-'
# (anything else reads as unknown), and a gene whose introns cannot carry an
# arrow prints LABEL_GLYPH on its label instead. The intron arrowhead is drawn as
# a two-stroke chevron: one arrow every ~4% of the plotted span, kept
# INTRON_ARROW_MARGIN clear of the (widened) exon boxes on both sides, and sized
# in span fractions across and in panel units up (an exon box is 0.32) so that it
# stays legible at any zoom without depending on font metrics.
STRANDS = ("+", "-")
LABEL_GLYPH = {"+": "\u2192", "-": "\u2190"}
INTRON_ARROW_STEP = 0.04
INTRON_ARROW_MARGIN = 0.006
INTRON_ARROW_HALF_WIDTH = 0.006
INTRON_ARROW_HALF_HEIGHT = 0.07

# Colour-blind-safe palette shared with analyze_haplotype_region.py. The hues
# follow Paul Tol's qualitative schemes (blue / red / green plus a neutral grey)
# and stay distinguishable under protanopia and deuteranopia; one meaning per
# hue is kept across panels:
#   red    captured tag-variant set, comparator cohort, thresholds
#   blue   region-wide union, reference cohort
#   grey   de-emphasised or uninformative data (1KGP rows)
COLOUR_PRIMARY = "#4477AA"
COLOUR_ACCENT = "#CC6677"
COLOUR_PASS = "#228833"
COLOUR_GREY = "#BBBBBB"
COLOUR_MUTED = "#7F7F7F"
COLOUR_TEXT = "#4D4D4D"
COLOUR_GRID = "#E5E5E5"
COLOUR_LINK = "#B0B0B0"

MISSING_TOKENS = ("", "NA", "NAN", ".", "N/A")

# mean_r2_to_other_tags is written with 4 decimals, so a re-computed mean can
# differ by up to 5e-5 through rounding alone; one order of magnitude above that
# is still rounding, anything larger means a different reference panel.
MEAN_R2_TOLERANCE = 5e-4


@dataclass
class TagVariant:
    """One row of the tag table, with the columns the figures actually use."""

    key: VariantKey
    chrom: str
    pos: int
    ref: str
    alt: str
    ref_af: Optional[float]
    nipt_af: Optional[float]
    pop_af: Dict[str, Optional[float]]
    mean_r2: Optional[float] = None


@dataclass
class TagTable:
    """A parsed tag TSV: normalised header, index and raw rows with line numbers."""

    path: Path
    header: List[str]
    names: List[str]
    index: Dict[str, int]
    rows: List[Tuple[int, List[str]]]


def log(message: str) -> None:
    print(f"[INFO] {message}", file=sys.stderr, flush=True)


def warn(message: str) -> None:
    print(f"[WARN] {message}", file=sys.stderr, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=("Draw the block overview (gene model, LD heatmap, cross-cohort "
                     "allele frequencies) and the FST comparison from the tag table "
                     "written by analyze_haplotype_region.py."),
        epilog=("The LD heatmap (panel b) is blank unless --ref-vcf is given; the "
                "FST comparison is written only when --fst-tsv carries region_all "
                "rows."),
    )
    parser.add_argument("--tag-tsv", required=True, type=Path,
                        help="Tag table from analyze_haplotype_region.py; the merged "
                             "--all-blocks table keeps its block_id column.")
    parser.add_argument("--block-id", default=None,
                        help="Block to draw when --tag-tsv has a block_id column, as one "
                             "name (Block_02), a comma-separated list "
                             "(Block_01,Block_02) or 'all' for every block of the table; "
                             "the first block is used when omitted. Several blocks append "
                             "their id to --out-prefix so the pages do not overwrite "
                             "each other.")
    parser.add_argument("--ref-vcf", type=Path, default=None,
                        help="Phased reference panel used to recompute the block's "
                             "pairwise LD r2 (fetched over the block span only).")
    parser.add_argument("--fst-tsv", type=Path, default=None,
                        help=".fst_summary.tsv; supplies the tag-set FST in panel c "
                             "and enables the FST comparison. With --all-blocks its "
                             "leading block_id selects the plotted block's tag rows.")
    parser.add_argument("--region", default=None,
                        help="Interval of panel a as chr:start-end (1-based "
                             "inclusive); it also sets the --gene-model trimming. The "
                             "contig must match --tag-tsv. Default: the block's tag span.")
    parser.add_argument("--gene-model", type=Path, default=None,
                        help="Exon BED (0-based half-open) drawn in panel a. Its "
                             "fourth column labels each exon: '.' keeps the box but "
                             "hides the label, and a gene name is printed once, in "
                             "the middle of that gene's span. A fifth column of "
                             "'+' or '-' is the transcript strand and adds '>' / "
                             "'<' arrows in the introns, or an arrow on the label "
                             "of a gene too short for one. Rows without a label are "
                             "numbered 1, 2, 3 by coordinate, so they read left to "
                             "right even when the file is not sorted.")
    parser.add_argument("--recomb-map", type=Path, default=None,
                        help="Genetic map drawn as a cM/Mb track on a right-hand "
                             "axis of panel a. A SHAPEIT5/GLIMPSE2 'pos chr cM' gmap "
                             "is read with or without a header; any other map must "
                             "have a header naming its position and its cM/Mb or cM "
                             "column. .gz is read directly; a cM-only map is turned "
                             "into dcM/dMb.")
    parser.add_argument("--recomb-ymax", type=float, default=None,
                        help="Fixed upper limit of the recombination axis, e.g. 10 to "
                             "keep low-recombination cold spots visible. Default: 1.15 x "
                             "the region maximum; the lower limit is always 0.")
    parser.add_argument("--cmap", default="YlOrRd",
                        help="matplotlib colormap name for the LD heatmap "
                             "(default: YlOrRd).")
    parser.add_argument("--no-fst-ci", action="store_true",
                        help="Do not show the 95%% jackknife confidence intervals in "
                             "the FST comparison; the intervals stay in --fst-tsv.")
    parser.add_argument("-o", "--out-prefix", required=True, type=Path,
                        help="Output prefix; the PDFs get a fixed suffix.")
    return parser.parse_args()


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


def _normalise_column(name: str) -> str:
    return "chrom" if name.strip().lower() == "#chrom" else name.strip().lower()


def read_tag_table(path: Path) -> TagTable:
    """Parse the tag TSV, keeping both the original and the normalised header."""
    if not path.exists():
        sys.exit(f"[ERROR] --tag-tsv does not exist: {path}")
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            sys.exit(f"[ERROR] {path} is empty")
        names = [_normalise_column(name) for name in header]
        if len(names) != len(set(names)):
            sys.exit(f"[ERROR] Duplicate column names in {path}: {' '.join(names)}")
        index = {name: position for position, name in enumerate(names)}
        missing = [name for name in ("chrom", "pos", "ref", "alt") if name not in index]
        if missing:
            sys.exit(f"[ERROR] {path} is missing required column(s): {', '.join(missing)}")
        rows: List[Tuple[int, List[str]]] = []
        for line_number, row in enumerate(reader, start=2):
            if not any(cell.strip() for cell in row):
                continue
            if len(row) != len(header):
                sys.exit(f"[ERROR] {path}:{line_number}: expected {len(header)} "
                         f"columns, found {len(row)}")
            rows.append((line_number, row))
    if not rows:
        sys.exit(f"[ERROR] {path} has no data rows")
    return TagTable(path=path, header=header, names=names, index=index, rows=rows)


def block_values(table: TagTable) -> List[str]:
    """Every block_id value in first-appearance order (empty without the column)."""
    if "block_id" not in table.index:
        return []
    position = table.index["block_id"]
    seen: List[str] = []
    for _, row in table.rows:
        value = row[position].strip()
        if value and value not in seen:
            seen.append(value)
    return seen


def parse_block_ids(token: Optional[str]) -> List[str]:
    """Split --block-id on commas: trimmed, empties dropped, first use wins."""
    if token is None:
        return []
    requested: List[str] = []
    for part in token.split(","):
        value = part.strip()
        if value and value not in requested:
            requested.append(value)
    return requested


def select_blocks(table: TagTable, block_id: Optional[str]
                  ) -> List[Tuple[Optional[str], List[Tuple[int, List[str]]]]]:
    """Rows of every requested block, still in the order they were asked for.

    --block-id takes one name, a comma-separated list, or 'all' for every block of
    the table. A table without a block_id column keeps behaving as it did before
    the list was accepted: without --block-id its single tag set is the one block,
    and naming a block stays an error.
    """
    requested = parse_block_ids(block_id)
    if "block_id" not in table.index:
        if requested:
            sys.exit(f"[ERROR] --block-id '{block_id}' requires a block_id column in "
                     f"{table.path} (was it written without --all-blocks?)")
        return [(None, table.rows)]

    position = table.index["block_id"]
    available = block_values(table)
    if not available:
        sys.exit(f"[ERROR] {table.path} has a block_id column but every value is "
                 f"empty; cannot pick a block")
    if not requested:
        first = available[0]
        warn(f"No --block-id given; drawing the first block '{first}'. Available: "
             f"{', '.join(available)}.")
        requested = [first]
    # 'all' is the whole-table shorthand; a block literally named 'all' is still
    # drawn because the expansion is a superset of any single name.
    if any(value.lower() == "all" for value in requested):
        requested = list(available)

    missing = [value for value in requested if value not in available]
    if missing:
        names = ", ".join(f"'{value}'" for value in missing)
        sys.exit(f"[ERROR] Block{'s' if len(missing) > 1 else ''} {names} "
                 f"{'are' if len(missing) > 1 else 'is'} not present in {table.path} "
                 f"(available: {', '.join(available)}).")
    return [(value, [(line, row) for line, row in table.rows
                     if row[position].strip() == value]) for value in requested]


def _to_float(text: Optional[str], where: str) -> Optional[float]:
    if text is None:
        return None
    value = text.strip()
    if value.upper() in MISSING_TOKENS:
        return None
    try:
        return float(value)
    except ValueError:
        sys.exit(f"[ERROR] {where}: '{value}' is not a number")


def _to_int(text: Optional[str], where: str) -> Optional[int]:
    number = _to_float(text, where)
    if number is None:
        return None
    if abs(number - round(number)) > 1e-9:
        sys.exit(f"[ERROR] {where}: expected an integer, found '{text.strip()}'")
    return int(round(number))


def build_tag_variants(table: TagTable,
                       rows: Sequence[Tuple[int, List[str]]]) -> Tuple[List[TagVariant], str, int, int]:
    """Convert one block into TagVariant objects sorted by position."""
    pop_columns = [table.header[position][3:] for position, name in enumerate(table.names)
                   if name.startswith("af_") and len(table.header[position]) > 3]
    tags: List[TagVariant] = []
    seen: Dict[VariantKey, int] = {}
    chrom: Optional[str] = None
    for line_number, row in rows:
        values = dict(zip(table.names, row))
        where = f"{table.path}:{line_number}"
        pos = _to_int(values["pos"], f"{where} column pos")
        if pos is None or pos < 1:
            sys.exit(f"[ERROR] {where}: pos must be a positive integer")
        row_chrom = values["chrom"].strip()
        if not row_chrom:
            sys.exit(f"[ERROR] {where}: chrom is empty")
        ref = values["ref"].strip().upper()
        alt = values["alt"].strip().upper()
        if not ref or not alt:
            sys.exit(f"[ERROR] {where}: ref/alt must not be empty")
        if chrom is None:
            chrom = row_chrom
        elif row_chrom.lower() != chrom.lower():
            sys.exit(f"[ERROR] {where}: block mixes contigs '{chrom}' and '{row_chrom}'")
        key = (row_chrom.lower(), pos, ref, alt)
        if key in seen:
            sys.exit(f"[ERROR] {where}: duplicate variant {row_chrom}:{pos}:{ref}:{alt} "
                     f"(first seen on line {seen[key]})")
        seen[key] = line_number
        tags.append(TagVariant(
            key=key,
            chrom=row_chrom,
            pos=pos,
            ref=ref,
            alt=alt,
            ref_af=_to_float(values.get("ref_af"), f"{where} column ref_af"),
            nipt_af=_to_float(values.get("nipt_af"), f"{where} column nipt_af"),
            pop_af={pop: _to_float(values.get(f"af_{pop.lower()}"), f"{where} column af_{pop}") for pop in pop_columns},
            mean_r2=_to_float(values.get("mean_r2_to_other_tags"), f"{where} column mean_r2_to_other_tags"),
        ))
    if chrom is None:
        sys.exit(f"[ERROR] Block has no tag variants in {table.path}")
    tags.sort(key=lambda tag: (tag.pos, tag.ref, tag.alt))
    return tags, chrom, tags[0].pos, tags[-1].pos


def open_variant_file(path: Path) -> pysam.VariantFile:
    if not path.exists():
        sys.exit(f"[ERROR] --ref-vcf does not exist: {path}")

    try:
        return pysam.VariantFile(str(path))
    except (ValueError, OSError) as exc:
        sys.exit(f"[ERROR] Cannot open --ref-vcf '{path}': {exc}")


def resolve_contig(header: pysam.VariantHeader, chrom: str, source: Path) -> str:
    """Match the block contig against the VCF header, case-insensitively.

    The 'chr' prefix is never added or removed: a mismatch would silently fetch
    nothing and leave the LD panel blank for the wrong reason.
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
             f"(declared: {visible}). Use the same contig name as the tag table.")


def is_biallelic(rec: pysam.VariantRecord) -> bool:
    """Keep simple biallelic records; pysam returns ALT=None for ALT='.'."""
    alts = rec.alts
    if alts is None or len(alts) != 1:
        return False

    alt = alts[0]
    return bool(alt) and alt not in (".", "*") and not alt.startswith("<")


def make_key(rec: pysam.VariantRecord) -> VariantKey:
    return (rec.chrom.lower(), rec.pos, rec.ref.upper(), rec.alts[0].upper())


def haplotype_row(rec: pysam.VariantRecord, n_samples: int) -> Tuple[np.ndarray, int]:
    """Encode gt[0]/gt[1] of every sample as a 0/1 haplotype row (missing -> REF)."""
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


def load_block_r2(path: Path, chrom: str, start: int, end: int,
                  tags: Sequence[TagVariant]) -> Tuple[np.ndarray, int, int, int]:
    """Pairwise LD r2 of the block from one indexed fetch over its span.

    Returns (r2, n_found, n_unphased, n_samples). Rows for tag variants absent
    from the VCF stay NaN, so they blank out in the heatmap instead of being
    drawn as "no LD"; the diagonals of the found rows are unaffected.
    """
    vcf = open_variant_file(path)
    n_samples = len(vcf.header.samples)
    if n_samples == 0:
        vcf.close()
        sys.exit("[ERROR] --ref-vcf must contain samples (phased genotypes).")
    contig = resolve_contig(vcf.header, chrom, path)

    wanted = {tag.key for tag in tags}
    rows: Dict[VariantKey, np.ndarray] = {}
    n_unphased = 0
    try:
        iterator = vcf.fetch(contig, start - 1, end)
    except (ValueError, KeyError, OSError) as exc:
        vcf.close()
        sys.exit(f"[ERROR] {path}: indexed fetch failed for {contig}:{start:,}-{end:,} "
                 f"({exc}). Panel b needs a tabix/CSI index; writing the LD panel from "
                 f"an unindexed VCF would require a whole-file scan.")
    for rec in iterator:
        if rec.chrom.lower() != contig.lower() or not (start <= rec.pos <= end):
            continue
        if not is_biallelic(rec):
            continue
        key = make_key(rec)
        if key not in wanted or key in rows:
            continue
        row, unphased = haplotype_row(rec, n_samples)
        rows[key] = row
        n_unphased += unphased
        if len(rows) == len(wanted):
            break
    vcf.close()

    r2 = np.full((len(tags), len(tags)), np.nan, dtype=np.float64)
    found = [position for position, tag in enumerate(tags) if tag.key in rows]
    if found:
        subset = np.vstack([rows[tags[position].key] for position in found]).astype(np.int8)
        r2[np.ix_(found, found)] = pairwise_r2(subset)
    return r2, len(found), n_unphased, n_samples


def _gene_name(label: str) -> str:
    """The gene a fourth BED column names, '' for a blank, '.' or numbered cell."""
    value = label.strip()
    if not value or value == LABEL_HIDDEN or value.isdigit():
        return ""
    return value


def load_gene_model(path: Path, chrom: str, start: int, end: int) -> List[GeneExon]:
    """Read exon intervals from a BED file and clip them to the block span.

    BED is 0-based half-open, so start+1 is the first 1-based base and end is the
    1-based inclusive end. Rows on other contigs are ignored, following the same
    case-insensitive, prefix-preserving contig rule as the tag table.

    Column 4 labels the box and column 5, when it reads '+' or '-', is the
    transcript strand; any other value is left empty rather than guessed, so a
    3- or 4-column file asks for neither arrows nor a direction mark. A name that
    is neither '.' nor a plain exon number also names the gene the row belongs
    to: every exon of that gene keeps its box, but the name survives on the
    middle row only, from where the figure prints it once, centred on the gene's
    own span. The group is the name alone, so a row whose fifth cell is missing
    does not split its gene in two; the figure takes the direction from the rows
    of that gene that do give one. A stock GENCODE/RefSeq export (chr, start,
    end, gene_name, strand) therefore needs no hand-marked '.' rows.

    Exons are drawn and numbered in genome order rather than in the order the
    rows happen to be written, so an unsorted BED still reads 1, 2, 3 from left
    to right. A number is the exon's rank among the rows that are actually drawn
    (other contigs and rows outside the block span are dropped first), and a '.'
    row keeps its rank, so hiding a label leaves a gap in the visible numbers
    instead of renumbering every exon after it.
    """
    intervals: List[Tuple[int, int, str, str]] = []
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
            # An empty fourth column asks for a number, settled below once every
            # row is in genome order; '.' is a label in its own right ('box only')
            # and must not be swapped for one.
            label = fields[3].strip() if len(fields) > 3 else ""
            strand = fields[4].strip() if len(fields) > 4 else ""
            if strand not in STRANDS:
                strand = ""
            intervals.append((clipped_start, clipped_end, label, strand))
    intervals.sort(key=lambda interval: (interval[0], interval[1]))

    exons: List[GeneExon] = []
    groups: Dict[str, List[int]] = {}
    for rank, (exon_start, exon_end, label, strand) in enumerate(intervals, start=1):
        gene = _gene_name(label)
        exons.append(GeneExon(exon_start, exon_end, label or str(rank), strand, gene))
        if gene:
            groups.setdefault(gene, []).append(len(exons) - 1)
    # One name per gene: its middle exon keeps the text and every other exon of
    # the group keeps only its box, so the name is printed once. The group is the
    # name alone: a row that lost its strand cell still belongs to its gene.
    for members in groups.values():
        middle = members[(len(members) - 1) // 2]
        for index in members:
            if index != middle:
                exons[index].label = LABEL_HIDDEN
    if not exons:
        warn(f"{path}: no exon intervals overlap {chrom}:{start:,}-{end:,}; "
             f"the gene-model panel is omitted.")
    return exons


# Column names accepted in a genetic-map header. Only the maps that do name their
# columns need them: SHAPEIT5/GLIMPSE2 'pos chr cM', Eagle/1KGP
# 'chr pos rate(cM/Mb) map(cM)', deCODE 'Chromosome Position cM/Mb cM', and
# GLIMPSE2's own export '# position COMBINED_rate(cM/Mb) Genetic_Map(cM)', which
# carries no contig at all (the chromosome then lives in the file name).
CHROM_COLUMNS = ("chr", "chrom", "chromosome", "chromo", "chr_name", "chrom_name")
POSITION_COLUMNS = ("pos", "position", "bp", "position_(bp)", "position_bp",
                    "physical_position", "physical_pos")
RATE_COLUMNS = ("rate", "rate_(cm/mb)", "rate(cm/mb)", "recomb_rate",
                "recombination_rate", "combined_rate", "combined_rate_(cm/mb)",
                "combined_rate(cm/mb)", "cm/mb", "cmmb")
MAP_COLUMNS = ("map", "map_(cm)", "map(cm)", "cm", "cmo", "genetic_map",
               "genetic_map_(cm)", "genetic_map(cm)")


@dataclass
class RecombLayout:
    """How one genetic-map file is laid out, resolved from its header or row 1."""

    mode: str                       # "rate": cM/Mb given; "derive": from cM
    pos_index: int
    rate_index: Optional[int]
    map_index: Optional[int]
    chrom_index: Optional[int]      # None: no contig column, the file holds one contig


@dataclass
class RecombScan:
    """Those rows of one contig that parsed, and what the scan had to reject."""

    positions: List[float]
    values: List[float]             # cM/Mb when the layout is "rate", cM otherwise
    layout: Optional[RecombLayout] = None
    matched: Optional[str] = None   # the contig cell as the file spells it
    skipped: int = 0
    first_skipped: Optional[str] = None


def _is_number(text: str) -> bool:
    try:
        float(text.replace(",", ""))
    except ValueError:
        return False
    return True


def _normalise_map_column(name: str) -> str:
    """Lower-case a header cell and drop the '#' and spacing a map may carry."""
    return name.strip().lstrip("#").strip().lower().replace(" ", "_")


def _find_column(names: Sequence[str], candidates: Sequence[str],
                 substring: Optional[str] = None) -> Optional[int]:
    """Exact column name first, then a looser 'any name containing' pass."""
    for order, name in enumerate(names):
        if name in candidates:
            return order
    if substring is not None:
        for order, name in enumerate(names):
            if substring in name:
                return order
    return None


def _looks_like_header(fields: Sequence[str]) -> bool:
    """A genetic-map header is a row whose cells are column names.

    'The second cell is not a number' would look simpler but would misread every
    plink '.map', whose second column is a marker id, as a header line.
    """
    known = CHROM_COLUMNS + POSITION_COLUMNS + RATE_COLUMNS + MAP_COLUMNS
    return any(_normalise_map_column(cell) in known for cell in fields)


def _instant_rates(positions: np.ndarray, cumulative: np.ndarray) -> np.ndarray:
    """Between-point rates of a cumulative map, in cM/Mb.

    The centred difference keeps a point's rate from depending on which
    neighbour happens to follow it; the two ends fall back to a one-sided
    difference, which is all a cumulative map can offer there.
    """
    if positions.size < 2:
        return np.full(positions.size, np.nan)
    return np.gradient(cumulative, positions) * 1e6


def _header_layout(path: Path, fields: Sequence[str]) -> RecombLayout:
    """Resolve a map that names its columns."""
    names = [_normalise_map_column(name) for name in fields]
    position = _find_column(names, POSITION_COLUMNS)
    rate = _find_column(names, RATE_COLUMNS, substring="rate")
    map_column = _find_column(names, MAP_COLUMNS)
    if rate is not None:
        mode = "rate"
    elif map_column is not None:
        mode = "derive"
    else:
        sys.exit(f"[ERROR] {path}: the header names neither a cM/Mb nor a cM column "
                 f"(found: {', '.join(names)}).")
    return RecombLayout(mode=mode,
                        pos_index=1 if position is None else position,
                        rate_index=rate, map_index=map_column,
                        chrom_index=_find_column(names, CHROM_COLUMNS))


def _headerless_layout(fields: Sequence[str]) -> Optional[RecombLayout]:
    """Resolve a headerless map: only the SHAPEIT5/GLIMPSE2 'pos chr cM' one.

    Without column names Eagle's 'chr pos cM/Mb cM' and plink's 'chr id cM bp'
    are the same four cells, and a numeric marker id makes the two rows identical
    -- so a plink map would have its cumulative cM read as cM/Mb without a word
    of complaint. That cannot be settled from the row itself, so nothing but the
    gmap layout is guessed at: every other map has to name its columns. A leading
    number above 1000 can only be a coordinate, which is what identifies this
    layout; the first cell decides rather than the second, because the contig
    beside it may itself be a number ('10').
    """
    if len(fields) < 3 or not _is_number(fields[0]):
        return None
    if float(fields[0].replace(",", "")) < 1000:
        return None
    return RecombLayout(mode="derive", pos_index=0, rate_index=None,
                        map_index=2, chrom_index=1)


def _filename_contig(path: Path) -> Optional[str]:
    """Best-effort contig from a name like 'chr10.b38.gmap.gz'."""
    match = re.match(r"^(?:chr)?([0-9]{1,2}|X|Y|MT|M)\b", path.name, flags=re.IGNORECASE)
    return match.group(1) if match else None


def _scan_map(path: Path, chrom: str, strict: bool) -> RecombScan:
    """Collect one contig's rows; strict=False also accepts '10' for 'chr10'.

    The layout is settled on the first usable line and then reused, so a stray
    comment cannot change it halfway down. Rows that do not parse are counted
    here and reported once by the caller, so that the two-pass contig scan does
    not report the same file twice.
    """
    scan = RecombScan(positions=[], values=[])

    def contig_matches(cell: str) -> bool:
        name = cell.strip().lower()
        target = chrom.lower()
        if name == target:
            return True
        return not strict and name.removeprefix("chr") == target.removeprefix("chr")

    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt") as handle:
        for raw in handle:
            body = raw.strip().lstrip("#").strip()
            if not body or body.split(None, 1)[0].lower() in ("track", "browser"):
                continue
            fields = body.split("\t") if "\t" in body else body.split()
            if scan.layout is None and _looks_like_header(fields):
                scan.layout = _header_layout(path, fields)
                continue
            if scan.layout is None:
                scan.layout = _headerless_layout(fields)
                if scan.layout is None:
                    sys.exit(
                        f"[ERROR] {path}: without a header only the SHAPEIT5/"
                        f"GLIMPSE2 'pos chr cM' layout is read, and this file starts "
                        f"with '{body[:60]}'. Add a header naming the position and "
                        f"the cM/Mb or cM column, or convert the file to "
                        f"'pos chr cM' (e.g. awk '{{print $4, $1, $3}}' plink.map).")
            if scan.layout.chrom_index is not None:
                cell = (fields[scan.layout.chrom_index]
                        if scan.layout.chrom_index < len(fields) else "")
                if not contig_matches(cell):
                    continue
                scan.matched = scan.matched or cell.strip()
            index = (scan.layout.rate_index if scan.layout.mode == "rate"
                     else scan.layout.map_index)
            try:
                position = float(fields[scan.layout.pos_index].replace(",", ""))
                value = float(fields[index].replace(",", ""))
            except (IndexError, TypeError, ValueError):
                scan.skipped += 1
                if scan.first_skipped is None:
                    scan.first_skipped = body[:60]
                continue
            scan.positions.append(position)
            scan.values.append(value)
    return scan


def load_recomb_map(path: Path, chrom: str, start: int,
                    end: int) -> Tuple[np.ndarray, np.ndarray]:
    """Read the local recombination rate around one interval, in cM/Mb.

    The SHAPEIT5/GLIMPSE2 *.gmap.gz layout is read as it is, header or no header:

      pos chr cM                     SHAPEIT5/GLIMPSE2 *.gmap.gz; the rate is
                                     derived from the cumulative cM column

    Any other map has to name its columns, because a headerless one cannot be
    classified safely: 'chr pos cM/Mb cM' and plink's 'chr id cM bp' are both
    four cells, and a numeric marker id makes the rows identical, so the
    cumulative cM would be drawn as a rate. A named map is read like this:

      <named columns>                the header names the position and either a
                                     cM/Mb or a cM column (HapMap, 1KGP, deCODE,
                                     Eagle and GLIMPSE2's own export all do)

    A headerless map is recognised by its first data row: a first cell above 1000
    can only be a coordinate, which is what marks 'pos chr cM'; nothing else is
    accepted without a header. A map whose header declares no contig column
    (GLIMPSE2's own export) is taken to hold one chromosome, and its file name is
    cross-checked.

    Rows on other contigs are ignored, following the same case-insensitive,
    prefix-preserving contig rule as the tag table. When no row matches exactly,
    the scan is repeated once with the 'chr' prefix dropped on both sides, since
    the maps spell '10' what UCSC spells 'chr10'; that fallback is reported
    instead of being applied silently.

    Only points inside [start, end] plus one neighbour on each side are kept, so
    the polyline still meets both edges of the panel instead of stopping short
    of the axis. NaN and negative rates are dropped: a negative slope on a
    cumulative map is a build error, not a recombination cold spot. Having no
    usable point is a warning rather than an error, because the rest of the
    figure must still be drawn.
    """
    if not path.exists():
        sys.exit(f"[ERROR] --recomb-map does not exist: {path}")

    scan = _scan_map(path, chrom, strict=True)
    if not scan.positions and scan.layout is not None and scan.layout.chrom_index is not None:
        fallback = _scan_map(path, chrom, strict=False)
        if fallback.positions:
            log(f"{path}: contig '{chrom}' matched the map's '{fallback.matched}' only "
                f"after dropping the 'chr' prefix; the file and --region use "
                f"different naming conventions.")
            scan = fallback

    if scan.skipped:
        first = f", first: '{scan.first_skipped}'" if scan.first_skipped else ""
        warn(f"{path}: {scan.skipped} genetic-map row(s) could not be parsed and "
             f"were skipped{first}.")
    if scan.layout is None or not scan.positions:
        warn(f"{path}: no recombination-rate rows for {chrom}; the panel a track "
             f"is omitted.")
        return np.empty(0), np.empty(0)

    if scan.layout.chrom_index is None:
        # Nothing inside the file can contradict the requested contig, so the
        # file name is the only cross-check available.
        guess = _filename_contig(path)
        if guess is not None and guess.lower() != chrom.lower().removeprefix("chr"):
            warn(f"{path}: the map has no contig column and its name suggests "
                 f"'{guess}', not '{chrom}'; every row is still used, so check that "
                 f"the right chromosome file was passed.")

    positions_arr = np.asarray(scan.positions, dtype=np.float64)
    order = np.argsort(positions_arr, kind="stable")
    positions_arr = positions_arr[order]
    data = np.asarray(scan.values, dtype=np.float64)[order]
    # Duplicate positions would divide by a zero-width bin when the rate is
    # derived, so only the first row of each position survives.
    unique = np.r_[True, np.diff(positions_arr) > 0]
    positions_arr, data = positions_arr[unique], data[unique]
    rates = _instant_rates(positions_arr, data) if scan.layout.mode == "derive" else data

    left = int(np.searchsorted(positions_arr, start, side="left"))
    right = int(np.searchsorted(positions_arr, end, side="right"))
    window = slice(max(left - 1, 0), min(right + 1, positions_arr.size))
    positions_arr, rates = positions_arr[window], rates[window]

    usable = np.isfinite(rates) & (rates >= 0.0)
    positions_arr, rates = positions_arr[usable], rates[usable]
    if positions_arr.size == 0:
        warn(f"{path}: no usable (finite, non-negative) recombination rate in "
             f"{chrom}:{start:,}-{end:,}; the panel a track is omitted.")
    return positions_arr, rates


def interval_weighted_mean(positions: np.ndarray, rates: np.ndarray,
                           start: int, end: int) -> float:
    """Length-weighted mean rate over [start, end], in cM/Mb.

    The number printed on the figure has to describe the shaded area the reader
    sees, so the drawn polyline is integrated over the part of [start, end] the
    map covers and divided by that length; averaging the map points instead
    would let a densely sampled cold spot outvote a long gene body. The integral
    is the trapezoid rule, so a single covered point falls back to that value.
    """
    if positions.size == 0:
        return float("nan")
    low = max(float(start), float(positions[0]))
    high = min(float(end), float(positions[-1]))
    if high <= low:
        return float(np.mean(rates))
    grid = np.unique(np.concatenate(([low, high],
                                     positions[(positions > low) & (positions < high)])))
    values = np.interp(grid, positions, rates)
    if grid.size < 2:
        return float(values[0])
    area = float(np.sum((values[1:] + values[:-1]) * 0.5 * np.diff(grid)))
    return area / (high - low)


FST_COLUMNS = ("comparison", "variant_set", "fst", "fst_ci_low", "fst_ci_high",
               "n_ref_samples", "n_kgp_samples")


def load_fst_table(path: Path) -> List[Dict[str, object]]:
    """Read .fst_summary.tsv into typed rows; NA cells become NaN.

    ``block_id`` is optional: only a table written with --all-blocks carries it,
    and a legacy table describes one captured block without saying which. The
    region_all rows carry the reserved value ``All`` rather than a block name.
    """
    if not path.exists():
        sys.exit(f"[ERROR] --fst-tsv does not exist: {path}")
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            sys.exit(f"[ERROR] {path} is empty")
        sources = {name.strip().lower(): name for name in reader.fieldnames}
        missing = [name for name in FST_COLUMNS if name not in sources]
        if missing:
            sys.exit(f"[ERROR] {path} is missing column(s): {', '.join(missing)}")
        block_source = sources.get("block_id")
        rows: List[Dict[str, object]] = []
        for line_number, raw in enumerate(reader, start=2):
            if not any(value.strip() for value in raw.values() if value):
                continue
            values = {name: raw[sources[name]] for name in FST_COLUMNS}
            where = f"{path}:{line_number}"
            fst = _to_float(values["fst"], f"{where} column fst")
            block_id = (raw.get(block_source) or "").strip() if block_source else ""
            rows.append({
                "block_id": block_id or None,
                "comparison": values["comparison"].strip(),
                "variant_set": values["variant_set"].strip(),
                "fst": float("nan") if fst is None else fst,
                "fst_ci_low": _to_float(values["fst_ci_low"], f"{where} column fst_ci_low"),
                "fst_ci_high": _to_float(values["fst_ci_high"], f"{where} column fst_ci_high"),
                "n_ref_samples": _to_int(values["n_ref_samples"],
                                         f"{where} column n_ref_samples") or 0,
                "n_kgp_samples": _to_int(values["n_kgp_samples"],
                                         f"{where} column n_kgp_samples") or 0,
            })
    if not rows:
        sys.exit(f"[ERROR] {path} has no data rows")
    return rows


def _row_population(row: Dict[str, object]) -> str:
    """Population of an fst_summary row ("REF_vs_EAS" -> "EAS")."""
    comparison = str(row["comparison"])
    return comparison[len("REF_vs_"):] if comparison.startswith("REF_vs_") else comparison


def select_fst_rows(rows: Sequence[Dict[str, object]], block_id: Optional[str],
                    tag_blocks: Sequence[str]) -> Tuple[List[Dict[str, object]],
                                                       List[Dict[str, object]]]:
    """Split FST rows into the plotted block's tag rows and the region-wide rows.

    With --all-blocks the table holds one haplotype_tag_variants row per block and
    population, so only the plotted block's rows may feed panel c and the FST
    comparison;
    mixing them would let the last row win silently. region_all rows carry the
    reserved block_id ``All``, belong to no block and are never filtered. A legacy
    table without block_id describes the run's single captured block, which is the
    plotted block only when the tag table has one block too.
    """
    tag_rows = [row for row in rows if row["variant_set"] == "haplotype_tag_variants"]
    region_rows = [row for row in rows if row["variant_set"] == "region_all"]
    available: List[str] = []
    for row in tag_rows:
        value = row.get("block_id")
        if value and value not in available:
            available.append(str(value))

    if not available:
        if tag_rows and len(tag_blocks) > 1:
            warn("--fst-tsv has no block_id column: its haplotype_tag_variants rows "
                 "describe the single captured block of the run that wrote it, so "
                 "panel c and the FST comparison may not describe the plotted block.")
        return tag_rows, region_rows
    if block_id is None:
        if len(available) > 1:
            warn(f"--fst-tsv carries tag-set FST rows for several blocks "
                 f"({', '.join(available)}) but --tag-tsv has no block_id column; "
                 f"the tag-set FST is omitted.")
            return [], region_rows
        return tag_rows, region_rows
    selected = [row for row in tag_rows if row.get("block_id") == block_id]
    if not selected:
        warn(f"--fst-tsv has no haplotype_tag_variants row for block '{block_id}' "
             f"(available: {', '.join(available)}); its tag-set FST is omitted.")
    return selected, region_rows


def mean_sem(values: Sequence[Optional[float]]) -> Tuple[float, float]:
    array = np.asarray([value for value in values
                        if value is not None and np.isfinite(value)], dtype=np.float64)
    if array.size == 0:
        return float("nan"), float("nan")
    mean = float(array.mean())
    sem = float(array.std(ddof=1) / np.sqrt(array.size)) if array.size > 1 else 0.0
    return mean, sem


def _format_count(value: Optional[int]) -> str:
    return f"{value:,}" if value is not None else "NA"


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


def position_axis(span: int) -> Tuple[float, str, int]:
    """Pick one position scale for panels a and b so narrow blocks stay readable.

    Mb with three decimals resolves 1 kb, which is what a >=5-kb block needs;
    shorter blocks switch to kb (100-bp resolution) and then bp so that six
    evenly spread ticks never print the same label twice.
    """
    if span >= 5_000:
        return 1e6, "Mb", 3
    if span >= 500:
        return 1e3, "kb", 1
    return 1.0, "bp", 0


def _draw_introns(ax, boxes: Sequence[Tuple[GeneExon, float, float]], strand: str,
                  span: int) -> bool:
    """Join one gene's boxes and mark its direction in the introns.

    The connector runs from the first box's left edge to the last one's right
    edge along the boxes' centre line, and the arrowheads sit in the gaps between
    them, one every ~4% of the plotted span, so their density follows the page
    rather than the gene. A gap is only used when it can hold an arrow clear of
    the widened boxes on both sides. The boxes are sorted here, so a gene whose
    rows arrive out of order still connects its outer edges. Returns False when
    no arrowhead was placed, so the caller can put the direction on the label
    instead of losing it.
    """
    boxes = sorted(boxes, key=lambda box: box[1])
    step = span * INTRON_ARROW_STEP
    margin = span * INTRON_ARROW_MARGIN
    half_width = span * INTRON_ARROW_HALF_WIDTH
    facing = 1.0 if strand == "+" else -1.0

    # Kept just under the baseline: a lighter line drawn over it would hollow out
    # the dark axis along the gene and read as a printing artefact, while the
    # baseline already connects the exons the way this line is meant to.
    ax.plot([boxes[0][1] - boxes[0][2] / 2.0, boxes[-1][1] + boxes[-1][2] / 2.0],
            [0.0, 0.0], color=COLOUR_MUTED, lw=0.8, solid_capstyle="butt", zorder=1.9)

    xs: List[float] = []
    ys: List[float] = []
    for (_, centre, width), (_, next_centre, next_width) in zip(boxes, boxes[1:]):
        gap_start = centre + width / 2.0 + margin
        gap_end = next_centre - next_width / 2.0 - margin
        if gap_end - gap_start < step * 0.5:
            continue
        count = max(1, int((gap_end - gap_start) // step))
        first = (gap_start + gap_end) / 2.0 - step * (count - 1) / 2.0
        for index in range(count):
            tip = first + step * index
            # tail above, tip on the line, tail below: one chevron, one stroke run
            xs.extend([np.nan, tip - facing * half_width, tip,
                       tip - facing * half_width])
            ys.extend([np.nan, INTRON_ARROW_HALF_HEIGHT, 0.0,
                       -INTRON_ARROW_HALF_HEIGHT])
    if not xs:
        return False
    ax.plot(xs, ys, color=COLOUR_TEXT, lw=0.9, solid_capstyle="butt",
            solid_joinstyle="miter", zorder=4)
    return True


def _gene_groups(
        boxes: Sequence[Tuple[GeneExon, float, float]]) -> Dict[str, List[int]]:
    """The box indexes of every named gene, in the order the boxes were given."""
    groups: Dict[str, List[int]] = {}
    for index, (exon, _, _) in enumerate(boxes):
        if exon.gene:
            groups.setdefault(exon.gene, []).append(index)
    return groups


def _group_strand(group: Sequence[GeneExon]) -> str:
    """The strand a gene's rows agree on, '' when none of them names one.

    One row missing its fifth BED cell must not split its gene in two: the name
    is printed once and the direction comes from the rows that do give one. Two
    contradicting strands on one name are a broken file; the first row wins and
    the file is named, so the reader is not silently handed a transcript drawn
    backwards.
    """
    strands = [exon.strand for exon in group if exon.strand]
    if not strands:
        return ""
    if len(set(strands)) > 1:
        warn(f"gene '{group[0].gene}' carries both '+' and '-' rows; "
             f"drawing it as '{strands[0]}'.")
    return strands[0]


def _transcript_marks(ax, boxes: Sequence[Tuple[GeneExon, float, float]],
                      span: int) -> Dict[str, str]:
    """Draw the intron line and arrows of every gene; return the label marks.

    A gene that cannot carry an intron arrow -- one single exon, or introns too
    narrow at this zoom -- gets the direction on its label instead, so the
    reading direction is never silently dropped. The returned mapping is {gene:
    glyph} for those labels; a BED without a strand asks for neither the arrows
    nor the marks and gets an empty mapping. Rows are grouped by gene name alone:
    a row that lost its strand cell still belongs to the same gene.
    """
    marks: Dict[str, str] = {}
    for gene, members in _gene_groups(boxes).items():
        strand = _group_strand([boxes[index][0] for index in members])
        if not strand:
            # No fifth column, or a cell that is not '+' / '-': nothing to draw.
            continue
        if len(members) > 1 and _draw_introns(ax, [boxes[index] for index in members],
                                              strand, span):
            continue
        marks[gene] = LABEL_GLYPH[strand]
    return marks


def _gene_labels(boxes: Sequence[Tuple[GeneExon, float, float]],
                 marks: Dict[str, str]) -> List[Tuple[float, str]]:
    """Every label panel a prints, as (anchor, text) in genome order.

    A gene's name is anchored to the middle of the gene's own span -- from its
    first exon's left edge to its last one's right edge -- and not to the exon
    that happens to carry the text: the middle exon of a gene can sit a long way
    from the centre of the gene it belongs to (PTEN's fifth exon is 15 kb from
    the centre of PTEN), and the reader looks for the name in the middle of the
    gene. A row that names no gene keeps its own text over its own box. Rows are
    grouped by gene name alone, so a row without a strand cell neither splits the
    name nor moves it.
    """
    labels: List[Tuple[float, str]] = []
    for exon, centre, _ in boxes:
        if not exon.gene and exon.label != LABEL_HIDDEN:
            labels.append((centre, exon.label))

    for gene, members in _gene_groups(boxes).items():
        group = [boxes[index][0] for index in members]
        # The text lives on the one exon that kept it (the middle one); a gene
        # whose rows were all hidden still names itself.
        text = next((exon.label for exon in group if exon.label != LABEL_HIDDEN),
                    gene)
        mark = marks.get(gene)
        if mark is not None:
            # The glyph already encodes the strand it was drawn for.
            text = f"{mark} {text}" if mark == LABEL_GLYPH["-"] else f"{text} {mark}"
        labels.append(((min(exon.start for exon in group) + max(exon.end for exon in group))
                       / 2.0, text))
    labels.sort(key=lambda item: item[0])
    return labels


def _panel_gene(ax, tag_infos: Sequence[TagVariant], exons: Sequence[GeneExon],
                region_start: int, region_end: int, chrom: str,
                scale: Tuple[float, str, int],
                recomb_positions: Optional[np.ndarray] = None,
                recomb_rates: Optional[np.ndarray] = None,
                recomb_ymax: Optional[float] = None) -> None:
    """Panel a: optional gene model with tag-variant positions."""
    ax.hlines(0.0, region_start, region_end, color=COLOUR_TEXT, lw=1.6, zorder=2)

    labelled = False
    if exons:
        span = region_end - region_start + 1
        # Short exons are invisible at 100-kb scale, so each box is widened around
        # its true centre to stay legible in the schematic.
        min_width = max(span * 0.006, 1.0)
        # Labels share one baseline; labels closer together than one label width
        # are nudged sideways and tied back to their anchor with a short leader.
        min_gap = span * 0.022
        boxes = [(exon, (exon.start + exon.end) / 2.0,
                  max(exon.end - exon.start + 1, min_width)) for exon in exons]
        marks = _transcript_marks(ax, boxes, span)
        labels = _gene_labels(boxes, marks)
        for _, centre, width in boxes:
            ax.add_patch(Rectangle((centre - width / 2.0, -0.16), width, 0.32,
                                   facecolor=COLOUR_MUTED, edgecolor="none", zorder=3))
        previous_x: Optional[float] = None
        for anchor, text in labels:
            label_x = anchor if previous_x is None else max(anchor, previous_x + min_gap)
            if abs(label_x - anchor) > 1.0:
                ax.plot([anchor, label_x], [-0.18, -0.27], color=COLOUR_MUTED,
                        lw=0.5, solid_capstyle="butt", clip_on=False, zorder=2)
            ax.text(label_x, -0.30, text, ha="center", va="top", fontsize=5.8,
                    color=COLOUR_MUTED)
            previous_x = label_x
        labelled = bool(labels)

    positions = np.asarray([info.pos for info in tag_infos], dtype=np.float64)
    if positions.size:
        tag_span = int(positions.max() - positions.min() + 1)
        ax.vlines(positions, 0.22, 0.96, color=COLOUR_ACCENT, lw=1.0, zorder=2)
        ax.scatter(positions, np.full(positions.size, 0.96), s=12, c=COLOUR_ACCENT, edgecolors="none", zorder=3)
        ax.text(region_start, 1.10, f"Tag variants (n={positions.size}, span {tag_span:,} bp)",
                color=COLOUR_ACCENT, fontsize=6.5, ha="left", va="bottom")

    # Keep the original 500-bp breathing room at 100-kb scale, but shrink it on
    # narrow blocks where it would otherwise dominate the plotted interval.
    pad = min(500.0, max((region_end - region_start + 1) * 0.02, 1.0))
    ax.set_xlim(region_start - pad, region_end + pad)
    # The negative space exists for the labels; with no label to print (no gene
    # model, or only boxes) there is nothing to reserve -- but the bottom still
    # has to stay below the boxes' own edge (-0.16), or the lower half of every
    # box is clipped away.
    if labelled:
        bottom = -0.62
    else:
        bottom = -0.20 if exons else -0.05
    ax.set_ylim(bottom, 1.18)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda value, _: f"{value / scale[0]:.{scale[2]}f}"))
    # No genome build is claimed here: the tag table does not record one and the
    # block span alone cannot prove GRCh38.
    ax.set_xlabel(f"{chrom}:{region_start:,}-{region_end:,} position ({scale[1]})")
    if recomb_positions is not None and recomb_rates is not None:
        _panel_recomb(ax, recomb_positions, recomb_rates, region_start, region_end, recomb_ymax)


def _panel_recomb(ax, positions: np.ndarray, rates: np.ndarray, start: int,
                  end: int, ymax: Optional[float] = None) -> None:
    """Panel a, twin right axis: the local recombination rate in cM/Mb.

    The twin axes is pushed *below* the gene-model axes: its filled area covers
    the whole panel, so an axes on top would hide the exon rectangles and the
    tag-variant stems. The upper axes keeps its frame and ticks but loses its
    background patch, which is what lets the wash show through.
    """
    if positions.size == 0:
        return
    mean_rate = interval_weighted_mean(positions, rates, start, end)
    if ymax is not None and ymax > 0:
        top = float(ymax)
    else:
        highest = float(np.max(rates))
        top = highest * 1.15 if highest > 0 else 1.0

    twin = ax.twinx()
    twin.fill_between(positions, 0.0, rates, color=COLOUR_PRIMARY, alpha=0.14,
                      linewidth=0.0, zorder=1)
    twin.plot(positions, rates, color=COLOUR_PRIMARY, lw=1.0, alpha=0.85, zorder=2,
              solid_joinstyle="round")
    twin.set_ylim(0.0, top)
    twin.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[1, 2, 5, 10]))
    # Ticks read 0/1/2 rather than 0.8/1.6: the right axis is what pushes the
    # 183 mm page wide, so the label is kept as short as the scale allows.
    twin.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    for side in ("top", "left", "bottom"):
        twin.spines[side].set_visible(False)
    twin.spines["right"].set_linewidth(0.8)
    twin.spines["right"].set_color(COLOUR_PRIMARY)
    twin.set_ylabel("Recombination\n(cM/Mb)", fontsize=6.5, color=COLOUR_PRIMARY,
                    labelpad=0.5, linespacing=0.95)
    twin.tick_params(axis="y", labelsize=6.0, colors=COLOUR_PRIMARY, width=0.6,
                     length=1.2, pad=1.2)
    ax.set_zorder(twin.get_zorder() + 1)
    ax.patch.set_visible(False)

    # Mirrors the tag-variant caption at region_start, y=1.10 on the other side.
    if np.isfinite(mean_rate):
        ax.text(end, 1.10, f"Mean recomb = {mean_rate:.2f} cM/Mb",
                color=COLOUR_PRIMARY, fontsize=6.5, ha="right", va="bottom")


def mean_pairwise_r2(tag_r2: np.ndarray) -> float:
    """Mean of the unique off-diagonal pairwise LD r2 values (NaN when there is none)."""
    matrix = np.asarray(tag_r2, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[0] < 2:
        return float("nan")

    values = matrix[np.triu_indices(matrix.shape[0], k=1)]
    values = values[np.isfinite(values)]
    return float(values.mean()) if values.size else float("nan")


def per_tag_mean_r2(tag_r2: np.ndarray) -> np.ndarray:
    """Mean off-diagonal LD r2 of every tag, aligned with the matrix order.

    This mirrors mean_r2_to_other_tags as written by the analysis (the diagonal
    is dropped, tag rows missing from the panel stay NaN), so the two can be
    compared tag by tag.
    """
    matrix = np.asarray(tag_r2, dtype=np.float64)
    means = np.full(matrix.shape[0], np.nan, dtype=np.float64)
    for index in range(matrix.shape[0]):
        values = np.delete(matrix[index], index)
        values = values[np.isfinite(values)]
        if values.size:
            means[index] = float(values.mean())

    return means


def mean_r2_mismatches(tags: Sequence[TagVariant], tag_r2: np.ndarray,
                       tolerance: float = MEAN_R2_TOLERANCE):
    """Tags whose stored mean_r2_to_other_tags disagrees with the re-computed mean.

    Returns (tag, stored, recomputed) triples. Tables without the column, and tags
    absent from --ref-vcf (all-NaN row), are skipped: their absence is reported by
    its own warning instead.
    """
    if len(tags) < 2:
        return []

    recomputed = per_tag_mean_r2(tag_r2)
    mismatches = []
    for tag, value in zip(tags, recomputed):
        if tag.mean_r2 is None or not np.isfinite(value):
            continue

        if abs(tag.mean_r2 - value) > tolerance:
            mismatches.append((tag, tag.mean_r2, float(value)))

    return mismatches


def _panel_ld(ax, tag_infos: Sequence[TagVariant], tag_r2: Optional[np.ndarray],
              cmap: str, blank_reason: str, scale: Tuple[float, str, int]) -> None:
    """Panel b: lower-triangle LD r2 heatmap of the block (blank without a matrix)."""
    n_tags = len(tag_infos)
    if n_tags == 0:
        ax.text(0.5, 0.5, "No tag variants captured", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_axis_off()
        return

    if tag_r2 is None:
        ax.text(0.5, 0.5, blank_reason, ha="center", va="center",
                fontsize=7, color=COLOUR_MUTED, transform=ax.transAxes, wrap=True)
        ax.set_axis_off()
        return

    data = np.array(tag_r2, dtype=np.float64, copy=True)
    # Both axes increase left-to-right and bottom-to-top, so the retained
    # half-matrix is the visual lower-left triangle: mask the cells below the
    # diagonal (i > j) and pin row 0 to the bottom edge (origin="lower").
    mask = np.tril(np.ones_like(data, dtype=bool), k=-1) | ~np.isfinite(data)
    masked = np.ma.array(data, mask=mask)
    image = ax.imshow(masked, cmap=cmap, vmin=0.0, vmax=1.0, origin="lower",
                      interpolation="nearest", aspect="auto")
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=0.046, pad=0.03)
    colorbar.set_label(r"Pairwise LD $r^2$", fontsize=7)
    colorbar.ax.tick_params(labelsize=7)

    # Masking the upper triangle leaves that corner blank, so the block mean can
    # sit there at a readable size without covering a single cell.
    mean_r2 = mean_pairwise_r2(tag_r2)
    ax.text(0.03, 0.97,
            f"Mean LD r² = {mean_r2:.3f}" if np.isfinite(mean_r2) else "Mean LD r² = n/a",
            transform=ax.transAxes, ha="left", va="top", fontsize=7)

    # Evenly spread a fixed number of ticks: appending the last index to a
    # regular grid leaves the final two labels only a hair apart at 183 mm.
    ticks = np.unique(np.round(np.linspace(0, n_tags - 1, min(n_tags, 6))).astype(int)).tolist()
    labels = [f"{tag_infos[index].pos / scale[0]:.{scale[2]}f}" for index in ticks]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6.5)
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xlabel(f"Tag variant position ({scale[1]})", fontsize=7)
    ax.set_ylabel(f"Tag variant position ({scale[1]})", fontsize=7)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def _panel_frequency(ax, n_ref: Optional[int], n_nipt: Optional[int],
                     ref_values: Sequence[Optional[float]],
                     nipt_values: Sequence[Optional[float]],
                     pops: Sequence[str], pop_values: Dict[str, Sequence[Optional[float]]],
                     pop_samples: Dict[str, int], fst_tag: Dict[str, float]) -> None:
    """Panel c: mean tag-variant AF in the reference, NIPT and 1KGP cohorts."""
    # Every cohort gets three lines so the tick labels share one baseline: name,
    # sample count and, for the 1KGP populations, the FST against the reference.
    categories = [f"{REF_LABEL}\nn={_format_count(n_ref)}\n",
                  f"{NIPT_LABEL}\nn={_format_count(n_nipt)}\n"]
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
        # This panel never shows an interval, so a negative estimate would read as a
        # real deficit; it is displayed as zero and stays raw in the tables.
        fst_label = _format_fst(fst, floor_zero=True) if np.isfinite(fst) else "NA"
        categories.append(f"{pop}\nn={_format_count(pop_samples.get(pop))}\n{fst_label}")
        means.append(mean)
        errors.append(sem)

    x_positions = np.arange(len(categories))
    # Blue and red identify the two study cohorts; the 1KGP rows stay grey
    # because the x-axis labels, not the hue, carry their identity.
    palette = [COLOUR_PRIMARY, COLOUR_ACCENT] + [COLOUR_GREY] * max(len(categories) - 2, 0)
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
    ax.set_xticklabels(categories, rotation=0, ha="center", fontsize=5.6)
    ax.set_ylabel("Mean tag-variant AF (%)", fontsize=7)
    ax.set_ylim(0, y_limit * 1.55)
    # Nature asks for axis lines and tick marks but avoids background gridlines;
    # the open frame (no top/right spine) follows the house plotting style.
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def plot_block_overview(path: Path, tag_infos: Sequence[TagVariant],
                        tag_r2: Optional[np.ndarray], n_ref: Optional[int],
                        n_nipt: Optional[int],
                        ref_values: Sequence[Optional[float]],
                        nipt_values: Sequence[Optional[float]], pops: Sequence[str],
                        pop_values: Dict[str, Sequence[Optional[float]]],
                        pop_samples: Dict[str, int], fst_tag: Dict[str, float],
                        region_start: int, region_end: int, chrom: str,
                        exons: Sequence[GeneExon], cmap: str,
                        blank_reason: str,
                        recomb_positions: Optional[np.ndarray] = None,
                        recomb_rates: Optional[np.ndarray] = None,
                        recomb_ymax: Optional[float] = None) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    # Double-column width for Nature Portfolio journals: 183 mm. The height is
    # set so panel b's heatmap axes stay square once the colorbar has taken its
    # share of the cell; hspace keeps panel a close to b/c below it and the wide
    # c column keeps the three-line tick labels of panel c from touching.
    figure = plt.figure(figsize=(8.0, 4.4))
    grid = figure.add_gridspec(2, 2, height_ratios=(1.05, 2.35),
                               width_ratios=(1.0, 1.44),
                               hspace=0.55, wspace=0.55)
    ax_a = figure.add_subplot(grid[0, :])
    ax_b = figure.add_subplot(grid[1, 0])
    ax_c = figure.add_subplot(grid[1, 1])

    scale = position_axis(region_end - region_start + 1)
    _panel_gene(ax_a, tag_infos, exons, region_start, region_end, chrom, scale,
                recomb_positions, recomb_rates, recomb_ymax)
    _panel_ld(ax_b, tag_infos, tag_r2, cmap, blank_reason, scale)
    _panel_frequency(ax_c, n_ref, n_nipt, ref_values, nipt_values, pops,
                     pop_values, pop_samples, fst_tag)

    # Letters are added last because their anchor is the left edge of each
    # y-axis label, which is only known after everything is laid out. Panel a
    # has no y-axis label, and panel b has none when it is left blank, so both
    # fall back to the first panel that does have one. A recombination twin of
    # panel a is deliberately not in this tuple: it carries a right-hand y-axis
    # label, and only the left-hand labels may move the shared anchor.
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    edges = {id(axis): _label_left_edge(axis, renderer) for axis in (ax_a, ax_b, ax_c)}
    shared_left = next((edges[id(axis)] for axis in (ax_b, ax_c, ax_a)
                        if edges[id(axis)] is not None),
                       float(ax_b.get_window_extent(renderer).x0))
    for axis, letter in ((ax_a, "a"), (ax_b, "b"), (ax_c, "c")):
        own_left = edges[id(axis)]
        _panel_letter(axis, letter, own_left if own_left is not None else shared_left)

    # Crop to the drawn content so the page has no empty margins; the trimmed
    # page is still under the 183 mm double-column limit, so nothing is rescaled.
    figure.savefig(path, bbox_inches="tight", pad_inches=0.02)
    plt.close(figure)


def _shown_fst(value: float, floor_zero: bool = False) -> float:
    """Estimate as read off a figure, optionally floored at zero (see analyze)."""
    if floor_zero and np.isfinite(value):
        return max(0.0, float(value))
    return float(value)


def _format_fst(value: float, floor_zero: bool = False) -> str:
    """Format an FST estimate at four decimals without a distracting negative zero."""
    text = f"{_shown_fst(value, floor_zero):.4f}"
    return "0.0000" if text == "-0.0000" else text


def _sort_pops_by_fst(pops: Sequence[str],
                      rows_by_pop: Dict[str, Dict[str, Dict[str, object]]]) -> List[str]:
    """Order populations by region-wide FST, ascending, with NA estimates last."""
    def value(pop: str, variant_set: str) -> float:
        try:
            number = float(rows_by_pop[pop].get(variant_set, {}).get("fst"))
        except (TypeError, ValueError):
            return float("inf")
        return number if np.isfinite(number) else float("inf")

    return sorted((pop for pop in pops if pop in rows_by_pop),
                  key=lambda pop: (value(pop, "region_all"),
                                   value(pop, "haplotype_tag_variants"), pop))


def plot_fst_comparison(path: Path, pops: Sequence[str],
                        fst_rows: Sequence[Dict[str, object]],
                        pop_samples: Dict[str, int], n_ref: int,
                        show_ci: bool = True) -> bool:
    """Double-column Hudson FST dumbbell: tag set against the region-wide union.

    Returns True when a figure was written, False when no population had both
    variant sets and the figure was skipped.
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    tag_colour = COLOUR_ACCENT
    region_colour = COLOUR_PRIMARY

    rows_by_pop: Dict[str, Dict[str, Dict[str, object]]] = {}
    for row in fst_rows:
        rows_by_pop.setdefault(_row_population(row), {})[str(row["variant_set"])] = row

    # Rows run top to bottom in increasing region-wide FST.
    visible_pops = _sort_pops_by_fst(pops, rows_by_pop)
    complete = [pop for pop in visible_pops
                if "haplotype_tag_variants" in rows_by_pop[pop]
                and "region_all" in rows_by_pop[pop]]
    dropped = [pop for pop in visible_pops if pop not in complete]
    if dropped:
        warn(f"FST rows without both variant sets are skipped: {', '.join(dropped)}")
    visible_pops = complete
    if not visible_pops:
        warn(f"No usable FST rows for {path}; the FST comparison figure is skipped.")
        return False

    def vector(variant_set: str, field: str) -> np.ndarray:
        values = []
        for pop in visible_pops:
            number = rows_by_pop[pop][variant_set][field]
            values.append(float("nan") if number is None else float(number))
        return np.asarray(values, dtype=np.float64)

    tag_values = vector("haplotype_tag_variants", "fst")
    region_values = vector("region_all", "fst")
    tag_low = vector("haplotype_tag_variants", "fst_ci_low")
    tag_high = vector("haplotype_tag_variants", "fst_ci_high")
    region_low = vector("region_all", "fst_ci_low")
    region_high = vector("region_all", "fst_ci_high")

    # Without CI the right-hand column is a bare number with nothing to explain a
    # minus sign, so a negative estimate (no differentiation, only sampling noise)
    # is drawn and printed as zero. With CI the interval itself shows that zero is
    # inside it, so the raw estimate stays. The table always keeps the raw value.
    floor_zero = not show_ci
    tag_shown = np.asarray([_shown_fst(value, floor_zero) for value in tag_values])
    region_shown = np.asarray([_shown_fst(value, floor_zero) for value in region_values])

    # Without CI error bars the axis can follow the point estimates alone, which
    # keeps the estimates from being squeezed against the left edge.
    arrays = [tag_shown, region_shown]
    if show_ci:
        arrays.extend([tag_low, tag_high, region_low, region_high])
    finite = np.concatenate([array[np.isfinite(array)] for array in arrays])

    if finite.size:
        low = min(0.0, float(finite.min()))
        high = max(0.0, float(finite.max()))
    else:
        low, high = -0.05, 0.05

    margin = max(high - low, 0.05) * 0.12
    # A floored figure has nothing to the left of zero, so it gets a token pad
    # there instead of a full margin of empty plot.
    left_edge = low - margin * (0.15 if floor_zero and low == 0.0 else 1.0)

    figure = plt.figure(figsize=(7.2, 3.5))
    ax = figure.add_axes([0.12, 0.17, 0.63, 0.74])
    text_transform = ax.get_yaxis_transform()

    # y grows downwards, so y - offset sits visually above the row centre. The tag
    # marker is drawn last and the region marker is hollow, so a near-zero tag value
    # stays visible when both estimates almost coincide.
    def draw_ci(x: float, row_y: float, low_ci: Optional[float],
                high_ci: Optional[float], colour: str) -> None:
        if not show_ci or low_ci is None or high_ci is None:
            return
        if not (np.isfinite(low_ci) and np.isfinite(high_ci)):
            return
        ax.errorbar([x], [row_y],
                    xerr=[[max(x - low_ci, 0.0)], [max(high_ci - x, 0.0)]],
                    fmt="none", ecolor=colour, elinewidth=0.9,
                    capsize=2.2, capthick=0.9, zorder=2)

    def value_label(value: float, low_ci: Optional[float], high_ci: Optional[float]) -> str:
        if (not show_ci or low_ci is None or high_ci is None
                or not (np.isfinite(low_ci) and np.isfinite(high_ci))):
            return _format_fst(value)
        return (f"{_format_fst(value)}  "
                f"[{_format_fst(low_ci)}, {_format_fst(high_ci)}]")

    y_positions = np.arange(len(visible_pops), dtype=np.float64)
    for y, tag_value, region_value, t_low, t_high, r_low, r_high in zip(
            y_positions, tag_shown, region_shown, tag_low, tag_high,
            region_low, region_high
    ):
        if np.isfinite(tag_value) and np.isfinite(region_value):
            ax.plot([tag_value, region_value], [y, y], color=COLOUR_LINK, lw=1.0, zorder=1)

        if np.isfinite(region_value):
            draw_ci(region_value, y, r_low, r_high, region_colour)
            ax.scatter([region_value], [y], s=40, marker="s", facecolors="none",
                       edgecolors=region_colour, linewidths=1.2, zorder=3)
            ax.text(1.04, y + 0.17, value_label(region_value, r_low, r_high),
                    transform=text_transform, ha="left", va="center",
                    fontsize=6.0, fontfamily="DejaVu Sans Mono", color=region_colour)

        if np.isfinite(tag_value):
            draw_ci(tag_value, y, t_low, t_high, tag_colour)
            ax.scatter([tag_value], [y], s=36, marker="o", color=tag_colour,
                       edgecolors="white", linewidths=0.8, zorder=4)
            ax.text(1.04, y - 0.17, value_label(tag_value, t_low, t_high),
                    transform=text_transform, ha="left", va="center",
                    fontsize=6.0, fontfamily="DejaVu Sans Mono", color=tag_colour)

    ax.text(1.04, -0.62, "F$_{ST}$  [95% CI]" if show_ci else "F$_{ST}$",
            transform=text_transform, ha="left", va="center", fontsize=6.0,
            color=COLOUR_TEXT)

    ax.axvline(0.0, color=COLOUR_TEXT, ls="--", lw=0.8, zorder=1)
    ax.set_xlim(left_edge, high + margin)
    ax.set_ylim(len(visible_pops) - 0.5, -0.75)
    ax.set_yticks(y_positions)
    ax.set_yticklabels([f"{pop} (N={pop_samples.get(pop, 0):,})" for pop in visible_pops],
                       fontsize=7.0)
    ax.set_xlabel(
        f"$F_{{ST}}$ (ratio of averages) of the {REF_LABEL} (N={n_ref:,}) "
        "against 1KGP super-populations",
        fontsize=7
    )
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=2)

    handles = [Line2D([], [], marker="o", linestyle="", color=tag_colour,
                      label="Haplotype tag variants"),
               Line2D([], [], marker="s", linestyle="", markerfacecolor="white",
                      markeredgecolor=region_colour, label="Region-wide")]
    ax.legend(handles=handles, loc="upper right", fontsize=6.0, frameon=False,
              handletextpad=0.4, borderaxespad=0.2)

    # Crop to the drawn content so the page has no empty margins.
    figure.savefig(path, bbox_inches="tight", pad_inches=0.02)
    plt.close(figure)
    return True


def _resolve_cmap(name: str):
    """Validate --cmap and return the colormap (works across matplotlib versions)."""
    try:
        return matplotlib.colormaps[name]
    except (AttributeError, KeyError):
        try:
            return plt.get_cmap(name)
        except ValueError:
            sys.exit(f"[ERROR] Unknown --cmap '{name}'; pass any matplotlib colormap name.")


def _ordered_pops(pop_columns: Sequence[str]) -> List[str]:
    """1KGP display order first, then any extra population in header order."""
    known = {pop.upper() for pop in SUPER_POP_ORDER}
    by_upper = {pop.upper(): pop for pop in pop_columns}
    ordered = [by_upper[pop.upper()] for pop in SUPER_POP_ORDER if pop.upper() in by_upper]
    return ordered + [pop for pop in pop_columns if pop.upper() not in known]


def _sample_count(an_values: Sequence[Optional[int]]) -> Optional[int]:
    """Recover the cohort size from AN = 2N (AN shrinks when genotypes are missing)."""
    called = [value for value in an_values if value is not None and value > 0]
    return max(called) // 2 if called else None


def main() -> None:
    args = parse_args()
    if args.block_id is not None:
        args.block_id = args.block_id.strip() or None
    for label, path in (("--tag-tsv", args.tag_tsv), ("--ref-vcf", args.ref_vcf),
                        ("--fst-tsv", args.fst_tsv), ("--gene-model", args.gene_model),
                        ("--recomb-map", args.recomb_map)):
        if path is not None and not path.exists():
            sys.exit(f"[ERROR] {label} does not exist: {path}")
    if args.recomb_ymax is not None:
        if args.recomb_ymax <= 0:
            sys.exit("[ERROR] --recomb-ymax must be a positive number of cM/Mb.")
        if args.recomb_map is None:
            warn("--recomb-ymax has no effect without --recomb-map.")
    cmap_name = _resolve_cmap(args.cmap).name

    table = read_tag_table(args.tag_tsv)
    selected = select_blocks(table, args.block_id)
    # Both tables describe the whole run, so they are read once; every block then
    # takes its own rows out of them instead of re-parsing the files.
    fst_rows = load_fst_table(args.fst_tsv) if args.fst_tsv is not None else []
    block_ids = block_values(table)
    if len(selected) > 1:
        log(f"Drawing {len(selected)} block(s) from {args.tag_tsv}: "
            f"{', '.join(str(block) for block, _ in selected)}.")

    # The FST table is block-independent apart from its per-block tag rows, so the
    # population list and the cohort sizes are collected here, once.
    fst_pops: List[str] = []
    pop_samples: Dict[str, int] = {}
    n_ref_from_fst: Optional[int] = None
    for row in fst_rows:
        pop = _row_population(row)
        if pop not in fst_pops:
            fst_pops.append(pop)

        pop_samples[pop] = int(row["n_kgp_samples"])
        if n_ref_from_fst is None or int(row["n_ref_samples"]) > n_ref_from_fst:
            n_ref_from_fst = int(row["n_ref_samples"])

    pop_columns = [table.header[position][3:] for position, name in enumerate(table.names)
                   if name.startswith("af_") and len(table.header[position]) > 3]
    pops = _ordered_pops(pop_columns)
    if not pops:
        warn("The tag table carries no af_<population> columns; panel c shows only the "
             "reference and NIPT cohorts.")

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    for index, (block_id, block_rows) in enumerate(selected):
        tags, chrom, tag_start, tag_end = build_tag_variants(table, block_rows)
        title = f"block '{block_id}'" if block_id is not None else "tag set"
        log(f"{args.tag_tsv}: {title} with {len(tags)} tag variant(s) on "
            f"{chrom}:{tag_start:,}-{tag_end:,} "
            f"({tag_end - tag_start + 1:,} bp).")

        # Panel a spans --region when given, otherwise this block's tag span; panel
        # b keeps fetching only the tag span either way.
        region_start, region_end = tag_start, tag_end
        if args.region is not None:
            region_chrom, region_start, region_end = parse_region(args.region)
            if region_chrom.lower() != chrom.lower():
                sys.exit(f"[ERROR] --region contig '{region_chrom}' does not match "
                         f"'{chrom}' in --tag-tsv.")
            outside = [tag.pos for tag in tags if not region_start <= tag.pos <= region_end]
            if outside:
                warn(f"--region {args.region} excludes {len(outside)} of {len(tags)} tag "
                     f"variant(s); those positions fall outside the plotted axis.")
            log(f"Plotted interval: {chrom}:{region_start:,}-{region_end:,} "
                f"({region_end - region_start + 1:,} bp) from --region.")

        # The exon BED and the genetic map are both sliced to the plotted interval,
        # so they are read per block rather than once per run.
        exons: List[GeneExon] = []
        if args.gene_model is not None:
            exons = load_gene_model(args.gene_model, chrom, region_start, region_end)
            log(f"Gene model: {len(exons)} exon interval(s) from {args.gene_model}.")

        recomb_positions: Optional[np.ndarray] = None
        recomb_rates: Optional[np.ndarray] = None
        if args.recomb_map is not None:
            recomb_positions, recomb_rates = load_recomb_map(
                args.recomb_map, chrom, region_start, region_end)
            if recomb_positions.size:
                mean_rate = interval_weighted_mean(recomb_positions, recomb_rates,
                                                   region_start, region_end)
                log(f"Recombination: {recomb_positions.size} map point(s) from "
                    f"{args.recomb_map}; mean {mean_rate:.2f} cM/Mb over "
                    f"{chrom}:{region_start:,}-{region_end:,}.")

        r2: Optional[np.ndarray] = None
        blank_reason = "LD r² heatmap requires --ref-vcf"
        if args.ref_vcf is None:
            warn("No --ref-vcf supplied; the LD heatmap (panel b) is left blank.")
        else:
            r2, n_found, n_unphased, n_samples = load_block_r2(
                args.ref_vcf, chrom, tag_start, tag_end, tags)
            log(f"LD: {n_found}/{len(tags)} tag variant(s) found in {args.ref_vcf} "
                f"({n_samples:,} samples), fetched from {chrom}:{tag_start:,}-{tag_end:,}.")
            if n_found < len(tags):
                warn(f"{len(tags) - n_found} tag variant(s) are absent from --ref-vcf; "
                     f"their heatmap rows are blank and excluded from Mean LD r².")
            if n_unphased:
                warn(f"{n_unphased:,} tag-variant genotypes are unphased; their allele order "
                     f"is taken as stored in the VCF, so the LD panel inherits that ordering "
                     f"and only phased input gives a meaningful r².")

            if n_found == 0:
                r2 = None
                blank_reason = "No tag variant of this block was found in --ref-vcf"

            else:
                # Cross-check the panel against the table it is meant to illustrate:
                # the same genotypes must reproduce the table's mean_r2_to_other_tags.
                mismatches = mean_r2_mismatches(tags, r2)
                if mismatches:
                    examples = "; ".join(
                        f"{tag.chrom}:{tag.pos:,} stored {stored:.4f} vs recomputed "
                        f"{computed:.4f}"
                        for tag, stored, computed in mismatches[:3])
                    warn(f"mean_r2_to_other_tags disagrees with the re-computed LD for "
                         f"{len(mismatches)}/{len(tags)} tag variant(s) beyond "
                         f"{MEAN_R2_TOLERANCE:g} ({examples}); --ref-vcf is probably not "
                         f"the panel that wrote --tag-tsv (different phasing or sample "
                         f"subset), so panel b shows that panel's LD, not the table's.")

        tag_fst_rows, region_fst_rows = select_fst_rows(fst_rows, block_id, block_ids)
        fst_blocks = [str(row["block_id"]) for row in tag_fst_rows if row.get("block_id")]
        if fst_blocks:
            log(f"F_ST: panel c and the FST comparison use the haplotype_tag_variants "
                f"rows of "
                f"{', '.join(dict.fromkeys(fst_blocks))}; region_all rows stay "
                f"block-independent.")

        fst_tag: Dict[str, float] = {}
        for row in tag_fst_rows:
            fst_tag[_row_population(row)] = float(row["fst"])

        n_ref = _sample_count([_to_int(row[table.index["ref_an"]], "ref_an")
                               for _, row in block_rows]) if "ref_an" in table.index else None
        if n_ref is None:
            n_ref = n_ref_from_fst

        n_nipt = _sample_count([_to_int(row[table.index["nipt_an"]], "nipt_an")
                                for _, row in block_rows]) if "nipt_an" in table.index else None

        pop_values: Dict[str, List[Optional[float]]] = {
            pop: [tag.pop_af.get(pop) for tag in tags] for pop in pops
        }
        # FST rows for a population the tag table has no AF column for would draw an
        # empty bar; name them once instead of hiding them silently.
        orphan_pops = [pop for pop in fst_tag if pop not in pop_values]
        if orphan_pops:
            warn(f"--fst-tsv has FST rows without af_ columns in --tag-tsv: "
                 f"{', '.join(orphan_pops)}.")

        # One block keeps the plain prefix it has always had; several blocks are told
        # apart by their id so that one run cannot overwrite the previous block.
        if len(selected) == 1:
            prefix = args.out_prefix
        else:
            named = block_id if block_id is not None else f"block{index + 1}"
            prefix = Path(f"{args.out_prefix}.{named}")
        overview = Path(f"{prefix}.LD_FST.pdf")
        plot_block_overview(overview, tags, r2, n_ref, n_nipt,
                            [tag.ref_af for tag in tags], [tag.nipt_af for tag in tags],
                            pops, pop_values, pop_samples, fst_tag,
                            region_start, region_end, chrom, exons, cmap_name, blank_reason,
                            recomb_positions, recomb_rates, args.recomb_ymax)
        log(f"Wrote {overview}")

        if fst_rows:
            usable_region_rows = [row for row in region_fst_rows
                                  if np.isfinite(float(row["fst"]))]
            if not usable_region_rows:
                warn("--fst-tsv has no usable region_all row; the FST comparison is skipped.")
            else:
                fst_comparison = Path(f"{prefix}.FST_Comparison.pdf")
                if plot_fst_comparison(fst_comparison, fst_pops,
                                       tag_fst_rows + usable_region_rows,
                                       pop_samples, n_ref_from_fst or 0,
                                       show_ci=not args.no_fst_ci):
                    log(f"Wrote {fst_comparison}")
        # Both plotters close their own figure; this makes sure a block that stopped
        # early cannot leave one alive for the next.
        plt.close("all")


if __name__ == "__main__":
    main()
