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
own rows, its own span, and its own gene model and map slice out of them. Every
named block inserts its id into the output name (<prefix>.Block_01.LD_FST.pdf),
one block or ten, so two runs can never land on the same file.

Without --block-id a merged table asks for no block in particular, and no block
is what the page gets: panels b and c describe one tag set's LD matrix and
allele frequencies, and the union of every block has neither. Such a run draws
panel a alone -- all of the file's tag variants over --region when it is given,
otherwise over the span of those tags -- with --gene-model and --recomb-map as
usual, and prints no panel letter, because a page holding one panel is not panel
'a' of anything. --ref-vcf and --fst-tsv only feed panels b and c, so they are
not read in that mode. A table without a block_id column is already one tag set
and keeps the three-panel page.

That region page measures itself instead of the three-panel page: nothing above
or below it has to keep a size, so it pays for what it holds -- 1.35 in for the
tag lollipops, the summary line and the room under the axis, 0.22 in per
haplotype-block span track and 0.30 in per gene track row -- and is then held
within 1.80 in and 8.6 in (218 mm). Every gene row is therefore drawn at the
size it has on a single-gene page whether the interval holds two of them or
fifteen; only about twenty-five rows reach the cap, and a warning then says the
rows were drawn smaller rather than clipped.

When the table carries a block_id column the region page also draws the blocks
themselves: one compact span track per block between the tag stems and the first
gene row -- a bar from the block's first to its last tag position, with an end
cap at each end and the block id printed above its midpoint -- packed greedily
into the first row whose bars and labels do not overprint. The summary line then
reads 'Haplotype blocks (n=...), tag variants (n=..., span ... bp)'.
--highlight-block takes one block id or a comma-separated list and keeps those
bars, and the stems of their tag variants, in the accent hue, while the other
blocks and their tags stay grey and blue as the background they are read against.

--region-overview asks a run that draws named blocks (--block-id all, or a list)
for that region page as well, as <prefix>.Region_Overview.pdf beside the
per-block pages; without it such a run writes only the blocks it was asked for.
A run with no --block-id is already drawing the region page and gets no second
copy of it.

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
gene are joined by a thin intron line and carry small arrowheads in the gaps to
show which way the transcript runs; a gene with a single exon, or one whose
introns are too narrow at this zoom, has its own box tapered into an arrow
instead, so its direction is read off the shape of the box. Every gene is
marked the same way -- on its gene, never on its name -- so no label carries a
glyph its neighbour's does not, and every exon of a named gene keeps its box.
The name is printed once, in the middle of the gene's own span (first exon to
last), so a multi-exon gene is not named on every box -- a 4-column file that
repeats one gene name on every exon is therefore named once too. A '.' still
means 'box only', a blank label is numbered by rank, and without a fifth column
no arrows or direction marks are drawn at all. A row that lost its strand cell
while its gene keeps one is still the same gene: it is drawn with the direction
the rest of its rows give.

A locus usually holds more than one gene, and two genes drawn on one baseline
overprint each other's boxes, arrows and names until neither start nor end can
be read. Panel a therefore stacks them the LocusZoom way: every named gene is a
unit, units are sorted by their left edge and packed greedily into the first
track row whose genes they would not overprint, and each gene draws its
baseline, boxes, intron arrows and name across its own start and end only -- so
two neighbours that do share a row stay as far apart as the BED puts them. What
a unit claims on its row is its interval, its widened exon box and its printed
name together, so a cluster of 55-bp genes is stacked even though their BED
intervals never touch. The tag-variant stems hang from one fixed line above the
rows and never run down behind the boxes. The page grows by one row period per
extra row -- 0.30 in (7.6 mm) of panel a, the height that holds an exon box
plus the gene name under it -- and stops at 8.6 in (218 mm), under the 225 mm
two-column limit. Panels b and c keep their own size, which is why a single-gene
model looks exactly as it did. Rows whose fourth cell numbers a box (E1,
exon_3) are not genes and stay on the first row, as a plain exon BED has always
been drawn.

The visual language is copied from analyze_haplotype_region.py: Paul Tol's
colour-blind-safe blue/red/green palette, 8-pt bold lowercase panel letters
anchored to the left edge of each y-axis label, open frames (no top/right
spines), 183-mm double-column canvas trimmed with bbox_inches="tight", and
pdf.fonttype = 42 so every label stays editable.

Outputs, one pair per drawn block:
  <prefix>.<block_id>.LD_FST.pdf           gene model, LD heatmap, frequencies
  <prefix>.<block_id>.FST_Comparison.pdf   cross-population FST (only with --fst-tsv)
  <prefix>.Region_Overview.pdf             the region page (only with --region-overview)

The id is in the name even when a single block is drawn, so the page carries its
block and two runs cannot land on the same file. A run with no block -- a table
without a block_id column, or a merged table drawn without --block-id -- has no
id to insert and writes <prefix>.LD_FST.pdf; in the merged case that page holds
panel a alone and no FST comparison is written. --region-overview adds the same
region page to a run that does draw blocks, under its own fixed name.


--ref-vcf ──► load_block_r2()  ──► r2 (K×K)
                 │                    └──► plot_block_overview(..., r2, ...) ──► _panel_ld() → 热图 + "Mean LD r²"
                 ├── n_found    → 只进 [WARN]/[ERROR] 文案
                 ├── n_unphased → 只进 [WARN] 文案
                 └── n_samples  → 只进一行 [INFO] 日志



Example
-------
# One block: plots/pten.Block_02.LD_FST.pdf and plots/pten.Block_02.FST_Comparison.pdf
python3 plot_haplotype_region.py \
    --tag-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.all_haplotype_tag_variants.tsv \
    --block-id Block_02 \
    --ref-vcf bigcsII.Combine.chr1-22X.all_parents.HighQual.vcf.gz \
    --region chr10:87863625-87971930 \
    --gene-model pten_locus_exons.bed \
    --recomb-map chr10.b38.gmap.gz \
    --cmap YlOrRd \
    --fst-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.fst_summary.tsv \
    -o plots/pten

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

# The same run plus the page over the whole region,
# plots/study.Region_Overview.pdf, with Block_02 read against the blocks around it
python3 plot_haplotype_region.py \
    --tag-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.all_haplotype_tag_variants.tsv \
    --block-id all \
    --region-overview \
    --highlight-block Block_02 \
    --ref-vcf bigcsII.Combine.chr1-22X.all_parents.HighQual.vcf.gz \
    --gene-model pten_locus_exons.bed \
    --recomb-map chr10.b38.gmap.gz \
    --fst-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.fst_summary.tsv \
    -o plots/study

# The region page of a merged table: no block named, so panel a alone over every
# tag variant of the file (panels b and c belong to a block and are not drawn)
python3 plot_haplotype_region.py \
    --tag-tsv haplotype_pad4Mb/bigcsII.chr10_86000000_90000000.all_haplotype_tag_variants.tsv \
    --region chr10:87863625-87971930 \
    --gene-model pten_locus_exons.bed \
    --recomb-map chr10.b38.gmap.gz \
    -o plots/chr10_region
"""

import argparse
import csv
import gzip
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Collection, Dict, List, Optional, Sequence, Set, Tuple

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
    from matplotlib.patches import Polygon, Rectangle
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
# (anything else reads as unknown). The direction is never on the name: a
# multi-exon gene puts an arrowhead in each intron, and a gene with no intron to
# mark -- one exon, or introns too narrow at this zoom -- tapers the box its
# transcript ends in into an arrow, so the box itself points the way. Every gene
# is therefore marked the same way, so no label carries a glyph that its
# neighbour's gene already shows. The arrowhead is a two-stroke chevron: one
# every ~4% of the plotted span, kept INTRON_ARROW_MARGIN clear of the (widened)
# exon boxes on both sides, and sized in span fractions across and in panel units
# up (an exon box is 0.32) so that it stays legible at any zoom without depending
# on font metrics.
STRANDS = ("+", "-")
INTRON_ARROW_STEP = 0.04
INTRON_ARROW_MARGIN = 0.006
INTRON_ARROW_HALF_WIDTH = 0.006
INTRON_ARROW_HALF_HEIGHT = 0.07

# Panel a stacks genes the way LocusZoom does: two genes that would overprint get
# a baseline each instead of sharing one, so neither box, arrow nor name can be
# read as the other's. A gene then draws only across its own start and end, which
# leaves the ground bare between two neighbours that do share a row -- the gap
# between them is the gap their BED intervals give, so a reader can see where one
# gene stops without a label having to say so. The page grows with the rows while
# panels b and c keep the height they have at one row (see overview_geometry).
#
# What a gene claims on its row is not just its BED interval. Its box is widened
# to EXON_BOX_MIN_SPAN so an exon of a few dozen bp stays visible, and its name
# hangs centred under the gene at 5.8 pt, which on the 183-mm page (panel a is
# about 160 mm wide, so ~3.2 pt per character) comes to about
# GENE_LABEL_CHAR_SPAN of the plotted span per character. Packing on the raw
# interval alone therefore puts a cluster of 55-bp genes on one row and prints
# their names on top of each other; the packing uses the union instead.
EXON_BOX_MIN_SPAN = 0.006      # narrowest an exon box is drawn, span fraction
GENE_LABEL_CHAR_SPAN = 0.007   # one character of a gene name, span fraction
#
# The tag-variant stems hang from one fixed rule whatever the track count: a
# lollipop belongs to the top of panel a, above every gene row. Running the stems
# down through the rows instead would turn them into a grid of rules behind the
# exon boxes, and a variant would look like it belonged to each gene in turn. The
# rule itself is drawn too: a stem that just stops in mid-air reads as a line
# that lost its baseline.
TAG_STEM_BOTTOM = 0.22          # foot of the tag-variant stems, panel units
# Baseline-to-baseline distance of two track rows, in panel units. One row has
# to hold an exon box (0.16 above its baseline) and the whole name printed under
# it: the label's top is at -0.30 and its box falls to about -0.48 at 5.8 pt. Two
# rows therefore need 0.48 of label plus 0.16 of the next row's box, and 0.66
# leaves them a hair apart even when a gene of the row below sits directly under
# the name. This is the only number the rows are spaced by -- the page buys
# exactly one row period of height per row, so every row keeps the size a
# single-gene model has always been drawn at.
GENE_TRACK_PITCH = 0.66         # baseline-to-baseline distance, panel units
PANEL_A_TOP = 1.18              # top of panel a's data range
PANEL_A_SINGLE_BOTTOM = -0.62   # bottom of panel a with a single labelled track

# 'E1' / 'exon_3' numbers a box in a plain exon BED; it does not name a gene, so
# the packing leaves those rows on the first track instead of stacking one gene's
# own exons. Their label and strand mark are drawn exactly as before.
EXON_LABELS = re.compile(r"^[Ee](?:[Xx][Oo][Nn])?[ _.\-]?\d+[A-Za-z]?$")

# Page geometry of the block overview before any gene track is added: the lower
# row is square only at this height, so it is the unit the extra tracks are
# measured against and must not drift.
PLOT_BASE_HEIGHT_IN = 4.4
PLOT_ROW_RATIOS = (1.05, 2.35)
PLOT_BASE_HSPACE = 0.55
PLOT_MAX_HEIGHT_IN = 8.6        # 218 mm, under the 225 mm two-column limit

# The region page -- panel a alone -- is not a three-panel page: nothing above or
# below it has to keep a size, so it is measured against what it actually holds
# instead of against PLOT_BASE_HEIGHT_IN and PLOT_ROW_RATIOS. The top band pays
# for the tag lollipops, the summary line above them and the tick labels and
# axis title under the axes; then one row per haplotype-block span track and one
# row period per gene track. Every gene row adds exactly
# SINGLE_PANEL_GENE_ROW_IN of page and of panel together, so the rows keep the
# size a single-gene page has always drawn them at whether the window holds two
# of them or fifteen: the page grows by the row instead of the rows shrinking
# into the page. Only the two-column cap can still compress them, and it says so.
SINGLE_PANEL_TOP_IN = 1.35        # lollipops + summary line + room under the axes
SINGLE_PANEL_BLOCK_ROW_IN = 0.22  # one haplotype-block span track
SINGLE_PANEL_GENE_ROW_IN = 0.30   # one gene track row, the single-gene period
SINGLE_PANEL_MIN_HEIGHT_IN = 1.80
SINGLE_PANEL_XLABEL_IN = 0.55     # tick labels and axis title, under the axes
SINGLE_PANEL_TOP_PAD_IN = 0.10    # air above the topmost printed line
SINGLE_PANEL_WIDTH_IN = 7.2       # 183 mm, the double-column canvas
SINGLE_PANEL_LEFT_IN = 0.12       # panel a carries no y tick labels
SINGLE_PANEL_RIGHT_IN = 0.50      # room for the recombination twin axis label

# The block span track sits between the tag stems and the first gene row: a bar
# per haplotype block over the ground its tag variants cover, its id printed
# above the middle of the bar, packed into one row each time two labels would
# overprint. The stem foot is lifted over the last bar and its name, so the
# lollipops never run down through a bar.
BLOCK_BASE = 0.30                 # first span bar, panel units above row 0
BLOCK_LABEL_GAP = 0.10            # block id above its own bar
BLOCK_CAP_HALF = 0.07             # end cap, panel units either side of the bar
BLOCK_BAND_TAIL = 0.34            # from the last bar to the tag-stem foot
TAG_STEM_TOP = 0.96               # head of the tag-variant stems, panel units
TAG_LABEL_GAP = 0.14              # summary line above the stem heads
REGION_TOP_AIR = 0.10             # air kept above the summary line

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
                             "(Block_01,Block_02) or 'all' for every block of the table. "
                             "Omitting it draws no block at all: the run then writes "
                             "panel a alone, over every tag variant of the file, and "
                             "panels b and c are not drawn. The id is inserted into "
                             "every output name (<prefix>.<block-id>.LD_FST.pdf), one "
                             "block or several, so two runs cannot overwrite each "
                             "other.")
    parser.add_argument("--ref-vcf", type=Path, default=None,
                        help="Phased reference panel used to recompute the block's "
                             "pairwise LD r2 (fetched over the block span only). Only "
                             "panel b reads it, so a run without --block-id does not.")
    parser.add_argument("--fst-tsv", type=Path, default=None,
                        help=".fst_summary.tsv; supplies the tag-set FST in panel c "
                             "and enables the FST comparison. With --all-blocks its "
                             "leading block_id selects the plotted block's tag rows. "
                             "Only panels c and the comparison read it, so a run "
                             "without --block-id does not.")
    parser.add_argument("--region", default=None,
                        help="Interval of panel a as chr:start-end (1-based "
                             "inclusive); it also sets the --gene-model trimming. The "
                             "contig must match --tag-tsv. Default: the tag span of "
                             "what is drawn -- one block's rows, or every tag variant "
                             "of the file when no --block-id is given.")
    parser.add_argument("--gene-model", type=Path, default=None,
                        help="Exon BED (0-based half-open) drawn in panel a. Its "
                             "fourth column labels each exon: '.' keeps the box but "
                             "hides the label, and a gene name is printed once, in "
                             "the middle of that gene's span. A fifth column of "
                             "'+' or '-' is the transcript strand and adds vector "
                             "arrowheads to the introns, or tapers the exon the "
                             "transcript ends in into an arrow when the gene is too "
                             "short to hold an intron arrow. The direction is never "
                             "drawn on the name, so every gene is marked alike. "
                             "Rows without a "
                             "label are "
                             "numbered 1, 2, 3 by coordinate, so they read left to "
                             "right even when the file is not sorted. "
                             "Several genes in the window are stacked: genes whose "
                             "boxes and names would overprint each other are drawn on "
                             "separate LocusZoom-style track rows and the page grows "
                             "by about 8 mm per extra row. Each gene is drawn across "
                             "its own start and end only, so genes that do share a "
                             "row are separated by the gap the file gives.")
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
    parser.add_argument("--highlight-block", default=None,
                        help="Block id, or a comma-separated list, to single out on "
                             "the region page: its span bar and its tag stems keep "
                             "the accent hue while every other block of the table is "
                             "drawn grey and blue as the background it is read "
                             "against. The three-panel block pages draw one block "
                             "each and are not restyled.")
    parser.add_argument("--region-overview", action="store_true",
                        help="Also write <prefix>.Region_Overview.pdf: one page over "
                             "every tag variant of the table, beside the per-block "
                             "pages the run draws. Meant for --block-id all or a "
                             "list; a run without --block-id already writes the "
                             "region page and gets no second copy of it.")
    parser.add_argument("-o", "--out-prefix", required=True, type=Path,
                        help="Output prefix; a drawn block's id and a fixed suffix "
                             "are appended to it (<prefix>.<block-id>.LD_FST.pdf).")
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
    the table. A table with a block_id column and no --block-id names no block, so
    every row comes back as one unnamed tag set: the caller draws that as the
    region panel rather than silently picking a block the user never asked for.
    A table without a block_id column keeps behaving as it did before the list was
    accepted: its single tag set is the whole table, and naming a block stays an
    error.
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
        return [(None, table.rows)]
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


def build_tag_variants(table: TagTable, rows: Sequence[Tuple[int, List[str]]],
                       allow_repeats: bool = False
                       ) -> Tuple[List[TagVariant], str, int, int]:
    """Convert one tag set into TagVariant objects sorted by position.

    A single block is a closed set, so a variant repeated inside it is a broken
    file and stops the run. The union of every block is not: two neighbouring
    blocks may legitimately share a boundary variant, so allow_repeats keeps the
    first row and counts the rest instead of exiting.
    """
    pop_columns = [table.header[position][3:] for position, name in enumerate(table.names)
                   if name.startswith("af_") and len(table.header[position]) > 3]
    tags: List[TagVariant] = []
    seen: Dict[VariantKey, int] = {}
    repeats = 0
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
            if allow_repeats:
                repeats += 1
                continue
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
    if repeats:
        warn(f"{table.path}: {repeats} tag variant(s) appear in more than one block; "
             f"each position is drawn once.")
    tags.sort(key=lambda tag: (tag.pos, tag.ref, tag.alt))
    return tags, chrom, tags[0].pos, tags[-1].pos


@dataclass
class BlockSpan:
    """One haplotype block as the region page draws it: its span and its tags.

    start/end are the first and last tag position of the block -- the analysis
    run names a block and writes its variants, not its coordinates -- and n_tags
    counts the rows that name it. row is the span track the packing gave the bar.
    """

    name: str
    start: int
    end: int
    n_tags: int
    row: int = 0


def block_spans(table: TagTable, region_start: int, region_end: int
                ) -> List[BlockSpan]:
    """Every block of the table that touches the plotted interval, left to right.

    A block that lies wholly outside --region cannot be drawn on the axis and is
    dropped rather than piled onto the edge of it; a block that only overlaps is
    clipped to the axis, so the bar says as much as the page can show.
    """
    if "block_id" not in table.index:
        return []
    block_at = table.index["block_id"]
    pos_at = table.index["pos"]
    found: Dict[str, BlockSpan] = {}
    for line_number, row in table.rows:
        name = row[block_at].strip()
        if not name:
            continue
        pos = _to_int(row[pos_at], f"{table.path}:{line_number} column pos")
        if pos is None:
            continue
        span = found.get(name)
        if span is None:
            found[name] = BlockSpan(name=name, start=pos, end=pos, n_tags=1)
        else:
            span.start = min(span.start, pos)
            span.end = max(span.end, pos)
            span.n_tags += 1
    kept = [span for span in found.values()
            if span.end >= region_start and span.start <= region_end]
    for span in kept:
        span.start = max(span.start, region_start)
        span.end = min(span.end, region_end)
    return sorted(kept, key=lambda span: (span.start, span.end, span.name))


def pack_block_spans(spans: Sequence[BlockSpan], region_start: int,
                     region_end: int) -> List[BlockSpan]:
    """Pack the block bars into the first track row their labels do not overprint.

    The same rule the gene tracks are packed by: what a bar claims on its row is
    its interval widened to EXON_BOX_MIN_SPAN plus the ground its id takes at
    GENE_LABEL_CHAR_SPAN per character, since two blocks of a few hundred bp are
    narrower than the name printed between them. Two bars share a row exactly
    when those claims do not touch, and the interval claim is the block's own
    span with no half-base margin, so neighbouring blocks of one haplotype map
    stay on one row instead of zigzagging over a shared boundary variant.
    """
    span = region_end - region_start + 1
    box_min = max(span * EXON_BOX_MIN_SPAN, 1.0)
    row_ends: List[float] = []
    packed = list(spans)
    for item in sorted(packed, key=lambda bar: (bar.start, bar.end, bar.name)):
        centre = (item.start + item.end) / 2.0
        # The bar claims its own interval and nothing more -- end - start, so an
        # interval of one base claims none of the ground beside it. Two blocks
        # that meet on a boundary variant therefore share a track instead of
        # trading rows over half a base each; only the id printed at the midpoint
        # must not overprint, which is what the label term below is for.
        half = max(item.end - item.start, box_min) / 2.0
        half = max(half, len(item.name) * GENE_LABEL_CHAR_SPAN * span / 2.0)
        left, right = centre - half, centre + half
        row = next((index for index, end in enumerate(row_ends) if left >= end), None)
        if row is None:
            row = len(row_ends)
            row_ends.append(right)
        else:
            row_ends[row] = max(row_ends[row], right)
        item.row = row
    return sorted(packed, key=lambda bar: (bar.row, bar.start, bar.end, bar.name))


def tag_keys_of_blocks(table: TagTable, names: Sequence[str]) -> Set[VariantKey]:
    """Keys of every tag row that belongs to one of the named blocks.

    --highlight-block is about blocks, and what a page colours is their variants,
    so the ids are resolved to the variants the table stores under them rather
    than to positions: two blocks can share a boundary variant, and a run that
    highlights one of them is still drawing that variant.
    """
    if "block_id" not in table.index or not names:
        return set()
    wanted = set(names)
    block_at = table.index["block_id"]
    keys: Set[VariantKey] = set()
    for line_number, row in table.rows:
        if row[block_at].strip() not in wanted:
            continue
        values = dict(zip(table.names, row))
        pos = _to_int(values.get("pos"), f"{table.path}:{line_number} column pos")
        if pos is None:
            continue
        keys.add((values["chrom"].strip().lower(), pos,
                  values["ref"].strip().upper(), values["alt"].strip().upper()))
    return keys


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


def _is_exon_label(name: str) -> bool:
    """True for an 'E1' / 'exon_3' cell, which numbers a box instead of a gene.

    A plain exon BED labels its rows E1, E2, ... while the whole file describes
    one gene, so treating those as gene names would stack a single gene's own
    exons across several tracks. Only the track packing skips them: the label and
    the strand mark of such a row are still drawn the way they always were.
    """
    return bool(EXON_LABELS.match(name.strip()))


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


def _chevron(tip: float, facing: float, span: int,
             y_base: float) -> Tuple[List[float], List[float]]:
    """One arrowhead: two strokes from a tail above and below the line to the tip."""
    half_width = span * INTRON_ARROW_HALF_WIDTH
    half_height = INTRON_ARROW_HALF_HEIGHT
    return ([tip - facing * half_width, tip, tip - facing * half_width],
            [y_base + half_height, y_base, y_base - half_height])


def _draw_introns(ax, boxes: Sequence[Tuple[GeneExon, float, float]], strand: str,
                  span: int, y_base: float = 0.0) -> bool:
    """Join one gene's boxes and mark its direction in the introns.

    The connector runs from the first box's left edge to the last one's right
    edge along the boxes' centre line, and the arrowheads sit in the gaps between
    them, one every ~4% of the plotted span, so their density follows the page
    rather than the gene. A gap is only used when it can hold an arrow clear of
    the widened boxes on both sides. The boxes are sorted here, so a gene whose
    rows arrive out of order still connects its outer edges. Returns False when
    no arrowhead was placed, so the caller can point the gene's own box instead
    of losing the direction.
    """
    boxes = sorted(boxes, key=lambda box: box[1])
    step = span * INTRON_ARROW_STEP
    margin = span * INTRON_ARROW_MARGIN
    facing = 1.0 if strand == "+" else -1.0

    # Kept just under the baseline: a lighter line drawn over it would hollow out
    # the dark axis along the gene and read as a printing artefact, while the
    # baseline already connects the exons the way this line is meant to.
    ax.plot([boxes[0][1] - boxes[0][2] / 2.0, boxes[-1][1] + boxes[-1][2] / 2.0],
            [y_base, y_base], color=COLOUR_MUTED, lw=0.8, solid_capstyle="butt",
            zorder=1.9)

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
            # A NaN pair starts a new stroke run, so each arrowhead is its own
            # polyline instead of being joined to its neighbour by a stray line.
            tip = first + step * index
            xs.append(np.nan)
            ys.append(np.nan)
            arrow_x, arrow_y = _chevron(tip, facing, span, y_base)
            xs.extend(arrow_x)
            ys.extend(arrow_y)
    if not xs:
        return False
    ax.plot(xs, ys, color=COLOUR_TEXT, lw=0.9, solid_capstyle="butt",
            solid_joinstyle="miter", zorder=4)
    return True


def _arrow_nose(width: float, span: int) -> float:
    """How much of a box an arrow's nose takes.

    A fixed share of the plotted span, so every gene ends in the same length of
    nose whatever its own length, and a wide gene does not trail a long spike.
    Capped at less than half the box, so one widened to stay legible at this
    zoom still has a body to point from.
    """
    return min(span * 0.02, width * 0.45)


def _add_exon_box(ax, centre: float, width: float, y_base: float,
                  facing: float = 0.0, span: int = 0) -> None:
    """One exon box; the box that carries the direction is an arrow instead.

    A gene with no intron to hold an arrowhead -- a single exon, or introns too
    narrow at this zoom -- points its own box the way the transcript runs, the
    way a LocusZoom gene glyph does, rather than pinning a chevron on top of the
    box: the shape says it, so nothing is added to the picture. `facing` is +1
    when the 3' end is on the right, -1 when it is on the left, 0 for a plain
    rectangle. The nose stops at the box's own edge, so the arrow reaches no
    further into its neighbour than the box already did.
    """
    height = 0.32
    bottom, top = y_base - height / 2.0, y_base + height / 2.0
    if not facing:
        ax.add_patch(Rectangle((centre - width / 2.0, bottom), width, height,
                               facecolor=COLOUR_MUTED, edgecolor="none", zorder=3))
        return
    half = width / 2.0
    nose = _arrow_nose(width, span)
    if facing > 0:
        tip, shoulder, back = centre + half, centre + half - nose, centre - half
        vertices = [(back, bottom), (shoulder, bottom), (tip, y_base),
                    (shoulder, top), (back, top)]
    else:
        tip, shoulder, back = centre - half, centre - half + nose, centre + half
        vertices = [(tip, y_base), (shoulder, top), (back, top),
                    (back, bottom), (shoulder, bottom)]
    ax.add_patch(Polygon(vertices, closed=True, facecolor=COLOUR_MUTED,
                         edgecolor="none", zorder=3))


def _gene_groups(exons: Sequence[GeneExon]) -> Dict[str, List[int]]:
    """The indexes of every named gene's exons, in the order they were given."""
    groups: Dict[str, List[int]] = {}
    for index, exon in enumerate(exons):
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


@dataclass
class GeneTrack:
    """One named gene and the track row the packing put it on."""

    name: str
    start: int
    end: int
    strand: str
    exons: List[int]       # indexes into the exon sequence the panel was given
    row: int = 0


def gene_tracks(exons: Sequence[GeneExon], region_start: int,
                region_end: int) -> List[GeneTrack]:
    """Pack every named gene into the first track row it does not overprint.

    Track rows are the LocusZoom answer to a dense locus: two genes sharing one
    baseline run their boxes, arrows and names into each other, and the reader
    can no longer tell where one gene ends. Units are sorted by their left edge
    and a row is reused only when the gene's footprint -- the ground its
    interval, its widened box and its name claim (see EXON_BOX_MIN_SPAN and
    GENE_LABEL_CHAR_SPAN) -- begins at or past the end of the last unit already
    on it, so two genes share a row exactly when nothing they draw would touch.
    The unit packed is the footprint and not the raw BED interval: a cluster of
    55-bp genes spread over a few hundred bp has intervals that never overlap,
    yet at a 200-kb zoom their boxes and names are many pixels wide and print on
    top of each other. Each gene still draws only across its own start..end, so
    the bare ground between two neighbours on one row is the gap the file gives.
    Rows are numbered from 0, top first; the caller reads the count off
    max(row) + 1.

    An exon whose fourth BED cell names no gene stays off the packing and is
    drawn on row 0, which is what a plain 3- or 4-column BED has always looked
    like. A cell that only numbers a box (E1, exon_3) does become a unit -- the
    row keeps its own label and its own strand mark -- but it is pinned to row 0
    instead of being packed, so the exons of one numbered gene do not end up on
    three separate baselines.
    """
    units: List[GeneTrack] = []
    for name, members in _gene_groups(exons).items():
        group = [exons[index] for index in members]
        units.append(GeneTrack(name=name,
                               start=min(exon.start for exon in group),
                               end=max(exon.end for exon in group),
                               strand=_group_strand(group),
                               exons=list(members)))

    packed = sorted((unit for unit in units if not _is_exon_label(unit.name)),
                    key=lambda track: (track.start, track.end, track.name))

    span = region_end - region_start + 1
    box_min = max(span * EXON_BOX_MIN_SPAN, 1.0)

    def footprint(track: GeneTrack) -> Tuple[float, float]:
        """Left and right edge of the ground a unit claims on its row.

        Both shapes panel a draws for a gene are wider than its interval when
        the interval is short: the box is widened around the gene's centre to
        stay visible, and the name hangs centred under that same centre. Their
        union is what must not be shared with a neighbour.
        """
        centre = (track.start + track.end) / 2.0
        half = max(track.end - track.start + 1, box_min) / 2.0
        half = max(half, len(track.name) * GENE_LABEL_CHAR_SPAN * span / 2.0)
        return centre - half, centre + half

    row_ends: List[float] = []
    for track in packed:
        left, right = footprint(track)
        # Touching counts as fitting: a box that ends exactly where the next
        # begins is still readable, which is the rule the interval packing had.
        row = next((index for index, end in enumerate(row_ends) if left >= end), None)
        if row is None:
            row = len(row_ends)
            row_ends.append(right)
        else:
            row_ends[row] = max(row_ends[row], right)
        track.row = row
    return sorted(units, key=lambda track: (track.row, track.start, track.end, track.name))


def _draw_transcript_arrows(ax, boxes: Sequence[Tuple[GeneExon, float, float]],
                            span: int, tracks: Sequence[GeneTrack],
                            track_pitch: float) -> Dict[int, float]:
    """Mark which way every gene is read, on the gene's own line.

    A multi-exon gene puts a chevron in each intron wide enough to hold one.
    Returns the boxes that have to point the way themselves, as {exon index:
    +1 right / -1 left}, for a gene no intron can carry an arrow for: one exon,
    or introns too narrow at this zoom. Such a gene tapers the exon its
    transcript ends in into an arrow (see _add_exon_box) instead of taking a mark
    on top of its box, so the direction stays on the gene's line without adding
    anything to it. The name is never touched, so a reader is not left wondering
    why one label carries a glyph and its neighbour's does not. A BED without a
    strand asks for neither and gets nothing drawn: the file simply does not say
    which way the gene runs. Each gene works on its own track row, and its strand
    is the one gene_tracks settled on, so a row that lost its strand cell still
    belongs to the same gene.
    """
    tapered: Dict[int, float] = {}
    for track in tracks:
        if not track.strand:
            # No fifth column, or a cell that is not '+' / '-': nothing to draw.
            continue
        members = [boxes[index] for index in track.exons]
        y_base = -track.row * track_pitch
        if len(members) > 1 and _draw_introns(ax, members, track.strand, span, y_base):
            continue
        facing = 1.0 if track.strand == "+" else -1.0
        # The transcript ends in its most downstream exon, so that is the box
        # that becomes the arrow: rightmost for '+', leftmost for '-'.
        tapered[max(track.exons, key=lambda index: boxes[index][1] * facing)] = facing
    return tapered


def _gene_labels(boxes: Sequence[Tuple[GeneExon, float, float]],
                 tracks: Sequence[GeneTrack],
                 track_pitch: float) -> List[Tuple[float, float, str]]:
    """Every label panel a prints, as (baseline y, anchor, text) in row order.

    A gene's name is anchored to the middle of the gene's own span -- from its
    first exon's left edge to its last one's right edge -- and not to the exon
    that happens to carry the text: the middle exon of a gene can sit a long way
    from the centre of the gene it belongs to (PTEN's fifth exon is 15 kb from
    the centre of PTEN), and the reader looks for the name in the middle of the
    gene. The text is the name alone: the direction lives on the gene's line (see
    _draw_transcript_arrows), so no label carries a glyph. A row that names no
    gene keeps its own text over its own box, on the first track. Rows are
    grouped by gene name alone, so a row without a strand cell neither splits the
    name nor moves it.
    """
    labels: List[Tuple[float, float, str]] = []
    for exon, centre, _ in boxes:
        if not exon.gene and exon.label != LABEL_HIDDEN:
            labels.append((0.0, centre, exon.label))

    for track in tracks:
        group = [boxes[index][0] for index in track.exons]
        # The text lives on the one exon that kept it (the middle one); a gene
        # whose rows were all hidden still names itself.
        text = next((exon.label for exon in group if exon.label != LABEL_HIDDEN), track.name)
        labels.append((-track.row * track_pitch,
                       (min(exon.start for exon in group)
                        + max(exon.end for exon in group)) / 2.0, text))
    labels.sort(key=lambda item: (item[0], item[1]))
    return labels


def _draw_block_spans(ax, spans: Sequence["BlockSpan"], base_y: float,
                      pitch: float, highlight: Sequence[str] = ()) -> None:
    """Draw one span bar per haplotype block, its id above the bar's middle.

    The bar covers the ground a block's tag variants cover, with a short cap at
    each end so two touching blocks still read as two ends and not as one rule
    that runs on. Rows are numbered from the top, the way the gene tracks below
    count them, so the first block of the file is also the first bar read down
    the page. --highlight-block keeps the named blocks in the accent hue and
    drops every other bar to grey, so the page shows the blocks under discussion
    against the ones around them instead of hiding what is around them.
    """
    chosen = set(highlight)
    top_row = max((span.row for span in spans), default=0)
    for span in spans:
        y = base_y + (top_row - span.row) * pitch
        if not chosen:
            colour = COLOUR_PRIMARY
        else:
            colour = COLOUR_ACCENT if span.name in chosen else COLOUR_MUTED
        ax.hlines(y, span.start, span.end, color=colour, lw=2.4, zorder=2,
                  capstyle="butt")
        ax.vlines([span.start, span.end], y - BLOCK_CAP_HALF, y + BLOCK_CAP_HALF,
                  color=colour, lw=1.0, zorder=2)
        ax.text((span.start + span.end) / 2.0, y + BLOCK_LABEL_GAP, span.name,
                ha="center", va="bottom", fontsize=5.5, color=colour, zorder=3)


def _panel_gene(ax, tag_infos: Sequence[TagVariant], exons: Sequence[GeneExon],
                region_start: int, region_end: int, chrom: str,
                scale: Tuple[float, str, int],
                recomb_positions: Optional[np.ndarray] = None,
                recomb_rates: Optional[np.ndarray] = None,
                recomb_ymax: Optional[float] = None,
                tracks: Optional[Sequence[GeneTrack]] = None,
                track_pitch: float = GENE_TRACK_PITCH,
                stem_foot: float = TAG_STEM_BOTTOM,
                stem_top: float = TAG_STEM_TOP,
                y_top: float = PANEL_A_TOP,
                bottom: Optional[float] = None,
                tag_colours: Optional[Sequence[str]] = None,
                summary: Optional[str] = None,
                block_spans: Sequence[BlockSpan] = (),
                block_base: float = BLOCK_BASE,
                block_pitch: float = 0.0,
                highlight: Sequence[str] = ()) -> None:
    """Panel a: a LocusZoom-style gene track over the tag-variant positions.

    Genes whose boxes and names would overprint are stacked on baselines of
    their own (see gene_tracks): every gene draws its baseline, exon boxes,
    intron arrows and name across its own start..end only, on the row the
    packing gave it, so two neighbours that do share a row are kept apart by the
    gap their intervals leave instead of a rule joining them. A gene with no
    intron to mark its direction points its own box the way the transcript runs
    instead of taking a chevron on top of the box, so the shape says it and
    nothing is added to the picture; the rule under such a gene stops at the
    shoulder of that nose, where the stroke would otherwise show past the tip.
    The tag-variant stems stand on their own fixed rule above every row, where
    the single-row panel has always drawn them.
    The caller passes the tracks it already packed, because the row count is what
    sizes the page; without them they are packed here.

    The region page measures itself, so it also places the furniture: stem_foot
    and stem_top lift the lollipops over the haplotype-block span track it draws
    instead of over a fixed rule, y_top and bottom are the panel's own data range
    for the row count it holds, and summary replaces the tag line with the line
    that counts blocks and tags together. tag_colours de-emphasises the tag stems
    of the blocks a run does not highlight. All of them default to the values the
    three-panel page draws at, so that page is unchanged pixel for pixel.
    """
    tracks = (gene_tracks(exons, region_start, region_end) if tracks is None
              else list(tracks))
    n_tracks = max((track.row for track in tracks), default=-1) + 1
    lowest = -max(0, n_tracks - 1) * track_pitch

    named = [track for track in tracks if not _is_exon_label(track.name)]
    labelled = False
    span = region_end - region_start + 1
    # Short exons are invisible at 100-kb scale, so each box is widened around
    # its true centre to stay legible in the schematic -- to the same width the
    # packing reserved for it (EXON_BOX_MIN_SPAN).
    min_width = max(span * EXON_BOX_MIN_SPAN, 1.0)
    boxes = [(exon, (exon.start + exon.end) / 2.0,
              max(exon.end - exon.start + 1, min_width)) for exon in exons]
    # The direction is settled before the rules: a box that points the way is at
    # its narrowest exactly where the rule ends.
    tapered = (_draw_transcript_arrows(ax, boxes, span, tracks, track_pitch)
               if boxes else {})

    if named:
        # One rule per gene, over its own interval, so the ground between two
        # genes on one row stays bare and each start and end reads as itself. The
        # end that carries an arrow stops at the shoulder of its nose, because
        # past that the box is only a hair wider than the rule and the rest of
        # the stroke would show as a dark stub beside the tip.
        spans = []
        for track in tracks:
            left, right = float(track.start), float(track.end)
            for index in track.exons:
                facing = tapered.get(index, 0.0)
                if not facing:
                    continue
                _, centre, width = boxes[index]
                nose = _arrow_nose(width, span)
                if facing > 0:
                    right = min(right, centre + width / 2.0 - nose)
                else:
                    left = max(left, centre - width / 2.0 + nose)
            spans.append((-track.row * track_pitch, left, right))
    else:
        # No gene in the window, or a BED that only numbers its boxes (E1, E2,
        # ...) and describes one gene: keep the one rule the panel has always
        # drawn rather than cutting it into anonymous fragments.
        spans = [(0.0, region_start, region_end)]
    for y_base, x0, x1 in spans:
        # butt caps, like every other stroke here, so no cap can poke out.
        ax.hlines(y_base, x0, x1, color=COLOUR_TEXT, lw=1.6, zorder=2,
                  capstyle="butt")

    if exons:
        # Labels share one baseline per track row; labels closer together than one
        # label width are nudged sideways and tied back with a short leader.
        min_gap = span * 0.022
        labels = _gene_labels(boxes, tracks, track_pitch)
        row_of = {index: track.row for track in tracks for index in track.exons}
        for index, (_, centre, width) in enumerate(boxes):
            y_base = -row_of.get(index, 0) * track_pitch
            _add_exon_box(ax, centre, width, y_base, tapered.get(index, 0.0), span)
        previous_x: Optional[float] = None
        previous_y: Optional[float] = None
        for y_base, anchor, text in labels:
            if previous_y is None or y_base != previous_y:
                # The sideways nudge is per row: two rows are already apart in y.
                previous_x = None
            label_x = anchor if previous_x is None else max(anchor, previous_x + min_gap)
            if abs(label_x - anchor) > 1.0:
                ax.plot([anchor, label_x], [y_base - 0.18, y_base - 0.27],
                        color=COLOUR_MUTED, lw=0.5, solid_capstyle="butt",
                        clip_on=False, zorder=2)
            ax.text(label_x, y_base - 0.30, text, ha="center", va="top", fontsize=5.8,
                    color=COLOUR_MUTED)
            previous_x = label_x
            previous_y = y_base
        labelled = bool(labels)

    # Keep the original 500-bp breathing room at 100-kb scale, but shrink it on
    # narrow blocks where it would otherwise dominate the plotted interval.
    pad = min(500.0, max((region_end - region_start + 1) * 0.02, 1.0))
    ax.set_xlim(region_start - pad, region_end + pad)
    # The negative space exists for the labels; with no label to print (no gene
    # model, or only boxes) there is nothing to reserve -- but the bottom still
    # has to stay below the boxes' own edge (-0.16), or the lower half of every
    # box is clipped away. Every extra track row adds its pitch on top of that.
    if bottom is None:
        if labelled:
            bottom = lowest + PANEL_A_SINGLE_BOTTOM
        elif exons:
            # Boxes but no name under them: the band only has to clear the boxes of
            # the last track, which is at lowest.
            bottom = lowest - 0.20
        else:
            bottom = -0.05

    positions = np.asarray([info.pos for info in tag_infos], dtype=np.float64)
    if positions.size:
        tag_span = int(positions.max() - positions.min() + 1)
        colours = (list(tag_colours) if tag_colours is not None
                   else [COLOUR_ACCENT] * positions.size)
        # One fixed foot whatever the track count: the lollipop belongs to the
        # top of the panel and must not run down behind the gene rows. The rule
        # under it is what the stems stand on.
        ax.hlines(stem_foot, region_start, region_end, color=COLOUR_TEXT, lw=0.8, zorder=2)
        ax.vlines(positions, stem_foot, stem_top, colors=colours, lw=1.0, zorder=2)
        ax.scatter(positions, np.full(positions.size, stem_top), s=12, c=colours,
                   edgecolors="none", zorder=3)
        ax.text(region_start, stem_top + TAG_LABEL_GAP,
                summary or f"Tag variants (n={positions.size}, span {tag_span:,} bp)",
                color=COLOUR_ACCENT if summary is None else COLOUR_TEXT,
                fontsize=6.5, ha="left", va="bottom")

    if block_spans:
        _draw_block_spans(ax, block_spans, block_base, block_pitch, highlight)

    ax.set_ylim(bottom, y_top)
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


@dataclass
class OverviewGeometry:
    """Page height and gridspec numbers for a panel a of n_tracks rows.

    height_ratios are in inches of the usable column rather than in the 1.05 :
    2.35 proportions the page is described by, so height_ratios[1] reads
    straight off as the height panels b and c are drawn at, and height_ratios[0]
    as the band a page of panel a alone is: one panel pays for its own rows and
    nothing else.
    """

    figure_height: float
    height_ratios: Tuple[float, float]
    hspace: float
    track_pitch: float


def overview_geometry(n_tracks: int) -> OverviewGeometry:
    """Grow the page by one gene track row without touching panels b and c.

    Panel b is square only because 4.4 in leaves the lower gridspec row 1.837 in
    tall, so that row and the gap above it are held at their one-row size and
    the extra height goes to panel a alone. hspace is recomputed from the fixed
    gap because matplotlib measures it as a fraction of the mean row height, and
    leaving it alone would quietly steal height from panels b and c as the page
    grows. The track pitch is in panel units, so it is converted at the scale a
    single-gene model has always been drawn at: that is what the page pays for
    one more row, and paying exactly that is what keeps the exon boxes, arrows
    and labels of every row the size they have at a single row.
    """
    usable = (plt.rcParams["figure.subplot.top"]
              - plt.rcParams["figure.subplot.bottom"])
    upper_ratio, lower_ratio = PLOT_ROW_RATIOS
    space = PLOT_BASE_HEIGHT_IN * usable
    rows = space / (1.0 + PLOT_BASE_HSPACE / 2.0)
    upper = rows * upper_ratio / (upper_ratio + lower_ratio)
    lower = rows * lower_ratio / (upper_ratio + lower_ratio)
    gap = space - rows
    pitch = GENE_TRACK_PITCH
    # What one track row comes to on the page at the one-row scale. The page
    # grows by exactly this much per row, and panel a's data range grows by
    # exactly one pitch, so the inches-per-unit ratio is unchanged and the rows
    # are drawn at the size a single gene always had.
    row_height = pitch * upper / (PANEL_A_TOP - PANEL_A_SINGLE_BOTTOM)
    total = upper + lower + gap + max(0, n_tracks - 1) * row_height
    if total > PLOT_MAX_HEIGHT_IN * usable:
        total = PLOT_MAX_HEIGHT_IN * usable
        warn(f"{n_tracks} gene track rows do not fit under "
             f"{PLOT_MAX_HEIGHT_IN:g} in; panel a is squeezed to keep the page "
             f"within the two-column limit.")
    upper = total - lower - gap
    return OverviewGeometry(figure_height=total / usable,
                            height_ratios=(upper, lower),
                            hspace=2.0 * gap / (upper + lower),
                            track_pitch=pitch)


@dataclass
class RegionGeometry:
    """Page and panel numbers of the one-panel region page.

    Unlike OverviewGeometry this does not describe a slice of the three-panel
    page: the region page has no panels b and c whose size has to be kept, so it
    is measured top to bottom against what it holds, and scale -- the inches one
    panel unit is drawn at -- stays fixed, so a gene row comes out the same size
    whatever the page height turned out to be.
    """

    figure_height: float
    axes_height: float
    scale: float
    bottom: float
    y_top: float
    stem_foot: float
    stem_top: float
    title_y: float
    block_base: float
    block_pitch: float
    block_tracks: int


def region_geometry(n_gene_tracks: int, n_block_tracks: int,
                    has_exons: bool) -> RegionGeometry:
    """Size the region page from the rows it holds, not from a three-panel page.

    The page is asked for the fixed top band, one row per haplotype-block span
    track and one row period per gene track, and that height is then held within
    [SINGLE_PANEL_MIN_HEIGHT_IN, PLOT_MAX_HEIGHT_IN]. The panel keeps a fixed
    inches-per-unit scale -- one gene row period over GENE_TRACK_PITCH -- so the
    rows are drawn at the size a single-gene page always had, and the height the
    row count did not need is split between a longer lollipop and air above the
    summary line rather than turning into a squeeze. Rows are anchored at the
    foot of the lowest gene track, as on the three-panel page.

    Only when the cap has to cut in -- about twenty-five gene rows -- is the
    scale reduced: a row drawn smaller is still readable, a row cut off or pushed
    past the page edge is not, and the warning says which happened.
    """
    def layout(scale: float) -> Tuple[float, float, float, float]:
        """Block pitch, stem foot, stem head and summary baseline at this scale."""
        block_pitch = SINGLE_PANEL_BLOCK_ROW_IN / scale
        if n_block_tracks:
            # Clear of the last bar and of the id printed above it.
            stem_foot = BLOCK_BASE + (n_block_tracks - 1) * block_pitch + BLOCK_BAND_TAIL
        else:
            stem_foot = TAG_STEM_BOTTOM
        stem_top = stem_foot + (TAG_STEM_TOP - TAG_STEM_BOTTOM)
        return block_pitch, stem_foot, stem_top, stem_top + TAG_LABEL_GAP

    lowest = -max(0, n_gene_tracks - 1) * GENE_TRACK_PITCH
    bottom = lowest + (PANEL_A_SINGLE_BOTTOM if has_exons else -0.05)
    scale = SINGLE_PANEL_GENE_ROW_IN / GENE_TRACK_PITCH
    block_pitch, stem_foot, stem_top, title_y = layout(scale)
    # The panel units the drawing needs at the single-gene scale, summary line
    # and the air above it included.
    content = title_y + REGION_TOP_AIR - bottom
    asked = (SINGLE_PANEL_TOP_IN
             + n_block_tracks * SINGLE_PANEL_BLOCK_ROW_IN
             + n_gene_tracks * SINGLE_PANEL_GENE_ROW_IN)
    needed = content * scale + SINGLE_PANEL_XLABEL_IN + SINGLE_PANEL_TOP_PAD_IN
    height = min(max(asked, needed, SINGLE_PANEL_MIN_HEIGHT_IN), PLOT_MAX_HEIGHT_IN)
    axes_height = height - SINGLE_PANEL_XLABEL_IN - SINGLE_PANEL_TOP_PAD_IN
    span = axes_height / scale
    if span < content:
        warn(f"{n_gene_tracks} gene track row(s) do not fit under "
             f"{PLOT_MAX_HEIGHT_IN:g} in; the region page draws its rows smaller "
             f"rather than clip them, to stay within the two-column limit.")
        scale = axes_height / content
        block_pitch, stem_foot, stem_top, title_y = layout(scale)
        span = content
    # Half of what the rows did not need lengthens the lollipops, half stays as
    # air over the summary line, so the page reads as filled instead of as a
    # drawing pinned to the bottom with a blank band on top.
    grow = max(0.0, span - content) / 2.0
    return RegionGeometry(figure_height=height, axes_height=axes_height,
                          scale=scale, bottom=bottom, y_top=bottom + span,
                          stem_foot=stem_foot, stem_top=stem_top + grow,
                          title_y=title_y + grow, block_base=BLOCK_BASE,
                          block_pitch=block_pitch, block_tracks=n_block_tracks)


def plot_region_panel(path: Path, tag_infos: Sequence[TagVariant],
                      region_start: int, region_end: int, chrom: str,
                      exons: Sequence[GeneExon],
                      recomb_positions: Optional[np.ndarray] = None,
                      recomb_rates: Optional[np.ndarray] = None,
                      recomb_ymax: Optional[float] = None,
                      spans: Sequence[BlockSpan] = (),
                      highlight: Sequence[str] = (),
                      highlight_keys: Optional[Collection[VariantKey]] = None
                      ) -> None:
    """Panel a alone: every tag variant of the file over one interval.

    A tag table drawn without --block-id names no haplotype block, and panels b
    and c belong to one: the LD matrix and the allele frequencies describe a
    single tag set, which a union of every block is not. What is left is the
    region around the tags -- their positions, the gene model sliced to the
    plotted interval and the optional recombination track -- so this page is one
    panel and carries no panel letter: a lone 'a' would only send the reader
    looking for the neighbours it does not have.

    The page measures itself (see region_geometry): unlike the three-panel page
    there is nothing above or below it to keep a size for, so it pays for its own
    rows and is held between 1.8 in and 8.6 in. When the table names blocks, one
    span track per packed block goes between the tag stems and the first gene
    row, and the summary line counts blocks and variants together; the blocks
    named by --highlight-block keep the accent hue while the rest of the page is
    drawn as their background.
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    })
    tracks = gene_tracks(exons, region_start, region_end)
    n_gene_tracks = max((track.row for track in tracks), default=-1) + 1
    packed = pack_block_spans(spans, region_start, region_end)
    n_block_tracks = max((span.row for span in packed), default=-1) + 1
    geometry = region_geometry(n_gene_tracks, n_block_tracks, bool(exons))
    log(f"Region page: {n_gene_tracks} gene track row(s), {n_block_tracks} block "
        f"span track row(s), {geometry.figure_height:.2f} in tall.")

    # A fixed canvas in inches and no bbox_inches="tight": the height the rows
    # asked for is the page, so the margins are not cropped back and no row loses
    # the size the geometry gave it.
    figure = plt.figure(figsize=(SINGLE_PANEL_WIDTH_IN, geometry.figure_height))
    ax_a = figure.add_axes([
        SINGLE_PANEL_LEFT_IN / SINGLE_PANEL_WIDTH_IN,
        SINGLE_PANEL_XLABEL_IN / geometry.figure_height,
        ((SINGLE_PANEL_WIDTH_IN - SINGLE_PANEL_LEFT_IN - SINGLE_PANEL_RIGHT_IN)
         / SINGLE_PANEL_WIDTH_IN),
        geometry.axes_height / geometry.figure_height,
    ])

    colours: Optional[List[str]] = None
    summary: Optional[str] = None
    if packed and tag_infos:
        # One line counts both tracks, so the reader sees what the bar track and
        # the lollipops above it are: the blocks of the file, the variants drawn.
        tag_span = int(max(tag.pos for tag in tag_infos)
                       - min(tag.pos for tag in tag_infos) + 1)
        summary = (f"Haplotype blocks (n={len(packed)}), tag variants "
                   f"(n={len(tag_infos)}, span {tag_span:,} bp)")
        if highlight:
            chosen = highlight_keys or set()
            colours = [COLOUR_ACCENT if tag.key in chosen else COLOUR_MUTED
                       for tag in tag_infos]

    scale = position_axis(region_end - region_start + 1)
    _panel_gene(ax_a, tag_infos, exons, region_start, region_end, chrom, scale,
                recomb_positions, recomb_rates, recomb_ymax,
                tracks=tracks, track_pitch=GENE_TRACK_PITCH,
                stem_foot=geometry.stem_foot, stem_top=geometry.stem_top,
                y_top=geometry.y_top, bottom=geometry.bottom,
                tag_colours=colours, summary=summary,
                block_spans=packed, block_base=geometry.block_base,
                block_pitch=geometry.block_pitch, highlight=highlight)

    figure.savefig(path)
    plt.close(figure)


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
    # Double-column width for Nature Portfolio journals: 183 mm. The height comes
    # from the gene tracks: one row is what a single gene model has always been
    # drawn at, and each extra track row buys one row period of page height
    # (about 0.3 in, 8 mm) while panels b and c keep the size that makes the
    # heatmap square.
    tracks = gene_tracks(exons, region_start, region_end)
    n_tracks = max((track.row for track in tracks), default=-1) + 1
    geometry = overview_geometry(n_tracks)
    if n_tracks > 1:
        log(f"Panel a: {n_tracks} gene track rows, page grown to "
            f"{geometry.figure_height:.2f} in.")
    figure = plt.figure(figsize=(8.0, geometry.figure_height))
    grid = figure.add_gridspec(2, 2, height_ratios=geometry.height_ratios,
                               width_ratios=(1.0, 1.44),
                               hspace=geometry.hspace, wspace=0.55)
    ax_a = figure.add_subplot(grid[0, :])
    ax_b = figure.add_subplot(grid[1, 0])
    ax_c = figure.add_subplot(grid[1, 1])

    scale = position_axis(region_end - region_start + 1)
    _panel_gene(ax_a, tag_infos, exons, region_start, region_end, chrom, scale,
                recomb_positions, recomb_rates, recomb_ymax,
                tracks=tracks, track_pitch=geometry.track_pitch)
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


def region_window(args: argparse.Namespace, chrom: str, tag_start: int,
                  tag_end: int, tags: Sequence[TagVariant]
                  ) -> Tuple[int, int, List[GeneExon], Optional[np.ndarray],
                             Optional[np.ndarray]]:
    """Panel a's interval, with the exon BED and the genetic map sliced to it.

    The interval is --region when it is given, otherwise the span of the tags
    being drawn. Both files are re-read per window, because one run may ask for
    several of them: every block of a merged table, and the region page beside
    those blocks, draws its own interval.
    """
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
    return region_start, region_end, exons, recomb_positions, recomb_rates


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
    # A merged table without --block-id names no block, and panels b and c belong
    # to one: the LD matrix and the allele frequencies of a union of blocks would
    # describe no tag set at all. That run draws panel a alone, over every tag of
    # the file, and the region spans them unless --region says otherwise. A table
    # without a block_id column is already one tag set and keeps all three panels.
    region_only = args.block_id is None and "block_id" in table.index
    selected = select_blocks(table, args.block_id)
    if region_only:
        log(f"No --block-id given: drawing panel a only, over every tag variant of "
            f"{args.tag_tsv}.")
        if args.ref_vcf is not None or args.fst_tsv is not None:
            warn("No --block-id given: panels b and c are not drawn, so --ref-vcf "
                 "and --fst-tsv are not read.")
    # Both tables describe the whole run, so they are read once; every block then
    # takes its own rows out of them instead of re-parsing the files.
    fst_rows = (load_fst_table(args.fst_tsv)
                if args.fst_tsv is not None and not region_only else [])
    block_ids = block_values(table)
    if len(selected) > 1:
        log(f"Drawing {len(selected)} block(s) from {args.tag_tsv}: "
            f"{', '.join(str(block) for block, _ in selected)}.")

    highlight = parse_block_ids(args.highlight_block)
    if highlight:
        if "block_id" not in table.index:
            sys.exit(f"[ERROR] --highlight-block requires a block_id column in "
                     f"{args.tag_tsv} (was it written without --all-blocks?).")
        unknown_blocks = [name for name in highlight if name not in block_ids]
        if unknown_blocks:
            sys.exit(f"[ERROR] --highlight-block names no block of {args.tag_tsv}: "
                     f"{', '.join(unknown_blocks)} (available: "
                     f"{', '.join(block_ids)}).")
        if args.block_id is not None and not args.region_overview:
            warn("--highlight-block styles the region page only; the three-panel "
                 "pages draw one block each and are left as they are, so it has "
                 "no effect here.")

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
    if not pops and not region_only:
        warn("The tag table carries no af_<population> columns; panel c shows only the "
             "reference and NIPT cohorts.")

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    for block_id, block_rows in selected:
        tags, chrom, tag_start, tag_end = build_tag_variants(
            table, block_rows, allow_repeats=region_only)
        if region_only:
            log(f"{args.tag_tsv}: all {len(tags)} tag variant(s) of "
                f"{len(block_ids)} block(s) on {chrom}:{tag_start:,}-{tag_end:,} "
                f"({tag_end - tag_start + 1:,} bp).")
        else:
            title = f"block '{block_id}'" if block_id is not None else "tag set"
            log(f"{args.tag_tsv}: {title} with {len(tags)} tag variant(s) on "
                f"{chrom}:{tag_start:,}-{tag_end:,} "
                f"({tag_end - tag_start + 1:,} bp).")

        # Panel a spans --region when given, otherwise the tag span of what is
        # being drawn; panel b keeps fetching only that span either way.
        region_start, region_end, exons, recomb_positions, recomb_rates = region_window(
            args, chrom, tag_start, tag_end, tags)

        if region_only:
            # No block, so no block overview: panel a alone, then the next (and
            # only) selected entry -- which never comes, the union is one entry.
            spans = block_spans(table, region_start, region_end)
            overview = Path(f"{args.out_prefix}.LD_FST.pdf")
            plot_region_panel(overview, tags, region_start, region_end, chrom,
                              exons, recomb_positions, recomb_rates, args.recomb_ymax,
                              spans=spans, highlight=highlight,
                              highlight_keys=tag_keys_of_blocks(table, highlight))
            log(f"Wrote {overview} (panel a only)")
            plt.close("all")
            continue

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

        # A named block puts its id in the file name, one block or ten: the page
        # then says which block it is, and two runs cannot land on the same file.
        # Only a run with no block at all (a table without a block_id column, or a
        # merged table drawn without --block-id) has no id to give and keeps the
        # plain prefix.
        prefix = (args.out_prefix if block_id is None else Path(f"{args.out_prefix}.{block_id}"))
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

    if args.region_overview:
        if region_only:
            log("--region-overview: this run already draws the region page, so no "
                "second copy was written.")
        elif not block_ids:
            warn("--region-overview needs a block_id column in --tag-tsv; no region "
                 "page was written.")
        else:
            # The region page is the union of every block, not a block: the same
            # table read once more with repeats allowed, which is what a merged
            # table's boundary variants are.
            tags, chrom, tag_start, tag_end = build_tag_variants(
                table, table.rows, allow_repeats=True)
            region_start, region_end, exons, recomb_positions, recomb_rates = region_window(
                args, chrom, tag_start, tag_end, tags)
            overview = Path(f"{args.out_prefix}.Region_Overview.pdf")
            plot_region_panel(overview, tags, region_start, region_end, chrom,
                              exons, recomb_positions, recomb_rates, args.recomb_ymax,
                              spans=block_spans(table, region_start, region_end),
                              highlight=highlight,
                              highlight_keys=tag_keys_of_blocks(table, highlight))
            log(f"Wrote {overview} (region overview)")
            plt.close("all")


if __name__ == "__main__":
    main()
