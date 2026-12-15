#!/usr/bin/env python3
"""
Capture the conserved haplotype of an arbitrary genomic region from a phased
reference panel, compare its carrier frequency with a large NIPT imputation
cohort, and quantify Hudson FST against the five 1KGP super-populations.

The analysis is done in four stages:
  1) Read every biallelic variant inside --region from the phased reference panel,
     vectorise the 2N phased haplotypes into a binary matrix, compute the exact
     pairwise r2 matrix, and keep the largest connected component above
     --r2-thresh as the core haplotype tag-variant set.
  2) Score every reference/NIPT haplotype by its tag-variant dosage, then classify
     complete carriers (score >= 0.80) into HET/HOM and count likely ancestral
     recombinants (0.20 <= score < 0.80).
  3) Compare reference and NIPT allele frequencies, and compute the unbiased
     ratio-of-averages Hudson FST (Bhatia et al. 2013) between the East Asian
     reference panel and each 1KGP super-population. The per-variant set is the
     union of all biallelic variants seen in any input; variants missing from a
     population are filled with AC=0 and AN=2N.
  4) Write the two TSV tables. No figure is drawn here: Figure 1 and Figure 3
     are redrawn from those tables by scripts/plot_haplotype_region.py, and the
     reference/NIPT concordance figure (Figure 2) by scripts/plot_nipt_concordance.py.

All VCF/BCF input is read with pysam.VariantFile only. Every input must use
the same contig name as --region: comparisons are case-insensitive, but the
'chr' prefix is never added or removed.



重要注意事项备忘录
---------------

## haplotype_row 代码的实际处理逻辑:

- 样本 i 的 `GT[0]` 写入第 2i 列、`GT[1]` 写入第 2i+1 列；
- 缺失等位按 0 (REF) 处理;
- 未定相只累加计数，不改变行为。

## 依赖单倍型的输出：未定相时不可信

1. **LD 与 tag 选择**。pairwise_r2 把 2N 列当作 2N 条真实染色体算 Pearson r²。若参考 VCF 未定相，`GT[0]/GT[1]` 只是存储顺序：
   - 如果某批位点在所有样本里都写成 `0/1`，真实无 LD 的位点会被算成 r²≈1;
   - 反之真实连锁关系也会被打散。
   
由于 tag 集来自 `connected_components(r2, --r2-thresh)`, `mean_r2_to_other_tags`、`min_r2_to_other_tags` 也来自这个矩阵，**未定相参考面板得到的 block/tag 结论没有统计意义**。

2. **携带者与单倍型频率**。carrier_stats 先把每个 tag 的 0/1 在“每条单倍型”上取平均，再以 0.80 判完整携带、0.20 起判 partial, 并按 `pairs = scores.reshape(-1, 2)` 分 HOM/HET。

未定相时:
   - 若各杂合位点存储顺序恰好一致, HET 样本会碰巧表现为 `0|1`，结果看似正确；
   - 只要顺序在不同位点间不一致, ALT 剂量被摊到两条“伪单倍型”，每条都低于 0.80, **真实完整携带者会被降为 partial 或直接不计为携带者**。
   
因此 `ref_carriers`/`ref_hap_freq`、`nipt_carriers`/`nipt_hap_freq`（含 `--all-blocks` 的区块统计）在未定相时是不准确的。


## 不依赖相位的输出：未定相基本不影响

`ref_ac/ref_an/ref_af`、`nipt_ac/nipt_an/nipt_af`、`af_EAS…af_AFR` 以及 Hudson `F_ST` 都是逐等位/逐群体计数，不经过 `haplotype_row`, 相位改变(等位与缺失状态不变)不改变这些数值。
NIPT 不参与参考 LD 构建，所以 NIPT 未定相不影响 LD 和 F_ST。

## “phased”也不等于“正确”

即使带 `|`，程序也：

- 不校验 `PS`/phase set, 混用不同 phase set 或区间内 switch 都不会被识别；
- 缺失补 0、0.80/0.20 阈值仍是实现假设

**参考面板需要“真实且跨位点一致的相位”才能得到正确的 LD/区块/携带者结论；仅仅格式上带 `|` 只是必要条件。**

## 所以

- 参考面板（`--ref-vcf`）必须是可靠定相的 VCF, 最好同一 phase set、同一染色体; 否则只应参考 AC/AN/AF/F_ST, 不要用 tag 集与区块表。
- NIPT 若未定相: LD/tag 选点不受影响，但应只看 `nipt_ac/an/af`，把 `nipt_carriers`/`nipt_hap_freq` 视为无效，直至重新定相。
- stderr 出现 `are unphased; their allele order is taken as stored in the VCF` 就说明上述风险已经生效。



-------

Author: Shujia Huang & Gemini + VS copilot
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
    -o haplotype_region

Outputs (all prefixed by -o/--out-prefix):
  .haplotype_tag_variants.tsv tag-variant coordinates, reference/NIPT/1KGP AF and mean r2;
                              with --vep-vcf it also carries the VEP columns
                              (SYMBOL ... CLIN_SIG) after the per-population AF columns
  .fst_summary.tsv            FST for the tag set and the region-wide union; with
                              --all-blocks it gains a leading block_id and one tag-set
                              row per block (region_all rows are labelled All)
  .all_haplotype_blocks.tsv   per-block carriers/AF summary (only with --all-blocks)
  .all_haplotype_tag_variants.tsv merged tag details with a leading block_id and the
                              same VEP columns (only with --all-blocks)
  .ref.all_haplotype_blocks.dosage.tsv
  .ref.all_haplotype_blocks.gt.tsv
  .nipt.all_haplotype_blocks.dosage.tsv
  .nipt.all_haplotype_blocks.gt.tsv
                              sample x block matrices (only with --all-blocks, unless
                              --no-sample-matrices): one row per sample in VCF order
                              (QC-passing order for NIPT) and one column per block_id.
                              dosage is the sum of the two haplotypes' tag dosages in
                              [0, 2]; gt is the discrete copy count 0/1/2 at the
                              0.80/0.20 cutoffs (--ambiguous-gt-policy decides a
                              haplotype in [0.20, 0.80)). A block the cohort cannot
                              score leaves its whole column NA, never 0.

"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Set, Tuple

import numpy as np
import pysam

# Built-in default: PTEN (10q23.31) on GRCh38. Any other region is driven by --region.
DEFAULT_REGION = "chr10:87863625-87971930"

SUPER_POP_ORDER = ("EAS", "SAS", "EUR", "AMR", "AFR")
# Reserved block_id for rows that belong to no exported block: the region-wide
# union, and the captured tag set when no r2 component reaches --min-block-size.
ALL_BLOCK_ID = "All"
# VEP CSQ fields copied into the tag tables when --vep-vcf is given, in the order the
# columns appear (after the per-population AF columns, before mean_r2_to_other_tags).
VEP_FIELDS = ("SYMBOL", "MANE", "MANE_SELECT", "Feature", "Consequence",
              "IMPACT", "HGVSc", "HGVSp", "CLIN_SIG")
CORE_DOSAGE = 0.80
PARTIAL_DOSAGE = 0.20
# Per-queue sample x block matrices written under --all-blocks. The suffix chain
# is ".{cohort}.all_haplotype_blocks.{metric}.tsv"; the column names carry only
# the block_id because the file name already states the metric.
MATRIX_COHORT_REF = "ref"
MATRIX_COHORT_NIPT = "nipt"
MATRIX_COHORT_SUFFIX = ".all_haplotype_blocks"
MATRIX_DOSAGE_SUFFIX = ".dosage.tsv"
MATRIX_GT_SUFFIX = ".gt.tsv"
MATRIX_DOSAGE_DIGITS = 6
MATRIX_CHUNK_ROWS = 4096
# Indexed by call + 1 so that the -1 sentinel (unscorable block or ambiguous
# haplotype under the default policy) maps to NA instead of 0.
GT_TEXT = np.array(["NA", "0", "1", "2"], dtype="U2")

VariantKey = Tuple[str, int, str, str]  # (chrom lower-cased, pos, ref, alt)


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
    sample_names: Tuple[str, ...] = ()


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
    parser.add_argument("--vep-vcf", type=Path, default=None,
                        help="Optional sites-only VEP VCF/BCF whose INFO/CSQ annotates each "
                             "tag variant; the tag tables gain SYMBOL, MANE, MANE_SELECT, "
                             "Feature, Consequence, IMPACT, HGVSc, HGVSp and CLIN_SIG "
                             "columns after the per-population AF columns.")
    parser.add_argument("--min-ac", type=int, default=20,
                        help="Minimum reference-panel allele count for candidate tag variants (default: 20).")
    parser.add_argument("--max-ac", type=int, default=45,
                        help="Maximum reference-panel allele count for candidate tag variants (default: 45).")
    parser.add_argument("--r2-thresh", type=float, default=0.80,
                        help="Pairwise r2 threshold defining the tag-variant graph edges (default: 0.80).")
    parser.add_argument("--all-blocks", action="store_true",
                        help="Additionally export every r2 connected component with at least "
                             "--min-block-size tag variants (block summary plus merged tag "
                             "table carrying a block_id column).")
    parser.add_argument("--min-block-size", type=int, default=10,
                        help="Minimum number of tag variants kept by --all-blocks (default: 10).")
    parser.add_argument("--no-sample-matrices", action="store_true",
                        help="With --all-blocks, skip the four per-queue sample x block "
                             "dosage/gt matrices (written by default).")
    parser.add_argument("--ambiguous-gt-policy", choices=("na", "round", "zero"),
                        default="na",
                        help="How the gt matrices treat a haplotype scoring in "
                             "[0.20, 0.80): 'na' writes NA for the sample (default), "
                             "'round' calls it 1 at >= 0.50 and 0 below, 'zero' calls "
                             "it 0.")
    parser.add_argument("-o", "--out-prefix", required=True, type=Path,
                        help="Output prefix for the TSV tables.")

    args = parser.parse_args()
    if args.min_ac < 1:
        parser.error("--min-ac must be >= 1")
    if args.max_ac < args.min_ac:
        parser.error("--max-ac must be >= --min-ac")
    if not 0.0 <= args.r2_thresh <= 1.0:
        parser.error("--r2-thresh must be between 0 and 1")
    if (args.kgp_vcf is None) != (args.kgp_panel is None):
        parser.error("--kgp-vcf and --kgp-panel must be provided together")
    if args.min_block_size < 2:
        parser.error("--min-block-size must be >= 2; a single site is not a haplotype")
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
    sample_names = tuple(vcf.header.samples)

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

    matrix = np.vstack(candidate_rows) if candidate_rows else np.zeros((0, 2 * n_samples), dtype=np.int8)
    cohort = CohortData("reference", n_samples, variants, n_unphased, sample_names)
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


def connected_components(r2: np.ndarray, threshold: float) -> List[List[int]]:
    """Every r2 >= threshold connected component, seeded in ascending index order.

    All components are returned so the caller can report the ones that were not
    chosen: keeping only the largest silently presents one block as the region's
    only haplotype, which is wrong whenever two independent blocks coexist.
    """
    n_variants = r2.shape[0]
    adjacency = r2 >= threshold
    np.fill_diagonal(adjacency, False)
    visited = np.zeros(n_variants, dtype=bool)
    components: List[List[int]] = []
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
        components.append(sorted(component))
    return components


def select_blocks(components: Sequence[Sequence[int]], infos: Sequence[VariantInfo],
                  min_block_size: int) -> List[Tuple[str, List[int]]]:
    """Name every component with >= min_block_size sites Block_01, Block_02, ...

    Components inside one candidate matrix are disjoint, so the same site can never
    appear in two exported blocks. Ordering is by descending site count with a
    positional tie-break to keep the block IDs stable across identical runs.
    """
    kept = [sorted(component, key=lambda index: (infos[index].pos, infos[index].ref, infos[index].alt))
            for component in components if len(component) >= min_block_size]
    
    kept.sort(key=lambda component: (-len(component), component[0]))
    return [(f"Block_{index:02d}", component) for index, component in enumerate(kept, start=1)]


def largest_connected_component(r2: np.ndarray, infos: Sequence[VariantInfo],
                                threshold: float) -> np.ndarray:
    """Largest r2 >= threshold connected component (deterministic tie-breaking)."""
    best: List[int] = []
    for component in connected_components(r2, threshold):
        if _component_is_better(component, best, infos):
            best = component
    return np.asarray(best, dtype=int)


def carrier_stats(tag_haplotypes: np.ndarray) -> CarrierStats:
    """Classify sample haplotypes by their dosage over the tag-variant set."""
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
    log(f"{label}: scored {n_tags} tag variants; {stats.n_complete:,}/{stats.n_haplotypes:,} "
        f"haplotypes are complete carriers ({stats.n_hom:,} HOM, {stats.n_het:,} HET; "
        f"{stats.n_carrier_samples:,} carrier samples); {stats.n_partial:,} potential "
        f"recombinant haplotype(s); haplotype frequency {stats.hap_frequency * 100:.3f}%.")


def log_dosage_profile(label: str, tag_haplotypes: np.ndarray) -> None:
    """Report how many tag alleles the accepted complete carriers actually carry.

    The 0.80 cutoff admits haplotypes that miss up to 20% of the tag set, so the
    dosage spread behind that cutoff is the in-run evidence for how pure the
    captured block is; without it the haplotype frequency cannot be judged.
    """
    n_tags = tag_haplotypes.shape[0]
    if n_tags == 0 or tag_haplotypes.shape[1] == 0:
        return
    counts = tag_haplotypes.sum(axis=0)
    complete = counts[counts >= CORE_DOSAGE * n_tags]
    if complete.size == 0:
        return
    exact = int((complete == n_tags).sum())
    if exact == complete.size:
        log(f"{label}: all {complete.size:,} complete carriers carry all {n_tags} tag alleles.")
        return
    short = complete[complete < n_tags]
    log(f"{label}: {exact:,}/{complete.size:,} complete carriers carry all {n_tags} tag "
        f"alleles; the other {short.size:,} carry {int(short.min())}-{int(short.max())} "
        f"of {n_tags}.")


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


def load_nipt_panel(path: Path, chrom: str, start: int, end: int,
                    keep_samples: Optional[List[str]],
                    tag_keys: Sequence[VariantKey],
                    label: str = "NIPT cohort") -> Tuple[CohortData, np.ndarray, int]:
    """Read the NIPT cohort, subset QC-passing samples and score tag-variant haplotypes."""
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
    # Subsetting keeps the VCF header order, which is the column order of the
    # haplotype matrix built below.
    sample_names = tuple(vcf.header.samples)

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

    cohort = CohortData("NIPT", n_samples, variants, n_unphased, sample_names)
    log(f"{label}: {n_samples:,} samples after subsetting, {len(variants):,} biallelic "
        f"variants in {contig}:{start}-{end}; {n_tag_found}/{len(tag_keys)} tag variants found.")

    if n_unphased:
        warn(f"{label}: {n_unphased:,} tag-variant genotypes are unphased; "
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
                                                          Dict[str, int], List[str],
                                                          Dict[str, Set[VariantKey]]]:
    """Collect per-super-population AC/AN for every biallelic variant in the region.

    A variant whose genotypes are all missing within a super-population has AN=0 for
    that population and is therefore absent from its count table. Those (population,
    variant) pairs are returned separately so the caller can flag them instead of
    silently treating an uncalled site as homozygous reference.
    """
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
    uncalled: Dict[str, Set[VariantKey]] = {pop: set() for pop in pops}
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
            else:
                uncalled[pop].add(key)
                
    vcf.close()

    if not any(counts.values()):
        sys.exit(f"[ERROR] No biallelic variants found in {contig}:{start}-{end} of "
                 f"{path}; check that --region uses the same contig name as the VCF header.")

    log("1KGP super-populations: " + ", ".join(
        f"{pop}={called_by_pop[pop]:,}" for pop in pops) + " samples.")
    
    return counts, called_by_pop, pops, uncalled


def csq_format_fields(header: pysam.VariantHeader) -> List[str]:
    """Column names of INFO/CSQ, read from the ``Format:`` part of its description."""
    if "CSQ" not in header.info or "Format:" not in header.info["CSQ"].description:
        return []

    return header.info["CSQ"].description.split("Format:")[1].strip().strip('"').split("|")


def _representative_csq(entries: Sequence[Dict[str, str]]) -> Dict[str, str]:
    """MANE Select first, then the VEP canonical transcript, then the first entry."""
    for entry in entries:
        if entry.get("MANE_SELECT"):
            return entry
    for entry in entries:
        if entry.get("CANONICAL") == "YES":
            return entry

    return entries[0] if entries else {}


def load_vep_annotations(path: Path, chrom: str, start: int, end: int,
                         keys: Sequence[VariantKey]) -> Dict[VariantKey, Dict[str, str]]:
    """One representative VEP CSQ entry per variant, limited to VEP_FIELDS.

    The VEP file is a sites-only VCF/BCF carrying the Ensembl VEP CSQ field in
    INFO. Multi-allelic records are matched per ALT allele through ALLELE_NUM. One
    entry is kept per variant: its MANE Select transcript's annotation, falling
    back to the canonical transcript and then to the first CSQ entry. Fields the
    CSQ Format does not declare are reported once and left empty (written as NA);
    variants the file does not annotate at all are absent from the result, so the
    caller can distinguish "not requested", "unannotated" and "annotated".
    """
    wanted = set(keys)
    annotations: Dict[VariantKey, Dict[str, str]] = {}
    with pysam.VariantFile(str(path)) as vcf:
        fields = csq_format_fields(vcf.header)
        if not fields:
            sys.exit(f"[ERROR] --vep-vcf carries no INFO/CSQ Format description: {path}")
            
        absent = [name for name in VEP_FIELDS if name not in fields]
        if absent:
            warn(f"--vep-vcf CSQ Format lacks {', '.join(absent)}; those column(s) are "
                 f"written as NA.")
            
        contig = resolve_contig(vcf.header, chrom, path)
        for record in region_records(vcf, contig, start, end, path):
            if "CSQ" not in record.info or record.alts is None:
                continue

            raw = record.info["CSQ"]
            rows = [raw] if isinstance(raw, str) else list(raw)
            entries = [dict(zip(fields, str(row).split("|"))) for row in rows]
            for alt_index, alt in enumerate(record.alts, start=1):
                key = (record.chrom.lower(), record.pos, record.ref, alt)
                if key not in wanted:
                    continue

                hits = [entry for entry in entries
                        if not (str(entry.get("ALLELE_NUM", "")).isdigit()
                                and int(entry["ALLELE_NUM"]) != alt_index)]
                entry = _representative_csq(hits)
                values = {name: str(entry.get(name, "")).strip() for name in VEP_FIELDS}
                # An entry without a Consequence carries no usable annotation; keeping
                # it would make the variant look annotated while every column is NA.
                if values["Consequence"]:
                    annotations[key] = values

    return annotations


def _jackknife_fst(numerator: np.ndarray, denominator: np.ndarray) -> Tuple[float, float, float]:
    """Leave-one-variant-out jackknife SE and normal-approximation 95% CI.

    Variants are assumed to be roughly independent. Strong LD among the usable
    sites (for example a tag set of perfectly linked variants) makes this SE a lower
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


def warn_uncalled_union_sites(uncalled: Dict[str, Set[VariantKey]],
                              keys: Sequence[VariantKey]) -> None:
    """Flag union variants with no called genotype in a 1KGP super-population.

    hudson_fst() fills such sites as AC=0/AN=2N, i.e. homozygous reference, which is
    only right when the population really is monomorphic for the reference allele; a
    merely uncalled site then inflates FST. Restricting the check to the union keeps
    variants that never enter a comparison from triggering noise.
    """
    key_set = set(keys)
    affected = {pop: [key for key in sorted(sites) if key in key_set]
                for pop, sites in uncalled.items()}
    affected = {pop: sites for pop, sites in affected.items() if sites}
    if not affected:
        return

    n_sites = sum(len(sites) for sites in affected.values())
    per_pop = ", ".join(f"{pop}={len(sites)}" for pop, sites in affected.items())
    examples = [f"{key[0]}:{key[1]:,} ({pop})"
                for pop, sites in affected.items() for key in sites[:2]]
    
    warn(f"1KGP: {n_sites} of {len(key_set):,} union site(s) have AN=0 in a "
         f"super-population ({per_pop}); the FST estimator fills them as AC=0/AN=2N "
         f"(homozygous reference), which inflates differentiation if they were merely "
         f"uncalled. Check the upstream call set. Examples: {', '.join(examples[:6])}.")


def log_missing_fill(label: str, keys: Sequence[VariantKey],
                     ref_counts: Dict[VariantKey, Tuple[int, int]],
                     kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]],
                     pops: Sequence[str]) -> None:
    """Report how many scored sites each side never recorded at all.

    hudson_fst() fills a site missing from one side as AC=0/AN=2N, i.e. homozygous
    reference, and a site that really is monomorphic for the reference allele is
    numerically indistinguishable from a site that was never assayed there. These
    counts are therefore exactly the sites where "not tested" is read as "no ALT",
    the one assumption in the estimator that can only push FST upwards.
    """
    n_total = len(keys)
    if n_total == 0:
        return
    n_ref = sum(1 for key in keys if key not in ref_counts)
    per_pop = ", ".join(f"{pop} {sum(1 for key in keys if key not in kgp_counts[pop]):,}"
                        for pop in pops if pop in kgp_counts)
    log(f"{label}: {n_total:,} site(s); absent from the reference panel {n_ref:,} "
        f"({n_ref / n_total:.1%}), from 1KGP {per_pop}; absent sites are scored as "
        f"AC=0/AN=2N (homozygous reference).")


def _format_float(value: float, digits: int) -> str:
    return f"{value:.{digits}f}" if value is not None and np.isfinite(value) else "NA"


def _tag_table_header(pop_columns: Sequence[str], with_vep: bool) -> List[str]:
    """Tag-table columns.

    The VEP block sits between the per-population AF columns and the LD summary so
    every statistic keeps its position; without --vep-vcf it is omitted entirely
    instead of being written as a row of NA columns.
    """
    header = ["chrom", "pos", "rsid", "ref", "alt", "ref_ac",
              "ref_an", "ref_af", "nipt_ac", "nipt_an", "nipt_af"]
    header.extend(f"af_{pop}" for pop in pop_columns)
    if with_vep:
        header.extend(VEP_FIELDS)
        
    header.append("mean_r2_to_other_tags")
    header.append("min_r2_to_other_tags")
    return header


def _tag_table_rows(tag_infos: Sequence[VariantInfo], tag_r2: np.ndarray,
                    nipt_variants: Dict[VariantKey, VariantInfo],
                    kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]],
                    pop_columns: Sequence[str],
                    vep_annotations: Optional[Dict[VariantKey, Dict[str, str]]]
                    ) -> Iterator[List[object]]:
    """One output row per tag variant; tag_r2 must be the square submatrix of the block.

    ``vep_annotations`` is None when --vep-vcf was not given, which keeps the VEP
    columns out of both the header and the rows.
    """
    n_tags = len(tag_infos)
    for index, info in enumerate(tag_infos):
        if n_tags > 1:
            mean_r2 = float((tag_r2[index].sum() - tag_r2[index, index]) / (n_tags - 1))
            # The graph only guarantees r2 >= threshold between neighbours, so the
            # weakest pair is the lower bound on how pure the captured block is.
            min_r2 = float(np.delete(tag_r2[index], index).min())
        else:
            mean_r2 = float("nan")
            min_r2 = float("nan")
            
        nipt = nipt_variants.get(info.key)
        row: List[object] = [info.chrom, info.pos, info.rsid, info.ref, info.alt,
                             info.ac, info.an, _format_float(info.af, 6)]
        if nipt is None:
            row.extend(["NA", "NA", "NA"])
        else:
            row.extend([nipt.ac, nipt.an, _format_float(nipt.af, 6)])
        
        for pop in pop_columns:
            pair = kgp_counts.get(pop, {}).get(info.key)
            row.append(_format_float(pair[0] / pair[1], 6) if pair is not None and pair[1] > 0 else "NA")
            
        if vep_annotations is not None:
            values = vep_annotations.get(info.key, {})
            row.extend(values.get(name) or "NA" for name in VEP_FIELDS)
        
        row.append(_format_float(mean_r2, 4))
        row.append(_format_float(min_r2, 4))
        
        yield row


def write_tag_table(path: Path,
                    tag_infos: Sequence[VariantInfo],
                    tag_r2: np.ndarray,
                    nipt_variants: Dict[VariantKey, VariantInfo],
                    kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]],
                    pop_columns: Sequence[str],
                    vep_annotations: Optional[Dict[VariantKey, Dict[str, str]]]) -> None:
    
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(_tag_table_header(pop_columns, vep_annotations is not None))
        writer.writerows(_tag_table_rows(tag_infos, tag_r2, nipt_variants, kgp_counts,
                                         pop_columns, vep_annotations))


def write_block_tag_table(path: Path,
                          blocks: Sequence[Tuple[str, Sequence[VariantInfo], np.ndarray]],
                          nipt_variants: Dict[VariantKey, VariantInfo],
                          kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]],
                          pop_columns: Sequence[str],
                          vep_annotations: Optional[Dict[VariantKey, Dict[str, str]]]) -> None:
    """Merged tag table: the --haplotype_tag_variants.tsv format plus a leading block_id."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["block_id"] + _tag_table_header(pop_columns, vep_annotations is not None))
        for block_id, tag_infos, tag_r2 in blocks:
            for row in _tag_table_rows(tag_infos, tag_r2, nipt_variants, kgp_counts,
                                       pop_columns, vep_annotations):
                writer.writerow([block_id] + row)


def write_block_summary(path: Path, rows: Sequence[Sequence[object]]) -> None:
    """Per-block carrier counts and mean tag AF for the five 1KGP super-populations."""
    header = ["block_id", "n_tags", "chrom", "start", "end", "span_bp", "ref_carriers",
              "ref_hap_freq", "nipt_carriers", "nipt_hap_freq"]
    header.extend(f"af_{pop}" for pop in SUPER_POP_ORDER)
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def block_sample_scores(tag_haplotypes: np.ndarray, policy: str
                        ) -> Tuple[np.ndarray, np.ndarray]:
    """Per-sample dosage and discrete genotype of one block, fully vectorized.

    ``tag_haplotypes`` is the (M, 2N) 0/1 tag matrix of one block. Each sample's
    dosage is the tag allele count summed over its two haplotypes (0..2M), kept as
    an integer count so the text matrix can be formatted through a lookup table.
    The gt call uses the same per-haplotype cutoffs as carrier_stats(): a
    haplotype scoring >= CORE_DOSAGE is a carrier (1), one below PARTIAL_DOSAGE
    is not (0), and a haplotype in [PARTIAL_DOSAGE, CORE_DOSAGE) is resolved by
    ``policy`` ("na" -> the whole sample is NA, "round" -> 1 at >= 0.50, "zero"
    -> 0). Both arrays use -1 as the NA sentinel.
    """
    n_tags = tag_haplotypes.shape[0]
    n_samples = tag_haplotypes.shape[1] // 2
    if n_tags == 0:
        return (np.full(n_samples, -1, dtype=np.int32),
                np.full(n_samples, -1, dtype=np.int8))
    counts = tag_haplotypes.sum(axis=0, dtype=np.int64).reshape(n_samples, 2)
    dose_counts = counts.sum(axis=1).astype(np.int32)
    scores = counts / float(n_tags)
    hap_calls = np.full(scores.shape, -1, dtype=np.int8)
    hap_calls[scores < PARTIAL_DOSAGE] = 0
    hap_calls[scores >= CORE_DOSAGE] = 1
    ambiguous = hap_calls < 0
    if policy == "zero":
        hap_calls[ambiguous] = 0
        calls = hap_calls.sum(axis=1)
    elif policy == "round":
        hap_calls[ambiguous] = (scores[ambiguous] >= 0.5).astype(np.int8)
        calls = hap_calls.sum(axis=1)
    else:
        calls = np.where(ambiguous.any(axis=1), -1, hap_calls.sum(axis=1))
    return dose_counts, calls.astype(np.int8)


def build_sample_matrices(block_ids: Sequence[str],
                          block_haps: Sequence[np.ndarray],
                          available: Sequence[bool],
                          n_samples: int, policy: str
                          ) -> Tuple[np.ndarray, np.ndarray, List[int]]:
    """Stack one dosage-count column and one gt-call column per block.

    A block the cohort cannot score (``available`` False, or zero tag rows) keeps
    the -1 sentinel across its whole column, which is written as NA; it is never
    written as a zero dosage.
    """
    n_blocks = len(block_ids)
    dose = np.full((n_samples, n_blocks), -1, dtype=np.int32)
    gt = np.full((n_samples, n_blocks), -1, dtype=np.int8)
    tags_per_block: List[int] = []
    for index, (haps, ok) in enumerate(zip(block_haps, available)):
        n_tags = int(haps.shape[0]) if ok else 0
        tags_per_block.append(n_tags)
        if n_tags == 0:
            continue
        if haps.shape[1] != 2 * n_samples:
            raise ValueError(f"block {block_ids[index]} carries {haps.shape[1] // 2} "
                             f"samples, expected {n_samples}")
        counts, calls = block_sample_scores(haps, policy)
        dose[:, index] = counts
        gt[:, index] = calls
    return dose, gt, tags_per_block


def write_sample_matrix(path: Path, sample_names: Sequence[str],
                        block_ids: Sequence[str], dose_counts: np.ndarray,
                        tags_per_block: Sequence[int], gt_calls: np.ndarray,
                        as_gt: bool) -> None:
    """Write one sample x block matrix, chunked to keep peak memory flat.

    dosage cells are the integer tag counts divided by the block's tag count,
    formatted through a per-block lookup table; gt cells are the 0/1/2 call text.
    The -1 sentinel is always written as NA, so an unscorable block column is NA
    for every sample rather than a misleading zero. Sample IDs come straight from
    the VCF header, which cannot hold tabs or newlines.
    """
    n_samples = len(sample_names)
    lookups: List[Optional[np.ndarray]] = []
    if not as_gt:
        for n_tags in tags_per_block:
            if n_tags > 0:
                lookups.append(np.asarray(
                    [f"{count / n_tags:.{MATRIX_DOSAGE_DIGITS}f}"
                     for count in range(2 * n_tags + 1)], dtype="U9"))
            else:
                lookups.append(None)

    with open(path, "w", newline="") as handle:
        handle.write("\t".join(["sample_id", *block_ids]) + "\n")
        for start in range(0, n_samples, MATRIX_CHUNK_ROWS):
            stop = min(start + MATRIX_CHUNK_ROWS, n_samples)
            if as_gt:
                table = GT_TEXT[gt_calls[start:stop].astype(np.int16) + 1]
            else:
                table = np.full((stop - start, len(block_ids)), "NA", dtype="U9")
                chunk = dose_counts[start:stop]
                for index, lookup in enumerate(lookups):
                    if lookup is None:
                        continue
                    values = chunk[:, index]
                    valid = values >= 0
                    table[valid, index] = lookup[values[valid]]
            handle.writelines(
                "\t".join((sample_names[start + offset], *table[offset])) + "\n"
                for offset in range(stop - start)
            )


def write_block_sample_matrices(out_prefix: Path,
                                block_ids: Sequence[str],
                                ref_cohort: CohortData,
                                ref_haps: Sequence[np.ndarray],
                                nipt_cohort: CohortData,
                                nipt_haps: Sequence[np.ndarray],
                                nipt_available: Sequence[bool],
                                policy: str) -> List[Path]:
    """Write the four per-queue, per-metric sample x block matrices."""
    written: List[Path] = []
    queues = (
        (MATRIX_COHORT_REF, ref_cohort, ref_haps,
         [True] * len(block_ids)),
        (MATRIX_COHORT_NIPT, nipt_cohort, nipt_haps, nipt_available),
    )
    for cohort_key, cohort, haps, available in queues:
        sample_names = cohort.sample_names
        if len(sample_names) != cohort.n_samples:
            raise ValueError(f"{cohort.label}: {len(sample_names)} sample name(s) "
                             f"for {cohort.n_samples} sample(s)")
        dose, gt, tags_per_block = build_sample_matrices(
            block_ids, haps, available, cohort.n_samples, policy)
        na_blocks = sum(1 for n_tags in tags_per_block if n_tags == 0)
        ambiguous_na = int(((gt < 0) & (dose >= 0)).sum())
        dose_path = Path(f"{out_prefix}.{cohort_key}{MATRIX_COHORT_SUFFIX}"
                         f"{MATRIX_DOSAGE_SUFFIX}")
        gt_path = Path(f"{out_prefix}.{cohort_key}{MATRIX_COHORT_SUFFIX}"
                       f"{MATRIX_GT_SUFFIX}")
        write_sample_matrix(dose_path, sample_names, block_ids, dose, tags_per_block,
                            gt, as_gt=False)
        write_sample_matrix(gt_path, sample_names, block_ids, dose, tags_per_block,
                            gt, as_gt=True)
        log(f"Wrote {dose_path} ({cohort.n_samples:,} sample(s) x {len(block_ids)} "
            f"block(s); {na_blocks} block(s) NA for this cohort)")
        log(f"Wrote {gt_path} ({cohort.n_samples:,} sample(s) x {len(block_ids)} "
            f"block(s); {na_blocks} block(s) NA for this cohort"
            + (f", {ambiguous_na:,} sample(s) written as NA under "
               f"--ambiguous-gt-policy {policy}" if ambiguous_na else "") + ")")
        written.extend((dose_path, gt_path))

    if ref_cohort.n_unphased or nipt_cohort.n_unphased:
        warn("Sample matrices inherit the unphased allele order of the VCF: reference "
             f"{ref_cohort.n_unphased:,} unphased candidate genotype(s), NIPT (all "
             f"blocks) {nipt_cohort.n_unphased:,} unphased tag genotype(s); their "
             "dosage and gt calls follow the stored allele order, as warned above.")
    return written


def _fst_row(block_id: str, variant_set: str, result: FstResult, pop: str,
             n_ref: int, n_kgp: int) -> Dict[str, object]:
    """One fst_summary.tsv record; region-wide rows carry ALL_BLOCK_ID."""
    return {
        "block_id": block_id,
        "comparison": f"REF_vs_{pop}",
        "variant_set": variant_set,
        "n_variants_total": result.n_total,
        "n_variants_used": result.n_used,
        "fst": result.fst,
        "fst_se": result.se,
        "fst_ci_low": result.ci_low,
        "fst_ci_high": result.ci_high,
        "n_ref_samples": n_ref,
        "n_kgp_samples": n_kgp,
    }


def write_fst_table(path: Path, rows: Sequence[Dict[str, object]],
                    include_block_id: bool = False) -> None:
    """Write the FST summary, optionally with a leading block_id column.

    The default single-block schema stays byte-identical. With --all-blocks the
    table carries one haplotype_tag_variants row per block and population so a
    downstream plot can pick its block; region_all rows are region-wide and are
    written once with ALL_BLOCK_ID rather than being duplicated per block.
    """
    fieldnames = (["block_id"] if include_block_id else []) + [
        "comparison", "variant_set", "n_variants_total", "n_variants_used",
        "fst", "fst_se", "fst_ci_low", "fst_ci_high",
        "n_ref_samples", "n_kgp_samples"]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            output = {name: row[name] for name in fieldnames}
            for name in ("fst", "fst_se", "fst_ci_low", "fst_ci_high"):
                output[name] = _format_float(float(row[name]), 6)
            writer.writerow(output)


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
    if args.vep_vcf is not None and not args.vep_vcf.exists():
        sys.exit(f"[ERROR] --vep-vcf does not exist: {args.vep_vcf}")

    chrom, region_start, region_end = parse_region(args.region)
    out_prefix = args.out_prefix
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    log(f"Target region: {args.region} -> {chrom}:{region_start}-{region_end} "
        f"(1-based, inclusive).")

    ref_cohort, candidate_infos, candidate_hap = load_ref_panel(
        args.ref_vcf, chrom, region_start, region_end, args.min_ac, args.max_ac
    )
    
    if not candidate_infos:
        sys.exit("[ERROR] No reference-panel variants satisfy --min-ac/--max-ac; "
                 "check the region, allele counts and the VCF sample set.")
        
    r2 = pairwise_r2(candidate_hap)
    components = connected_components(r2, args.r2_thresh)
    core_indices = largest_connected_component(r2, candidate_infos, args.r2_thresh)
    if core_indices.size == 0:
        sys.exit("[ERROR] No tag-variant connected component could be built.")

    # Report every component, not just the chosen one: a region can hold two
    # independent blocks, and silently dropping the runner-up would present one
    # of them as the region's only haplotype.
    sizes = sorted((len(component) for component in components), reverse=True)
    log(f"LD graph: {len(candidate_infos):,} candidate variants, {len(components):,} "
        f"component(s) at r2 >= {args.r2_thresh:.2f}; sizes {sizes[:6]}"
        f"{' ...' if len(sizes) > 6 else ''}.")

    if core_indices.size < 2:
        sys.exit("[ERROR] Only one variant passes --r2-thresh; a single site is a SNP "
                 "carrier call, not a haplotype. Lower --r2-thresh or widen --min-ac/--max-ac.")
    if core_indices.size == 2:
        warn("Only two tag variants form the haplotype; the 0.80/0.20 dosage cutoffs then "
             "separate 2-of-2 from 1-of-2 only, so carrier and recombinant calls are coarse.")

    captured = {int(index) for index in core_indices}
    captured_start = min(candidate_infos[index].pos for index in captured)
    captured_end = max(candidate_infos[index].pos for index in captured)
    for component in components:
        if len(component) < 2 or set(component) == captured:
            continue
        start = min(candidate_infos[index].pos for index in component)
        end = max(candidate_infos[index].pos for index in component)
        if start <= captured_end and end >= captured_start:
            label = candidate_infos[component[0]].chrom
            warn(f"A second {len(component)}-variant block ({label}:{start:,}-{end:,}) "
                 f"overlaps the captured block ({label}:{captured_start:,}-{captured_end:,}) "
                 f"but is not part of it; only the largest component is scored, so the "
                 f"region may hold more than one haplotype.")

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
    
    log(f"Captured haplotype: {len(tag_infos)} tag variants, span {tag_span:,} bp, "
        f"AF {min(tag_af) * 100:.3f}%-{max(tag_af) * 100:.3f}%.")
    
    stats_ref = carrier_stats(tag_hap_ref)
    log_carrier_stats("Reference panel", stats_ref, len(tag_infos))
    log_dosage_profile("Reference panel", tag_hap_ref)

    clean_samples = (load_sample_list(args.clean_nipt_samples)
                     if args.clean_nipt_samples is not None else None)
    
    nipt_cohort, tag_hap_nipt, n_tag_found = load_nipt_panel(
        args.nipt_vcf, chrom, region_start, region_end, clean_samples, tag_keys
    )
    if n_tag_found < len(tag_keys):
        warn(f"{len(tag_keys) - n_tag_found} tag variant(s) are absent or fully missing "
             f"from the NIPT cohort.")
    
    # Score against the full tag set, not only the polymorphic rows: dropping a
    # monomorphic/missing site shrinks the denominator and would silently promote
    # partial haplotypes to complete carriers.
    n_monomorphic = int((tag_hap_nipt.sum(axis=1) == 0).sum())
    if n_monomorphic:
        warn(f"{n_monomorphic} NIPT tag variant(s) are monomorphic or absent and therefore "
             f"contribute a zero dosage; NIPT carrier frequencies are conservative.")
        
    if n_tag_found == 0:
        warn("No tag variant is present in the NIPT cohort; NIPT carrier statistics are skipped.")
        stats_nipt: Optional[CarrierStats] = None
    else:
        stats_nipt = carrier_stats(tag_hap_nipt)
        log_carrier_stats("NIPT cohort", stats_nipt, len(tag_keys))
        log_dosage_profile("NIPT cohort", tag_hap_nipt)

    tag_table = Path(f"{out_prefix}.haplotype_tag_variants.tsv")
    fst_table = Path(f"{out_prefix}.fst_summary.tsv")

    # --all-blocks exports every r2 component that is large enough to be scored on
    # its own; the default single-block path is left untouched.
    blocks = select_blocks(components, candidate_infos, args.min_block_size) \
        if args.all_blocks else []
    if args.all_blocks and not blocks:
        warn(f"--all-blocks: no r2 component reaches --min-block-size "
             f"{args.min_block_size}; both all-block tables are written header-only.")
    # The captured set is normally Block_01, but equal-size components are ordered
    # by first position while the captured one is chosen by span, so match by keys
    # instead of assuming the ID.
    captured_block_id = next(
        (block_id for block_id, indices in blocks
         if {candidate_infos[index].key for index in indices} == set(tag_keys)), "")

    # Every exported block's tags, deduplicated in first-seen order; the shared NIPT
    # pass below and the VEP fetch both work off this union.
    block_keys: List[VariantKey] = []
    block_key_index: Dict[VariantKey, int] = {}
    for _, indices in blocks:
        for index in indices:
            key = candidate_infos[index].key
            if key not in block_key_index:
                block_key_index[key] = len(block_keys)
                block_keys.append(key)

    # The gene region of a tag variant (exon, intron, UTR, ...) comes from VEP and
    # only annotates the tag tables; every statistic above is independent of it.
    # --all-blocks annotates the union of the captured set and every exported block,
    # otherwise the merged table would be NA for every block but the captured one.
    vep_annotations: Optional[Dict[VariantKey, Dict[str, str]]] = None
    if args.vep_vcf is not None:
        vep_keys = list(dict.fromkeys(tag_keys + block_keys))
        vep_annotations = load_vep_annotations(args.vep_vcf, chrom, region_start,
                                               region_end, vep_keys)
        tag_key_set = set(tag_keys)
        # Tags that only the merged table needs, so the two warnings below never
        # repeat the same captured variant.
        extra_block_keys = [key for key in block_keys if key not in tag_key_set]
        n_missing_tag = sum(1 for key in tag_keys if key not in vep_annotations)
        if n_missing_tag:
            warn(f"{n_missing_tag}/{len(tag_keys)} captured tag variant(s) are not annotated "
                 f"in --vep-vcf; their VEP columns are written as NA.")
            
        n_missing_block = sum(1 for key in extra_block_keys
                              if key not in vep_annotations)
        if n_missing_block:
            warn(f"{n_missing_block}/{len(extra_block_keys)} tag variant(s) unique to the "
                 f"exported blocks are not annotated in --vep-vcf; their VEP columns are "
                 f"written as NA.")
            
        log(f"VEP annotation: {sum(1 for key in vep_keys if key in vep_annotations):,}"
            f"/{len(vep_keys):,} requested variants carry a consequence "
            f"({len(tag_keys):,} captured tags, {len(extra_block_keys):,} more in "
            f"exported blocks).")
    else:
        warn("No --vep-vcf was supplied; the tag tables carry no VEP columns.")

    ref_counts = {key: (info.ac, info.an) for key, info in ref_cohort.variants.items()}
    kgp_counts: Dict[str, Dict[VariantKey, Tuple[int, int]]] = {}
    kgp_samples: Dict[str, int] = {}
    pops: List[str] = []
    fst_rows: List[Dict[str, object]] = []
    if args.kgp_vcf is not None and args.kgp_panel is not None:
        sample2pop = load_kgp_panel(args.kgp_panel)
        kgp_counts, kgp_samples, pops, uncalled_kgp_sites = load_kgp_cohorts(
            args.kgp_vcf, chrom, region_start, region_end, sample2pop)
        
        union_keys = set(ref_cohort.variants) | set(nipt_cohort.variants)
        for pop in pops:
            union_keys |= set(kgp_counts[pop])
        
        union_keys_list = sorted(union_keys, key=lambda key: (key[1], key[2], key[3]))
        warn_uncalled_union_sites(uncalled_kgp_sites, union_keys_list)
        log_missing_fill("F_ST region_all", union_keys_list, ref_counts, kgp_counts, pops)
        log_missing_fill("F_ST haplotype_tag_variants", tag_keys, ref_counts, kgp_counts, pops)
        block_fst_values: Dict[str, List[Tuple[str, float]]] = {}
        for pop in pops:
            tag_result = hudson_fst(tag_keys, ref_counts, kgp_counts[pop], ref_cohort.n_samples, kgp_samples[pop])
            region_result = hudson_fst(union_keys_list, ref_counts, kgp_counts[pop], ref_cohort.n_samples, kgp_samples[pop])

            # --all-blocks: one tag-set row per exported block so a downstream plot
            # can select a block. The captured set is one of the blocks; reuse its
            # result instead of scoring the same sites a second time.
            for block_id, indices in blocks:
                result = tag_result if block_id == captured_block_id else hudson_fst(
                    [candidate_infos[index].key for index in indices], ref_counts,
                    kgp_counts[pop], ref_cohort.n_samples, kgp_samples[pop])
                fst_rows.append(_fst_row(block_id, "haplotype_tag_variants", result,
                                         pop, ref_cohort.n_samples, kgp_samples[pop]))
                block_fst_values.setdefault(block_id, []).append((pop, result.fst))

            if not captured_block_id:
                # No component reaches --min-block-size, so the captured set is not an
                # exported block; it is still the tag set this run scored and is
                # labelled with the reserved All ID instead of an empty cell.
                fst_rows.append(_fst_row(ALL_BLOCK_ID, "haplotype_tag_variants",
                                         tag_result, pop, ref_cohort.n_samples,
                                         kgp_samples[pop]))
                
            fst_rows.append(_fst_row(ALL_BLOCK_ID, "region_all", region_result, pop,
                                     ref_cohort.n_samples, kgp_samples[pop]))
            log(f"Hudson FST REF vs {pop}: tag set {tag_result.fst:.4f} "
                f"[{tag_result.ci_low:.4f}, {tag_result.ci_high:.4f}] "
                f"({tag_result.n_used:,}/{tag_result.n_total:,} variants), region "
                f"{region_result.fst:.4f} "
                f"[{region_result.ci_low:.4f}, {region_result.ci_high:.4f}] "
                f"({region_result.n_used:,}/{region_result.n_total:,} variants).")
        
        for block_id, values in block_fst_values.items():
            n_sites = next(row["n_variants_total"] for row in fst_rows
                           if row["block_id"] == block_id)
            log(f"F_ST {block_id} ({n_sites:,} site(s)): "
                + ", ".join(f"{pop} {fst:.4f}" for pop, fst in values))

    else:
        warn("No 1KGP input was supplied; the FST columns will be NA.")
        union_keys = set(ref_cohort.variants) | set(nipt_cohort.variants)

    # Keep the five super-population columns in a stable order even when the
    # 1KGP input only carries a subset; any extra panel populations are appended.
    pop_columns = list(SUPER_POP_ORDER)
    pop_columns.extend(pop for pop in pops if pop not in pop_columns)

    block_tag_tables: List[Tuple[str, Sequence[VariantInfo], np.ndarray]] = []
    block_summary_rows: List[List[object]] = []
    block_ids: List[str] = []
    ref_block_haps: List[np.ndarray] = []
    nipt_block_haps: List[np.ndarray] = []
    nipt_block_available: List[bool] = []
    block_nipt_cohort: CohortData = nipt_cohort
    if blocks:
        # One extra NIPT pass over the union of block tags instead of one pass per
        # block; load_nipt_panel returns rows in the order of the keys it is given.
        block_nipt_cohort, block_haplotypes, _ = load_nipt_panel(
            args.nipt_vcf, chrom, region_start, region_end, clean_samples, block_keys,
            label="NIPT cohort (all blocks)")
        
        block_nipt_coverage: List[Tuple[str, int, int]] = []
        for block_id, indices in blocks:
            block_infos = [candidate_infos[index] for index in indices]
            block_hap_ref = candidate_hap[indices]
            block_r2 = r2[np.ix_(indices, indices)]
            stats_ref_block = carrier_stats(block_hap_ref)
            row_ids = [block_key_index[info.key] for info in block_infos]
            if row_ids == list(range(row_ids[0], row_ids[0] + len(row_ids))):
                # Blocks are disjoint and fill block_keys in this exact order, so
                # the per-block rows are a view instead of a copy of the union
                # (the sample matrices keep every block's rows alive).
                block_hap_nipt = block_haplotypes[row_ids[0]:row_ids[0] + len(row_ids)]
            else:
                block_hap_nipt = block_haplotypes[row_ids]
            n_found_block = sum(1 for info in block_infos
                                if info.key in nipt_cohort.variants)
            block_nipt_coverage.append((block_id, n_found_block, len(block_infos)))
            stats_nipt_block = carrier_stats(block_hap_nipt) if n_found_block else None
            block_start = block_infos[0].pos
            block_end = block_infos[-1].pos
            row: List[object] = [block_id, len(block_infos), block_infos[0].chrom,
                                 block_start, block_end, block_end - block_start + 1,
                                 stats_ref_block.n_carrier_samples,
                                 _format_float(stats_ref_block.hap_frequency, 6)]
            if stats_nipt_block is None:
                row.extend(["NA", "NA"])
            else:
                row.extend([stats_nipt_block.n_carrier_samples,
                            _format_float(stats_nipt_block.hap_frequency, 6)])
            for pop in SUPER_POP_ORDER:
                values = []
                for info in block_infos:
                    pair = kgp_counts.get(pop, {}).get(info.key)
                    if pair is not None and pair[1] > 0:
                        values.append(pair[0] / pair[1])
                row.append(_format_float(float(np.mean(values)), 6) if values else "NA")
            block_summary_rows.append(row)
            block_tag_tables.append((block_id, block_infos, block_r2))
            block_ids.append(block_id)
            ref_block_haps.append(block_hap_ref)
            nipt_block_haps.append(block_hap_nipt)
            nipt_block_available.append(n_found_block > 0)
            log(f"{block_id}: {len(block_infos)} tag variants, "
                f"{block_infos[0].chrom}:{block_start:,}-{block_end:,} "
                f"({block_end - block_start + 1:,} bp); reference "
                f"{stats_ref_block.n_carrier_samples:,} carrier samples.")

        partial = [(block_id, found, total) for block_id, found, total in block_nipt_coverage if found < total]
        if partial:
            # A block scored on fewer NIPT tags keeps the full-length denominator, so
            # its carrier frequency silently becomes conservative; say so explicitly.
            warn("NIPT tag coverage by block: "
                 + "; ".join(f"{block_id} {found}/{total}"
                             for block_id, found, total in partial)
                 + "; absent tag rows contribute a zero dosage, so these NIPT carrier "
                   "frequencies are conservative (NA when no tag is found).")

    write_tag_table(tag_table, tag_infos, tag_r2, nipt_cohort.variants, 
                    kgp_counts, pop_columns,
                    vep_annotations)
    write_fst_table(fst_table, fst_rows, include_block_id=args.all_blocks)

    if args.all_blocks:
        block_summary_table = Path(f"{out_prefix}.all_haplotype_blocks.tsv")
        block_tag_table = Path(f"{out_prefix}.all_haplotype_tag_variants.tsv")
        write_block_summary(block_summary_table, block_summary_rows)
        write_block_tag_table(block_tag_table, block_tag_tables, nipt_cohort.variants,
                              kgp_counts, pop_columns, vep_annotations)
        log(f"Wrote {block_summary_table} ({len(block_summary_rows)} block(s))")
        log(f"Wrote {block_tag_table}")
        if not args.no_sample_matrices:
            write_block_sample_matrices(
                out_prefix, block_ids, ref_cohort, ref_block_haps,
                block_nipt_cohort, nipt_block_haps, nipt_block_available,
                args.ambiguous_gt_policy)

    log(f"Wrote {tag_table}")
    log(f"Wrote {fst_table}")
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