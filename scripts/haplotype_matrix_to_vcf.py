#!/usr/bin/env python3
"""Convert sample x haplotype-block matrices into SAIGE-ready pseudo-variant VCFs.

Inputs
------

--dosage-tsv / --gt-tsv (at least one)
    The sample-level matrices written by analyze_haplotype_region.py:
    row 1 is ``sample_id`` followed by bare ``block_id`` column names, and
    every later row is one sample. Values are dosage sums in [0.0, 2.0] for
    --dosage-tsv and copy counts in {0, 1, 2} for --gt-tsv; NA, NaN and empty
    cells mean missing and never become zero. Sample ids are kept verbatim and
    in file order (no trimming, numeric coercion or row reordering); duplicate,
    empty or whitespace-containing sample ids are rejected. Block columns are
    matched to --blocks-tsv by exact block_id, never by column position.

--blocks-tsv
    The ``*.all_haplotype_blocks.tsv`` table of analyze_haplotype_region.py.
    Each matrix block must have a row there (chrom, start, end, span_bp and
    n_tags are read from it); a block id absent from the table is an error,
    never silently dropped.

What is written
---------------

When both --gt-tsv and --dosage-tsv are given, the two matrices are merged
into ONE VCF with FORMAT=GT:DS (the imputation-VCF convention): GT carries
the hard-called copy count and DS the dosage, and each field keeps its own
missing values (./. or .). The merged file works with either --vcfField=GT
or --vcfField=DS in SAIGE. Merging requires the two matrices to list exactly
the same sample ids in the same order (otherwise the run fails); the record
set is the union of the two block sets, and a block absent from one matrix
(or dropped there by --drop-zero-or-na-blocks) gets that field written as
missing for every sample. INFO AC/AN/AF in the merged file are computed
from GT only (AC is an Integer).

With a single matrix the output keeps FORMAT=GT (--gt-tsv: 0 -> 0/0,
1 -> 0/1, 2 -> 1/1, missing -> ./.) or FORMAT=DS only (--dosage-tsv: six
decimals, missing -> '.'), so no pseudo-genotype is invented from a dosage.

Every record uses the virtual alleles REF=N, ALT=<HAPBLOCK>, QUAL='.',
FILTER=PASS, ID=block_id and INFO carrying BLOCK_ID/END/SPAN_BP/N_TAGS/
AC/AN/AF. AC is the sum of the non-missing values (integer ALT copies for
gt, summed dosage for a dosage-only VCF), AN is twice the number of
non-missing samples and AF is AC/AN ('.' when AN is 0). The symbolic ALT
allele marks every record as a non-SNP pseudo-variant, so it can never be
mistaken for a real SNP even when the block coordinate overlaps one. POS is
the block's start (--pos-mode start) or (start + end) // 2 (--pos-mode mid);
when two blocks share a chrom:pos, later blocks are moved by +1 until the
position is free. Records are written in chromosome order (natural order, so
chr2 precedes chr10) and ascending POS, so the file is sorted for tabix/SAIGE.

--out-prefix names the outputs. Its trailing .vcf, .vcf.gz or .bcf (if any)
is taken as the requested format and stripped before the kind tag (.gt_ds
for the merged VCF, otherwise .dosage or .gt) is appended:

    plain prefix or .vcf     <base>.<kind>.vcf.gz + .tbi
    .vcf.gz                  <base>.<kind>.vcf.gz + .tbi
    .bcf                     <base>.<kind>.bcf + .csi

The plain text VCF is only an intermediate and is always removed after
compression.

The bgzip compression, tabix index, BCF conversion and BCF index are done with
pysam. --cohort is recorded in the VCF header (##cohort=...) and in the logs.

With --drop-zero-or-na-blocks, a block is dropped from the current matrix when
its non-missing sample count is below --min-non-na (default 1) or the sum of
its non-missing values is below --min-carrier-sum (default 1; for gt the total
ALT copy count, for dosage the summed dosage).

Example
-------

python3 haplotype_matrix_to_vcf.py \\
  --gt-tsv run.nipt.all_haplotype_blocks.gt.tsv \\
  --dosage-tsv run.nipt.all_haplotype_blocks.dosage.tsv \\
  --blocks-tsv run.all_haplotype_blocks.tsv \\
  --cohort NIPT \\
  -o out/nipt_haplotype

Logs go to stderr and stdout stays free for piping.
"""

import argparse
import csv
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pysam
import pysam.bcftools

MISSING_TOKENS = ("", "NA", "NaN", "nan", ".")
REQUIRED_BLOCK_COLUMNS = ("block_id", "chrom", "start", "end", "span_bp",
                          "n_tags")
DOSAGE_DECIMALS = 6
SAMPLE_CHUNK_ROWS = 4096
GT_TEXT = np.array(["0/0", "0/1", "1/1", "./."], dtype="U3")

PSEUDO_REF = "N"
PSEUDO_ALT = "<HAPBLOCK>"
ALT_HEADER = ('##ALT=<ID=HAPBLOCK,Description="Haplotype-block pseudo-variant allele">')
INFO_HEADER = (
    '##INFO=<ID=BLOCK_ID,Number=1,Type=String,Description="Haplotype block identifier">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the haplotype block">',
    '##INFO=<ID=SPAN_BP,Number=1,Type=Integer,Description="Haplotype block span in bp">',
    '##INFO=<ID=N_TAGS,Number=1,Type=Integer,Description="Number of tag variants in block">',
)
ALLELE_INFO_HEADER = {
    "gt": (
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count in called genotypes">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency = AC/AN">',
    ),
    "dosage": (
        '##INFO=<ID=AC,Number=A,Type=Float,Description="Summed alternate allele dosage in called genotypes">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency = AC/AN">',
    ),
}
FORMAT_HEADER = {
    "gt": ('##FORMAT=<ID=GT,Number=1,Type=String,Description="Diploid '
           'pseudo-genotype representing 0/1/2 haplotype copies">'),
    "dosage": ('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Haplotype '
               'dosage sum across two chromosomes [0.0, 2.0]">'),
}


def log(message: str) -> None:
    print(f"[INFO] {message}", file=sys.stderr, flush=True)


def fail(message: str) -> None:
    """Stop the run with an actionable message (exit status 1)."""
    raise SystemExit(f"[ERROR] {message}")


@dataclass(frozen=True)
class BlockInfo:
    block_id: str
    chrom: str
    start: int
    end: int
    span_bp: int
    n_tags: int


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert sample x haplotype-block dosage/gt matrices into "
                    "sorted, indexed pseudo-variant VCF/BCF files for SAIGE.",
        epilog="With both matrices the merged GT:DS VCF works with either "
               "--vcfField=GT or --vcfField=DS; a single-matrix VCF uses its "
               "own field. Missing values stay missing (./. or .), never 0.",
    )
    parser.add_argument(
        "--dosage-tsv", default=None,
        help="Sample x block dosage matrix (sample_id + block_id columns, "
             "values in [0.0, 2.0] or NA).")
    parser.add_argument(
        "--gt-tsv", default=None,
        help="Sample x block copy-count matrix (sample_id + block_id columns, "
             "values 0/1/2 or NA).")
    parser.add_argument(
        "--blocks-tsv", required=True,
        help="*.all_haplotype_blocks.tsv table of analyze_haplotype_region.py.")
    parser.add_argument(
        "--cohort", default="AUTO",
        help="Cohort label recorded in the VCF header and logs (default: AUTO).")
    parser.add_argument(
        "--drop-zero-or-na-blocks", action="store_true",
        help="Drop blocks whose non-NA sample count or summed values fall "
             "below --min-non-na / --min-carrier-sum.")
    parser.add_argument(
        "--min-non-na", type=int, default=1,
        help="Minimum number of non-NA samples for a kept block (default: 1).")
    parser.add_argument(
        "--min-carrier-sum", type=float, default=1.0,
        help="Minimum sum of non-NA values for a kept block (default: 1; "
             "total ALT copies for gt, summed dosage for dosage).")
    parser.add_argument(
        "--pos-mode", choices=("start", "mid"), default="start",
        help="Pseudo-variant POS: block start (default) or (start + end) // 2.")
    parser.add_argument(
        "-o", "--out-prefix", required=True,
        help="Output prefix; a trailing .vcf.gz or .bcf selects the compressed "
             "output format.")
    return parser.parse_args(argv)


def _clean(value: object) -> str:
    if value is None:
        return ""

    return str(value).strip()


def _parse_int(value: object, label: str, block_id: str) -> int:
    text = _clean(value)
    try:
        number = float(text)
    except (TypeError, ValueError):
        fail(f"blocks-tsv {block_id}: {label} is not a number ({text!r}).")

    if not np.isfinite(number) or number != int(number):
        fail(f"blocks-tsv {block_id}: {label} is not an integer ({text!r}).")
    return int(number)


def read_blocks(path: Path) -> Dict[str, BlockInfo]:
    """Parse the block summary into {block_id: BlockInfo}."""
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            fields = handle.readline().rstrip("\r\n").split("\t")
            expected_fields = len(fields)
            for line_number, line in enumerate(handle, start=2):
                if line.isspace():
                    continue
                
                count = line.count("\t") + 1
                if count != expected_fields:
                    fail(f"{path} line {line_number} has {count} field(s); "
                         f"the header has {expected_fields}.")
                    
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, index_col=False,
                            encoding="utf-8-sig", quoting=csv.QUOTE_NONE)
        
    except (OSError, UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
        fail(f"{path} could not be read as a TSV ({error}).")

    missing = [name for name in REQUIRED_BLOCK_COLUMNS if name not in frame.columns]
    if missing:
        fail(f"{path} has no column(s) {', '.join(missing)}.")

    blocks: Dict[str, BlockInfo] = {}
    for row in frame.to_dict("records"):
        block_id = _clean(row.get("block_id"))
        if not block_id:
            fail(f"{path} has a row without a block_id.")
            
        if any(char.isspace() or char in ";=," for char in block_id):
            fail(f"{path} block_id {block_id!r} contains whitespace or a VCF delimiter (';', '=' or ',').")
        
        if block_id in blocks:
            fail(f"{path} lists block_id {block_id} more than once.")

        chrom = _clean(row.get("chrom"))
        if not chrom:
            fail(f"{path} block {block_id} has no chrom.")
            
        if any(char.isspace() or char in ',<>=";' for char in chrom):
            fail(f"{path} block {block_id} chrom {chrom!r} contains "
                 f"whitespace or a VCF delimiter.")
            
        start = _parse_int(row.get("start"), "start", block_id)
        end = _parse_int(row.get("end"), "end", block_id)
        span_bp = _parse_int(row.get("span_bp"), "span_bp", block_id)
        n_tags = _parse_int(row.get("n_tags"), "n_tags", block_id)
        
        if start < 1 or end < start:
            fail(f"{path} block {block_id} has an invalid interval {chrom}:{start}-{end}.")
        if span_bp < 0 or n_tags < 0:
            fail(f"{path} block {block_id} has a negative span_bp or n_tags.")

        blocks[block_id] = BlockInfo(block_id, chrom, start, end, span_bp, n_tags)

    if not blocks:
        fail(f"{path} lists no blocks.")
        
    return blocks


def read_matrix(
    path: Path, 
    kind: str, 
    blocks: Dict[str, BlockInfo]
) -> Tuple[pd.DataFrame, np.ndarray, List[str]]:
    """Read and validate one sample x block matrix."""
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            header_line = handle.readline()
            fields = header_line.rstrip("\r\n").split("\t")
            if not fields or fields[0] != "sample_id":
                fail(f"{path} must start with a sample_id column; its header "
                     f"starts with {fields[0] if fields else ''!r}.")
                
            block_ids = fields[1:]
            if not block_ids:
                fail(f"{path} has no block columns after sample_id.")

            seen = {"sample_id"}
            duplicates = []
            for block_id in block_ids:
                if block_id in seen and block_id not in duplicates:
                    duplicates.append(block_id)    
                seen.add(block_id)
                
            if duplicates:
                fail(f"{path} names block column(s) more than once: {', '.join(duplicates)}.")

            missing_blocks = [block_id for block_id in block_ids if block_id not in blocks]
            if missing_blocks:
                fail(f"{path} has block_id(s) absent from --blocks-tsv: "
                     f"{', '.join(missing_blocks)}.")

            # Catch truncated or padded rows before pandas can shift fields
            # under the wrong header column or fill them with NaN.
            expected_fields = len(fields)
            for line_number, line in enumerate(handle, start=2):
                if line.isspace():
                    continue
                
                count = line.count("\t") + 1
                if count != expected_fields:
                    fail(f"{path} line {line_number} has {count} field(s); "
                         f"the header has {expected_fields}.")
                    
    except (OSError, UnicodeDecodeError) as error:
        fail(f"{path} could not be read ({error}).")

    dtype = {"sample_id": str}
    dtype.update({block_id: "float64" for block_id in block_ids})
    na_values = {block_id: list(MISSING_TOKENS) for block_id in block_ids}
    try:
        frame = pd.read_csv(path, sep="\t", dtype=dtype, na_values=na_values,
                            keep_default_na=False, index_col=False,
                            encoding="utf-8-sig", quoting=csv.QUOTE_NONE)
    except (OSError, ValueError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
        fail(f"{path} could not be read as a {kind} matrix ({error}).")

    if len(frame) == 0:
        fail(f"{path} has no sample rows.")
    if list(frame.columns) != ["sample_id"] + block_ids:
        fail(f"{path} columns do not match its header line.")

    samples = frame["sample_id"].astype(str).to_numpy()
    blank = [index for index, value in enumerate(samples) if not value.strip()]
    if blank:
        fail(f"{path} has an empty sample_id at data row(s) "
             f"{', '.join(str(index + 2) for index in blank[:5])}.")
        
    whitespace_samples = [value for value in samples if any(char.isspace() for char in value)]
    if whitespace_samples:
        fail(f"{path} has sample_id(s) containing whitespace: "
             f"{', '.join(repr(value) for value in whitespace_samples[:5])}.")
        
    sample_series = pd.Series(samples)
    duplicated = sample_series[sample_series.duplicated(keep=False)]
    if len(duplicated):
        duplicate_samples = sorted(duplicated.unique().tolist())
        fail(f"{path} has duplicate sample_id(s): "
             f"{', '.join(duplicate_samples[:5])}.")

    for block_id in block_ids:
        values = frame[block_id].to_numpy(dtype=np.float64, copy=False)
        if np.isinf(values).any():
            fail(f"{path} block {block_id} has infinite value(s).")
            
        valid = ~np.isnan(values)
        if not valid.any():
            continue
        
        finite = values[valid]
        if kind == "dosage":
            bad = (finite < 0.0) | (finite > 2.0)
            if bad.any():
                fail(f"{path} block {block_id} has dosage value(s) outside "
                     f"[0.0, 2.0] (min {finite.min():.6g}, max "
                     f"{finite.max():.6g}).")
        else:
            if not np.isin(finite, (0.0, 1.0, 2.0)).all():
                fail(f"{path} block {block_id} has non-integer or out-of-range "
                     f"copy count(s); allowed are 0, 1, 2 or missing.")

    return frame, samples, block_ids


def select_blocks(frame: pd.DataFrame, block_ids: Sequence[str],
                  drop_zero_or_na: bool, min_non_na: int,
                  min_carrier_sum: float) -> Tuple[List[str], List[str]]:
    """Keep every block, or drop those below the configured thresholds."""
    if not drop_zero_or_na:
        return list(block_ids), []

    kept: List[str] = []
    dropped: List[str] = []
    for block_id in block_ids:
        values = frame[block_id].to_numpy(dtype=np.float64, copy=False)
        valid = ~np.isnan(values)
        non_na = int(valid.sum())
        carrier_sum = float(values[valid].sum()) if non_na else 0.0
        if non_na < min_non_na or carrier_sum < min_carrier_sum:
            dropped.append(block_id)
        else:
            kept.append(block_id)
            
    return kept, dropped


def _natural_key(text: str) -> Tuple[Tuple[int, object], ...]:
    parts = re.split(r"(\d+)", text.lower())
    return tuple((0, int(part)) if part.isdigit() else (1, part) for part in parts if part)


def build_records(block_ids: Sequence[str], blocks: Dict[str, BlockInfo],
                  pos_mode: str
                  ) -> Tuple[List[Tuple[BlockInfo, int]], List[str]]:
    """Place each block, shift duplicate positions and sort for indexing."""
    used = defaultdict(set)
    placed: List[Tuple[BlockInfo, int]] = []
    for block_id in block_ids:
        info = blocks[block_id]
        if pos_mode == "mid":
            pos = (info.start + info.end) // 2
        else:
            pos = info.start
            
        while pos in used[info.chrom]:
            pos += 1
            
        used[info.chrom].add(pos)
        placed.append((info, pos))

    chrom_order = sorted({info.chrom for info, _ in placed}, key=_natural_key)
    rank = {chrom: index for index, chrom in enumerate(chrom_order)}
    records = sorted(placed, key=lambda item: (rank[item[0].chrom], item[1]))
    return records, chrom_order


def _gt_text(values: np.ndarray) -> np.ndarray:
    """Map copy counts to GT strings; missing stays ./. (never 0/0)."""
    codes = np.full(values.shape[0], 3, dtype=np.int8)
    valid = ~np.isnan(values)
    codes[valid] = values[valid].astype(np.int8)
    return GT_TEXT[codes]


def _ds_text(values: np.ndarray) -> np.ndarray:
    """Format dosages with six decimals; missing stays '.' (never 0)."""
    missing = np.isnan(values)
    values = np.where(values == 0.0, 0.0, values)
    text = np.char.mod(f"%.{DOSAGE_DECIMALS}f", values)
    if missing.any():
        text[missing] = "."
    return text


def _write_sample_fields(handle, values: np.ndarray, kind: str) -> None:
    """Append the tab-prefixed sample columns of one record in chunks."""
    text = _gt_text(values) if kind == "gt" else _ds_text(values)
    for start in range(0, text.shape[0], SAMPLE_CHUNK_ROWS):
        chunk = text[start:start + SAMPLE_CHUNK_ROWS]
        handle.write("\t" + "\t".join(chunk.tolist()))


def _format_info_float(value: float) -> str:
    text = f"{value:.10g}"
    return "0" if text == "-0" else text


def summarize_alleles(values: np.ndarray, kind: str) -> Tuple[str, int, str]:
    """Return formatted (AC, AN, AF) for one block's non-missing values."""
    valid = ~np.isnan(values)
    n_called = int(valid.sum())
    an = 2 * n_called
    ac = float(values[valid].sum()) if n_called else 0.0
    if kind == "gt":
        ac_text = str(int(round(ac)))
    else:
        ac_text = _format_info_float(ac)
    af_text = "." if an == 0 else _format_info_float(ac / an)
    return ac_text, an, af_text


def write_vcf(
    path: Path, 
    kind: str, 
    samples: np.ndarray,
    records: Sequence[Tuple[BlockInfo, int]], 
    frame: pd.DataFrame,
    chrom_order: Sequence[str], 
    cohort: str
) -> None:
    header = ["##fileformat=VCFv4.2",
              "##source=haplotype_matrix_to_vcf.py",
              f"##cohort={cohort}"]
    header.extend(f"##contig=<ID={chrom}>" for chrom in chrom_order)
    header.append(ALT_HEADER)
    header.extend(INFO_HEADER)
    header.extend(ALLELE_INFO_HEADER[kind])
    header.append(FORMAT_HEADER[kind])

    with path.open("w", encoding="utf-8", newline="") as handle:
        for line in header:
            handle.write(line + "\n")
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
        handle.write("\t" + "\t".join(samples.tolist()) + "\n")

        for info, pos in records:
            end = max(info.end, pos)
            values = frame[info.block_id].to_numpy(dtype=np.float64, copy=False)
            ac_text, an, af_text = summarize_alleles(values, kind)
            fixed = "\t".join([
                info.chrom, str(pos), info.block_id, PSEUDO_REF, PSEUDO_ALT, ".", "PASS",
                f"BLOCK_ID={info.block_id};END={end};"
                f"SPAN_BP={info.span_bp};N_TAGS={info.n_tags};"
                f"AC={ac_text};AN={an};AF={af_text}",
                "GT" if kind == "gt" else "DS",
            ])
            handle.write(fixed)
            _write_sample_fields(handle, values, kind)
            handle.write("\n")


def _block_values(frame: pd.DataFrame, block_id: str, n_samples: int,
                  kept: Optional[set] = None) -> np.ndarray:
    """Return a kept block column, or all-missing when absent or dropped."""
    if block_id in frame.columns and (kept is None or block_id in kept):
        return frame[block_id].to_numpy(dtype=np.float64, copy=False)
    return np.full(n_samples, np.nan)


def write_merged_vcf(
    path: Path,
    samples: np.ndarray,
    records: Sequence[Tuple[BlockInfo, int]],
    gt_frame: pd.DataFrame,
    ds_frame: pd.DataFrame,
    chrom_order: Sequence[str],
    cohort: str,
    gt_kept: Optional[set] = None,
    ds_kept: Optional[set] = None
) -> None:
    """Write one GT:DS VCF covering the union of both matrices' blocks."""
    header = ["##fileformat=VCFv4.2",
              "##source=haplotype_matrix_to_vcf.py",
              f"##cohort={cohort}"]
    header.extend(f"##contig=<ID={chrom}>" for chrom in chrom_order)
    header.append(ALT_HEADER)
    header.extend(INFO_HEADER)
    header.extend(ALLELE_INFO_HEADER["gt"])
    header.append(FORMAT_HEADER["gt"])
    header.append(FORMAT_HEADER["dosage"])

    n_samples = len(samples)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for line in header:
            handle.write(line + "\n")
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
        handle.write("\t" + "\t".join(samples.tolist()) + "\n")

        for info, pos in records:
            end = max(info.end, pos)
            gt_values = _block_values(gt_frame, info.block_id, n_samples, gt_kept)
            ds_values = _block_values(ds_frame, info.block_id, n_samples, ds_kept)
            ac_text, an, af_text = summarize_alleles(gt_values, "gt")
            fixed = "\t".join([
                info.chrom, str(pos), info.block_id, PSEUDO_REF, PSEUDO_ALT, ".", "PASS",
                f"BLOCK_ID={info.block_id};END={end};"
                f"SPAN_BP={info.span_bp};N_TAGS={info.n_tags};"
                f"AC={ac_text};AN={an};AF={af_text}",
                "GT:DS",
            ])
            handle.write(fixed)
            combined = np.char.add(np.char.add(_gt_text(gt_values), ":"), _ds_text(ds_values))
            for start in range(0, n_samples, SAMPLE_CHUNK_ROWS):
                chunk = combined[start:start + SAMPLE_CHUNK_ROWS]
                handle.write("\t" + "\t".join(chunk.tolist()))
            handle.write("\n")


def split_out_prefix(raw: str) -> Tuple[str, str]:
    """Strip a trailing output suffix and return (base, format mode)."""
    text = str(raw)
    lower = text.lower()
    if lower.endswith(".vcf.gz"):
        return text[:-7], "vcf.gz"
    if lower.endswith(".bcf"):
        return text[:-4], "bcf"
    if lower.endswith(".vcf"):
        return text[:-4], "vcf"
    return text, "default"


def compress_and_index(vcf_path: Path, core: Path, mode: str) -> List[Path]:
    """Compress/index the plain VCF according to the requested suffix."""
    if mode == "bcf":
        bcf_path = Path(f"{core}.bcf")
        try:
            pysam.bcftools.view("-Ob", "-o", str(bcf_path), str(vcf_path),
                                catch_stdout=False)
            pysam.bcftools.index("-f", str(bcf_path))
        except Exception as error:
            fail(f"could not convert/index {bcf_path} with pysam bcftools "
                 f"({error}); the plain VCF is kept at {vcf_path}.")
            
        index_path = Path(f"{bcf_path}.csi")
        if not bcf_path.is_file() or not index_path.is_file():
            fail(f"BCF conversion did not produce {bcf_path} and {index_path}.")
            
        vcf_path.unlink(missing_ok=True)
        return [bcf_path, index_path]

    gz_path = Path(f"{core}.vcf.gz")
    index_path = Path(f"{gz_path}.tbi")
    try:
        pysam.tabix_compress(str(vcf_path), str(gz_path), force=True)
        pysam.tabix_index(str(gz_path), preset="vcf", force=True)
    except Exception as error:
        fail(f"could not bgzip/index {gz_path} with pysam ({error}); the "
             f"plain VCF is kept at {vcf_path}.")
        
    if not gz_path.is_file() or not index_path.is_file():
        fail(f"bgzip/tabix did not produce {gz_path} and {index_path}.")
        
    vcf_path.unlink(missing_ok=True)
    return [gz_path, index_path]


def convert_matrix(kind: str, matrix_path: Path, blocks: Dict[str, BlockInfo],
                   args: argparse.Namespace, base: str, mode: str,
                   cohort: str) -> None:
    frame, samples, block_ids = read_matrix(matrix_path, kind, blocks)
    kept, dropped = select_blocks(frame, block_ids, args.drop_zero_or_na_blocks, 
                                  args.min_non_na, args.min_carrier_sum)
    records, chrom_order = build_records(kept, blocks, args.pos_mode)

    core = Path(f"{base}.{kind}")
    vcf_path = Path(f"{core}.vcf")
    write_vcf(vcf_path, kind, samples, records, frame, chrom_order, cohort)
    outputs = compress_and_index(vcf_path, core, mode)

    log(f"{kind}: converted {len(records)} block(s) x {len(samples)} "
        f"sample(s) (cohort {cohort}).")
    
    if dropped:
        log(f"{kind}: dropped {len(dropped)} block(s): {', '.join(dropped)}")
        
    log(f"{kind}: wrote " + ", ".join(str(path) for path in outputs))


def convert_merged(gt_path: Path, dosage_path: Path,
                   blocks: Dict[str, BlockInfo], args: argparse.Namespace,
                   base: str, mode: str, cohort: str) -> None:
    """Merge both matrices into one GT:DS VCF over the union of blocks."""
    gt_frame, gt_samples, gt_block_ids = read_matrix(gt_path, "gt", blocks)
    ds_frame, ds_samples, ds_block_ids = read_matrix(dosage_path, "dosage", blocks)
    if list(gt_samples) != list(ds_samples):
        fail(f"{gt_path} and {dosage_path} must list the same sample ids in "
             f"the same order to merge into one GT:DS VCF "
             f"({len(gt_samples)} vs {len(ds_samples)} sample(s)).")

    gt_kept, gt_dropped = select_blocks(gt_frame, gt_block_ids,
                                        args.drop_zero_or_na_blocks,
                                        args.min_non_na, args.min_carrier_sum)
    ds_kept, ds_dropped = select_blocks(ds_frame, ds_block_ids,
                                        args.drop_zero_or_na_blocks,
                                        args.min_non_na, args.min_carrier_sum)
    gt_set = set(gt_kept)
    union = list(gt_kept) + [block_id for block_id in ds_kept
                             if block_id not in gt_set]
    records, chrom_order = build_records(union, blocks, args.pos_mode)

    core = Path(f"{base}.gt_ds")
    vcf_path = Path(f"{core}.vcf")
    write_merged_vcf(vcf_path, gt_samples, records, gt_frame, ds_frame,
                     chrom_order, cohort, set(gt_kept), set(ds_kept))
    outputs = compress_and_index(vcf_path, core, mode)

    log(f"merged: converted {len(records)} block(s) x {len(gt_samples)} sample(s) (cohort {cohort}).")
    if gt_dropped:
        log(f"merged: gt dropped {len(gt_dropped)} block(s): {', '.join(gt_dropped)}")
    if ds_dropped:
        log(f"merged: dosage dropped {len(ds_dropped)} block(s): {', '.join(ds_dropped)}")
    log("merged: wrote " + ", ".join(str(path) for path in outputs))


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    if not args.dosage_tsv and not args.gt_tsv:
        fail("at least one of --dosage-tsv and --gt-tsv is required.")
    if args.min_non_na < 0:
        fail("--min-non-na must be non-negative.")
    if not np.isfinite(args.min_carrier_sum) or args.min_carrier_sum < 0:
        fail("--min-carrier-sum must be a finite non-negative number.")
    if not str(args.out_prefix).strip():
        fail("--out-prefix must not be empty.")

    cohort = args.cohort.strip()
    if not cohort or any(char in cohort for char in "\t\r\n"):
        fail("--cohort must be a non-empty single-line label.")

    blocks = read_blocks(Path(args.blocks_tsv))
    base, mode = split_out_prefix(args.out_prefix)
    if not base.strip():
        fail(f"--out-prefix {args.out_prefix!r} leaves an empty base name.")

    Path(base).parent.mkdir(parents=True, exist_ok=True)

    if args.gt_tsv and args.dosage_tsv:
        convert_merged(Path(args.gt_tsv), Path(args.dosage_tsv), blocks, args, base, mode, cohort)
    else:
        for kind, raw_path in (("dosage", args.dosage_tsv), ("gt", args.gt_tsv)):
            if raw_path:
                convert_matrix(kind, Path(raw_path), blocks, args, base, mode, cohort)
    return 0


if __name__ == "__main__":
    sys.exit(main())
