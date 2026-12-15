#!/usr/bin/env python3
"""One wide table per haplotype block: archaic ALT sharing, block carriers,
GTEx v11 cis-eQTLs and a first-pass archaic label.

Inputs
------

--archaic-pattern
    One or more glob patterns, directories or files naming the per-block
    summaries check_archaic_match.py writes with --group-col/--summary-out:

        Archaic  Total_Variants  Covered_Variants  ALT_Shared  Match_Pct

    The block id is read from the file name, never from a column, because the
    same summary may be written without one. The regular expression below is
    anchored at the end and matches through any number of dotted fields, so
    both names give Block_01:

        bigcsII.pten_tag_archaic_match.Block_01.summary.txt
        run2.2026-12-14.bigcsII.pten_tag_archaic_match.Block_01.summary.txt

    A --summary-out file that does carry a leading block_id column is read by
    column name regardless of its position, and its value is checked against
    the name.

--blocks-tsv
    The *.all_haplotype_blocks.tsv table of analyze_haplotype_region.py:
    block_id  n_tags  chrom  start  end  span_bp  ref_carriers  ref_hap_freq
    nipt_carriers  nipt_hap_freq  af_EAS  af_SAS  af_EUR  af_AMR  af_AFR

--eqtl-tsv
    Optional output of query_gtex_eqtl.py. Its significant pairs are folded
    into four per-block columns: v11_eqtl_rows (pairs), v11_eqtl_tissues
    (distinct tissues), v11_min_p (the smallest pValue as the file spells it,
    so it stays in scientific notation) and v11_eqtl_genes (distinct symbols,
    smallest p first, joined by ';'). A block without a pair gets 0, 0, NA, NA.

What is written
---------------

One row per block id found among the summaries. Each archaic sample seen gets
two adjacent columns: <name>_pct keeps the summary's Match_Pct string with its
raw counts appended as Match_Pct(ALT_Shared/Covered_Variants) ('97.96%(144/147)',
'NA(0/0)' when nothing was covered, NA when the sample is absent from the
summary), and <name>_ratio is the computed ALT_Shared/Covered_Variants
proportion as a four-decimal number ('0.9796', '0' when nothing was covered,
NA when the sample is absent from the summary).
The samples keep the order in which the summaries first name them.

archaic_class is a coarse, purely objective filter, applied in this order:

    Uncovered_in_Archaic      no archaic genome covers a single tag
    Shared_with_Ust_Ishim     Ust_Ishim shares >= 50% of its covered tags
    Neanderthal_like          a Neanderthal (Vindija/Chagyrskaya/Altai)
                              shares >= 80% and Ust_Ishim none
    Denisovan_like            Denisova shares >= 50%, every Neanderthal
                              shares < 20% and Ust_Ishim none
    No_clear_archaic_match    everything else

The label says what the ALT-sharing numbers look like, not what happened:
Match_Pct is sharing among callable loci, not an introgression estimate.

--sort-by block_num orders by the integer in Block_<n>; --sort-by start orders
by the genomic start (blocks absent from --blocks-tsv last).

Example
-------

python3 merge_archaic_block_report.py \
  --archaic-pattern 'haplotype_pad4Mb/bigcsII.pten_tag_archaic_match.*.summary.txt' \
  --blocks-tsv haplotype_pad4Mb/bigcsII.all_haplotype_blocks.tsv \
  --eqtl-tsv haplotype_pad4Mb/bigcsII.gtex_v11_eqtl.tsv \
  -o haplotype_pad4Mb/bigcsII.archaic_block_report.tsv

Requires pandas (pip install pandas); every other import is the standard
library. The run's summary goes to stderr, so stdout stays free for piping.
"""

import argparse
import glob
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

try:
    import pandas as pd
except ImportError:                                   # pragma: no cover
    raise SystemExit("[ERROR] this script needs pandas (pip install pandas)")

NA = "NA"

# The block id of a summary file name: any number of dotted fields, then
# .Block_<n>.summary.txt. Anchored so that a directory named Block_01 cannot
# be mistaken for it.
BLOCK_PATTERN = re.compile(r"\.(Block_\d+)\.summary\.txt$")

SUMMARY_COLUMNS = ("Archaic", "Total_Variants", "Covered_Variants",
                   "ALT_Shared", "Match_Pct")
BLOCK_COLUMNS = ("block_id", "n_tags", "chrom", "start", "end", "span_bp",
                 "ref_carriers", "ref_hap_freq", "nipt_carriers",
                 "nipt_hap_freq", "af_EAS", "af_SAS", "af_EUR", "af_AMR",
                 "af_AFR")
EQTL_COLUMNS = ("block_id", "eqtl_gene", "tissue", "pValue")

NEANDERTHALS = ("Vindija", "Chagyrskaya", "Altai")
UST_ISHIM = "Ust_Ishim"
DENISOVA = "Denisova"

LEAD_COLUMNS = ("block_id", "chrom", "start", "end", "region_hg38", "span_kb",
                "n_tags", "total_archaic_vars", "ref_carriers",
                "ref_hap_freq", "nipt_carriers", "nipt_hap_freq", "af_EAS",
                "af_SAS", "af_EUR", "af_AMR", "af_AFR")
TAIL_COLUMNS = ("v11_eqtl_rows", "v11_eqtl_tissues", "v11_min_p",
                "v11_eqtl_genes")


def log(message: str) -> None:
    print(f"[INFO] {message}", file=sys.stderr, flush=True)


def warn(message: str) -> None:
    print(f"[WARN] {message}", file=sys.stderr, flush=True)


def fail(message: str) -> None:
    """Stop the run with a message the reader can act on (exit status 1)."""
    raise SystemExit(f"[ERROR] {message}")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge the per-block archaic-match summaries, the block "
                    "carrier summary and optional GTEx v11 eQTLs into one "
                    "wide TSV, one row per haplotype block.",
        epilog="Match_Pct is ALT sharing among callable loci, not an "
               "introgression estimate; archaic_class is a coarse filter over "
               "those numbers, not a test.",
    )
    parser.add_argument(
        "--archaic-pattern",
        required=True,
        nargs="+",
        metavar="PATTERN",
        help=("Glob pattern(s), directory(ies) or file(s) naming the "
              "*.summary.txt files of check_archaic_match.py; the block id is "
              "read from each name as .Block_<n>.summary.txt."),
    )
    parser.add_argument(
        "--blocks-tsv",
        required=True,
        help="The *.all_haplotype_blocks.tsv table of analyze_haplotype_region.py.",
    )
    parser.add_argument(
        "--eqtl-tsv",
        default=None,
        help=("Optional GTEx v11 eQTL table of query_gtex_eqtl.py; its pairs "
              "become the four v11_* columns."),
    )
    parser.add_argument(
        "--sort-by",
        choices=("block_num", "start"),
        default="block_num",
        help="Order of the output rows: the integer in Block_<n> (default), "
             "or the genomic start.",
    )
    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Path of the merged TSV.",
    )
    return parser.parse_args(argv)


def _clean(value: object) -> str:
    if value is None:
        return ""

    return str(value).strip()


def _int(value: object) -> Optional[int]:
    """int of 144, 144.0 or '144'; None when the cell is not a count."""
    try:
        return int(float(_clean(value)))
    except (TypeError, ValueError, OverflowError):
        return None


def _float(value: object) -> Optional[float]:
    """The cell as a finite float; None for NA, nan and inf alike.

    A left join leaves a missing cell as nan, and 'nan' must not reach the
    output where the source file says NA.
    """
    try:
        number = float(_clean(value))
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #

def expand_paths(patterns: Sequence[str]) -> List[Path]:
    """Every summary file the patterns, directories and files name, once each.

    A token carrying a glob metacharacter is expanded; a directory is searched
    recursively for *.summary.txt; a plain path must be a file. The result is
    sorted so that a run over the same inputs reads them in the same order.
    """
    found, seen = [], set()
    for token in patterns:
        text = token.strip()
        if not text:
            continue
        
        path = Path(text).expanduser()
        if any(char in text for char in "*?["):
            candidates = [Path(match) for match in sorted(glob.glob(str(path), recursive=True))]
            if not candidates:
                warn(f"--archaic-pattern {text} matches no file.")
                
        elif path.is_dir():
            candidates = sorted(path.rglob("*.summary.txt"))
            if not candidates:
                warn(f"--archaic-pattern {path} holds no *.summary.txt file.")

        elif path.is_file():
            candidates = [path]
            
        else:
            candidates = []
            warn(f"--archaic-pattern {text} is neither a file, a directory "
                 f"nor a glob that matches one.")
            
        for candidate in candidates:
            if not candidate.is_file():
                continue
            
            key = candidate.resolve()
            if key in seen:
                continue
            
            seen.add(key)
            found.append(candidate)
    
    return found


def block_of(path: Path) -> str:
    """The block id a summary file name ends with, or a stop."""
    match = BLOCK_PATTERN.search(path.name)
    if match is None:
        fail(f"{path} does not end in .Block_<n>.summary.txt, so no block id "
             f"can be read from its name.")
        
    return match.group(1)


def read_table(path: Path, required: Sequence[str]) -> pd.DataFrame:
    """A TSV as strings, with its NA cells kept as the text 'NA'.

    dtype=str and keep_default_na=False are the point: a frequency of NA and a
    p-value of 1e-30 must reach the output exactly as the file spells them,
    instead of becoming a missing float and a re-formatted number.
    """
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, na_filter=False)
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
        fail(f"{path} could not be read as a TSV ({error}).")
        
    missing = [name for name in required if name not in frame.columns]
    if missing:
        fail(f"{path} has no column(s) {', '.join(missing)}; header: "
             f"{' '.join(str(name) for name in frame.columns)}")
    return frame


def read_archaic(paths: Sequence[Path]):
    """({block id: {sample: (covered, shared, pct)}}, totals, sample order).

    The samples are kept in first-seen order across all files, which is the
    order --archaic named them, so the output's columns follow the run.
    """
    samples_by_block: Dict[str, Dict[str, Tuple[int, int, str]]] = {}
    totals: Dict[str, Optional[int]] = {}
    order: List[str] = []
    samples_order: List[str] = []
    for path in sorted(paths):
        block = block_of(path)
        if block in samples_by_block:
            warn(f"{path} names {block}, which an earlier file already "
                 f"supplied; the first one is kept.")
            continue
        
        frame = read_table(path, SUMMARY_COLUMNS)
        order.append(block)

        stated = ""
        if "block_id" in frame.columns and len(frame):
            stated = _clean(frame["block_id"].iloc[0])
            
        if stated and stated != block:
            warn(f"{path} is named {block} but its block_id column says "
                 f"{stated}; the name is used.")

        total = None
        for value in frame["Total_Variants"]:
            parsed = _int(value)
            if parsed is None:
                continue
            
            if total is None:
                total = parsed
            
            elif parsed != total:
                warn(f"{path} states Total_Variants {total} and {parsed}; "
                     f"{total} is kept.")
                
        if total is None:
            warn(f"{path} states no readable Total_Variants; "
                 f"total_archaic_vars is written as {NA}.")
            
        totals[block] = total
        taken: Dict[str, Tuple[int, int, str]] = {}
        for record in frame.to_dict("records"):
            name = _clean(record.get("Archaic"))
            if not name:
                warn(f"{path} has a row without an Archaic name; row skipped.")
                continue
            
            if name in taken:
                warn(f"{path} names {name} twice for {block}; the first row is kept.")
                continue
            
            covered = _int(record.get("Covered_Variants"))
            shared = _int(record.get("ALT_Shared"))
            pct = _clean(record.get("Match_Pct")) or NA
            taken[name] = (0 if covered is None else covered, 0 if shared is None else shared, pct)
            if name not in samples_order:
                samples_order.append(name)
                
        samples_by_block[block] = taken
    return samples_by_block, totals, order, samples_order


def read_blocks(path: Path) -> pd.DataFrame:
    """The block summary, one row per block id, in string form."""
    frame = read_table(path, BLOCK_COLUMNS)
    frame = frame.assign(block_id=frame["block_id"].map(_clean))
    duplicated = frame["block_id"].duplicated()
    if duplicated.any():
        names = sorted(set(frame.loc[duplicated, "block_id"]))
        warn(f"{path} lists {', '.join(names)} more than once; the first row of each is kept.")
        frame = frame.loc[~duplicated]
        
    return frame


def aggregate_eqtl(path: Path) -> Dict[str, Dict[str, object]]:
    """{block id: {rows, tissues, min_p, genes}} from an eQTL table.

    The genes are ordered by their smallest p, not by the file's row order, so
    v11_eqtl_genes reads as a ranking; a gene repeated across tissues is named
    once, at the position of its first (smallest-p) pair.
    """
    frame = read_table(path, EQTL_COLUMNS)
    frame = frame.assign(block_id=frame["block_id"].map(_clean),
                         eqtl_gene=frame["eqtl_gene"].map(_clean),
                         tissue=frame["tissue"].map(_clean))
    
    aggregated: Dict[str, Dict[str, object]] = {}
    for block, group in frame.groupby("block_id", sort=False):
        if not block:
            warn(f"{path} has {len(group)} row(s) without a block_id; they are left out.")
            continue
        
        pairs: List[Tuple[float, int, str]] = []
        for index, record in enumerate(group.to_dict("records")):
            p_value = _float(record.get("pValue"))
            pairs.append((float("inf") if p_value is None else p_value, index,
                          _clean(record.get("eqtl_gene")), _clean(record.get("pValue"))))
            
        pairs.sort()
        genes: List[str] = []
        min_p = NA
        for rank, (_, _, gene, stated) in enumerate(pairs):
            if rank == 0:
                min_p = stated if _float(stated) is not None else NA
            if gene and gene not in genes:
                genes.append(gene)
                
        tissues = {name for name in group["tissue"] if name}
        aggregated[block] = {
            "v11_eqtl_rows": len(group),
            "v11_eqtl_tissues": len(tissues),
            "v11_min_p": min_p,
            "v11_eqtl_genes": ";".join(genes) if genes else NA
        }
        
    return aggregated


# --------------------------------------------------------------------------- #
# Derived columns
# --------------------------------------------------------------------------- #

def _pct(sample: Optional[Tuple[int, int, str]]) -> str:
    """Match_Pct with its ALT_Shared/Covered_Variants counts appended."""
    if sample is None:
        return NA
    
    return f"{sample[2]}({sample[1]}/{sample[0]})"


def _ratio(sample: Optional[Tuple[int, int, str]]) -> str:
    """ALT_Shared / Covered_Variants as a four-decimal proportion."""
    if sample is None:
        return NA
    
    covered, shared = sample[0], sample[1]
    return "0" if covered == 0 else f"{shared/covered:.4f}"


def _share(sample: Optional[Tuple[int, int, str]]) -> float:
    """ALT_Shared / Covered_Variants, 0.0 when nothing was covered."""
    if sample is None or sample[0] == 0:
        return 0.0
    
    return sample[1] / sample[0]


def classify(taken: Dict[str, Tuple[int, int, str]]) -> str:
    """The first-pass label of a block's ALT sharing (rules in the docstring)."""
    if not taken or all(sample[0] == 0 for sample in taken.values()):
        return "Uncovered_in_Archaic"
    
    ust = _share(taken.get(UST_ISHIM))
    neanderthal = max((_share(taken[name]) for name in NEANDERTHALS
                       if name in taken), default=0.0)
    
    denisovan = _share(taken.get(DENISOVA))
    
    if ust >= 0.50:
        return "Shared_with_Ust_Ishim"
    
    if neanderthal >= 0.80 and ust == 0.0:
        return "Neanderthal_like"
    
    if denisovan >= 0.50 and neanderthal < 0.20 and ust == 0.0:
        return "Denisovan_like"
    
    return "No_clear_archaic_match"


def _span_kb(value: object) -> str:
    span = _float(value)
    return NA if span is None else f"{span / 1000.0:.2f}"


def _region(chrom: str, start: str, end: str) -> str:
    if not chrom or _int(start) is None or _int(end) is None:
        return NA
    
    return f"{chrom}:{start}-{end}"


# --------------------------------------------------------------------------- #
# The report
# --------------------------------------------------------------------------- #

def build_report(samples_by_block, totals, order, samples_order,
                 blocks: pd.DataFrame, eqtl: Optional[Dict[str, dict]],
                 sort_by: str) -> Tuple[pd.DataFrame, int]:
    """The merged table, plus how many blocks --blocks-tsv could not name."""
    records = []
    for block in order:
        taken = samples_by_block[block]
        record: Dict[str, object] = {"block_id": block, "total_archaic_vars": totals[block]}
        for name in samples_order:
            record[f"{name}_pct"] = _pct(taken.get(name))
            record[f"{name}_ratio"] = _ratio(taken.get(name))
            
        record["archaic_class"] = classify(taken)
        records.append(record)
        
    frame = pd.DataFrame(records)

    merged = frame.merge(blocks, on="block_id", how="left")
    known = set(blocks["block_id"])
    unnamed = int((~frame["block_id"].isin(known)).sum())
    if unnamed:
        names = [name for name in frame["block_id"] if name not in known]
        warn(f"{unnamed} block(s) not in --blocks-tsv, their coordinates and "
             f"frequencies are {NA}: {', '.join(names)}")

    merged["span_kb"] = merged["span_bp"].map(_span_kb)
    merged["region_hg38"] = [
        _region(_clean(chrom), _clean(start), _clean(end))
        for chrom, start, end in zip(merged["chrom"], merged["start"], merged["end"])
    ]

    columns = list(LEAD_COLUMNS)
    for name in samples_order:
        columns.extend([f"{name}_pct", f"{name}_ratio"])
        
    columns.append("archaic_class")
    if eqtl is not None:
        defaults = {"v11_eqtl_rows": 0, "v11_eqtl_tissues": 0,
                    "v11_min_p": NA, "v11_eqtl_genes": NA}
        
        for name in TAIL_COLUMNS:
            merged[name] = [eqtl.get(block, {}).get(name, defaults[name]) for block in merged["block_id"]]

        columns.extend(TAIL_COLUMNS)

    if sort_by == "block_num":
        numbers = merged["block_id"].str.extract(r"Block_(\d+)", expand=False)
        merged["_rank"] = pd.to_numeric(numbers, errors="coerce").fillna(-1)
        merged = merged.sort_values(["_rank", "block_id"], kind="stable")
    else:
        merged["_rank"] = pd.to_numeric(merged["start"], errors="coerce")
        merged = merged.sort_values("_rank", kind="stable", na_position="last")
        
    merged = merged.drop(columns=["_rank"]).reset_index(drop=True)
    return merged.loc[:, columns].fillna(NA), unnamed


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)

    paths = expand_paths(args.archaic_pattern)
    if not paths:
        fail(f"--archaic-pattern {', '.join(args.archaic_pattern)} matches no *.summary.txt file.")
        
    samples_by_block, totals, order, samples_order = read_archaic(paths)
    log(f"Read {len(paths)} summary file(s) for {len(order)} block(s); "
        f"archaic sample(s) in first-seen order: "
        f"{', '.join(samples_order) if samples_order else 'none'}.")

    blocks = read_blocks(Path(args.blocks_tsv).expanduser())
    log(f"--blocks-tsv: {len(blocks)} block row(s).")

    eqtl = None
    if args.eqtl_tsv:
        eqtl = aggregate_eqtl(Path(args.eqtl_tsv).expanduser())
        pairs = sum(int(value["v11_eqtl_rows"]) for value in eqtl.values())
        log(f"--eqtl-tsv: {pairs} significant pair(s) over {len(eqtl)} block(s).")

    report, unnamed = build_report(samples_by_block, totals, order, samples_order, blocks, eqtl, args.sort_by)
    output = Path(args.output).expanduser()
    try:
        report.to_csv(output, sep="\t", index=False, lineterminator="\n")
    except OSError as error:
        fail(f"cannot write --output {output}: {error}")

    label_counts: Dict[str, int] = {}
    for label in report["archaic_class"]:
        label_counts[label] = label_counts.get(label, 0) + 1
        
    log("archaic_class: " + ", ".join(f"{label}={count}" for label, count in sorted(label_counts.items())))
    log(f"Wrote {output} ({len(report)} row(s), {len(report.columns)} column(s); "
        f"{len(order) - unnamed} of {len(order)} block(s) found in --blocks-tsv).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
