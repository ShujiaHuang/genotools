#!/usr/bin/env python3
"""Compare target Tag-site ALT alleles against archaic VCF/BCF genotypes.

Inputs must use the same reference assembly and variant representation. Each row
specifies one target ALT composed of A/C/G/T bases (SNVs and sequence indels are
supported). Only records with matching POS and REF are considered. No gVCF
reference-block expansion or FILTER/GQ/DP filtering is performed; an absent
record does not imply a homozygous-reference genotype.

Only complete GTs with fully resolved sequence alleles contribute to statistics.
HAP_ALT/HAP_REF denote haploid calls; HOM_ALT/HOM_REF denote multiple copies all
matching the target ALT/REF; HET_ALT denotes a subset of copies matching the target
ALT; OTHER_ALT denotes a non-target sequence ALT without the target ALT. All other
calls are MISSING. Multiple samples or records are aggregated with ALT-sharing
states taking priority, not by joint genotyping or haplotype inference.
Match_Pct is the percentage of callable loci sharing the target ALT, not an
estimate of archaic introgression. With --group-col the per-SNP table keeps that
column as its first field and the summary is reported per group in first-seen
order instead of as one overall total.


Example
-------

python3 check_archaic_match.py \
  --tag-tsv ptEN_192_tag_snps.tsv \
  --archaic \
    Vindija=Vindija33.19.chr10.hg38.vcf.gz \
    Altai=Altai.chr10.hg38.vcf.gz \
    Chagyrskaya=Chagyrskaya8.chr10.hg38.vcf.gz \
    Denisova=Denisova.chr10.hg38.vcf.gz \
  -o pten_tag_archaic_match.tsv


"""
import argparse
import csv
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam


SHARED_STATUSES = ("HOM_ALT", "HET_ALT", "HAP_ALT")
STATUS_PRIORITY = SHARED_STATUSES + ("OTHER_ALT", "HOM_REF", "HAP_REF", "MISSING")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare target haplotype Tag-SNP alleles against archaic VCF/BCF files.",
        epilog=(
            "Requires indexed files on the same reference assembly and variant representation. "
            "No FILTER/GQ/DP filtering or gVCF reference-block expansion is performed. "
            "Complete GTs are aggregated across samples by any-carrier status. "
            "Match_Pct is ALT-sharing among callable loci, not an introgression estimate. "
            "With --group-col the summary is per group value instead of overall. "
            "Statuses: HOM_ALT, HET_ALT, HAP_ALT, OTHER_ALT, HOM_REF, HAP_REF, MISSING."
        ),
    )
    parser.add_argument(
        "--tag-tsv",
        required=True,
        help=("Input TSV with chrom (or #chrom), pos (1-based), ref, alt (optional: rsid); "
              "one distinct A/C/G/T sequence allele per ref/alt field."),
    )
    parser.add_argument(
        "--archaic",
        nargs="+",
        required=True,
        help=("One or more Name=Path pairs for indexed VCF/BCF files, "
              "e.g. Vindija=vindija.vcf.gz Altai=altai.vcf.gz"),
    )
    parser.add_argument(
        "-o",
        "--output",
        default="archaic_match.tsv",
        help="Output TSV path for per-SNP matching details (default: archaic_match.tsv).",
    )
    parser.add_argument(
        "--group-col",
        default=None,
        help=("Optional tag-TSV column (e.g. block_id) used to group the summary; "
              "without it a single overall summary is printed."),
    )
    parser.add_argument(
        "--summary-out",
        default=None,
        help="Optional TSV path for the per-group summary table (requires --group-col).",
    )
    return parser.parse_args()


def parse_archaic_specs(specs: List[str]) -> List[Tuple[str, str]]:
    parsed: List[Tuple[str, str]] = []
    seen_names = set()
    for item in specs:
        if "=" not in item:
            sys.exit(f"[ERROR] Invalid --archaic entry '{item}': expected format Name=Path")
            
        name, path = item.split("=", 1)
        name = name.strip()
        path = path.strip()
        if not name or not path:
            sys.exit(f"[ERROR] Invalid --archaic entry '{item}': empty name or path")
        if name in seen_names:
            sys.exit(f"[ERROR] Duplicate archaic dataset name '{name}'")
            
        seen_names.add(name)
        parsed.append((name, path))
        
    return parsed


def normalize_chrom(chrom: str) -> str:
    c = chrom.strip()
    return c[3:] if c.lower().startswith("chr") else c


def resolve_contig(vcf: pysam.VariantFile, chrom: str) -> Optional[str]:
    contigs = list(vcf.header.contigs)
    if chrom in contigs:
        return chrom
    
    bare = normalize_chrom(chrom)
    if bare in contigs:
        return bare
    
    with_chr = f"chr{bare}"
    if with_chr in contigs:
        return with_chr
    
    return None


def is_sequence_allele(allele: str) -> bool:
    return bool(allele) and set(allele) <= set("ACGT")


def aggregate_statuses(states: List[str]) -> str:
    """Preserve any-carrier aggregation across samples or records."""
    return next((state for state in STATUS_PRIORITY if state in states), "MISSING")


def classify_gt(rec: pysam.VariantRecord, target_ref: str, target_alt: str) -> str:
    """Classify complete GTs by ploidy without treating other or unknown alleles as REF."""
    if (rec.ref or "").upper() != target_ref.upper():
        return "MISSING"

    # Preserve original VCF allele indices instead of renumbering after filtering placeholders.
    alleles = tuple((allele or "").upper() for allele in (rec.alleles or ()))
    target_alt = target_alt.upper()
    sample_states: List[str] = []
    for sample in rec.samples.values():
        gt = sample.get("GT")
        if not gt or any(a is None or a < 0 or a >= len(alleles) for a in gt):
            sample_states.append("MISSING")
            continue

        called = [alleles[a] for a in gt]
        # Called symbolic ALTs, spanning deletions, or N do not provide resolved sequence evidence.
        if any(not is_sequence_allele(allele) for allele in called):
            sample_states.append("MISSING")
            continue

        alt_matches = sum(allele == target_alt for allele in called)
        if alt_matches == len(gt):
            sample_states.append("HAP_ALT" if len(gt) == 1 else "HOM_ALT")
        elif alt_matches:
            sample_states.append("HET_ALT")
        elif all(a == 0 for a in gt):
            sample_states.append("HAP_REF" if len(gt) == 1 else "HOM_REF")
        else:
            sample_states.append("OTHER_ALT")

    return aggregate_statuses(sample_states)


def fetch_locus_status(
    vcf: pysam.VariantFile,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
) -> str:
    contig = resolve_contig(vcf, chrom)
    if contig is None:
        return "MISSING"

    matched_states: List[str] = []
    try:
        for rec in vcf.fetch(contig, pos - 1, pos):
            if rec.pos == pos and (rec.ref or "").upper() == ref.upper():
                matched_states.append(classify_gt(rec, ref, alt))
                
    except (ValueError, OSError) as exc:
        raise ValueError(f"Failed to fetch {contig}:{pos}: {exc}") from exc

    return aggregate_statuses(matched_states)


def load_tag_snps(tag_tsv_path: str,
                  group_col: Optional[str] = None) -> Tuple[List[Dict[str, str]], bool]:
    rows: List[Dict[str, str]] = []
    with open(tag_tsv_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            sys.exit(f"[ERROR] Empty or headerless TSV file: {tag_tsv_path}")
            
        normalized_names = [name.strip().lower() for name in reader.fieldnames]
        normalized_names = ["chrom" if name == "#chrom" else name for name in normalized_names]

        if len(normalized_names) != len(set(normalized_names)):
            sys.exit(f"[ERROR] Duplicate TSV column names in {tag_tsv_path}")
        
        lower_map = dict(zip(normalized_names, reader.fieldnames))
        required = ("chrom", "pos", "ref", "alt")
        for req in required:
            if req not in lower_map:
                sys.exit(f"[ERROR] Missing required column '{req}' in {tag_tsv_path}")

        group_key: Optional[str] = None
        if group_col is not None:
            group_key = group_col.strip().lower()
            if not group_key:
                sys.exit("[ERROR] --group-col must not be empty")
            if group_key in required + ("rsid",):
                sys.exit(f"[ERROR] --group-col '{group_col}' conflicts with an output column")
            if group_key not in lower_map:
                sys.exit(f"[ERROR] Missing group column '{group_col}' in {tag_tsv_path}")
        
        has_rsid = "rsid" in lower_map
        for raw in reader:
            line_no = reader.line_num
            if None in raw:
                sys.exit(f"[ERROR] Too many TSV fields at line {line_no} in {tag_tsv_path}")
                
            chrom = (raw[lower_map["chrom"]] or "").strip()
            pos_str = (raw[lower_map["pos"]] or "").strip()
            ref = (raw[lower_map["ref"]] or "").strip().upper()
            alt = (raw[lower_map["alt"]] or "").strip().upper()
            rsid = (raw[lower_map["rsid"]] or "").strip() if has_rsid else ""
            group = ""
            if group_key is not None:
                group = (raw[lower_map[group_key]] or "").strip()
                if not group:
                    sys.exit(f"[ERROR] Missing value for group column '{group_col}' "
                             f"at line {line_no} in {tag_tsv_path}")

            if not chrom or not pos_str or not ref or not alt:
                sys.exit(f"[ERROR] Missing required value at line {line_no} in {tag_tsv_path}")
                
            if not is_sequence_allele(ref) or not is_sequence_allele(alt) or ref == alt:
                sys.exit(f"[ERROR] Invalid REF/ALT '{ref}/{alt}' at line {line_no}: "
                         "expected distinct A/C/G/T sequences with one ALT per row")
                
            try:
                pos = int(pos_str)
            except ValueError:
                sys.exit(f"[ERROR] Invalid integer position '{pos_str}' at line {line_no}")
                
            if pos < 1:
                sys.exit(f"[ERROR] Position must be >= 1 at line {line_no}, got {pos}")

            entry = {
                "chrom": chrom,
                "pos": str(pos),
                "pos_int": str(pos),
                "ref": ref,
                "alt": alt,
                "rsid": rsid,
            }
            if group_key is not None:
                entry["group"] = group
            rows.append(entry)

    return rows, has_rsid


def summary_fields(stats: Dict[str, int]) -> List[str]:
    """Total, covered, ALT-shared counts and the Match_Pct string of one dataset."""
    total = stats["total"]
    covered = stats["covered"]
    shared = stats["alt_shared"]
    pct = f"{(shared / covered) * 100:.2f}%" if covered > 0 else "NA"
    return [str(total), str(covered), str(shared), pct]


def main() -> None:
    args = parse_args()
    group_col = args.group_col.strip() if args.group_col is not None else None
    if group_col is not None and not group_col:
        sys.exit("[ERROR] --group-col must not be empty")
    if args.summary_out is not None and group_col is None:
        sys.exit("[ERROR] --summary-out requires --group-col")
    if args.summary_out is not None:
        summary_path = Path(args.summary_out).expanduser()
        if not summary_path.parent.is_dir():
            sys.exit(f"[ERROR] Directory for --summary-out does not exist: {summary_path.parent}")
        if summary_path.resolve() == Path(args.output).expanduser().resolve():
            sys.exit("[ERROR] --summary-out must differ from --output")
    archaic_specs = parse_archaic_specs(args.archaic)
    tag_rows, has_rsid = load_tag_snps(args.tag_tsv, group_col)

    vcfs: List[Tuple[str, pysam.VariantFile]] = []
    for name, path in archaic_specs:
        try:
            vf = pysam.VariantFile(path)
            vcfs.append((name, vf))
            if vf.index is None:
                raise ValueError("Random access requires an index (.tbi or .csi)")
            
        except Exception as exc:
            for _, opened in vcfs:
                opened.close()          
            sys.exit(f"[ERROR] Failed to open '{name}' ({path}): {exc}")

    stats: Dict[str, Dict[str, int]] = {
        name: {"total": len(tag_rows), "covered": 0, "alt_shared": 0}
        for name, _ in vcfs
    }
    group_order: List[str] = []
    group_stats: Dict[str, Dict[str, Dict[str, int]]] = {}

    base_cols = ["chrom", "pos", "ref", "alt"] + (["rsid"] if has_rsid else [])
    status_cols = [f"{name}_status" for name, _ in vcfs]
    if group_col is not None and group_col in status_cols:
        sys.exit(f"[ERROR] --group-col '{group_col}' conflicts with an output column")
    out_cols = ([group_col] if group_col is not None else []) + base_cols + status_cols

    out_rows: List[Dict[str, str]] = []
    try:
        for row in tag_rows:
            pos = int(row["pos_int"])
            out_row: Dict[str, str] = {col: row[col] for col in base_cols}
            group_entry: Optional[Dict[str, Dict[str, int]]] = None
            if group_col is not None:
                group = row["group"]
                out_row = {group_col: group, **out_row}
                if group not in group_stats:
                    group_order.append(group)
                    group_stats[group] = {
                        name: {"total": 0, "covered": 0, "alt_shared": 0}
                        for name, _ in vcfs
                    }
                group_entry = group_stats[group]

            for name, vf in vcfs:
                try:
                    status = fetch_locus_status(vf, row["chrom"], pos, row["ref"], row["alt"])
                except ValueError as exc:
                    sys.exit(f"[ERROR] Dataset '{name}': {exc}")
                out_row[f"{name}_status"] = status
                if group_entry is not None:
                    group_entry[name]["total"] += 1

                if status != "MISSING":
                    stats[name]["covered"] += 1
                    if group_entry is not None:
                        group_entry[name]["covered"] += 1
                    if status in SHARED_STATUSES:
                        stats[name]["alt_shared"] += 1
                        if group_entry is not None:
                            group_entry[name]["alt_shared"] += 1

            out_rows.append(out_row)
    finally:
        for _, vf in vcfs:
            vf.close()

    with open(args.output, "w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=out_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    if group_col is None:
        print("Archaic\tTotal_Variants\tCovered_Variants\tALT_Shared\tMatch_Pct")
        for name, _ in archaic_specs:
            print("\t".join([name] + summary_fields(stats[name])))
        return

    summary_lines = [[group_col, "Archaic", "Total_Variants", "Covered_Variants",
                      "ALT_Shared", "Match_Pct"]]
    for group in group_order:
        for name, _ in archaic_specs:
            summary_lines.append([group, name] + summary_fields(group_stats[group][name]))
    for line in summary_lines:
        print("\t".join(line))

    if args.summary_out is not None:
        try:
            with open(args.summary_out, "w", encoding="utf-8", newline="") as summary_fh:
                writer = csv.writer(summary_fh, delimiter="\t", lineterminator="\n")
                writer.writerows(summary_lines)
        except OSError as exc:
            sys.exit(f"[ERROR] Cannot write --summary-out {args.summary_out}: {exc}")


if __name__ == "__main__":
    main()
