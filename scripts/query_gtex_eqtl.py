#!/usr/bin/env python3
"""Query GTEx Portal v2 for cis-eQTLs of the tag variants of a haplotype table.

The input is the tag table written by analyze_haplotype_region.py (or its merged
--all-blocks form), which names a block per row and carries the variant alleles:

    block_id  chrom  pos  rsid  ref  alt  ...  SYMBOL

Every selected row is turned into GTEx's GRCh38 variant id
``chr<contig>_<pos>_<REF>_<ALT>_b38`` and sent to

    /api/v2/association/singleTissueEqtl?variantId=...&datasetId=gtex_v8

in batches of 20 ids -- a URL carrying a thousand ids is refused -- one JSON
page of up to 1000 records at a time, with the remaining pages of a batch
fetched when the response's paging_info asks for them. A failed batch is
reported and skipped: a run over a whole block list must not die on one 500.

Effect direction. GTEx reports the normalised effect size (NES) of its own ALT
allele, and its ALT is not always the ALT of the tag table -- a variant can be
stored as G/A here and A/G there. Every record is therefore aligned before it
is written: the same reference/alternate pair keeps ``nes`` and is tagged
``exact_match``; the swapped pair is written as ``-nes`` and tagged
``flipped_ref_alt``. A record whose alleles are neither is not alignable and is
dropped (counted in the summary) rather than guessed at. ``alt_regulation``
reads the sign of the aligned value: Up for a positive NES, Down for a
negative one.

Fallback by rsID. The eQTL endpoint accepts variant ids or gene ids only
(``snpId`` answers 400 "expects either a list of gene identifiers or a list of
variant identifiers"), so a variant the constructed b38 id does not find is
resolved through /api/v2/dataset/variant, which does take ``snpId``, and the
resolved id is queried once more. That is what catches a build or naming
disagreement between the tag table and GTEx; every resolved record is aligned
against the input row exactly as above.

What the response carries. A singleTissueEqtl record holds snpId, variantId,
geneSymbol, gencodeId, tissueSiteDetailId, nes and pValue -- and no MAF (the
endpoint's own schema has no such field, and maf01 of /dataset/variant is a
truncation flag, not a frequency). The ``maf`` column is kept for the table's
shape and written as NA; a warning says so once per run.

The gencode_id column. Both sources name a gene twice: by the symbol
``geneSymbol`` carries and by the GENCODE id ``gencodeId`` carries. The symbol
is the readable name, but it is also the field that moves between releases -- a
locus stored as RP11-80H5.9 in v8 is KIF20B in v11, and the KLLN of v8 is part
of PTEN in v11 -- while several v11 genes have no symbol at all and carry their
bare id as gene_name. The gencode_id column therefore prints the id beside the
symbol, so that two runs can be joined on the id instead of the name. A release
keeps its GENCODE version (ENSG00000152778.10) in this column; a Portal record
is printed as the endpoint sends it.

A run whose every request failed still writes its (empty) table, but exits
non-zero, so an outage cannot be read as a locus without eQTL.

Local release. --gtex-dir reads a downloaded release instead of the Portal, for
the runs where the network is the unreliable part. GTEx v11
(GTEx_Analysis_v11_eQTL: *.eGenes.txt.gz plus *.eQTLs.signif_pairs.parquet) and
v8 (*.egenes.txt.gz plus *.signif_variant_gene_pairs.txt.gz) are both
recognised, as direct children or inside subdirectories. A parquet file is
snappy compressed and needs pyarrow, which only this mode imports, so an API run
still needs nothing beyond the standard library; a v8 release is read with gzip
and csv alone. Each release row is shaped like a Portal record before it is
aligned, so the direction rules stay the same code for both sources. v11
reports ``af``, the frequency of its ALT allele, where v8 reports ``maf``; the
maf column is min(af, 1-af) from v11 and the file's own maf from v8, so unlike
the API path it is never NA here. A gene symbol comes from the eGenes files of
the same directory, since a v11 pair names its gene by ENSG only. No rsID round
runs here: a release stores no rsID beside the pairs.

The threshold column. A pair sits in a release because its nominal p is at or
below the pval_nominal_threshold of its gene in that tissue -- the value the
gene's own 1000-permutation null gave it -- and a --gtex-dir run reads that
threshold out of the release's eGenes files and writes it beside the pair, so
the reader sees the p each pair was tested against. It is per gene and per
tissue, never a global cut-off: the median is 1e-5 in Bladder and 1.2e-4 in
Artery_Aorta, so no fixed value reproduces a release's call across tissues. A
Portal run writes NA here: singleTissueEqtl carries no threshold.

"""

import argparse
import csv
import gzip
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EQTL_ENDPOINT = "https://gtexportal.org/api/v2/association/singleTissueEqtl"
SNP_ENDPOINT = "https://gtexportal.org/api/v2/dataset/variant"
USER_AGENT = "query_gtex_eqtl.py/1.0 (Python urllib; GTEx Portal v2)"
BATCH_SIZE = 20          # variant ids per request
ITEMS_PER_PAGE = 1000
REQUEST_PAUSE = 0.3      # seconds between requests, to stay under the rate limit
TIMEOUT_SECONDS = 60
MAX_PAGES = 200          # one batch cannot legitimately span more pages
NA = "NA"

# What a downloaded release names its files. v11 keeps the significant pairs in
# snappy parquet beside a text eGenes table; v8 keeps both in gzip text. The
# eGenes file is read either way: v11's pairs carry no gene symbol of their own.
PARQUET_SUFFIX = ".eQTLs.signif_pairs.parquet"
TEXT_SUFFIX = ".signif_variant_gene_pairs.txt.gz"
EGENES_SUFFIXES = (".eGenes.txt.gz", ".egenes.txt.gz")
LOCAL_BATCH_ROWS = 200000  # rows decoded per parquet batch

# The genes a PTEN-locus study reads first; the run closes with their counts.
FOCUS_GENES = ("KLLN", "PTEN", "RNLS", "IFIT2", "IFIT3")

OUTPUT_COLUMNS = ("block_id", "chrom", "pos", "rsid", "ref", "alt",
                  "input_symbol", "eqtl_gene", "gencode_id", "tissue",
                  "aligned_nes", "alt_regulation", "pValue", "threshold",
                  "maf", "allele_status")
REQUIRED_COLUMNS = ("chrom", "pos", "ref", "alt")
MISSING_TOKENS = ("", ".", "na", "nan", "n/a", "none")


def log(message: str) -> None:
    print(f"[INFO] {message}", flush=True)


def warn(message: str) -> None:
    print(f"[WARN] {message}", flush=True)


def fail(message: str) -> None:
    """Stop the run with a message the reader can act on (exit status 1)."""
    raise SystemExit(f"[ERROR] {message}")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Query GTEx Portal v2 single-tissue cis-eQTLs for the tag "
                    "variants of a haplotype table and align every NES to the "
                    "table's ALT allele.",
        epilog="Only significant associations are returned by the endpoint; a "
               "variant whose constructed b38 id finds nothing is retried "
               "through /dataset/variant by its rsID. Records whose GTEx "
               "alleles match neither orientation of the input row are "
               "dropped and counted, never guessed.",
    )
    parser.add_argument("--tag-tsv", required=True,
                        help="Tag table from analyze_haplotype_region.py "
                             "(tab-separated, with block_id, chrom, pos, rsid, "
                             "ref, alt and optionally SYMBOL).")
    parser.add_argument("--blocks", default="Block_01,Block_02",
                        help="Comma-separated block ids to query, or 'all' for "
                             "every row of the table (default: "
                             "Block_01,Block_02).")
    parser.add_argument("--dataset", default="gtex_v11",
                        help="GTEx dataset id, (default: gtex_v11). Unused with --gtex-dir.")
    parser.add_argument("--gtex-dir", default=None,
                        help="A downloaded GTEx release to read instead of the "
                             "Portal, e.g. the unpacked "
                             "GTEx_Analysis_v11_eQTL directory. v11 "
                             "(*.eGenes.txt.gz + *.eQTLs.signif_pairs.parquet, "
                             "needs pyarrow) and v8 (*.egenes.txt.gz + "
                             "*.signif_variant_gene_pairs.txt.gz, standard "
                             "library only) are both recognised, "
                             "subdirectories included; gene symbols and each "
                             "gene's pval_nominal_threshold -- written to the "
                             "threshold column -- are read from its eGenes "
                             "files. --dataset is unused.")
    parser.add_argument("--tissues", default=None,
                        help="Comma-separated tissue names to read from "
                             "--gtex-dir, e.g. Artery_Aorta,Thyroid "
                             "(default: every tissue of the directory).")
    parser.add_argument("-o", "--out-tsv", required=True,
                        help="Output TSV of aligned eQTL records, one row per "
                             "block x variant x gene x tissue, sorted by pValue.")
    return parser.parse_args(argv)


# --------------------------------------------------------------------------- #
# Input table
# --------------------------------------------------------------------------- #

def _clean(value) -> str:
    return "" if value is None else str(value).strip()


def _cell(values, index, name: str) -> str:
    position = index.get(name)
    if position is None or position >= len(values):
        return ""
    return values[position]


def _column_index(header) -> dict:
    """Header cells by lower-cased name, a leading '#' ignored."""
    index = {}
    for position, name in enumerate(header):
        key = name.strip().lstrip("#").strip().lower()
        if key and key not in index:
            index[key] = position
    return index


def _allele(value) -> str:
    allele = _clean(value).upper()
    return "" if allele.lower() in MISSING_TOKENS else allele


def _rsid(value) -> str:
    """The rsID of the row, or '' when the cell is not one (some rows store
    chr:pos:ref:alt there, which no API takes, and 'rs' alone is no rsID)."""
    rsid = _clean(value)
    return rsid if rsid[:2].lower() == "rs" and rsid[2:].isdigit() else ""


def normalise_chrom(chrom) -> str:
    """The contig with one 'chr' prefix, spelled the way GTEx spells it."""
    chrom = _clean(chrom)
    if chrom[:3].lower() == "chr":
        chrom = chrom[3:]
    return "chr" + chrom


def variant_id(chrom, pos: int, ref: str, alt: str) -> str:
    """GTEx's GRCh38 variant id: chr10_87863625_G_A_b38."""
    return f"{normalise_chrom(chrom)}_{pos}_{ref.upper()}_{alt.upper()}_b38"


def parse_blocks(text: str):
    """The requested block ids, or None for 'all'."""
    text = _clean(text)
    if text.lower() == "all":
        return None
    names = [name.strip() for name in text.split(",") if name.strip()]
    if not names:
        fail("--blocks is empty; give block ids or 'all'.")
    return names


def read_tag_table(path: str, blocks):
    """Selected rows of the tag table, plus the counts of what was left out.

    A row that cannot name a variant (no integer pos, no usable ref/alt) is
    reported and skipped: one broken cell must not cost the other 1800 rows.
    """
    try:
        handle = open(path, newline="", encoding="utf-8-sig")
    except OSError as error:
        fail(f"cannot open --tag-tsv {path}: {error}")
    rows, seen, skipped, duplicated = [], set(), 0, 0
    with handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            fail(f"--tag-tsv {path} is empty.")
        index = _column_index(header)
        missing = [name for name in REQUIRED_COLUMNS if name not in index]
        if missing:
            fail(f"--tag-tsv {path} has no column(s) {', '.join(missing)}; "
                 f"header: {' '.join(header)}")
        has_block = "block_id" in index
        if not has_block:
            warn(f"--tag-tsv {path} has no block_id column; every row is used "
                 f"and block_id is written as {NA}.")
        wanted = (None if blocks is None or not has_block
                  else {name.lower() for name in blocks})
        for line_number, values in enumerate(reader, start=2):
            if not values or not any(value.strip() for value in values):
                continue
            block = _clean(_cell(values, index, "block_id")) if has_block else NA
            block = block or NA
            if wanted is not None and block.lower() not in wanted:
                continue
            pos_text = _clean(_cell(values, index, "pos")).replace(",", "")
            try:
                pos = int(pos_text)
            except ValueError:
                warn(f"{path}:{line_number} pos '{pos_text}' is not an integer; "
                     f"row skipped.")
                skipped += 1
                continue
            ref = _allele(_cell(values, index, "ref"))
            alt = _allele(_cell(values, index, "alt"))
            if not ref or not alt:
                warn(f"{path}:{line_number} has no usable ref/alt "
                     f"({ref or NA}/{alt or NA}); row skipped.")
                skipped += 1
                continue
            chrom = normalise_chrom(_cell(values, index, "chrom"))
            row = {
                "block_id": block,
                "chrom": chrom,
                "pos": pos,
                "rsid": _rsid(_cell(values, index, "rsid")),
                "ref": ref,
                "alt": alt,
                "symbol": _clean(_cell(values, index, "symbol")) or NA,
                "variant_id": variant_id(chrom, pos, ref, alt),
            }
            key = (row["block_id"], row["variant_id"])
            if key in seen:
                duplicated += 1
                continue
            seen.add(key)
            rows.append(row)
    if wanted is not None and rows:
        found = {row["block_id"].lower() for row in rows}
        absent = [name for name in blocks if name.lower() not in found]
        if absent:
            warn(f"--blocks names no row of {path}: {', '.join(absent)}.")
    return rows, skipped, duplicated


# --------------------------------------------------------------------------- #
# GTEx Portal v2
# --------------------------------------------------------------------------- #

def _request(endpoint: str, params) -> dict:
    """One GET, with the User-Agent the portal asks for."""
    url = endpoint + "?" + urllib.parse.urlencode(params, doseq=True)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=TIMEOUT_SECONDS) as response:
        return json.loads(response.read().decode("utf-8"))


def _fetch_page(endpoint: str, params: dict):
    """A page of JSON, or None for a request that failed (already reported).

    The pause lives in the finally clause so every request is followed by the
    same gap, whether it succeeded or not. A response that is not the
    documented JSON object is reported and skipped like a failed request: one
    odd answer must not end a run over a whole block list.
    """
    try:
        payload = _request(endpoint, params)
    except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError,
            ConnectionError, json.JSONDecodeError) as error:
        warn(f"request to {endpoint} failed "
             f"({type(error).__name__}: {error}); batch skipped.")
        return None
    finally:
        time.sleep(REQUEST_PAUSE)
    if not isinstance(payload, dict):
        warn(f"request to {endpoint} answered a JSON {type(payload).__name__}, "
             f"not an object; batch skipped.")
        return None
    return payload


def _batches(items, size: int = BATCH_SIZE):
    return [items[start:start + size] for start in range(0, len(items), size)]


def fetch_eqtl(ids, dataset: str):
    """Every significant eQTL record of these variant ids.

    Returns the records, the number of failed requests and the number of pages
    read. Paging is followed because a variant with many genes in many tissues
    can pass 1000 records, and a silently truncated page would read as a
    variant that only regulates the first few.
    """
    records, failures, pages = [], 0, 0
    for batch in _batches(ids):
        params = {"variantId": batch, "datasetId": dataset,
                  "itemsPerPage": ITEMS_PER_PAGE}
        payload = _fetch_page(EQTL_ENDPOINT, params)
        if payload is None:
            failures += 1
            continue
        records.extend(_records(payload))
        pages += 1
        paging = payload.get("paging_info")
        total_pages = (_int(paging.get("numberOfPages"))
                       if isinstance(paging, dict) else None)
        total_pages = max(total_pages or 1, 1)
        if total_pages > MAX_PAGES:
            warn(f"a batch claims {total_pages} page(s); only the first "
                 f"{MAX_PAGES} are read.")
            total_pages = MAX_PAGES
        for page in range(1, total_pages):
            params["page"] = page
            more = _fetch_page(EQTL_ENDPOINT, params)
            if more is None:
                failures += 1
                break
            records.extend(_records(more))
            pages += 1
    return records, failures, pages


def resolve_by_rsid(rsids, dataset: str):
    """{rsID as given: [variant record, ...]} from /dataset/variant.

    This is the round the eQTL endpoint cannot run itself: it has no snpId
    parameter, while the variant lookup does, and the lookup answers with the
    b38 id, the alleles and the chromosome GTEx actually stores.
    """
    resolved, failures = {}, 0
    wanted = {}
    for rsid in rsids:
        wanted.setdefault(_clean(rsid).lower(), []).append(_clean(rsid))
    for batch in _batches(sorted(wanted)):
        params = {"snpId": batch, "datasetId": dataset,
                  "itemsPerPage": ITEMS_PER_PAGE}
        payload = _fetch_page(SNP_ENDPOINT, params)
        if payload is None:
            failures += 1
            continue
        for variant in _records(payload):
            snp = _clean(variant.get("snpId")).lower()
            if snp in wanted:
                resolved.setdefault(snp, []).append(variant)
    return resolved, failures


def split_variant_id(value):
    """(chrom, pos, ref, alt) of a GTEx b38 id, or None when it is not one."""
    parts = _clean(value).split("_")
    if len(parts) < 5:
        return None
    chrom, pos_text, ref = parts[0], parts[1], parts[2]
    alt = "_".join(parts[3:-1])
    if not chrom or not pos_text.isdigit() or not ref or not alt:
        return None
    return chrom, int(pos_text), ref.upper(), alt.upper()


def _int(value):
    """int of a count that may arrive as 2, 2.0 or '2.0'; None otherwise."""
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def _records(payload: dict) -> list:
    """The JSON-object records of a response's ``data`` member, others dropped."""
    data = payload.get("data")
    if not isinstance(data, list):
        return []
    items = [item for item in data if isinstance(item, dict)]
    if len(items) != len(data):
        warn(f"{len(data) - len(items)} record(s) of a response are not JSON "
             f"objects and were ignored.")
    return items


def _float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def align_effect(record: dict, row: dict):
    """(aligned NES, allele status) of a GTEx record read as this row's ALT.

    None when the record's alleles are neither the row's pair nor its flip:
    such a record describes a different allele of the same position, and its
    sign cannot be carried over to the ALT this study counts.
    """
    parsed = split_variant_id(record.get("variantId"))
    if parsed is None:
        return None
    _, _, gtex_ref, gtex_alt = parsed
    nes = _float(record.get("nes"))
    if nes is None:
        return None
    if (gtex_ref, gtex_alt) == (row["ref"], row["alt"]):
        return nes, "exact_match"
    if (gtex_ref, gtex_alt) == (row["alt"], row["ref"]):
        return -nes, "flipped_ref_alt"
    return None


def _regulation(aligned_nes: float) -> str:
    return "Up" if aligned_nes > 0 else ("Down" if aligned_nes < 0 else "None")


def collect_hits(records, rows_by_variant: dict, rows_by_rsid: dict,
                 resolved_by_variant: dict):
    """Alignable output rows, plus what had to be left out and why."""
    hits, seen = [], set()
    counters = {"unaligned": 0, "malformed": 0, "orphan": 0}
    for record in records:
        variant = _clean(record.get("variantId"))
        parsed = split_variant_id(variant)
        targets = rows_by_variant.get(variant) or resolved_by_variant.get(variant)
        if not targets:
            # Last resort: the same rsID, but only at the same b38 position --
            # a stale rsID must not carry an effect onto another locus.
            position = parsed[1] if parsed else None
            targets = [row for row in
                       rows_by_rsid.get(_clean(record.get("snpId")).lower(), [])
                       if position is None or row["pos"] == position]
        if not targets:
            counters["orphan"] += 1
            continue
        p_value = _float(record.get("pValue"))
        if p_value is None:
            counters["malformed"] += 1
            continue
        gene = _clean(record.get("geneSymbol")) or NA
        gencode = _clean(record.get("gencodeId")) or NA
        tissue = _clean(record.get("tissueSiteDetailId")) or NA
        maf = _float(record.get("maf"))
        threshold = _float(record.get("pvalNominalThreshold"))
        for row in targets:
            aligned = align_effect(record, row)
            if aligned is None:
                counters["unaligned"] += 1
                continue
            aligned_nes, status = aligned
            key = (row["block_id"], row["variant_id"], gene, tissue, status)
            if key in seen:
                continue
            seen.add(key)
            hits.append({
                "block_id": row["block_id"],
                "chrom": row["chrom"],
                "pos": row["pos"],
                "rsid": row["rsid"] or NA,
                "ref": row["ref"],
                "alt": row["alt"],
                "input_symbol": row["symbol"],
                "eqtl_gene": gene,
                "gencode_id": gencode,
                "tissue": tissue,
                "aligned_nes": aligned_nes,
                "alt_regulation": _regulation(aligned_nes),
                "p_value": p_value,
                "threshold": threshold,
                "maf": NA if maf is None else f"{maf:.6g}",
                "allele_status": status,
            })
    return hits, counters


# --------------------------------------------------------------------------- #
# GTEx release on disk
# --------------------------------------------------------------------------- #

def _pyarrow():
    """pyarrow's parquet reader, or a message saying how to get it.

    Only a --gtex-dir run over a v11 release needs it. The Portal path and a v8
    text release are read with the standard library alone, so an API run keeps
    working on a bare Python.
    """
    try:
        import pyarrow as pa
        import pyarrow.compute as compute
        import pyarrow.parquet as parquet
    except ImportError:
        fail("--gtex-dir reads the *" + PARQUET_SUFFIX + " files of a GTEx v11 "
             "release, and that needs pyarrow, which a bare Python does not "
             "ship. Install it (pip install pyarrow), or point --gtex-dir at a "
             "v8 release, whose *" + TEXT_SUFFIX + " files are read "
             "without it.")
    return pa, compute, parquet


def _tissue_of(path) -> str:
    """The tissue a release file names: Bladder.v11.eGenes.txt.gz -> Bladder."""
    name = Path(path).name
    for suffix in (PARQUET_SUFFIX, TEXT_SUFFIX) + EGENES_SUFFIXES:
        if name.endswith(suffix):
            return name[:len(name) - len(suffix)].split(".")[0]
    return name


def release_files(directory: str):
    """(parquet files, text files, eGenes files) of a release directory."""
    root = Path(directory)
    if not root.is_dir():
        fail(f"--gtex-dir {directory} is not a directory.")
    parquet_files, text_files, egenes = [], [], []
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        name = path.name
        if name.endswith(PARQUET_SUFFIX):
            parquet_files.append(path)
        elif name.endswith(TEXT_SUFFIX):
            text_files.append(path)
        if name.endswith(EGENES_SUFFIXES):
            egenes.append(path)
    if not parquet_files and not text_files:
        fail(f"--gtex-dir {directory} holds no *{PARQUET_SUFFIX} (v11) and no "
             f"*{TEXT_SUFFIX} (v8) file.")
    return parquet_files, text_files, egenes


def load_egenes(egenes, chosen=None):
    """The two tables the eGenes files carry: gene symbols and p thresholds.

    Returns ({gene id: symbol}, {(tissue, gene id): pval_nominal_threshold}).
    A v11 significant pair names its gene by ENSG only, so both the symbol the
    output prints beside it and the threshold it is read against come from here.
    The threshold is keyed by tissue as well as gene: the same gene passes at a
    different nominal p in every tissue, because each tissue's permutation null
    is computed from its own samples. A gene id is kept with and without its
    GENCODE version, since the pairs and the eGenes table need not carry the
    same release. ``chosen`` (lower-cased tissue names) limits the read to the
    tissues a --tissues run asks for, so that run does not decompress the other
    forty-nine eGenes files for nothing.
    """
    symbols, thresholds = {}, {}
    for path in egenes:
        tissue = _tissue_of(path).lower()
        if chosen is not None and tissue not in chosen:
            continue
        try:
            with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
                for record in csv.DictReader(handle, delimiter="\t"):
                    gene = _clean(record.get("gene_id"))
                    if not gene:
                        continue
                    symbol = _clean(record.get("gene_name"))
                    if symbol:
                        symbols.setdefault(gene, symbol)
                        symbols.setdefault(gene.split(".")[0], symbol)
                    threshold = _float(record.get("pval_nominal_threshold"))
                    if threshold is None:
                        continue
                    for name in (gene, gene.split(".")[0]):
                        thresholds.setdefault((tissue, name), threshold)
        except (OSError, EOFError, UnicodeDecodeError) as error:
            warn(f"{path} could not be read for gene symbols and thresholds "
                 f"({error}).")
    if not symbols:
        warn("no eGenes file of --gtex-dir gave a gene symbol; the eqtl_gene "
             "column then shows the ENSG id.")
    if not thresholds:
        warn("no eGenes file of --gtex-dir gave a pval_nominal_threshold; the "
             f"threshold column is written as {NA}.")
    return symbols, thresholds


def release_threshold(thresholds: dict, tissue: str, gene: str):
    """This gene's pval_nominal_threshold in this tissue, or None if unstated.

    None is not 0: a gene the eGenes tables do not name has no threshold to be
    compared against, and the output must say so rather than pass it silently.
    """
    for name in (gene, gene.split(".")[0]):
        value = thresholds.get((_clean(tissue).lower(), name))
        if value is not None:
            return value
    return None


def _release_record(variant, gene, symbol, tissue, slope, p_value, maf,
                    threshold):
    """One release row under the names a Portal record has.

    The alignment below reads variantId, geneSymbol, tissueSiteDetailId, nes,
    pValue and maf, so a release row is brought to those names once and the
    direction rules are then literally the same code for both sources.
    pvalNominalThreshold rides along for the output's threshold column, and
    gencodeId is the pair's gene_id exactly as the release stores it -- GENCODE
    version included -- which the output prints so two runs can be joined on it.
    """
    return {"variantId": variant, "snpId": "",
            "geneSymbol": symbol or gene, "gencodeId": gene,
            "tissueSiteDetailId": tissue,
            "nes": _float(slope), "pValue": _float(p_value), "maf": maf,
            "pvalNominalThreshold": threshold}


def fetch_eqtl_local(directory: str, ids, tissues=None):
    """Every significant pair of these variant ids in a downloaded release.

    Returns the records, the number of unreadable files and the number of files
    read. v11's parquet is snappy compressed, so only the five columns the table
    needs are decoded, one batch of rows at a time, and is_in picks the wanted
    variants out of each batch before any row is materialised. v8's text release
    is streamed line by line with gzip and csv. Both end up as Portal-shaped
    records, so one alignment path serves the two sources.
    """
    parquet_files, text_files, egenes = release_files(directory)
    chosen = ({name.strip().lower() for name in tissues if name.strip()} if tissues else None)
    symbols, thresholds = load_egenes(egenes, chosen)
    wanted = sorted({_clean(variant) for variant in ids if _clean(variant)})
    if not wanted:
        return [], 0, 0
    
    keep = set(wanted)
    records, failures, files = [], 0, 0

    if parquet_files:
        pa, compute, parquet = _pyarrow()
        lookup = pa.array(wanted)
        for path in parquet_files:
            tissue = _tissue_of(path)
            if chosen is not None and tissue.lower() not in chosen:
                continue
            
            files += 1
            try:
                batches = parquet.ParquetFile(path).iter_batches(
                    batch_size=LOCAL_BATCH_ROWS,
                    columns=["phenotype_id", "variant_id", "af",
                             "pval_nominal", "slope"])
                
                for batch in batches:
                    mask = compute.is_in(batch.column("variant_id"),
                                        value_set=lookup)
                    if not compute.any(mask).as_py():
                        continue
                    for item in batch.filter(mask).to_pylist():
                        af = _float(item.get("af"))
                        gene = _clean(item.get("phenotype_id"))
                        records.append(_release_record(
                            _clean(item.get("variant_id")), gene,
                            symbols.get(gene) or symbols.get(gene.split(".")[0]),
                            tissue, item.get("slope"), item.get("pval_nominal"),
                            None if af is None else min(af, 1.0 - af),
                            release_threshold(thresholds, tissue, gene)))
                        
            except (OSError, pa.ArrowInvalid, pa.ArrowNotImplementedError) as error:
                warn(f"{path} could not be read ({error}); tissue skipped.")
                failures += 1
                continue

    for path in text_files:
        tissue = _tissue_of(path)
        if chosen is not None and tissue.lower() not in chosen:
            continue
        
        files += 1
        try:
            with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
                for item in csv.DictReader(handle, delimiter="\t"):
                    variant = _clean(item.get("variant_id"))
                    if variant not in keep:
                        continue
                    gene = _clean(item.get("gene_id"))
                    records.append(_release_record(
                        variant, gene,
                        symbols.get(gene) or symbols.get(gene.split(".")[0]),
                        tissue, item.get("slope"), item.get("pval_nominal"),
                        _float(item.get("maf")),
                        release_threshold(thresholds, tissue, gene)))
        except (OSError, EOFError, UnicodeDecodeError) as error:
            warn(f"{path} could not be read ({error}); tissue skipped.")
            failures += 1
            continue

    return records, failures, files


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #

def write_hits(path: str, hits) -> None:
    try:
        handle = open(path, "w", newline="", encoding="utf-8")
    except OSError as error:
        fail(f"cannot write --out-tsv {path}: {error}")
        
    with handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(OUTPUT_COLUMNS)
        for hit in hits:
            writer.writerow([
                hit["block_id"], hit["chrom"], hit["pos"], hit["rsid"],
                hit["ref"], hit["alt"], hit["input_symbol"], hit["eqtl_gene"],
                hit["gencode_id"], hit["tissue"],
                f"{hit['aligned_nes']:.6g}", hit["alt_regulation"],
                f"{hit['p_value']:.6g}",
                NA if hit["threshold"] is None else f"{hit['threshold']:.6g}",
                hit["maf"], hit["allele_status"],
            ])


def summarise(hits, rows, n_variants: int, dataset: str, out_path: str,
              counters: dict, failures: int) -> None:
    genes = {hit["eqtl_gene"].upper() for hit in hits}
    tissues = {hit["tissue"] for hit in hits}
    log(f"{dataset}: {len(hits)} aligned cis-eQTL record(s) from {n_variants} "
        f"queried variant id(s) of {len(rows)} tag row(s), over {len(genes)} "
        f"gene(s) and {len(tissues)} tissue(s).")
    log(f"Left out: {counters['unaligned']} record(s) whose GTEx alleles match "
        f"neither orientation of the input row, {counters['malformed']} without "
        f"nes or pValue, {counters['orphan']} for a variant no selected row "
        f"names; {failures} request(s) failed.")
    # A release keeps a pair only when its nominal p is at or below its gene's
    # threshold, so a matching release passes this check on every row. A run
    # that does not is reading pairs and eGenes of different releases, or of a
    # different gene build, and its threshold column means nothing.
    graded = [hit for hit in hits if hit["threshold"] is not None]
    if graded:
        over = [hit for hit in graded if hit["p_value"] > hit["threshold"]]
        log(f"Threshold: {len(graded) - len(over)} of {len(graded)} record(s) "
            f"are at or below their gene's pval_nominal_threshold.")
        if over:
            worst = max(over, key=lambda hit: hit["p_value"] - hit["threshold"])
            warn(f"{len(over)} record(s) exceed their gene's threshold, e.g. "
                 f"{worst['eqtl_gene']} in {worst['tissue']} "
                 f"(p={worst['p_value']:.3g} > {worst['threshold']:.3g}); the "
                 f"pairs and the eGenes tables of --gtex-dir may come from "
                 f"different releases.")
    # A release may name a gene by its bare ENSG id, and then eqtl_gene is that
    # id; the count says how much of the table is read that way, so a reader who
    # joins two runs knows to join on gencode_id.
    unlabeled = sum(1 for hit in hits if hit["eqtl_gene"].upper().startswith("ENSG"))
    if unlabeled:
        log(f"Gene ids: {unlabeled} of {len(hits)} record(s) carry no gene "
            f"symbol (eqtl_gene shows the ENSG id); gencode_id is the id to "
            f"join on across releases.")

    log(f"Wrote {out_path}")
    log("Focus genes (aligned hits and smallest pValue):")
    for gene in FOCUS_GENES:
        seen = [hit for hit in hits if hit["eqtl_gene"].upper() == gene]
        if seen:
            best = min(hit["p_value"] for hit in seen)
            log(f"  {gene:<7s} hits={len(seen):>5d}  min P={best:.3g}")
        else:
            log(f"  {gene:<7s} hits={0:>5d}  min P={NA}")


# --------------------------------------------------------------------------- #
# Run
# --------------------------------------------------------------------------- #

def main(argv=None) -> int:
    args = parse_args(argv)
    blocks = parse_blocks(args.blocks)
    rows, skipped, duplicated = read_tag_table(args.tag_tsv, blocks)
    if not rows:
        fail(f"no tag row of {args.tag_tsv} belongs to --blocks {args.blocks}.")
    if skipped or duplicated:
        warn(f"{skipped + duplicated} row(s) left out: {skipped} unreadable, "
             f"{duplicated} duplicate(s) of a row already selected.")
    log(f"{len(rows)} tag row(s) from {len({row['block_id'] for row in rows})} "
        f"block(s): {len({row['variant_id'] for row in rows})} unique variant "
        f"id(s).")

    rows_by_variant, rows_by_rsid = {}, {}
    for row in rows:
        rows_by_variant.setdefault(row["variant_id"], []).append(row)
        if row["rsid"]:
            rows_by_rsid.setdefault(row["rsid"].lower(), []).append(row)

    tissues = ([name for name in args.tissues.split(",") if name.strip()]
               if args.tissues else None)
    resolved_by_variant = {}
    targets_by_variant = rows_by_variant
    if args.gtex_dir:
        # A downloaded release answers the same question without the network:
        # every pair it stores is already past its per-gene permutation
        # threshold, so there is no significance test left to run here.
        source = f"local release {args.gtex_dir}"
        # GTEx orders a variant's REF/ALT by the reference genome and stores one
        # orientation only (Bladder: 95390 ids, not one position twice), so a
        # tag row that writes the pair the other way round builds an id the
        # release does not hold. The swapped id is therefore queried beside the
        # original, and what it returns has the row's pair reversed -- which
        # align_effect already writes as -nes and flipped_ref_alt.
        lookup = {vid: list(rows) for vid, rows in rows_by_variant.items()}
        for row in rows:
            swapped = variant_id(row["chrom"], row["pos"], row["alt"], row["ref"])
            if swapped != row["variant_id"]:
                lookup.setdefault(swapped, []).append(row)
        targets_by_variant = lookup
        records, failures, files = fetch_eqtl_local(
            args.gtex_dir, list(lookup), tissues)
        log(f"{source}: {len(records)} record(s) from {files} file(s); "
            f"{failures} file(s) failed.")
    else:
        source = args.dataset
        if tissues:
            warn("--tissues applies to --gtex-dir only; a Portal run already "
                 "covers every tissue.")
        records, failures, pages = fetch_eqtl(list(rows_by_variant), args.dataset)
        log(f"{source}: {len(records)} record(s) in {pages} page(s); "
            f"{failures} request(s) failed.")
        if records and not any("maf" in record for record in records):
            warn("GTEx singleTissueEqtl records carry neither MAF nor the "
                 "per-gene pval_nominal_threshold, so the maf and threshold "
                 f"columns are written as {NA}.")

        # Round two: the constructed b38 id found nothing for some rows, so ask
        # the variant lookup which id GTEx stores for their rsID and query that
        # id. The resolved variant must be the row's own locus -- a stale or
        # merged rsID must not carry an effect onto another position -- and an
        # id the b38 round already answered is paired but not queried twice.
        answered = {_clean(record.get("variantId")) for record in records}
        unanswered = {vid for vid in rows_by_variant if vid not in answered}
        retry = {row["rsid"] for vid in unanswered
                 for row in rows_by_variant[vid] if row["rsid"]}
        if retry:
            resolved, lookup_failures = resolve_by_rsid(sorted(retry), args.dataset)
            failures += lookup_failures
            paired, seen_pairs = 0, set()
            for snp, variants in sorted(resolved.items()):
                for row in rows_by_rsid.get(snp, []):
                    if row["variant_id"] not in unanswered:
                        continue
                    for variant in variants:
                        vid = _clean(variant.get("variantId"))
                        if not vid:
                            continue
                        position = _int(variant.get("pos"))
                        if position is not None and position != row["pos"]:
                            continue
                        chromosome = _clean(variant.get("chromosome"))
                        if chromosome and (normalise_chrom(chromosome).lower()
                                           != row["chrom"].lower()):
                            continue
                        key = (vid, row["block_id"], row["variant_id"])
                        if key in seen_pairs:
                            continue
                        seen_pairs.add(key)
                        resolved_by_variant.setdefault(vid, []).append(row)
                        paired += 1
            log(f"rsID fallback: {len(retry)} rsID(s) of {len(unanswered)} "
                f"unanswered variant id(s) resolved to "
                f"{len(resolved_by_variant)} GTEx variant id(s) for {paired} "
                f"tag row(s).")
            pending = [vid for vid in resolved_by_variant if vid not in answered]
            if pending:
                more, more_failures, more_pages = fetch_eqtl(pending, args.dataset)
                records.extend(more)
                failures += more_failures
                log(f"rsID fallback: {len(more)} record(s) in {more_pages} "
                    f"page(s) from the resolved id(s).")

    hits, counters = collect_hits(records, targets_by_variant, rows_by_rsid,
                                 resolved_by_variant)
    # pValue is the primary key the study reads first; position breaks a tie so
    # the file is the same on every run instead of following the API's order.
    hits.sort(key=lambda hit: (hit["p_value"], hit["block_id"], hit["pos"],
                               hit["eqtl_gene"], hit["tissue"]))
    write_hits(args.out_tsv, hits)
    queried = set(rows_by_variant) | set(resolved_by_variant)
    summarise(hits, rows, len(queried), source, args.out_tsv, counters, failures)
    if not records and failures:
        # A dead endpoint and a variant without significant eQTL print the same
        # empty table; only one of them is a result the reader may rely on.
        warn(f"nothing could be read ({failures} failure(s)); {args.out_tsv} "
             f"is empty because of that, not because nothing is significant.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
