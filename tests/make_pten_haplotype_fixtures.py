#!/usr/bin/env python3
"""
Deterministic fixture generator for tests/test_analyze_haplotype_region.py.

Builds three tiny synthetic cohorts on the real PTEN coordinates so the CLI can
run with its default --region (no FASTA is needed because only VCFs are read):

  * ref_panel.vcf.gz   phased reference panel, 400 samples.  A 12-SNP core
                       haplotype is carried by 20 chromosomes (6 HOM + 8 HET),
                       plus six independent rare candidates and 48 background
                       variants spanning MAC 1 to 700.
  * nipt_imputed.vcf.gz  150 samples on the same 'chr10' contig, with
                       deliberately dropped rare variants.
  * kgp_region.vcf.gz  30 samples per 1KGP super-population (EAS/EUR/AFR/SAS/AMR).
  * kgp_panel.tsv      sample -> super_pop mapping.
  * clean_nipt_samples.txt  NIPT IDs after removing the last three samples.

Usage:
    python tests/make_pten_haplotype_fixtures.py
    python tests/make_pten_haplotype_fixtures.py --force
"""

import argparse
import random
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pysam

OUTDIR = Path(__file__).resolve().parent / "data" / "pten_haplotype"
REGION_START = 87863625
REGION_END = 87971930
CONTIG_LENGTH = REGION_END
N_REF = 400
N_NIPT = 150
N_KGP_PER_POP = 30
POPS = ("EAS", "EUR", "AFR", "SAS", "AMR")
SEED = 20261128

CORE_POSITIONS = (
    87864100, 87870500, 87880000, 87894060, 87900000, 87925530,
    87931070, 87933130, 87952200, 87957940, 87961000, 87968000,
)
INDEPENDENT_POSITIONS = (87866000, 87875000, 87885000, 87905000, 87920000, 87950000)
INDEPENDENT_AC = (21, 23, 25, 27, 29, 31)
BACKGROUND_AC = (
    [1] * 8
    + [2, 3, 4, 5, 2, 3, 4, 5, 3, 4]
    + [6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
    + [16, 18, 20, 22, 24, 26, 28, 30]
    + [35, 45, 60, 90, 120, 180, 240, 320, 450, 600, 700, 50]
)
NIPT_ONLY = ((87970000, 1), (87971000, 2), (87971500, 3))
CORE_HOM = 6
CORE_HET = 8
NIPT_CORE_HOM = 2
NIPT_CORE_HET = 4

REF_SAMPLES = [f"REF{index:04d}" for index in range(1, N_REF + 1)]
NIPT_SAMPLES = [f"NIPT{index:04d}" for index in range(1, N_NIPT + 1)]
KGP_SAMPLES = [f"KGP{index:04d}" for index in range(1, N_KGP_PER_POP * len(POPS) + 1)]
KGP_SAMPLE_POPS = [pop for pop in POPS for _ in range(N_KGP_PER_POP)]


def core_genotypes(n_samples: int, n_hom: int, n_het: int) -> List[Tuple[int, int]]:
    genotypes: List[Tuple[int, int]] = []
    for index in range(n_samples):
        if index < n_hom:
            genotypes.append((1, 1))
        elif index < n_hom + n_het:
            genotypes.append((0, 1))
        else:
            genotypes.append((0, 0))
    return genotypes


def random_genotypes(n_samples: int, ac: int, rng: random.Random,
                     sample_pool: Optional[Sequence[int]] = None) -> List[Tuple[int, int]]:
    """Place ac alternate chromosomes at random, returning phased diploid GTs."""
    pool = list(range(n_samples)) if sample_pool is None else list(sample_pool)
    chromosomes: List[int] = []
    for sample in pool:
        chromosomes.extend((2 * sample, 2 * sample + 1))
    ac = max(0, min(ac, len(chromosomes)))
    chosen = set(rng.sample(chromosomes, ac))
    return [((1 if 2 * index in chosen else 0), (1 if 2 * index + 1 in chosen else 0))
            for index in range(n_samples)]


def binomial_genotypes(n_samples: int, probability: float,
                       rng: random.Random) -> List[Tuple[int, int]]:
    probability = max(0.0, min(probability, 1.0))
    ac = sum(1 for _ in range(2 * n_samples) if rng.random() < probability)
    return random_genotypes(n_samples, ac, rng)


def ac_from_gts(genotypes: Sequence[Tuple[int, int]]) -> int:
    return sum(1 for genotype in genotypes for allele in genotype if allele > 0)


def background_positions() -> List[int]:
    used = set(CORE_POSITIONS) | set(INDEPENDENT_POSITIONS)
    positions: List[int] = []
    position = REGION_START + 1500
    for _ in BACKGROUND_AC:
        while position in used:
            position += 37
        positions.append(position)
        used.add(position)
        position += 1900
    return positions


def build_variants(rng: random.Random) -> List[Dict[str, object]]:
    variants: List[Dict[str, object]] = []
    ref_core = core_genotypes(N_REF, CORE_HOM, CORE_HET)
    nipt_core = core_genotypes(N_NIPT, NIPT_CORE_HOM, NIPT_CORE_HET)
    non_core_pool = list(range(CORE_HOM + CORE_HET, N_REF))

    for index, position in enumerate(CORE_POSITIONS):
        kgp_gts = {
            "EAS": binomial_genotypes(N_KGP_PER_POP, 0.025, rng),
            "EUR": binomial_genotypes(N_KGP_PER_POP, 0.0015, rng),
            "AFR": binomial_genotypes(N_KGP_PER_POP, 0.0005, rng),
            "SAS": binomial_genotypes(N_KGP_PER_POP, 0.004, rng),
            "AMR": binomial_genotypes(N_KGP_PER_POP, 0.002, rng),
        }
        variants.append({
            "pos": position, "rsid": f"rsCORE{index + 1:02d}",
            "ref_gts": ref_core, "nipt_gts": nipt_core, "kgp_gts": kgp_gts,
        })

    for index, (position, ac) in enumerate(zip(INDEPENDENT_POSITIONS, INDEPENDENT_AC)):
        ref_gts = random_genotypes(N_REF, ac, rng, sample_pool=non_core_pool)
        ref_af = ac / (2.0 * N_REF)
        nipt_gts = binomial_genotypes(N_NIPT, ref_af, rng)
        kgp_gts = {
            pop: binomial_genotypes(N_KGP_PER_POP, ref_af * factor, rng)
            for pop, factor in (("EAS", 1.0), ("EUR", 0.2), ("AFR", 0.05),
                                ("SAS", 0.35), ("AMR", 0.25))
        }
        variants.append({
            "pos": position, "rsid": f"rsIND{index + 1:02d}",
            "ref_gts": ref_gts, "nipt_gts": nipt_gts, "kgp_gts": kgp_gts,
        })

    for index, (position, ac) in enumerate(zip(background_positions(), BACKGROUND_AC)):
        ref_gts = random_genotypes(N_REF, ac, rng)
        ref_af = ac / (2.0 * N_REF)
        drop_rate = 0.40 if ac <= 1 else (0.20 if ac <= 5 else 0.05)
        nipt_gts = (None if rng.random() < drop_rate
                    else binomial_genotypes(N_NIPT, ref_af, rng))
        kgp_gts = {
            pop: binomial_genotypes(N_KGP_PER_POP, min(ref_af * factor, 0.95), rng)
            for pop, factor in (("EAS", 1.0), ("EUR", 0.15), ("AFR", 0.05),
                                ("SAS", 0.3), ("AMR", 0.2))
        }
        variants.append({
            "pos": position, "rsid": f"rsBG{index + 1:03d}",
            "ref_gts": ref_gts, "nipt_gts": nipt_gts, "kgp_gts": kgp_gts,
        })

    for index, (position, ac) in enumerate(NIPT_ONLY):
        kgp_gts = {
            pop: binomial_genotypes(N_KGP_PER_POP, 0.001, rng) for pop in POPS
        }
        variants.append({
            "pos": position, "rsid": f"rsNIPTONLY{index + 1:02d}",
            "ref_gts": None,
            "nipt_gts": random_genotypes(N_NIPT, ac, rng),
            "kgp_gts": kgp_gts,
        })

    # Keep every cohort's records in coordinate order, as required by tabix.
    variants.sort(key=lambda item: int(item["pos"]))  # type: ignore[arg-type]
    return variants


def write_header(contig: str, samples: Sequence[str], length: int) -> pysam.VariantHeader:
    header = pysam.VariantHeader()
    header.contigs.add(contig, length=length)
    header.add_line('##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count">')
    header.add_line('##INFO=<ID=AN,Number=1,Type=Integer,Description="Total called alleles">')
    header.add_line('##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency">')
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    for sample in samples:
        header.add_sample(sample)
    return header


def write_vcf(path: Path, contig: str, samples: Sequence[str],
              variants: Sequence[Dict[str, object]], genotype_key: str) -> None:
    header = write_header(contig, samples, CONTIG_LENGTH)
    handle = pysam.VariantFile(str(path), "wz", header=header)
    written = 0
    for variant in variants:
        genotypes = variant.get(genotype_key)
        if genotypes is None:
            continue
        position = int(variant["pos"])  # type: ignore[arg-type]
        record = handle.new_record(contig=contig, start=position - 1, stop=position,
                                   alleles=("A", "C"), id=str(variant["rsid"]))
        for sample, genotype in zip(samples, genotypes):  # type: ignore[arg-type]
            record.samples[sample]["GT"] = genotype
            record.samples[sample].phased = True
        ac = ac_from_gts(genotypes)  # type: ignore[arg-type]
        an = 2 * len(samples)
        record.info["AC"] = (ac,)
        record.info["AN"] = an
        record.info["AF"] = (ac / an if an else 0.0,)
        handle.write(record)
        written += 1
    handle.close()
    pysam.tabix_index(str(path), preset="vcf", force=True)
    print(f"  {path.name}: {written} variants x {len(samples)} samples")


def write_kgp_panel(path: Path) -> None:
    with open(path, "w", newline="") as handle:
        handle.write("sample\tsuper_pop\n")
        for sample, pop in zip(KGP_SAMPLES, KGP_SAMPLE_POPS):
            handle.write(f"{sample}\t{pop}\n")


def write_clean_list(path: Path) -> None:
    with open(path, "w") as handle:
        for sample in NIPT_SAMPLES[:-3]:
            handle.write(f"{sample}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate synthetic PTEN haplotype fixtures.")
    parser.add_argument("--force", action="store_true", help="Regenerate existing fixtures.")
    args = parser.parse_args()

    expected = OUTDIR / "ref_panel.vcf.gz"
    if expected.exists() and not args.force:
        print(f"Fixtures already exist under {OUTDIR}; use --force to regenerate.")
        return
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    variants = build_variants(rng)

    print(f"Writing fixtures to {OUTDIR}")
    write_vcf(OUTDIR / "ref_panel.vcf.gz", "chr10", REF_SAMPLES, variants, "ref_gts")
    write_vcf(OUTDIR / "nipt_imputed.vcf.gz", "chr10", NIPT_SAMPLES, variants, "nipt_gts")

    kgp_variants: List[Dict[str, object]] = []
    for variant in variants:
        kgp_gts = variant.get("kgp_gts")
        if kgp_gts is None:
            continue
        merged: List[Tuple[int, int]] = []
        for pop in POPS:
            merged.extend(kgp_gts[pop])  # type: ignore[index]
        kgp_variants.append({
            "pos": variant["pos"],
            "rsid": variant["rsid"],
            "kgp_gts": merged,
        })
    write_vcf(OUTDIR / "kgp_region.vcf.gz", "chr10", KGP_SAMPLES, kgp_variants, "kgp_gts")
    write_kgp_panel(OUTDIR / "kgp_panel.tsv")
    write_clean_list(OUTDIR / "clean_nipt_samples.txt")
    print("Done.")


if __name__ == "__main__":
    main()