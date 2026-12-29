#!/usr/bin/env python
"""Run `ancient_mixture` and `f4_ratio` on the real AADR panels, as a first use (RM402).

    uv run python scripts/ancestry_panel_first_use.py --aadr DIR --panels DIR --work DIR --reference DIR \
        [--people Vindija.DG,Chimp.REF,...] [--genome FILE]

Each named individual of the release is written out as a GRCh37 VCF over the 1240K sites they are read at
(`--work`), loaded through `just_vcf.load`, and put to both panels. A `--genome` is a VCF of a person outside
the release, read the same way. Nothing here tunes anything: the numbers are reported as they come out.
"""

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.ancestry.aadr import AADR_ASSEMBLY, aadr_sites
from just_vcf.ancestry.aadr_sources import ANCIENT_PANEL, ARCHAIC_PANEL, BASELINE, alt_copies
from just_vcf.ancestry.ancient import ancient_mixture
from just_vcf.ancestry.eigenstrat import MISSING, read_ind, read_snp
from just_vcf.ancestry.f4 import f4_ratio
from just_vcf.ancestry.panels import load_panel
from just_vcf.ancestry.sites import facet_of
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.loading import load
from just_vcf.reference import ReferenceStore

PREFIX = "v66.p1_1240K.aadr.patch.PUB"

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("rm402")


def all_sites(aadr: Path, reference: Path | None, work: Path) -> pl.DataFrame:
    """Every 1240K site the panels could hold, cached in `work`: `row, chrom, pos, ref, alt, swapped`."""
    cached = work / "aadr_1240k_sites.parquet"
    if cached.is_file():
        return pl.read_parquet(cached)
    store = ReferenceStore.open(reference)
    sites, _ = aadr_sites(read_snp(aadr / f"{PREFIX}.snp").with_row_index("row"), store, store.collection_for(AADR_ASSEMBLY))
    sites.write_parquet(cached)
    return sites


def write_vcf(path: Path, sites: pl.DataFrame, copies: np.ndarray, sample: str) -> Path:
    """One person's genotypes at `sites` as a GRCh37 VCF, a row per site they were read at."""
    read = copies != MISSING
    rows = sites.filter(pl.Series(read)).with_columns(gt=pl.Series([("0/0", "0/1", "1/1")[int(value)] for value in copies[read]]))
    lengths = ASSEMBLY_LENGTHS[AADR_ASSEMBLY]
    header = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    for chrom in (str(number) for number in range(1, 23)):
        stated = lengths[chrom]
        header.append(f"##contig=<ID={chrom},length={min(stated) if isinstance(stated, (set, frozenset)) else stated}>")
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample)
    body = rows.select(
        pl.format("{}\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}", pl.col("chrom"), pl.col("pos"), pl.col("ref"), pl.col("alt"), pl.col("gt")).alias("line")
    )["line"].to_list()
    path.write_text("\n".join([*header, *body]) + "\n", encoding="utf-8")
    return path


def run_panels(loaded, ancient, archaic, name: str) -> dict:
    """Both methods on one loaded genome, each with its reason where there is no answer."""
    out: dict[str, object] = {"name": name}
    started = time.time()
    mixture = ancient_mixture(loaded, ancient)
    out["ancient_mixture"] = {
        "answered": bool(mixture),
        "reason": mixture.reason,
        "detail": mixture.detail,
        "shares": mixture.shares,
        "errors": mixture.errors,
        "low": mixture.low,
        "high": mixture.high,
        "distance": mixture.distance,
        "distance_limit": mixture.distance_limit,
        "fit": mixture.fit,
        "heterozygosity_excess": mixture.heterozygosity_excess,
        "n_sites": getattr(mixture, "n_sites", None),
    }
    ratio = f4_ratio(loaded, archaic, source="vindija", sister="altai", outgroup="chimp", baseline=BASELINE)
    out["f4_ratio"] = {
        "answered": bool(ratio),
        "reason": ratio.reason,
        "detail": ratio.detail,
        "share": ratio.share,
        "error": ratio.error,
        "low": ratio.low,
        "high": ratio.high,
        "separation": ratio.separation,
        "n_sites": getattr(ratio, "n_sites", None),
    }
    out["seconds"] = round(time.time() - started, 1)
    logger.info("%s: %s", name, json.dumps(out, default=str)[:500])
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aadr", type=Path, required=True)
    parser.add_argument("--panels", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--people", default="", help="Genetic IDs of the release to run, comma-separated")
    parser.add_argument("--genome", type=Path, action="append", default=[], help="a VCF of someone outside the release")
    parser.add_argument("--assembly", default=AADR_ASSEMBLY, help="which build of the panels to read (the lifted one is GRCh38)")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    ancient = load_panel(args.panels, ANCIENT_PANEL, args.assembly)
    archaic = load_panel(args.panels, ARCHAIC_PANEL, args.assembly)
    logger.info("panels: %d ancient sites, %d archaic sites", ancient.sites.height, archaic.sites.height)

    results = []
    names = [name for name in args.people.split(",") if name]
    if names:
        sites = all_sites(args.aadr, args.reference, args.work)
        ind = read_ind(args.aadr / f"{PREFIX}.ind").with_row_index("row")
        snp = read_snp(args.aadr / f"{PREFIX}.snp")
        rows = ind.filter(pl.col("genetic_id").is_in(names))
        if rows.height != len(names):
            raise ValueError(f"{rows.height} of {len(names)} named people are in the .ind")
        copies = alt_copies(args.aadr / f"{PREFIX}.geno", ind.height, snp.height, rows["row"].to_numpy(), sites)
        for column, name in enumerate(rows["genetic_id"].to_list()):
            vcf = write_vcf(args.work / f"{name.replace('.', '_')}.vcf", sites, copies[:, column], name)
            results.append(run_panels(load(vcf), ancient, archaic, name))
    for genome in args.genome:
        results.append(run_panels(load(genome), ancient, archaic, genome.name))
    (args.work / "first_use.json").write_text(json.dumps(results, indent=1, default=str) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
