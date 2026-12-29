#!/usr/bin/env python
"""Build the HGDP+1kGP counts panels on this machine (RM402, `just_vcf.ancestry.hgdp`).

Three stages, each writing what the next reads, so a run that is cut short goes on from where it stopped:

    uv run python scripts/ancestry_hgdp_panels.py sites      --fileset DIR --work DIR
    uv run python scripts/ancestry_hgdp_panels.py genotypes  --fileset DIR --work DIR
    uv run python scripts/ancestry_hgdp_panels.py panels     --fileset DIR --work DIR --panels DIR --reference DIR

The library holds every rule (which people, which sites, which groups); this script holds only the paths and
the stages. No panel it writes is committed or shipped: the fileset's terms are unreviewed.
"""

import argparse
import json
import logging
import resource
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.ancestry.hgdp import (
    EUROPEAN_CLASSES,
    EUROPEAN_PANEL,
    HGDP_ASSEMBLY,
    MERGED,
    MIN_CLASS_PEOPLE,
    REGION_ANCESTRY,
    WORLD_PANEL,
    choose_sites,
    hold_out,
    read_people,
    usable_sites,
)
from just_vcf.ancestry.panels import PanelSource, build_counts_panel, population_token
from just_vcf.loaders.pgen_records import read_alt_copies, read_index

FILESET = "GRCh38_HGDP+1kGP_ALL.pgen"
SOURCE = PanelSource(
    name="pgsc_HGDP+1kGP_v1 (gnomAD v3.1.2 HGDP + 1000 Genomes, GRCh38)",
    version="v1, written 2023-10-04 by plink2 v2.00a4",
    url="https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/pgsc_HGDP+1kGP_v1.tar.zst",
    sha256=None,
    licence=None,
    licence_reviewed=False,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("rm402")


def _say(work: Path, name: str, payload: dict) -> None:
    payload = {**payload, "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)}
    (work / f"{name}.json").write_text(json.dumps(payload, indent=1, default=str) + "\n", encoding="utf-8")
    logger.info("%s: %s", name, json.dumps(payload, default=str)[:400])


def stage_sites(fileset: Path, work: Path) -> None:
    index = read_index(fileset)
    pvar = fileset.with_suffix(".pvar.zst") if fileset.with_suffix(".pvar.zst").is_file() else fileset.with_suffix(".pvar")
    started = time.time()
    sites, counts = choose_sites(pvar, index, candidates=work / "candidates.parquet")
    sites.write_parquet(work / "sites.parquet")
    _say(work, "sites", {**counts, "seconds": round(time.time() - started, 1)})


def stage_genotypes(fileset: Path, work: Path) -> None:
    index = read_index(fileset)
    people = hold_out(read_people(fileset.with_suffix(".psam"), fileset.parent / "GRCh38_HGDP+1kGP.king.cutoff.out.id").with_row_index("row"), "region")
    people.write_parquet(work / "people.parquet")
    counted = people.filter(~pl.col("related") & ~pl.col("held_out"))
    sites = pl.read_parquet(work / "sites.parquet")
    started = time.time()
    copies = np.ascontiguousarray(
        np.vstack([_block(index, sites, counted, start) for start in range(0, sites.height, 50_000)])
    )
    np.save(work / "copies.npy", copies)
    _say(
        work,
        "genotypes",
        {
            "sites": sites.height,
            "people": counted.height,
            "related_left_out": int(people["related"].sum()),
            "held_out": int(people["held_out"].sum()),
            "unread_genotypes": int((copies < 0).sum()),
            "seconds": round(time.time() - started, 1),
        },
    )


def _block(index, sites: pl.DataFrame, people: pl.DataFrame, start: int) -> np.ndarray:
    part = sites.slice(start, 50_000)
    logger.info("reading sites %d to %d", start, start + part.height)
    return read_alt_copies(index, part["variant"].to_numpy(), samples=people["row"].to_numpy())


def stage_panels(fileset: Path, work: Path, panel_dir: Path, reference: Path | None, version: str) -> None:
    sites = pl.read_parquet(work / "sites.parquet")
    people = pl.read_parquet(work / "people.parquet")
    counted = people.filter(~pl.col("related") & ~pl.col("held_out"))
    copies = np.load(work / "copies.npy")
    frame = sites.select("chrom", "pos", "ref", "alt")
    columns = []
    for column, iid in enumerate(counted["iid"].to_list()):
        series = pl.Series(iid, copies[:, column], dtype=pl.Int8)
        unread = np.flatnonzero(copies[:, column] < 0)
        columns.append(series.scatter(unread, None) if unread.size else series)
    frame = frame.with_columns(columns)

    report: dict[str, object] = {}
    for name, panel, labels, ancestry in (
        ("world", WORLD_PANEL, counted["region"], REGION_ANCESTRY),
        ("europe", EUROPEAN_PANEL, counted["population"].replace(MERGED), dict.fromkeys(EUROPEAN_CLASSES, "EUR")),
    ):
        mine = counted.with_columns(group=labels)
        if name == "europe":
            big = [label for label in EUROPEAN_CLASSES if mine.filter(pl.col("group") == label).height >= MIN_CLASS_PEOPLE]
            mine = mine.filter(pl.col("group").is_in(big))
        ids = mine["iid"].to_list()
        started = time.time()
        keep = usable_sites(frame, ids)
        names = sorted(set(mine["group"].to_list()))
        tokens = {label: population_token(label) for label in names}
        groups = pl.DataFrame(
            {"population": [tokens[label] for label in names], "source_label": names, "ancestry": [ancestry.get(label) for label in names]},
            schema={"population": pl.String, "source_label": pl.String, "ancestry": pl.String},
        )
        members = mine.select("iid", population=pl.col("group").replace_strict(tokens), pseudo_haploid=pl.lit(False))
        parameters = {
            "source_fileset": "pgsc_HGDP+1kGP_v1",
            "sites_chosen": sites.height,
            "sites_kept": int(keep.sum()),
            "relatedness": "the release's own GRCh38_HGDP+1kGP.king.cutoff.out.id",
            "pruning": "none: one site a 10 kb stretch stands in for plink2 --indep-pairwise, not a dependency here",
            "held_out": sorted(people.filter(pl.col("held_out"))["iid"].to_list()),
            "groups_from": "SuperPop" if name == "world" else "Population, lite's classes",
        }
        built = build_counts_panel(
            frame.select(*("chrom", "pos", "ref", "alt"), *ids).filter(keep),
            members,
            groups,
            panel=panel,
            version=version,
            assembly=HGDP_ASSEMBLY,
            panel_dir=panel_dir,
            sources=[SOURCE],
            parameters=parameters,
            reference=reference,
        )
        report[name] = {
            "panel": panel,
            "sites": built.table.height,
            "people": mine.height,
            "groups": {group.source_label: group.n_people for group in built.metadata.groups},
            "seconds": round(time.time() - started, 1),
        }
    _say(work, "panels", report)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["sites", "genotypes", "panels"])
    parser.add_argument("--fileset", type=Path, required=True, help="the folder holding the .pgen fileset")
    parser.add_argument("--work", type=Path, required=True, help="where the stages' intermediates go")
    parser.add_argument("--panels", type=Path, help="where the panels go")
    parser.add_argument("--reference", type=Path, help="a refget store holding GRCh38")
    parser.add_argument("--version", default="0.1.0")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    pgen = args.fileset / FILESET
    if args.stage == "sites":
        stage_sites(pgen, args.work)
    elif args.stage == "genotypes":
        stage_genotypes(pgen, args.work)
    else:
        if args.panels is None:
            parser.error("--panels is needed to write the panels")
        args.panels.mkdir(parents=True, exist_ok=True)
        stage_panels(pgen, args.work, args.panels, args.reference, args.version)
    return 0


if __name__ == "__main__":
    sys.exit(main())
