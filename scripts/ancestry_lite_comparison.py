"""Every ancestry method of ours on one public genome, beside just-dna-lite's published answer for it (RM397).

    nice -n 18 uv run python scripts/ancestry_lite_comparison.py GENOME OUT.json --lite-panels DIR --counts-panels DIR
        --pca-panels DIR --installed-panels DIR

For the two consented-public genomes of Zenodo records 18370498 and 19487816 only. `--lite-panels` holds
just-dna-lite's published model files (dataset just-dna-seq/ancestry-models), read locally and never committed: a file
that is not there is named under `absent` and its method left out. The other three hold panels this repository built
or fetched (docs/ANCESTRY_PANELS.md). It writes answers and site counts, never a row.
"""

import argparse
import json
import logging
import sys
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

import polars as pl

from just_vcf import load
from just_vcf.ancestry import (
    AncestryPanel,
    GroupData,
    PanelGroup,
    PanelSource,
    ancient_mixture,
    classify_frequency,
    every,
    f4_ratio,
    group_mixture,
    infer_ancestry,
    load_panel,
    reads_as,
    vote_ancestry,
    write_panel,
)

GNOMAD_BROAD = {"afr": "AFR", "amr": "AMR", "asj": "EUR", "eas": "EAS", "fin": "EUR", "mid": None, "nfe": "EUR", "sas": "SAS"}
LITE_VOTE = {
    "temperature": 0.44668359215096326,
    "distance_limit": 7.68,
    "merges": {"CEU": "CEU_GBR", "GBR": "CEU_GBR", "Yoruba": "YRI", "Japanese": "JPT", "Tuscan": "TSI", "Dai": "CDX"},
}
"""just-dna-lite's fitted numbers for its fine model, which votes on the installed `hgdp_1kg` panel."""
KEY = ("chrom", "pos", "ref", "alt")
KEPT = (
    "reason", "detail", "estimate", "margin", "probabilities", "proportions", "broad_shares", "shares", "share", "error", "low", "high",
    "distance", "distance_limit", "fit", "heterozygosity_excess", "neighbour_distance_ratio", "within_panel", "centroid_distance",
    "centroid_distance_limit", "fits_a_group", "fits_reason", "temperature", "prior_alleles", "fitted_from", "n_sites_panel",
    "n_sites_used", "n_sites_observed", "n_sites_absent_as_reference", "answer", "measured",
)  # fmt: skip


def _panel(out: Path, table: pl.DataFrame, name: str, data: GroupData, groups: dict[str, str | None], people: dict[str, int | None]) -> AncestryPanel:
    source = PanelSource(name=f"just-dna-lite's {name}", version=None, url=None, sha256=None, licence=None, licence_reviewed=False)
    return write_panel(
        out, table, panel=name, version="just-dna-lite's own file, converted here", assembly="GRCh38", method="converted",
        method_version="1", parameters={}, sources=[source], group_data=data,
        groups=[PanelGroup(population_index=i + 1, population=g, source_label=g, ancestry=a, n_people=people[g]) for i, (g, a) in enumerate(groups.items())],
    )  # fmt: skip


def _keyed(table: pl.DataFrame) -> pl.DataFrame:
    return table.with_columns(pl.col("chrom").cast(pl.String), pl.col("pos").cast(pl.Int64)).unique(["chrom", "pos"], keep="first", maintain_order=True)


def gnomad(path: Path, out: Path) -> AncestryPanel:
    table = _keyed(pl.read_parquet(path)).select(*KEY, *(pl.col(f"AF_{g}").cast(pl.Float64).alias(f"af_{g}") for g in GNOMAD_BROAD))
    return _panel(out, table, "gnomad_aims", GroupData.FREQUENCIES, GNOMAD_BROAD, dict.fromkeys(GNOMAD_BROAD))


def _counts(table: pl.DataFrame, columns: dict[str, tuple[pl.Expr, pl.Expr]], name: str, out: Path) -> AncestryPanel:
    exprs = [e.cast(pl.Int32).alias(f"{kind}_{g}") for g, pair in columns.items() for kind, e in zip(("ac", "an"), pair, strict=True)]
    made = _keyed(table).select(*KEY, *exprs)
    people = {g: int(made[f"an_{g}"].max()) // 2 for g in columns}  # type: ignore[arg-type]
    return _panel(out, made, name, GroupData.COUNTS, dict.fromkeys(columns), people)


def neanderthal(path: Path, out: Path) -> AncestryPanel:
    pairs = {g: (pl.col(g), pl.lit(2)) for g in ("altai", "vindija", "chimp")} | {"africa": (pl.col("x_africa"), pl.col("n_africa"))}
    return _counts(pl.read_parquet(path), pairs, "neanderthal_panel", out)


def ancient(path: Path, out: Path) -> AncestryPanel:
    return _counts(pl.read_parquet(path), {s: (pl.col(f"x_{s}"), pl.col(f"n_{s}")) for s in ("whg", "farmer", "steppe")}, "ancient_panel", out)


def _kept(answer: object) -> dict[str, object]:
    found = {name: getattr(answer, name) for name in KEPT if getattr(answer, name, None) is not None}
    for name in ("probabilities", "proportions"):
        if isinstance(found.get(name), dict):
            found[name] = dict(sorted(found[name].items(), key=lambda kv: (-kv[1], kv[0]))[:8])
    return found


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genome", type=Path)
    parser.add_argument("out", type=Path)
    for name in ("lite", "counts", "pca", "installed"):
        parser.add_argument(f"--{name}-panels", type=Path, required=True)
    parser.add_argument("--only", nargs="*", default=[], help="methods to run, by their name in the output; all without it")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, format="%(asctime)s %(message)s")
    results: dict[str, object] = {}
    absent: list[str] = []
    started = time.monotonic()
    genome = load(args.genome)
    logging.info("loaded in %.0f s", time.monotonic() - started)
    made: dict[str, object] = {}

    def run(name: str, method: Callable[[], object]) -> None:
        if args.only and name not in args.only:
            return
        begun = time.monotonic()
        made[name] = method()
        results[name] = _kept(made[name]) | {"seconds": round(time.monotonic() - begun, 1)}
        args.out.write_text(json.dumps({"genome": args.genome.name, "absent": absent, "results": results}, indent=1, default=str))
        logging.info("%s done", name)

    roles = {"outgroup": "chimp", "baseline": "africa"}
    world, europe, sources, archaic = (load_panel(args.counts_panels, p, "GRCh38") for p in ("hgdp_1kgp_world", "hgdp_1kgp_europe", "aadr_ancient_sources", "aadr_archaic"))
    run("vote", lambda: vote_ancestry(genome, args.pca_panels, "hgdp_1kgp_pca"))
    run("vote_lite_panel", lambda: vote_ancestry(genome, args.installed_panels, "hgdp_1kg", **LITE_VOTE))
    run("superpopulation_1000g", lambda: infer_ancestry(genome, args.installed_panels, "1000g"))
    run("superpopulation_hgdp_1kg", lambda: infer_ancestry(genome, args.installed_panels, "hgdp_1kg"))
    run("frequency_europe", lambda: classify_frequency(genome, europe))
    run("frequency_world", lambda: classify_frequency(genome, world))
    run("ancient_ours", lambda: ancient_mixture(genome, sources))
    names = {role: next(g for g in archaic.groups if part in g.lower()) for role, part in (("source", "vindija"), ("sister", "altai"), ("outgroup", "chimp"))}
    names["baseline"] = next(g for g in archaic.groups if g not in names.values())
    run("neanderthal_ours", lambda: f4_ratio(genome, archaic, **names))
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        for file, convert, name, method in (
            ("neanderthal_panel.parquet", neanderthal, "neanderthal_lite", lambda p: f4_ratio(genome, p, source="vindija", sister="altai", **roles)),
            ("ancient_panel.parquet", ancient, "ancient_lite", lambda p: ancient_mixture(genome, p)),
            ("gnomad_aims.parquet", gnomad, "gnomad_lite", lambda p: group_mixture(genome, p)),
        ):
            path = args.lite_panels / file
            if not path.is_file():
                absent.append(file)
                continue
            where = Path(tmp) / name
            where.mkdir()
            panel = convert(path, where)
            run(name, lambda method=method, panel=panel: method(panel))
    if "gnomad_lite" in made:
        # just-dna-lite's two limits for its European models: 13 % outside Europe, 30 % Middle Eastern
        mixture = made["gnomad_lite"]
        run("reads_as_european", lambda: every([reads_as(mixture, gate="reads_as_european", outside_groups=("afr", "amr", "eas", "sas"), max_outside_share=0.13, near_groups=("mid",), max_near_share=0.30)]))  # type: ignore[arg-type]
    logging.info("all done in %.0f s", time.monotonic() - started)


if __name__ == "__main__":
    main()
