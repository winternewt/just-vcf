"""Ancestry on held-out genotypes: real people of the PGS Catalog's HGDP+1kGP release who are not in the panel they
are placed on (RM348 item 1, RM363).

Three steps, each re-runnable from the one before:

- `read`: each chosen person is read from the PLINK 2 fileset through the library's own loader, one sample at a
  time and restricted to the panels' sites (`load(pgen, sample=IID, sites=...)`, RM372: the union of the panels'
  positions, so the rows of the 84M variants elsewhere are never written or sorted), and their effect-allele dosage
  at each panel's sites (`site_dosages`, the reading `infer_ancestry` makes) is kept in OUT/<panel>/<IID>.npy, with OUT/read.<shard>.tsv (IID, population,
  broad group, the facet's assembly label, its sites read per panel, the seconds the load took). People any
  OUT/read.*.tsv names are skipped, whichever shard read them. The PGS Catalog's `.pvar.zst` header gives the facet GRCh38 by its `##contig` lengths (RM380;
  before, its header was not read and the label was null); the dosages are read the way `infer_ancestry` reads them,
  and the steps below project them with the functions it calls (`project_dosage`, `knn_vote`, `pca.panel_fit`).
- `curve`: RM346's missing-sites curve on them: at each share of the sites removed at random (each person's own draw,
  from the seed and their IID, so reading more people redraws no one; RM390), the projection on the
  sites read (`project_dosage`) and the one with an unread site at the panel's mean (FRAPOSA's), voted at the fine
  population and the broad group. Printed: the share placed in their own label where the panel has it, and the
  share placed as with every site.
- `range`: RM363's distance (`pca.panel_fit`) at each share removed: per person, the neighbour vote's leader, the
  distance ratio and the share flagged at each of a list of cuts, so a default can be read off held-out people;
  beside it the ratio to the same group members' stored coordinates instead (`stored_ratio`), the cut the
  proposal warned against.

Who is held out is the caller's choice (`--people`, a file of IIDs with a population and broad group each); the
docs say which sets were used (docs/ANCESTRY_PANELS.md). The fileset's `.psam` holds the HGDP+1kGP labels.

    uv run python scripts/ancestry_held_out.py read PGEN PANEL_DIR OUT people.tsv --shard 0 --shards 4

Each process caps its polars, rayon, tokio and BLAS pools at the physical cores divided by `--shards` and by
`STACKED_RUNS`, so several shards together use the machine's cores once and leave room for another agent's run
(CLAUDE.md §4).
    uv run python scripts/ancestry_held_out.py curve PANEL_DIR 1000g OUT
    uv run python scripts/ancestry_held_out.py range PANEL_DIR 1000g OUT
"""

import hashlib
import logging
import os
import sys
import time
from pathlib import Path


def _physical_cores() -> int:
    """The machine's physical cores: distinct (package, core) pairs in /proc/cpuinfo, else the logical count."""
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        pairs: set[tuple[str, str]] = set()
        package = core = ""
        for line in cpuinfo.read_text().splitlines():
            key, _, value = line.partition(":")
            key, value = key.strip(), value.strip()
            if key == "physical id":
                package = value
            elif key == "core id":
                core = value
                pairs.add((package, core))
        if pairs:
            return len(pairs)
    return os.cpu_count() or 1


# Threads per process: the physical cores shared out among the shards this run fans into, never one thread per
# logical core in each of them (the person, 2026-12-25: "Scale threads to real cores number. 48 threads is not
# speadup, it is slowdown"; `tests/conftest.py` does the same for pytest's workers, and CLAUDE.md §4 has the rule).
# The shard count is read from the command line here, because every one of these libraries reads its variable when
# it is first imported, which is the line below; a value the shell set stands.
_SHARDS = 1
for _n, _argument in enumerate(sys.argv):
    if _argument == "--shards" and _n + 1 < len(sys.argv):
        _SHARDS = max(int(sys.argv[_n + 1]), 1)
    elif _argument.startswith("--shards="):
        _SHARDS = max(int(_argument.split("=", 1)[1]), 1)
STACKED_RUNS = 2
"""The share is divided once more by this, as `tests/conftest.py` divides the test workers': several agents' runs
stack on one machine."""
for _name in ("POLARS_MAX_THREADS", "RAYON_NUM_THREADS", "TOKIO_WORKER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, str(max(_physical_cores() // _SHARDS // STACKED_RUNS, 1)))

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import typer  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402

from just_vcf import clear_cache, load  # noqa: E402
from just_vcf.ancestry._projection import DEFAULT_MISSING, project_samples  # noqa: E402
from just_vcf.ancestry.pca import knn_vote, load_pca_panel, neighbour_distance, panel_fit, panel_paths, project_dosage  # noqa: E402
from just_vcf.ancestry.sites import facet_of, site_dosages  # noqa: E402

SEED = 20261225
LEVELS = "0,0.2,0.4,0.6,0.7,0.8,0.9,0.95"
CUTS = "1.1,1.2,1.3,1.4,1.5,1.6,1.8,2.0"
HGDP_TO_1KG = "Yoruba=YRI,Han=CHB|CHS,Japanese=JPT,Tuscan=TSI,Dai=CDX"
"""HGDP populations 1000 Genomes sampled too, under its own labels (Han: CHB in Beijing, CHS in the south)."""

app = typer.Typer(add_completion=False)
logger = logging.getLogger("ancestry_held_out")


@app.command()
def read(
    pgen: Path,
    panel_dir: Path,
    out: Path,
    people: Path,
    panels: str = "1000g,hgdp_1kg",
    assembly: str = "GRCh38",
    shard: int = 0,
    shards: int = 1,
) -> None:
    """Read each person of `people` (iid, population, superpop; tab-separated, a header) from `pgen` through
    `load`, once, at the panels' sites, and keep their dosage at each panel's sites. Every `shards`-th person from
    `shard` on, so several processes can share the list; give each its own `JUST_VCF_CACHE_DIR`, which is cleared
    after every person."""
    models = {name: load_pca_panel(panel_dir, name, assembly) for name in panels.split(",")}
    # The rows `site_dosages` reads are the ones at a panel's position: the restricted load keeps every row there,
    # whatever its alleles, as a load of the whole fileset has them (RM372).
    sites = pl.concat([model.sites.select("chrom", "pos") for model in models.values()]).unique().sort("chrom", "pos")
    for name in models:
        (out / name).mkdir(parents=True, exist_ok=True)
    chosen = pl.read_csv(people, separator="\t").sort("iid")
    log = out / f"read.{shard}.tsv"
    # Anyone any log names is read already, whichever shard read them, so a run with another shard count resumes.
    seen = {iid for done in sorted(out.glob("read.*.tsv")) for iid in pl.read_csv(done, separator="\t", infer_schema=False)["iid"].to_list()}
    for n, (iid, population, superpop) in enumerate(chosen.select("iid", "population", "superpop").iter_rows()):
        if n % shards != shard or iid in seen:
            continue
        start = time.monotonic()
        loaded = load(pgen, sample=iid, sites=sites)
        facet = facet_of(loaded)
        row = {"iid": iid, "population": population, "superpop": superpop, "assembly_label": facet.assembly_label or ""}
        for name, model in models.items():
            counts = site_dosages(loaded, facet, model.sites)
            np.save(out / name / f"{iid}.npy", counts.dosage.astype(np.float32))
            row[f"{name}_used"] = counts.n_used
        clear_cache()
        row["seconds"] = round(time.monotonic() - start, 1)
        with log.open("a") as handle:
            if handle.tell() == 0:
                handle.write("\t".join(row) + "\n")
            handle.write("\t".join(str(value) for value in row.values()) + "\n")
        print(f"{iid} {population}: {row} ", flush=True)


def _people(out: Path, panel: str) -> tuple[pl.DataFrame, list[np.ndarray]]:
    """Everyone `read` wrote for `panel`, sorted by IID, and their dosages."""
    table = pl.concat([pl.read_csv(log, separator="\t", infer_schema=False) for log in sorted(out.glob("read.*.tsv"))])
    table = table.select("iid", "population", "superpop").unique().sort("iid")
    table = table.filter(pl.col("iid").map_elements(lambda iid: (out / panel / f"{iid}.npy").exists(), return_dtype=pl.Boolean))
    return table, [np.load(out / panel / f"{iid}.npy").astype(np.float64) for iid in table["iid"]]


def _iid_key(iid: str) -> int:
    """A stable integer for an IID: its SHA-256, never Python's `hash()`, which is salted per process."""
    return int.from_bytes(hashlib.sha256(iid.encode("utf-8")).digest(), "big")


def _masks(n_sites: int, iids: list[str], seed: int) -> list[np.ndarray]:
    """One uniform number per site and person: a site is gone at share `level` where its number is below it, so a
    person loses the same sites and more as the share grows. Each person's numbers come from the seed and their IID
    alone (RM390), so reading someone else does not redraw them; until RM390 they were handed out in roster order."""
    return [np.random.default_rng([seed, _iid_key(iid)]).random(n_sites) for iid in iids]


@app.command()
def curve(
    panel_dir: Path,
    panel: str,
    out: Path,
    assembly: str = "GRCh38",
    levels: str = LEVELS,
    seed: int = SEED,
    population_map: str = HGDP_TO_1KG,
) -> None:
    """The missing-sites curve on the people read: label accuracy and the share placed as with every site.

    `population_map` names, for a person's population, the panel populations that count as theirs
    (`Han=CHB|CHS,...`): HGDP and 1000 Genomes sampled some of the same peoples under other labels. A person who is
    one of the panel's reference samples (by IID) is voted with their own sample left out, as the drawn-people runs
    leave theirs out; the panel's factors still hold them, so on such a panel the curve is not a held-out one, and the
    first line says how many people that is."""
    model = load_pca_panel(panel_dir, panel, assembly)
    pca = model.pca
    pops, sups = model.populations.astype(str), model.superpops.astype(str)
    table, dosages = _people(out, panel)
    reference_iids = pl.read_parquet(panel_paths(panel_dir, panel, assembly)["refpcs"], columns=["iid"])["iid"].cast(pl.String).to_numpy()
    others = [reference_iids != iid for iid in table["iid"]]
    inside = sum(int((~keep).sum() > 0) for keep in others)
    mapping = {key: set(value.split("|")) for key, value in (pair.split("=") for pair in population_map.split(",") if pair)}
    # A person's own label counts as well as the mapped ones: `hgdp_1kg` holds both HGDP's `Yoruba` and 1000 Genomes' `YRI`.
    own = [mapping.get(population, set()) | {population} for population in table["population"]]
    table = table.with_columns(pl.Series("has_population", [bool(names & set(pops.tolist())) for names in own]))
    draws = _masks(pca.U.shape[0], table["iid"].to_list(), seed)
    has_pop = table["has_population"].to_numpy()
    has_sup = table["superpop"].is_in(sorted(set(sups.tolist()))).to_numpy()
    print(
        f"{panel}: {table.height} people, {int(has_pop.sum())} of a population it holds, {int(has_sup.sum())} of a broad group it holds, "
        f"{inside} of them its own reference samples (left out of their own vote; not held out of its factors)"
    )
    print("removed | method | population accuracy | broad accuracy | same population | same broad group")

    def votes(coords: np.ndarray, keep: np.ndarray) -> tuple[str, str]:
        reference = pca.pcs_ref[keep]
        return knn_vote(reference, pops[keep], coords, model.knn_k)[0], knn_vote(reference, sups[keep], coords, model.knn_k)[0]

    with threadpool_limits(limits=1, user_api="blas"):
        full = [votes(project_dosage(pca, dosage), keep) for dosage, keep in zip(dosages, others, strict=True)]
        for level in (float(x) for x in levels.split(",")):
            for method in ("mean", "read"):
                pop_right = sup_right = same_pop = same_sup = 0
                for n, (dosage, draw) in enumerate(zip(dosages, draws, strict=True)):
                    masked = np.where(draw < level, DEFAULT_MISSING, dosage)
                    coords = project_samples(pca, masked.reshape(-1, 1).copy())[0] if method == "mean" else project_dosage(pca, masked)
                    placed = votes(coords, others[n])
                    pop_right += placed[0] in own[n]
                    sup_right += placed[1] == table["superpop"][n]
                    same_pop += placed[0] == full[n][0]
                    same_sup += placed[1] == full[n][1]
                shares = (
                    pop_right / max(int(has_pop.sum()), 1),
                    sup_right / max(int(has_sup.sum()), 1),
                    same_pop / len(dosages),
                    same_sup / len(dosages),
                )
                print(f"{level:.2f} | {method} | " + " | ".join(f"{x:.3f}" for x in shares), flush=True)


@app.command("range")
def range_(
    panel_dir: Path,
    panel: str,
    out: Path,
    assembly: str = "GRCh38",
    levels: str = "0,0.4,0.6,0.8",
    cuts: str = CUTS,
    resolution: str = "superpop",
    seed: int = SEED,
) -> None:
    """RM363's distance ratio on the people read, at each share of sites removed; one row per person and share
    in OUT/<panel>/range.tsv, and per population the share flagged at each cut."""
    model = load_pca_panel(panel_dir, panel, assembly)
    pca = model.pca
    labels = (model.populations if resolution == "population" else model.superpops).astype(str)
    table, dosages = _people(out, panel)
    draws = _masks(pca.U.shape[0], table["iid"].to_list(), seed)
    rows = []
    for level in (float(x) for x in levels.split(",")):
        for n, (dosage, draw) in enumerate(zip(dosages, draws, strict=True)):
            masked = np.where(draw < level, DEFAULT_MISSING, dosage)
            with threadpool_limits(limits=1, user_api="blas"):
                coords = project_dosage(pca, masked)
            leader, votes = knn_vote(pca.pcs_ref, labels, coords, model.knn_k)
            fit = panel_fit(model, masked, labels, coords, leader, cut=float("inf"))
            members = np.flatnonzero(labels == leader)
            nearest = members[np.argsort(np.linalg.norm(pca.pcs_ref[members] - coords, axis=1), kind="stable")[: model.knn_k]]
            stored = np.median([neighbour_distance(pca.pcs_ref, pca.pcs_ref[m], model.knn_k, exclude=(int(m),)) for m in nearest])
            rows.append(
                {
                    "iid": table["iid"][n],
                    "population": table["population"][n],
                    "superpop": table["superpop"][n],
                    "removed": level,
                    "sites_read": int(np.count_nonzero(masked != DEFAULT_MISSING)),
                    "leader": leader,
                    "vote": votes[leader],
                    "distance": fit["neighbour_distance"],
                    "ratio": fit.get("neighbour_distance_ratio"),
                    "rank": fit.get("neighbour_distance_rank"),
                    "stored_ratio": fit["neighbour_distance"] / float(stored),
                }
            )
        print(f"{level:.2f} done", flush=True)
    frame = pl.DataFrame(rows)
    frame.write_csv(out / panel / "range.tsv", separator="\t")
    flagged = [pl.col("ratio").gt(float(cut)).mean().round(2).alias(f">{cut}") for cut in cuts.split(",")]
    with pl.Config(tbl_rows=200, tbl_cols=30, tbl_width_chars=250):
        print(frame.group_by("superpop", "population", "removed").agg(pl.len().alias("n"), pl.col("ratio").median().round(2).alias("median"), *flagged).sort("superpop", "population", "removed"))


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    app()
