"""How far apart the files `carriers_only` must refuse and those it must answer lie (RM404), as counts and shares alone.

The check (`just_vcf.ancestry.sites.carriers_only`) compares the homozygous-reference sites a file was read at with the
number the panel's frequencies predict there. This measures that share, "found over predicted", three ways:

- `people`: real people's dosages at a PCA panel's sites, as `scripts/ancestry_held_out.py read` wrote them
  (`<dir>/<panel>/<iid>.npy`, `<dir>/people.tsv`): the share of a complete reading, what the placement does as fewer of
  the person's `0/0` sites are written, and the share of one person taken out of a VCF called on k people.
- `files`: the share, the facet's type and what its silence means, for each file of a list (one path a line).
- `close`: made-up people of one of two close groups, the names both estimators give as fewer `0/0` sites are written.

Only public genomes belong in `files` (docs/PGP_HMS.md, docs/PROVENANCE.md). Nothing here prints a genotype or a path.

    uv run python scripts/ancestry_carriers_only.py people HELDOUT_DIR PANEL_DIR 1000g
    uv run python scripts/ancestry_carriers_only.py files LIST --pca GRCh38:PANEL_DIR:1000g --prive REFERENCE_DIR
    uv run python scripts/ancestry_carriers_only.py close WORK_DIR
"""

import sys
from collections.abc import Callable
from pathlib import Path
from typing import Annotated

import numpy as np
import polars as pl
import typer

from just_vcf import liftover, load, resolve_ref
from just_vcf.ancestry import load_pca_panel, pca, prive
from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.ancestry.sites import facet_of, panel_sites, site_dosages

app = typer.Typer(add_completion=False, help=__doc__)
WRITTEN = (0.0, 0.1, 0.25, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0)
"""The share of a person's `0/0` sites a file writes."""
COHORTS = (1, 2, 3, 5, 10, 20, 40)


def found_over_predicted(dosage: np.ndarray, frequency: np.ndarray) -> float:
    """The check's share: homozygous-reference sites read, over `sum (1 - f)^2` at the sites read."""
    read = (dosage != DEFAULT_MISSING) & ~np.isnan(frequency)
    predicted = float(((1 - frequency[read]) ** 2).sum())
    return float((dosage[read] == 0).sum()) / predicted if predicted else float("nan")


def spread(values: list[float]) -> str:
    v = np.asarray(values)
    return f"{v.min():.3f} {np.median(v):.3f} {v.max():.3f}"


@app.command()
def people(heldout: Path, panel_dir: Path, panel: str, assembly: str = "GRCh38", seed: int = 404) -> None:
    """Real people at a PCA panel's sites."""
    model = load_pca_panel(panel_dir, panel, assembly)
    frequency = model.pca.mean.ravel() / 2
    roster = pl.read_csv(heldout / "people.tsv", separator="\t")
    dosages = {iid: np.load(heldout / panel / f"{iid}.npy").astype(np.float64) for iid in roster["iid"] if (heldout / panel / f"{iid}.npy").exists()}
    group = dict(roster.select("iid", "superpop").iter_rows())
    print(f"{len(dosages)} people on {panel}, {frequency.size} sites; share found over predicted: lowest, median, highest")
    print("complete reading\tall\t" + spread([found_over_predicted(d, frequency) for d in dosages.values()]))
    for name in sorted(set(group.values())):
        shares = [found_over_predicted(d, frequency) for iid, d in dosages.items() if group[iid] == name]
        if shares:
            print(f"complete reading\t{name} ({len(shares)})\t{spread(shares)}")

    def place(dosage: np.ndarray) -> tuple[str, str, dict[str, float]]:
        coords, reference = pca.project_dosage(model.pca, dosage), model.pca.pcs_ref
        broad, fine = (pca.knn_vote(reference, labels, coords, model.knn_k)[0] for labels in (model.superpops, model.populations))
        return broad, fine, pca.centroid_proportions(reference, model.superpops, coords)

    whole = {iid: place(d) for iid, d in dosages.items()}

    def report(first: str, reading: Callable[[int, str], np.ndarray]) -> None:
        shares, broad, fine, moved = [], 0, 0, []
        for row, (iid, (name0, population0, mix0)) in enumerate(whole.items()):
            left = reading(row, iid)
            shares.append(found_over_predicted(left, frequency))
            name, population, mix = place(left)
            broad, fine = broad + (name != name0), fine + (population != population0)
            moved.append(sum(abs(mix[g] - mix0[g]) for g in mix) / 2)
        print(f"{first}\t{spread(shares)}\t{broad}/{len(whole)}\t{fine}/{len(whole)}\t{np.median(moved):.3f} {max(moved):.3f}", flush=True)

    print("0/0 written\tshare lowest median highest\tbroad group moved\tpopulation moved\tbroad shares moved by (median, highest)")
    for written in WRITTEN:

        def fewer(row: int, iid: str, written: float = written) -> np.ndarray:
            dropped = (dosages[iid] == 0) & (np.random.default_rng([seed, row]).random(frequency.size) >= written)
            return np.where(dropped, DEFAULT_MISSING, dosages[iid])

        report(f"{written:.2f}", fewer)

    print("people called together\tshare lowest median highest\tbroad group moved\tpopulation moved\tbroad shares moved by (median, highest)")
    iids = list(dosages)
    for size in COHORTS:

        def together(row: int, iid: str, size: int = size) -> np.ndarray:
            others = np.random.default_rng([seed, row, size]).choice([i for i in iids if i != iid], size - 1, replace=False)
            return np.where(np.any([dosages[i] > 0 for i in (iid, *others)], axis=0), dosages[iid], DEFAULT_MISSING)

        report(str(size), together)


@app.command()
def files(
    listed: Path,
    pca_panel: Annotated[list[str], typer.Option("--pca", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006 (typer reads the default)
    prive_dir: Annotated[Path | None, typer.Option("--prive")] = None,
    lift: Annotated[Path | None, typer.Option(help="A chain: each file is lifted through it first")] = None,
    reference: Annotated[Path | None, typer.Option(help="The reference store the lift reads")] = None,
) -> None:
    """Each file of LISTED (a label, a tab, a path) at every panel on its assembly."""
    print("label\ttype\tsilence\tassembly\tpanel\tsites\tread\tas reference\tsilent\tshare")
    panels = {}
    for text in pca_panel:
        assembly, directory, name = text.split(":")
        model = load_pca_panel(Path(directory), name, assembly)
        panels[name] = (assembly, model.sites, model.pca.mean.ravel() / 2)
    if prive_dir is not None:
        table = pl.read_parquet(prive_dir / prive.REFERENCE_FILE, columns=["chr", "pos", "a0", "a1"])
        names = [c for c in pl.read_parquet_schema(prive_dir / prive.REFERENCE_FILE) if c not in table.columns and not c.startswith("load")]
        frequency = pl.read_parquet(prive_dir / prive.REFERENCE_FILE, columns=names).to_numpy().mean(axis=1)
        sites = panel_sites(table.select(pl.col("chr").alias("chrom"), "pos", pl.col("a0").alias("ref_allele"), pl.col("a1").alias("effect_allele")))
        panels["prive"] = (prive.PRIVE_ASSEMBLY, sites, frequency)
    for line in listed.read_text().splitlines():
        label, path = line.split("\t")
        try:
            loaded = load(Path(path))
            if lift is not None:
                loaded = liftover(resolve_ref(loaded, reference), lift, reference).loaded
        except Exception as error:  # noqa: BLE001 (one unreadable upload must not end the survey; its class is reported)
            print(f"{label}\tnot read: {type(error).__name__}", flush=True)
            continue
        for facet_id in loaded.facets.select("facet_id").collect().to_series().sort():
            facet = facet_of(loaded, facet_id)
            row = loaded.facets.filter(pl.col("facet_id") == facet_id).select("callset_type", "absence_means").collect().row(0)
            on = [(name, *panel[1:]) for name, panel in panels.items() if panel[0] == facet.assembly_label]
            if not on:
                print(f"{label}\t{row[0]}\t{row[1]}\t{facet.assembly_label}\tno panel on it", flush=True)
            for name, sites, frequency in on:
                read = site_dosages(loaded, facet, sites)
                share = found_over_predicted(read.dosage, frequency)
                counts = f"{sites.height}\t{read.n_used}\t{read.n_absent_as_reference}\t{read.n_silent}"
                print(f"{label}\t{row[0]}\t{row[1]}\t{facet.assembly_label}\t{name}\t{counts}\t{share:.3f}", flush=True)


@app.command()
def close(work: Path, n_people: int = 20) -> None:
    """The test's two close groups (`tests/test_ancestry_carriers_only.py`), read with fewer and fewer `0/0` sites written."""
    sys.path.insert(0, str(Path(__file__).parents[1] / "tests"))
    from test_ancestry_carriers_only import GROUPS, OWN, World  # the made-up panel lives with the test that pins it

    from just_vcf.ancestry import infer_ancestry, prive_proportions

    work.mkdir(parents=True, exist_ok=True)
    world = World(work, n_people=n_people)
    for module in (pca, prive):
        module.panel_carriers_only = lambda *_: None
    frequency = load_pca_panel(work, "close", "GRCh37").pca.mean.ravel() / 2
    print("0/0 written\tshare lowest median highest\tneighbours wrong\tPrivé's method wrong\town share by it (median)")
    for written in WRITTEN:
        shares, wrong, own = [], [0, 0], []
        for row, copies in enumerate(world.people):
            keep = (copies > 0) | (np.random.default_rng([404, row]).random(copies.size) < written)
            loaded = world.listed(copies, keep)
            shares.append(found_over_predicted(np.where(keep, copies, DEFAULT_MISSING).astype(float), frequency))
            near = infer_ancestry(loaded, work, "close", jackknife=False, check_range=False)
            mixed = prive_proportions(loaded, work / "prive", n_bootstrap=0)
            wrong[0] += near.estimate != OWN
            wrong[1] += mixed.estimate != GROUPS[OWN]
            own.append(mixed.proportions[GROUPS[OWN]])
        print(f"{written:.2f}\t{spread(shares)}\t{wrong[0]}/{n_people}\t{wrong[1]}/{n_people}\t{np.median(own):.3f}", flush=True)


if __name__ == "__main__":
    app()
