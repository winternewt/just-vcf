"""How far apart the files `carriers_only` must refuse and those it must answer lie (RM404), as counts and shares alone.

The check (`just_vcf.ancestry.sites.carriers_only`) compares the homozygous-reference sites a file was read at with the
number the panel's frequencies predict there. This measures that share, "found over predicted", seven ways:

- `people`: real people's dosages at a PCA panel's sites, as `scripts/ancestry_held_out.py read` wrote them
  (`<dir>/<panel>/<iid>.npy`, `<dir>/people.tsv`): the share of a complete reading, what the placement does as fewer of
  the person's `0/0` sites are written, and the share of one person taken out of a VCF called on k people.
- `files`: the share, the facet's type and what its silence means, for each file of a list (one path a line).
- `close`: made-up people of one of two close groups, the names both estimators give as fewer `0/0` sites are written.
- `gvcf`: a public whole genome written as a gVCF that has a record at some of the panels' sites only and read back by
  `load`: every estimator's answer, checked and with the check taken away, where the sites without a record are the
  person's reference sites and where they are any sites.
- `cuts`: what each cut answers of files that write half or more of the person's `0/0` sites, of files that lack sites whatever
  the genotype, and of complete ones: how many, and how many of them under another name than the file read whole.
- `complete`: the share of complete readings alone, of people of every region of HGDP and 1000 Genomes, or of AADR's living
  people of the whole world, against every panel (Africans on the European one, say), whole and cut to a few sites at random.
- `small`: the share of complete readings of made-up people on the 198-site panel of `tests/test_ancestry.py`, 41 sites read.

Only public genomes belong in `files` (docs/PGP_HMS.md, docs/PROVENANCE.md). Nothing here prints a genotype or a path.

    uv run python scripts/ancestry_carriers_only.py people HELDOUT_DIR PANEL_DIR 1000g
    uv run python scripts/ancestry_carriers_only.py files LIST --pca GRCh38:PANEL_DIR:1000g --prive REFERENCE_DIR
    uv run python scripts/ancestry_carriers_only.py close WORK_DIR
    uv run python scripts/ancestry_carriers_only.py gvcf WORK_DIR GENOME --pca GRCh38:DIR:1000g --vote GRCh38:DIR:PANEL
        --counts GRCh38:DIR:PANEL --prive REFERENCE_DIR
    uv run python scripts/ancestry_carriers_only.py cuts GRCh38:PANEL_DIR:1000g --people HELDOUT_DIR
    uv run python scripts/ancestry_carriers_only.py cuts GRCh37:PANEL_DIR:aadr_ho --genome PATH
    uv run python scripts/ancestry_carriers_only.py complete --genotypes HGDP_WORK_DIR --pca GRCh38:DIR:1000g --counts GRCh38:DIR:PANEL
    uv run python scripts/ancestry_carriers_only.py complete --aadr AADR_DIR --prive REFERENCE_DIR --counts GRCh37:DIR:PANEL
    uv run python scripts/ancestry_carriers_only.py complete --genome PATH --pca GRCh37:DIR:aadr_ho --prive REFERENCE_DIR
    uv run python scripts/ancestry_carriers_only.py small WORK_DIR

`HGDP_WORK_DIR` is the work directory of `scripts/ancestry_hgdp_panels.py` (`people.parquet`, `sites.parquet`, `copies.npy`).
"""

import sys
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

import numpy as np
import polars as pl
import typer

from just_vcf import Loaded, liftover, load, resolve_ref
from just_vcf.ancestry import (
    AncestryPanel,
    _counts_reading,
    aadr,
    ancient,
    ancient_mixture,
    classify_frequency,
    f4,
    f4_ratio,
    frequency,
    group_mixture,
    infer_ancestry,
    load_panel,
    load_pca_panel,
    pca,
    prive,
    prive_proportions,
    vote,
    vote_ancestry,
)
from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.ancestry.eigenstrat import MISSING, read_anno, read_genotypes, read_ind, read_snp
from just_vcf.ancestry.sites import MIN_REFERENCE_SHARE, carriers_only, facet_of, panel_carriers_only, panel_sites, site_dosages

app = typer.Typer(add_completion=False, help=__doc__)
WRITTEN = (0.0, 0.1, 0.25, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0)
"""The share of a person's `0/0` sites a file writes."""
ANY_WRITTEN = (0.25, 0.4, 0.5, 0.75)
"""The share of all sites a file has a record at, whatever the genotype."""
ANSWERED = "\tanswered\tof them broad group moved\tof them population moved"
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
        shares, broad, fine, moved, passed = [], 0, 0, [], [0, 0, 0]
        for row, (iid, (name0, population0, mix0)) in enumerate(whole.items()):
            left = reading(row, iid)
            shares.append(found_over_predicted(left, frequency))
            name, population, mix = place(left)
            broad, fine = broad + (name != name0), fine + (population != population0)
            moved.append(sum(abs(mix[g] - mix0[g]) for g in mix) / 2)
            if shares[-1] >= MIN_REFERENCE_SHARE:
                passed = [n + new for n, new in zip(passed, (1, name != name0, population != population0), strict=True)]
        print(f"{first}\t{spread(shares)}\t{broad}/{len(whole)}\t{fine}/{len(whole)}\t{np.median(moved):.3f} {max(moved):.3f}\t{passed[0]}\t{passed[1]}\t{passed[2]}", flush=True)

    print("0/0 written\tshare lowest median highest\tbroad group moved\tpopulation moved\tbroad shares moved by (median, highest)" + ANSWERED)
    for written in WRITTEN:

        def fewer(row: int, iid: str, written: float = written) -> np.ndarray:
            dropped = (dosages[iid] == 0) & (np.random.default_rng([seed, row]).random(frequency.size) >= written)
            return np.where(dropped, DEFAULT_MISSING, dosages[iid])

        report(f"{written:.2f}", fewer)

    print("any site written\tshare lowest median highest\tbroad group moved\tpopulation moved\tbroad shares moved by (median, highest)" + ANSWERED)
    for written in ANY_WRITTEN:

        def thinned(row: int, iid: str, written: float = written) -> np.ndarray:
            return np.where(np.random.default_rng([seed, row]).random(frequency.size) < written, dosages[iid], DEFAULT_MISSING)

        report(f"{written:.2f}", thinned)

    print("people called together\tshare lowest median highest\tbroad group moved\tpopulation moved\tbroad shares moved by (median, highest)" + ANSWERED)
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


CHECKS = {pca: "panel_carriers_only", prive: "panel_carriers_only", vote: "carriers_only", frequency: "carriers_only", _counts_reading: "carriers_only"}
"""Where each estimator finds the check."""
KEPT = {
    "reference sites": (0.01, 0.25, 0.5, 0.6, 0.75),
    "any sites": (0.5,),
}
"""Which sites may lack a record, and the share of those that have one."""
F4_ROLES = {"source": "vindija", "sister": "altai", "outgroup": "chimp", "baseline": "africa"}


def shares_of(answer: object) -> dict[str, float]:
    """An answer's shares over groups; the f4 ratio's one share and the rest of it."""
    share = getattr(answer, "share", None)
    if share is not None:
        return {"source": share, "baseline": 1 - share}
    return getattr(answer, "shares", None) or getattr(answer, "proportions", None) or getattr(answer, "probabilities", None) or {}


def moved_by(answer: object, whole: object) -> float:
    a, b = shares_of(answer), shares_of(whole)
    return sum(abs(a.get(g, 0.0) - b.get(g, 0.0)) for g in a | b) / 2


def name_of(answer: object) -> str:
    """The group named; the ancient mixture names none, so its largest share."""
    if not answer:
        return f"none ({answer.reason})"
    return getattr(answer, "estimate", None) or max(shares_of(answer), key=shares_of(answer).get)


@app.command()
def gvcf(
    work: Path,
    genome: Path,
    pca_panel: Annotated[list[str], typer.Option("--pca", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006 (typer reads the default)
    vote_panel: Annotated[list[str], typer.Option("--vote", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006
    counts_panel: Annotated[list[str], typer.Option("--counts", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006
    prive_dir: Annotated[Path | None, typer.Option("--prive")] = None,
    seed: int = 404,
) -> None:
    """A gVCF with records at some of the panels' sites only."""
    sys.path.insert(0, str(Path(__file__).parents[1] / "tests"))
    from ancestry_drift import write_gvcf  # the made-up file lives with the tests that pin it

    work.mkdir(parents=True, exist_ok=True)
    estimators: dict[str, Callable[[Loaded], object]] = {}
    tables: list[tuple[str, pl.DataFrame]] = []
    for text in pca_panel:
        assembly, directory, name = text.split(":")
        tables.append((assembly, load_pca_panel(Path(directory), name, assembly).sites))
        estimators[f"infer_ancestry {name}"] = lambda f, d=Path(directory), n=name: infer_ancestry(f, d, n, jackknife=False, check_range=False)
    for text in vote_panel:
        assembly, directory, name = text.split(":")
        tables.append((assembly, load_pca_panel(Path(directory), name, assembly).sites))
        estimators[f"vote_ancestry {name}"] = lambda f, d=Path(directory), n=name: vote_ancestry(f, d, n)
    for text in counts_panel:
        assembly, directory, name = text.split(":")
        panel = load_panel(Path(directory), name, assembly)
        tables.append((assembly, panel_sites(panel.table.select("chrom", "pos", pl.col("ref").alias("ref_allele"), pl.col("alt").alias("effect_allele")))))
        if set(F4_ROLES.values()) <= set(panel.groups):
            estimators[f"f4_ratio {name}"] = lambda f, p=panel: f4_ratio(f, p, **F4_ROLES)
        elif "steppe" in panel.groups:
            estimators[f"ancient_mixture {name}"] = lambda f, p=panel: ancient_mixture(f, p, n_bootstrap=20)
        else:
            estimators[f"classify_frequency {name}"] = lambda f, p=panel: classify_frequency(f, p)
            estimators[f"group_mixture {name}"] = lambda f, p=panel: group_mixture(f, p, n_bootstrap=0)
    if prive_dir is not None:
        table = pl.read_parquet(prive_dir / prive.REFERENCE_FILE, columns=["chr", "pos", "a0", "a1"])
        tables.append((prive.PRIVE_ASSEMBLY, panel_sites(table.select(pl.col("chr").alias("chrom"), "pos", pl.col("a0").alias("ref_allele"), pl.col("a1").alias("effect_allele")))))
        estimators["prive_proportions"] = lambda f: prive_proportions(f, prive_dir, n_bootstrap=0)
    (assembly,) = {a for a, _ in tables}
    # One record a position, and bases alone: an indel's REF would run over its neighbours.
    sites = pl.concat([t for _, t in tables]).unique(maintain_order=True)
    sites = sites.filter(
        pl.len().over("chrom", "pos") == 1, pl.col("ref_allele").str.len_bytes() == 1, pl.col("effect_allele").str.len_bytes() == 1,
        pl.col("chrom").is_in(list(map(str, range(1, 23)))),
    )  # fmt: skip
    loaded = load(genome)
    copies = site_dosages(loaded, facet_of(loaded), sites).dosage
    read = copies != DEFAULT_MISSING

    def answers(keep: np.ndarray) -> tuple[dict[str, object], dict[str, object]]:
        made = load(write_gvcf(work / "made.g.vcf", assembly, sites.rename({"ref_allele": "ref", "effect_allele": "alt"}), copies, keep))
        checked, unchecked = {}, {}
        for name, estimator in estimators.items():
            checked[name] = unchecked[name] = estimator(made)
            if checked[name].reason == "carriers_only":
                for module, check in CHECKS.items():
                    setattr(module, check, lambda *_: None)
                unchecked[name] = estimator(made)
                for module, check in CHECKS.items():
                    setattr(module, check, {"carriers_only": carriers_only, "panel_carriers_only": panel_carriers_only}[check])
        return checked, unchecked

    print("estimator\tsites without a record\tof those with one\tpanel read\tchecked\twith the check taken away\tshares moved by")
    whole, _ = answers(read)
    for name, answer in whole.items():
        print(f"{name}\tnone\t1.00\t{answer.n_sites_used / answer.n_sites_panel:.3f}\t{name_of(answer)}\t\t", flush=True)
    for without, levels in KEPT.items():
        for kept in levels:
            may_lack = copies == 0 if without == "reference sites" else read
            checked, unchecked = answers(read & ~(may_lack & (np.random.default_rng(seed).random(copies.size) >= kept)))
            for name, got in unchecked.items():
                moved = f"{moved_by(got, whole[name]):.3f}" if got and whole[name] else ""
                read_share = got.n_sites_used / got.n_sites_panel
                print(f"{name}\t{without}\t{kept:.2f}\t{read_share:.3f}\t{name_of(checked[name])}\t{name_of(got)}\t{moved}", flush=True)


CUTS = (0.75, 0.80, 0.85, 0.90, 0.95)
CUTS_KEPT = {"reference sites": (0.5, 0.6, 0.7, 0.75, 0.8, 0.9), "any sites": (0.25, 0.5)}


@app.command()
def cuts(
    pca_panel: Annotated[str, typer.Argument(help="ASSEMBLY:DIRECTORY:PANEL")],
    people: Annotated[Path | None, typer.Option(help="Each person there once: <dir>/<panel>/<iid>.npy")] = None,
    genome: Annotated[Path | None, typer.Option(help="One public genome, `draws` times")] = None,
    draws: int = 20,
    seed: int = 7,
) -> None:
    """What each cut lets through on one PCA panel, and how much of it is named otherwise than the same file read whole."""
    assembly, directory, panel = pca_panel.split(":")
    model = load_pca_panel(Path(directory), panel, assembly)
    frequency = model.pca.mean.ravel() / 2
    if people is not None:
        dosages = [np.load(path).astype(np.float64) for path in sorted((people / panel).glob("*.npy"))]
    else:
        assert genome is not None, "give --people or --genome"
        loaded = load(genome)
        dosages = [site_dosages(loaded, facet_of(loaded), model.sites).dosage.astype(np.float64)]

    def place(dosage: np.ndarray) -> tuple[str, str]:
        coords, reference = pca.project_dosage(model.pca, dosage), model.pca.pcs_ref
        return tuple(pca.knn_vote(reference, labels, coords, model.knn_k)[0] for labels in (model.superpops, model.populations))

    whole = [place(d) for d in dosages]
    rows = [("none", 1.0, found_over_predicted(d, frequency), False, False) for d in dosages]
    for row in range(len(dosages) if people is not None else draws):
        at = row if people is not None else 0
        dosage, (broad, population) = dosages[at], whole[at]
        for without, levels in CUTS_KEPT.items():
            for kept in levels:
                may_lack = (dosage == 0) | (without == "any sites")
                left = np.where(may_lack & (np.random.default_rng([seed, row]).random(dosage.size) >= kept), DEFAULT_MISSING, dosage)
                name = place(left)
                rows.append((without, kept, found_over_predicted(left, frequency), name[0] != broad, name[1] != population))
    table = pl.DataFrame(rows, schema=["without", "kept", "share", "broad", "population"], orient="row")
    counted = [pl.col("broad").sum(), pl.col("population").sum()]
    print("panel\tsites without a record\tof those with one\tfiles\tbroad group moved\tpopulation moved\tshare lowest\thighest")
    by_level = table.group_by("without", "kept", maintain_order=True).agg(pl.len(), low=pl.col("share").min().round(3), high=pl.col("share").max().round(3), *counted)
    for line in by_level.iter_rows():
        print(panel, *line, sep="\t")
    print("panel\tcut\tsites without a record\tfiles\tanswered\tof them broad group moved\tof them population moved")
    for cut in CUTS:
        passes = pl.col("share") >= cut
        by_cut = table.group_by("without", maintain_order=True).agg(
            pl.len(), passes.sum().alias("answered"), (pl.col("broad") & passes).sum(), (pl.col("population") & passes).sum()
        )
        for line in by_cut.iter_rows():
            print(panel, f"{cut:.2f}", *line, sep="\t")


@dataclass(frozen=True)
class Reading:
    """The sites one estimator reads of a panel, the frequency its check takes there, and the fewest sites it answers from."""

    name: str
    assembly: str
    sites: pl.DataFrame
    frequency: np.ndarray
    floor: int


def readings_of(pca_panel: list[str], counts_panel: list[str], prive_dir: Path | None) -> list[Reading]:
    found = []
    for text in pca_panel:
        assembly, directory, name = text.split(":")
        model = load_pca_panel(Path(directory), name, assembly)
        found.append(Reading(name, assembly, model.sites, model.pca.mean.ravel() / 2, round(pca.DEFAULT_COVERAGE_FLOOR * model.sites.height)))

    def counts(name: str, panel: AncestryPanel, table: pl.DataFrame, groups: list[str], floor: int) -> Reading:
        ac, an = (table.select(pl.col(f"{kind}_{g}").cast(pl.Float64) for g in groups).to_numpy() for kind in ("ac", "an"))
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.nanmean(ac / an, axis=1)
        sites = panel_sites(table.select("chrom", "pos", pl.col("ref").alias("ref_allele"), pl.col("alt").alias("effect_allele")))
        return Reading(name, panel.metadata.assembly, sites, mean, floor)

    for text in counts_panel:
        assembly, directory, name = text.split(":")
        panel = load_panel(Path(directory), name, assembly)
        if set(F4_ROLES.values()) <= set(panel.groups):
            sister, outgroup = F4_ROLES["sister"], F4_ROLES["outgroup"]
            differ = pl.col(f"ac_{sister}").cast(pl.Int64) * pl.col(f"an_{outgroup}") != pl.col(f"ac_{outgroup}").cast(pl.Int64) * pl.col(f"an_{sister}")
            least = dict.fromkeys(F4_ROLES.values(), 1) | {F4_ROLES["baseline"]: f4.DEFAULT_MIN_BASELINE_ALLELES}
            usable = _counts_reading._usable(panel, least, differ)
            # The check predicts from the baseline alone (RM406); the mean of the four is what it took before.
            found.append(counts(f"{name} (f4_ratio)", panel, usable, [F4_ROLES["baseline"]], f4.DEFAULT_MIN_SITES))
            found.append(counts(f"{name} (f4_ratio, mean of four)", panel, usable, list(least), f4.DEFAULT_MIN_SITES))
        elif "steppe" in panel.groups:
            least = dict.fromkeys(panel.groups, ancient.DEFAULT_MIN_ALLELES)
            found.append(counts(f"{name} (ancient_mixture)", panel, _counts_reading._usable(panel, least, None), list(least), ancient.DEFAULT_MIN_SITES))
        else:
            floor = max(frequency.FREQUENCY_MIN_SITES, round(pca.DEFAULT_COVERAGE_FLOOR * panel.table.height))
            found.append(counts(name, panel, panel.table, list(panel.groups), floor))
    if prive_dir is not None:
        table = pl.read_parquet(prive_dir / prive.REFERENCE_FILE)
        groups = [c for c in table.columns if c not in ("chr", "pos", "a0", "a1") and not c.startswith("load")]
        sites = panel_sites(table.select(pl.col("chr").alias("chrom"), "pos", pl.col("a0").alias("ref_allele"), pl.col("a1").alias("effect_allele")))
        found.append(Reading("prive", prive.PRIVE_ASSEMBLY, sites, table.select(groups).to_numpy().mean(axis=1), prive.DEFAULT_MIN_SITES))
    return found


AADR_PREFIX = "v66.p1_compatibility_HO.aadr"
THIN = (1_000, 2_000, 5_000)


@app.command()
def complete(
    genotypes: Annotated[Path | None, typer.Option(help="The work directory of ancestry_hgdp_panels.py")] = None,
    aadr_dir: Annotated[Path | None, typer.Option("--aadr", help="AADR's compatibility_HO release, read as aadr_ho is built from it")] = None,
    genome: Annotated[Path | None, typer.Option(help="One public genome")] = None,
    pca_panel: Annotated[list[str], typer.Option("--pca", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006 (typer reads the default)
    counts_panel: Annotated[list[str], typer.Option("--counts", help="ASSEMBLY:DIRECTORY:PANEL")] = [],  # noqa: B006
    prive_dir: Annotated[Path | None, typer.Option("--prive")] = None,
    draws: int = 20,
    most: Annotated[int, typer.Option(help="At most this many of AADR's people, evenly through its list")] = 1_000,
    seed: int = 404,
) -> None:
    """The share of complete readings, whole and cut to a few sites at random (one draw of sites for everyone)."""
    if genotypes is not None:
        roster = pl.read_parquet(genotypes / "people.parquet").filter(~pl.col("related"), ~pl.col("held_out"))
        regions = roster["region"].to_numpy()
        copies = np.load(genotypes / "copies.npy", mmap_mode="r")
        assert copies.shape[1] == roster.height, "one column a person neither related to another nor held out"
        read_at = pl.read_parquet(genotypes / "sites.parquet").select("chrom", pl.col("pos").cast(pl.UInt32), ref_allele="ref", effect_allele="alt").with_row_index("row")
    elif aadr_dir is not None:
        ind = read_ind(aadr_dir / f"{AADR_PREFIX}.patch.PUB.ind").with_row_index("row")
        living, _, _ = aadr._choose(ind, read_anno(aadr_dir / f"{AADR_PREFIX}.PUB.anno"), (-90.0, 90.0, -180.0, 180.0))
        living = living[np.unique(np.linspace(0, living.height - 1, min(most, living.height)).astype(int)).tolist()]
        regions = living["group"].to_numpy()
        snp = read_snp(aadr_dir / f"{AADR_PREFIX}.patch.PUB.snp")
        copies = read_genotypes(aadr_dir / f"{AADR_PREFIX}.patch.PUB.geno", ind.height, snp.height, living["row"].to_numpy())
        # The file counts `allele1`: as it stands where that is the panel's effect allele, else 2 less it.
        written = snp.with_row_index("row").select("row", "chrom", pl.col("pos").cast(pl.UInt32), "allele1", "allele2")
        read_at = pl.concat(
            written.select("row", "chrom", "pos", ref_allele=ref, effect_allele=effect, swapped=pl.lit(effect == "allele2"))
            for ref, effect in (("allele2", "allele1"), ("allele1", "allele2"))
        )
    else:
        assert genome is not None, "give --genotypes, --aadr or --genome"
        loaded, regions = load(genome), np.array(["genome"])
    print("panel\tregion\tpeople\tsites\tthe estimator's floor\tshare lowest\tmedian\t" + "\t".join(f"under {cut:.2f}" for cut in CUTS[:4]))
    for reading in readings_of(pca_panel, counts_panel, prive_dir):
        if genome is None:
            at = reading.sites.with_row_index("at").join(read_at, on=["chrom", "pos", "ref_allele", "effect_allele"], how="inner").sort("row")
            held, expected = np.array(copies[at["row"].to_numpy()]), reading.frequency[at["at"].to_numpy()]
            if aadr_dir is not None:
                held[held == MISSING] = -1
                turned = at["swapped"].to_numpy()[:, None] & (held >= 0)
                held = np.where(turned, 2 - held, held)
        else:
            held = site_dosages(loaded, facet_of(loaded), reading.sites).dosage.reshape(-1, 1)
            expected = reading.frequency
        stated = ~np.isnan(expected) & (held >= 0).any(axis=1)
        held, expected = held[stated], (1 - expected[stated]) ** 2

        def shares(rows: np.ndarray) -> np.ndarray:
            found, predicted = np.zeros(held.shape[1]), np.zeros(held.shape[1])
            for start in range(0, rows.size, 10_000):  # 3,001 people at 243,554 sites are 3 GB as floats
                some = rows[start : start + 10_000]
                found += (held[some] == 0).sum(axis=0)
                predicted += expected[some] @ (held[some] >= 0)
            return found / predicted

        def report(region: str, n_sites: int, share: np.ndarray) -> None:
            under = "\t".join(f"{int((share < cut).sum())}/{share.size}" for cut in CUTS[:4])
            people = int((regions == region).sum()) if region != "all" else regions.size
            print(f"{reading.name}\t{region}\t{people}\t{n_sites}\t{reading.floor}\t{share.min():.3f}\t{np.median(share):.3f}\t{under}", flush=True)

        whole = shares(np.arange(held.shape[0]))
        named = sorted(set(regions.tolist()))
        if len(named) > 10:  # AADR names its groups, hundreds of them: the ones lowest, and everyone
            report("all", held.shape[0], whole)
            named = sorted(named, key=lambda group: float(whole[regions == group].min()))[:8]
        for region in named:
            report(region, held.shape[0], whole[regions == region])
        for n_sites in sorted({*THIN, reading.floor}):
            if n_sites < held.shape[0]:
                rng = np.random.default_rng([seed, n_sites])
                report("all", n_sites, np.concatenate([shares(np.sort(rng.choice(held.shape[0], n_sites, replace=False))) for _ in range(draws)]))


@app.command()
def small(work: Path, n_people: int = 2_000, n_sites: int = 41, seed: int = 404) -> None:
    """Complete readings at the default floor of a very small panel: how often counting noise alone falls under a cut."""
    sys.path.insert(0, str(Path(__file__).parents[1] / "tests"))
    from test_ancestry import SEED, _small_panel  # the panel lives with the test that reads 41 of its sites

    work.mkdir(parents=True, exist_ok=True)
    panel_dir, _, freqs = _small_panel(work, {str(c): 9 for c in range(1, 23)}, SEED + 198)
    expected = (1 - load_pca_panel(panel_dir, "small", "GRCh37").pca.mean.ravel() / 2) ** 2
    rng = np.random.default_rng(seed)
    print("group\tpanel sites\tsites read\tpeople\tshare lowest\t" + "\t".join(f"under {cut:.2f}" for cut in CUTS[:4]))
    for group, frequencies in freqs.items():
        shares = []
        for _ in range(n_people):
            copies, read = rng.binomial(2, frequencies), rng.choice(expected.size, n_sites, replace=False)
            shares.append((copies[read] == 0).sum() / expected[read].sum())
        under = "\t".join(f"{(np.array(shares) < cut).mean():.3f}" for cut in CUTS[:4])
        print(f"{group}\t{expected.size}\t{n_sites}\t{n_people}\t{min(shares):.3f}\t{under}")


if __name__ == "__main__":
    app()
