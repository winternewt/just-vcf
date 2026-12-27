"""Population inference against real reference panels, opt-in: `JUST_VCF_ANCESTRY_DIR`.

The directory may hold Privé's reference as `build_prive_reference` writes it, and any number of
reference-PCA panels in just-prs's layout. Each test skips when its kind of panel is not there. The
persons are synthetic, drawn from the panel itself, so the expected answer comes from the panel. One
test runs always: the reference-PCA panels' checks, on a synthetic panel.
"""

import json
from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")

from just_vcf import load  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    build_pca_panel,
    continental_of,
    infer_ancestry,
    load_pca_panel,
    prive_proportions,
    to_continental,
)
from just_vcf.ancestry._projection import DEFAULT_MISSING, project_samples  # noqa: E402
from just_vcf.ancestry.pca import PcaPanel, knn_vote, loo_accuracy, panel_paths, project_dosage  # noqa: E402
from just_vcf.ancestry.prive import META_FILE, REFERENCE_FILE  # noqa: E402
from just_vcf.assembly import ASSEMBLY_LENGTHS  # noqa: E402
from just_vcf.schema import canonical_chrom  # noqa: E402

SEED = 20261022
GT_TEXT = {0: "0/0", 1: "0/1", 2: "1/1"}


def write_vcf(path: Path, assembly: str, rows: list[tuple[str, int, str, str, int]]) -> Path:
    """A one-sample VCF of `(chrom, pos, ref, alt, dosage)` rows, contig lengths from `assembly`."""
    lengths = ASSEMBLY_LENGTHS[assembly]
    contigs = sorted({chrom for chrom, *_ in rows}, key=lambda c: (len(canonical_chrom(c)), canonical_chrom(c)))
    meta = ["##fileformat=VCFv4.2"]
    meta += [f"##contig=<ID={c},length={next(iter(lengths[canonical_chrom(c)]))}>" for c in contigs if canonical_chrom(c) in lengths]
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    body = [f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{GT_TEXT[d]}" for c, p, r, a, d in rows]
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


def test_prive_places_people_drawn_from_its_groups(ancestry_dir: Path, tmp_path: Path) -> None:
    """A person drawn from one group's frequencies at 50,000 sites lands on that group's continent."""
    if not (ancestry_dir / REFERENCE_FILE).exists():
        pytest.skip(f"no {REFERENCE_FILE} under {ancestry_dir}")
    meta = json.loads((ancestry_dir / META_FILE).read_text())
    groups = ["Africa (West)", "Japan", "United Kingdom"]
    sites = (
        pl.scan_parquet(ancestry_dir / REFERENCE_FILE)
        .select("chr", "pos", "a0", "a1", *groups)
        .filter(pl.col("chr").is_in([str(n) for n in range(1, 23)]))
        .collect()
        .unique(subset=["chr", "pos"], keep="none")
        .sample(n=50_000, seed=SEED)
        .sort(pl.col("chr").cast(pl.Int32), "pos")
    )
    rng = np.random.default_rng(SEED)
    for group in groups:
        dosage = rng.binomial(2, sites[group].to_numpy())
        rows = list(zip(sites["chr"], sites["pos"], sites["a0"], sites["a1"], dosage.tolist(), strict=True))
        loaded = load(write_vcf(tmp_path / f"{group}.vcf", meta["build"], rows))
        result = prive_proportions(loaded, ancestry_dir)
        assert result, result.detail
        assert result.n_sites_used == sites.height
        continental = to_continental(result.proportions, result.group_to_continental)
        assert continental_of(result.estimate) == continental_of(group)
        assert continental[continental_of(group)] >= 0.8, (group, result.proportions)


PEOPLE_PER_GROUP = 12
SPLIT_VOTE = 0.2
"""How far behind its leader a group may be in the panel's own vote and still be where a drawn person lands, as a
share of the neighbours: at 20 of them, two changing sides. Nearer than that the panel itself does not settle
the person. A choice; on the real panels it decides one person in 216 (2026-12-16)."""


def expected_counts(model: PcaPanel, i: int) -> np.ndarray:
    """Reference sample `i`'s expected ALT count at each site, from the panel's low-rank factors (U·diag(s)·Vᵀ,
    unstandardised)."""
    return np.clip(model.pca.U @ (model.pca.s * model.pca.V[i]) * model.pca.std.ravel() + model.pca.mean.ravel(), 0, 2)


def drawn(expected: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """A person's genotypes with those expected counts: two alleles, each ALT at half the count.

    Never the expectation rounded. The factors leave out most of a person's variation, so a site expected at
    0.4 would round to 0 every time and pull the person to the panel's centre: on `1000g`, 11 of 12 Europeans then
    read AMR (2026-12-16)."""
    return rng.binomial(2, expected / 2)


def members(model: PcaPanel, per_group: int) -> list[int]:
    """Up to `per_group` reference samples of every group, evenly spaced through the panel."""
    picked = []
    for group in np.unique(model.superpops):
        index = np.flatnonzero(model.superpops == group)
        picked += index[np.linspace(0, len(index) - 1, min(per_group, len(index))).astype(int)].tolist()
    return picked


def misplaced(model: PcaPanel, people: dict[int, np.ndarray]) -> list[tuple[str, dict[str, float], dict[str, float]]]:
    """The people, by the reference sample each was made from, that the projection puts where the panel does not.

    What the panel says is its own neighbour vote for that sample, the sample itself left out: where groups meet
    along a cline (`aadr_ho`) it is often not the sample's label. The person is voted on with the same sample left
    out, and is misplaced when their group is more than `SPLIT_VOTE` behind the leader of the panel's own vote."""
    wrong = []
    for i, dosage in people.items():
        others = np.arange(len(model.superpops)) != i
        reference, labels = model.pca.pcs_ref[others], model.superpops[others]
        leader, own = knn_vote(reference, labels, model.pca.pcs_ref[i], model.knn_k)
        coords = project_dosage(model.pca, dosage)
        group, votes = knn_vote(reference, labels, coords, model.knn_k)
        behind = round((own[leader] - own.get(group, 0.0)) * model.knn_k)  # in neighbours: shares differ by float error
        if behind > round(SPLIT_VOTE * model.knn_k):
            wrong.append((str(model.superpops[i]), own, votes))
    return wrong


def check_panel(model: PcaPanel) -> None:
    """People drawn from the panel land where its own vote puts them. The same people with their genotypes moved to
    other sites all land in one place, so most are misplaced (48 of 60, 59 of 72 and 72 of 84 on the real panels):
    the check can fail.

    What it cannot show: that the panel's files are right about the genome. The people are drawn from the factors
    that project them, so a panel whose sites, REF or means are wrong throughout agrees with itself; only a real
    genome placed on it says otherwise (docs/ANCESTRY_PANELS.md)."""
    rng = np.random.default_rng(SEED)
    people = {i: drawn(expected_counts(model, i), rng) for i in members(model, PEOPLE_PER_GROUP)}
    assert not misplaced(model, people), model.name
    moved = {i: rng.permutation(dosage) for i, dosage in people.items()}
    assert len(misplaced(model, moved)) > len(moved) / 4, model.name


def test_people_drawn_from_a_synthetic_panel_land_where_it_puts_them(tmp_path: Path) -> None:
    """`check_panel` and the way through a VCF, on a synthetic panel of three separated groups: runs always."""
    rng = np.random.default_rng(SEED)
    groups, n_per_group, n_sites = ("North", "South", "West"), 40, 600
    pairs = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")]
    picked = [pairs[i] for i in rng.integers(0, len(pairs), n_sites)]
    # Over all 22 autosomes, so the VCFs' contig lines tell their assembly.
    sites = pl.DataFrame(
        {
            "chrom": [str(1 + i % 22) for i in range(n_sites)],
            "pos": [10_000 + 1_000 * (i // 22) for i in range(n_sites)],
            "ref": [r for r, _ in picked],
            "alt": [a for _, a in picked],
        }
    ).sort(pl.col("chrom").cast(pl.Int32), "pos")
    freqs = {group: rng.uniform(0.05, 0.95, n_sites) for group in groups}
    genotypes = np.hstack([rng.binomial(2, freqs[group][:, None] * np.ones((1, n_per_group))) for group in groups]).astype(np.int8)
    labels = pl.DataFrame(
        {
            "iid": [f"{group}{i}" for group in groups for i in range(n_per_group)],
            "superpop": [group for group in groups for _ in range(n_per_group)],
            "population": [group for group in groups for _ in range(n_per_group)],
        }
    )
    panel_dir = tmp_path / "panel"
    build_pca_panel(genotypes, sites, labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir, dim_ref=4)
    check_panel(load_pca_panel(panel_dir, "synth", "GRCh37"))
    check_one_person_a_group_through_a_vcf(panel_dir, "synth", "GRCh37", tmp_path)


def check_one_person_a_group_through_a_vcf(panel_dir: Path, panel: str, assembly: str, tmp_path: Path) -> None:
    """One drawn person a group, written as a VCF and loaded, gets the coordinates of their genotypes projected
    directly, and that vote's group: the alleles, the sites and their order survive `load` and `infer_ancestry`."""
    model = load_pca_panel(panel_dir, panel, assembly)
    sites = pl.read_parquet(panel_paths(panel_dir, panel, assembly)["sites"], columns=["chrom", "pos", "ref", "alt"])
    # Two panel sites at one position (two ALTs) are two rows of one VCF position, which are read as unusable.
    shared = sites.select(pl.struct("chrom", "pos").is_duplicated()).to_series().to_numpy()
    rng = np.random.default_rng(SEED)
    for i in members(model, 1):
        dosage = drawn(expected_counts(model, i), rng)
        rows = list(zip(*(sites[c] for c in sites.columns), dosage.tolist(), strict=True))
        loaded = load(write_vcf(tmp_path / f"{panel}-{i}.vcf", assembly, rows))
        result = infer_ancestry(loaded, panel_dir, panel, jackknife=False)
        assert result.n_sites_used == sites.height - int(shared.sum()), (panel, i, result.n_sites_used)
        direct = project_dosage(model.pca, np.where(shared, DEFAULT_MISSING, dosage))
        np.testing.assert_allclose(result.pc_coords, direct, rtol=1e-6, atol=1e-6)
        assert (result.estimate, result.probabilities) == knn_vote(model.pca.pcs_ref, model.superpops, direct, model.knn_k)


def test_pca_panels_place_their_own_reference_samples(ancestry_dir: Path, tmp_path: Path) -> None:
    """Every reference-PCA panel there: its labels belong to its samples (its meta's leave-one-out accuracy is
    theirs), people drawn from it land where its own vote puts them, and a VCF of one a group is placed as their genotypes are."""
    metas = sorted(ancestry_dir.glob("ancestry_model_*_meta.json"))
    if not metas:
        pytest.skip(f"no reference-PCA panel under {ancestry_dir}")
    for meta_path in metas:
        meta = json.loads(meta_path.read_text())
        model = load_pca_panel(ancestry_dir, meta["panel"], meta["build"])
        assert loo_accuracy(model.pca.pcs_ref, model.superpops, model.knn_k) == pytest.approx(meta["loo_accuracy"], abs=1e-3)
        check_panel(model)
        check_one_person_a_group_through_a_vcf(ancestry_dir, meta["panel"], meta["build"], tmp_path)


MISSING_LEVELS = (0.2, 0.4, 0.6)
PEOPLE_PER_POPULATION = 2
HELD_POPULATION = 0.85
"""The share of drawn people a real panel must place in the same fine population with sites removed as with every
site. Measured 2026-12-24 (RM346), at 20, 40 and 60 % removed: `hgdp_1kg` 0.95, 0.92 and 0.89 (145 people), `1000g`
0.98, 0.96 and 0.96 (52); with an unread site at the panel's mean, 0.62, 0.26 and 0.12, and 0.73, 0.46 and 0.37."""
HELD_BROAD = 0.97
"""The same for the broad group: 1.00, 1.00 and 0.99 on `hgdp_1kg`, 1.00 throughout on `1000g` (0.99, 0.87 and 0.54,
and 0.98, 0.85 and 0.81, mean-filled)."""
MEAN_FILLED_POPULATION = 0.6
"""The control: with an unread site at the panel's mean, fewer than this share keep their fine population at 40 %."""
MISSING_SITES_MEASURED = ("1000g", "hgdp_1kg")
"""The panels the three thresholds above were measured on (RM346, 2026-12-24). The test asserts them on these alone:
another panel's own shares were never read (`aadr_ho`'s regions meet along clines, so its fine populations need not
hold as these do), and a threshold carried over unmeasured is a guess. Measure a panel and add it here, with its
figures in the notes above, before the test asserts anything of it."""


def _panel_metas(ancestry_dir: Path) -> dict[str, dict]:
    """Every reference-PCA panel under `ancestry_dir`, by name: its meta file read."""
    metas = {}
    for meta_path in sorted(ancestry_dir.glob("ancestry_model_*_meta.json")):
        meta = json.loads(meta_path.read_text())
        metas[meta["panel"]] = meta
    return metas


@pytest.mark.parametrize("panel", MISSING_SITES_MEASURED)
def test_pca_panels_place_people_missing_sites_as_with_every_site(ancestry_dir: Path, panel: str) -> None:
    """RM346 (S11): on each panel the thresholds were measured on (`MISSING_SITES_MEASURED`), people drawn from it, two
    a population, with 20, 40 and 60 % of the panel's sites removed at random (each person's draw nested: a site gone at
    20 % is gone at 40 %), are placed in the fine population and the broad group they are placed in reading every site,
    each voted with the sample they were drawn from left out. The control that must fail: the same people at 40 % with
    an unread site set to the panel's mean (`project_samples`, what `infer_ancestry` did until RM346) mostly change
    population. One panel per test, so a run holds one panel at a time.

    The people are drawn from the panel's own factors, not held-out genotypes; the panel's SVD still holds the sample
    each was drawn from. docs/ANCESTRY_PANELS.md has the curve on real held-out genotypes (RM348)."""
    metas = _panel_metas(ancestry_dir)
    if panel not in metas:
        pytest.skip(f"no reference-PCA panel {panel!r} under {ancestry_dir}")
    model = load_pca_panel(ancestry_dir, panel, metas[panel]["build"])
    pops, sups = model.populations.astype(str), model.superpops.astype(str)
    rng = np.random.default_rng(SEED)
    picked = []
    for population in sorted(set(pops.tolist())):
        index = np.flatnonzero(pops == population)
        picked += index[np.linspace(0, len(index) - 1, min(PEOPLE_PER_POPULATION, len(index))).astype(int)].tolist()
    held = {level: [0, 0] for level in MISSING_LEVELS}
    mean_filled_held = 0
    for i in picked:
        dosage = drawn(expected_counts(model, i), rng)
        draw = rng.random(dosage.size)
        others = np.arange(len(pops)) != i
        reference = model.pca.pcs_ref[others]

        def votes(coords: np.ndarray) -> tuple[str, str]:
            return (
                knn_vote(reference, pops[others], coords, model.knn_k)[0],
                knn_vote(reference, sups[others], coords, model.knn_k)[0],
            )

        full = votes(project_dosage(model.pca, dosage))
        for level in MISSING_LEVELS:
            placed = votes(project_dosage(model.pca, np.where(draw < level, DEFAULT_MISSING, dosage)))
            held[level][0] += placed[0] == full[0]
            held[level][1] += placed[1] == full[1]
        masked = np.where(draw < 0.4, DEFAULT_MISSING, dosage).reshape(-1, 1).astype(float)
        mean_filled_held += votes(project_samples(model.pca, masked)[0])[0] == full[0]
    shares = {level: (population / len(picked), broad / len(picked)) for level, (population, broad) in held.items()}
    assert all(p >= HELD_POPULATION and b >= HELD_BROAD for p, b in shares.values()), (model.name, shares)
    assert mean_filled_held / len(picked) < MEAN_FILLED_POPULATION, (model.name, mean_filled_held / len(picked))


def test_panels_without_measured_missing_sites_thresholds_are_named(ancestry_dir: Path) -> None:
    """The reference-PCA panels there that the missing-sites thresholds were not measured on (`aadr_ho`, a panel of
    one's own) are skipped by name, with the reason, rather than held to figures read off other panels."""
    unmeasured = sorted(set(_panel_metas(ancestry_dir)) - set(MISSING_SITES_MEASURED))
    if unmeasured:
        pytest.skip(
            f"missing-sites thresholds measured on {', '.join(MISSING_SITES_MEASURED)} only; not asserted on "
            f"{', '.join(unmeasured)} under {ancestry_dir}"
        )
