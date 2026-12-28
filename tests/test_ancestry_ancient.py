"""The ancient mixture (RM395): known shares recovered, a stranger refused, and every unknown answer.

Truth is the simulation's own parameter (`ancestry_drift`). The checks of accuracy are functions, so that a panel
broken on purpose can be put through the same check and seen to fail it.
"""

import zlib
from pathlib import Path

import numpy as np
import polars as pl
import pytest

pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import ASSEMBLY, MADE_UP, counts_panel, drift, facet, group, made_sites, mixed_person  # noqa: E402

from just_vcf import Loaded  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    ANCIENT_MIXTURE_REASONS,
    DEFAULT_DISTANCE_LIMIT,
    MIXTURE_FITS,
    AncestryPanel,
    AncientMixture,
    FittedNumbers,
    GroupData,
    ancient_mixture,
    build_counts_panel,
    load_panel,
    write_panel,
)
from just_vcf.ancestry._counts_reading import MIN_BLOCKS, genome_blocks  # noqa: E402
from just_vcf.ancestry.ancient import moment_fit, solve_on_simplex  # noqa: E402

N_SITES = 24_000
FLOOR = 1_000
ALLELES = {"whg": 60, "farmer": 150, "steppe": 30}
"""Alleles read per source and site, as thin as real ancient sources are."""
SOURCES = tuple(ALLELES)
TRUTH = [0.15, 0.45, 0.40]


class World:
    """Three sources drifted apart from one ancestor, a population far from all of them, and a panel of counts."""

    def __init__(self, panel_dir: Path, seed: int = 11) -> None:
        self.rng = np.random.default_rng(seed)
        self.dir = panel_dir
        ancestor = self.rng.uniform(0.1, 0.9, N_SITES)
        self.truth = np.stack([drift(self.rng, ancestor, 0.08) for _ in SOURCES], axis=1)
        self.stranger = drift(self.rng, ancestor, 0.30)
        self.sites = made_sites(N_SITES, 10_000)
        self.counts = {
            token: (self.rng.binomial(n, self.truth[:, i]), np.full(N_SITES, n)) for i, (token, n) in enumerate(ALLELES.items())
        }
        self.panel = counts_panel(panel_dir, self.sites, self.counts)

    def person(self, shares: list[float], rng: np.random.Generator | None = None) -> np.ndarray:
        return mixed_person(rng or self.rng, self.truth, shares)

    def matrices(self) -> tuple[np.ndarray, np.ndarray]:
        ac, an = (np.stack([self.counts[t][i] for t in SOURCES], axis=1).astype(float) for i in range(2))
        return ac, an


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> World:
    return World(tmp_path_factory.mktemp("ancient"))


@pytest.fixture(scope="module")
def mixed(world: World) -> Loaded:
    return facet(world.sites, world.person(TRUTH, np.random.default_rng(1)))


@pytest.fixture(autouse=True)
def _own_draws(world: World, request: pytest.FixtureRequest) -> None:
    """Each test draws its people from its own name, so none depends on which tests ran before it on its worker."""
    world.rng = np.random.default_rng(zlib.crc32(request.node.name.encode()))


def _shares(answer: AncientMixture) -> np.ndarray:
    assert answer.shares is not None, answer
    return np.array(list(answer.shares.values()))


def _check_recovered(panel: AncestryPanel, people: list[Loaded], truth: list[float]) -> None:
    """The mean of several people's shares lies within 0.015 of what they were drawn by, and each person's within 0.06."""
    found = np.array([_shares(ancient_mixture(person, panel, min_sites=FLOOR, n_bootstrap=2)) for person in people])
    assert np.abs(found.mean(axis=0) - truth).max() < 0.015, found.mean(axis=0)
    assert np.abs(found - truth).max() < 0.06, found


@pytest.fixture(scope="module")
def six(world: World) -> list[Loaded]:
    rng = np.random.default_rng(6)
    return [facet(world.sites, world.person(TRUTH, rng)) for _ in range(6)]


# --- the answer --------------------------------------------------------------------------------------------------------


def test_a_known_mixture_comes_back(world: World, six: list[Loaded]) -> None:
    _check_recovered(world.panel, six, TRUTH)


def test_labels_shuffled_among_the_sources_fail_the_same_check(world: World, six: list[Loaded], tmp_path: Path) -> None:
    """The control: the sources' names moved round, every number left as it was."""
    turned = dict(zip(SOURCES, [world.counts[token] for token in ("farmer", "steppe", "whg")], strict=True))
    with pytest.raises(AssertionError):
        _check_recovered(counts_panel(tmp_path, world.sites, turned), six, TRUTH)


def test_labels_shuffled_site_by_site_leave_no_sources_to_tell_apart(world: World, six: list[Loaded], tmp_path: Path) -> None:
    """The other control: at each site the three sources' counts are dealt out at random, so no column is a population."""
    order = world.rng.permuted(np.tile(np.arange(3), (N_SITES, 1)), axis=1)
    dealt = [np.take_along_axis(np.stack([world.counts[t][i] for t in SOURCES], axis=1), order, axis=1) for i in range(2)]
    panel = counts_panel(tmp_path, world.sites, {token: (dealt[0][:, k], dealt[1][:, k]) for k, token in enumerate(SOURCES)})
    with pytest.raises(AssertionError):
        _check_recovered(panel, six, TRUTH)


def test_the_answer_says_what_it_rests_on(world: World, mixed: Loaded) -> None:
    answer = ancient_mixture(mixed, world.panel, min_sites=FLOOR)
    assert answer and answer.reason is None and answer.fit == "inside"
    assert set(answer.shares) == set(SOURCES) and sum(answer.shares.values()) == pytest.approx(1.0)
    assert all(answer.low[s] <= answer.shares[s] <= answer.high[s] and answer.errors[s] > 0 for s in SOURCES)
    assert all(abs(answer.shares[s] - true) < 3 * answer.errors[s] for s, true in zip(SOURCES, TRUTH, strict=True))
    assert abs(answer.distance) < DEFAULT_DISTANCE_LIMIT / 2 and abs(answer.heterozygosity_excess) < 0.03
    assert (answer.distance_limit, answer.distance_limit_from) == (DEFAULT_DISTANCE_LIMIT, "default")
    assert answer.n_sites_used == answer.n_sites_observed + answer.n_sites_absent_as_reference == N_SITES
    assert answer.n_sites_absent_as_reference > 0
    assert answer.n_blocks == world.sites.select(pl.struct("chrom", (pl.col("pos") - 1) // 5_000_000).n_unique()).item()
    assert answer.panel_sha256 == world.panel.metadata.content_sha256


def test_the_bootstrap_error_is_the_spread_between_people(world: World) -> None:
    """Thirty people drawn alike scatter by about the error one of them is given."""
    ac, an = world.matrices()
    fits = [moment_fit(world.person(TRUTH), ac, an, genome_blocks(world.sites), 50, 0) for _ in range(30)]
    scatter = np.array([f.q for f in fits]).std(axis=0, ddof=1)
    stated = np.mean([f.draws.std(axis=0, ddof=1) for f in fits], axis=0)
    assert np.all((0.5 < scatter / stated) & (scatter / stated < 1.7)), (scatter, stated)


def test_sources_chosen_by_name_and_a_source_at_zero_is_the_edge(world: World) -> None:
    two = ancient_mixture(facet(world.sites, world.person([0.0, 0.6, 0.4])), world.panel, min_sites=FLOOR)
    assert two.fit == "edge" and two.low["whg"] < 0.01
    assert _shares(two)[1:] == pytest.approx([0.6, 0.4], abs=0.06)
    named = ancient_mixture(facet(world.sites, world.person([0.0, 0.6, 0.4])), world.panel, sources=("steppe", "farmer"), min_sites=FLOOR)
    assert named.sources == ("steppe", "farmer") and named.fit == "inside"
    assert _shares(named) == pytest.approx([0.4, 0.6], abs=0.06)


# --- the sampling noise --------------------------------------------------------------------------------------------------


def _ancient_people(world: World, tmp_path: Path, name: str, *, told: bool) -> AncestryPanel:
    """A panel counted from people. The steppe people are 24 read as one allele a site; `told` says so to the builder."""
    rng = np.random.default_rng(5)
    made, people = {}, []
    for token, n, haploid in (("whg", 30, False), ("farmer", 60, False), ("steppe", 24, True)):
        frequency = world.truth[:, [SOURCES.index(token)]]
        copies = 2 * rng.binomial(1, frequency, (N_SITES, n)) if haploid else rng.binomial(2, frequency, (N_SITES, n))
        for i in range(n):
            made[f"{token}{i}"] = copies[:, i]
            people.append((f"{token}{i}", token, haploid and told))
    return build_counts_panel(
        world.sites.with_columns(pl.Series(iid, values, dtype=pl.Int8) for iid, values in made.items()),
        pl.DataFrame(people, schema=["iid", "population", "pseudo_haploid"], orient="row"),
        pl.DataFrame({"population": list(SOURCES), "source_label": list(SOURCES), "ancestry": pl.Series([None] * 3, dtype=pl.String)}),
        panel=name, version="1", assembly=ASSEMBLY, panel_dir=tmp_path, sources=[MADE_UP],
    )


def test_a_person_wholly_of_a_thin_one_allele_source_comes_back_as_it(world: World, tmp_path: Path) -> None:
    """Pseudo-haploid people count one allele. Counted as two, their noise is taken for half what it is, and a held-out
    person of their own population falls short of it: the same check, failing on the panel that was told wrong."""
    people = [facet(world.sites, world.person([0.0, 0.0, 1.0])) for _ in range(4)]

    def check(panel: AncestryPanel) -> None:
        own = [ancient_mixture(p, panel, sources=SOURCES, min_sites=FLOOR, n_bootstrap=2).shares["steppe"] for p in people]
        assert min(own) > 0.95, own

    right = _ancient_people(world, tmp_path, "right", told=True)
    wrong = _ancient_people(world, tmp_path, "wrong", told=False)
    assert set(right.table["an_steppe"]) == {24} and set(wrong.table["an_steppe"]) == {48}
    check(right)
    with pytest.raises(AssertionError):
        check(wrong)


def test_a_group_read_at_other_numbers_of_alleles_from_site_to_site(world: World, six: list[Loaded], tmp_path: Path) -> None:
    """Missing genotypes make `an` vary; sites under the floor in any source are left out, null counts among them."""
    rng = np.random.default_rng(8)
    counts = dict(world.counts)
    an = rng.integers(10, 45, N_SITES)
    counts["steppe"] = (rng.binomial(an, world.truth[:, SOURCES.index("steppe")]), an)
    panel = counts_panel(tmp_path, world.sites, counts)
    nulled = panel.table.with_columns(pl.when(pl.int_range(pl.len()) >= 100).then(pl.col("ac_whg", "an_whg")))
    panel = panel.model_copy(update={"table": nulled})
    _check_recovered(panel, six, TRUTH)
    assert ancient_mixture(six[0], panel, min_sites=FLOOR).n_sites_usable == int((an[100:] >= 20).sum())


# --- the fit ------------------------------------------------------------------------------------------------------------


def test_a_person_from_outside_every_source_does_not_fit(world: World) -> None:
    answer = ancient_mixture(facet(world.sites, world.rng.binomial(2, world.stranger)), world.panel, min_sites=FLOOR)
    assert not answer and answer.reason == "no_fit" and answer.shares is None and answer.fit is None
    assert answer.distance > 2 * DEFAULT_DISTANCE_LIMIT
    # The distance is what refuses: with the limit moved past it the same person is given shares.
    assert ancient_mixture(facet(world.sites, world.rng.binomial(2, world.stranger)), world.panel, min_sites=FLOOR, distance_limit=1.0)


def test_a_child_of_two_populations_shows_in_the_heterozygosity_not_in_the_distance(world: World) -> None:
    """The distance's blind spot, stated in the module: the caller's gate reads the other number."""
    one_side = world.rng.binomial(1, world.truth[:, 0])
    child = ancient_mixture(facet(world.sites, one_side + world.rng.binomial(1, world.stranger)), world.panel, min_sites=FLOOR, n_bootstrap=2)
    plain = ancient_mixture(facet(world.sites, world.person([1.0, 0.0, 0.0])), world.panel, min_sites=FLOOR, n_bootstrap=2)
    assert child.distance < DEFAULT_DISTANCE_LIMIT
    assert child.heterozygosity_excess > plain.heterozygosity_excess + 0.03


def test_the_distance_is_the_expected_squared_difference_over_heterozygosity(world: World) -> None:
    """Computed from the true frequencies, which the fit never sees: a stranger's, against the mixture it was given."""
    found = ancient_mixture(facet(world.sites, world.rng.binomial(2, world.stranger)), world.panel, min_sites=FLOOR, distance_limit=1.0)
    p = world.truth @ _shares(found)
    expected = ((world.stranger - p) ** 2).sum() / (p * (1 - p)).sum()
    assert found.distance == pytest.approx(expected, rel=0.08)


def test_the_distance_and_the_excess_are_nought_on_average_for_a_mixture_of_the_sources(world: World) -> None:
    """The mixture's own sampling noise, q squared times each source's, is taken off both. Taken off in proportion to q
    instead it moves this mean distance by about -0.011."""
    ac, an = world.matrices()
    fits = [moment_fit(world.person(TRUTH), ac, an, genome_blocks(world.sites), 2, 0) for _ in range(30)]
    assert abs(np.mean([f.distance for f in fits])) < 0.005
    assert abs(np.mean([f.heterozygosity_excess for f in fits])) < 0.01


def test_the_limit_and_the_floor_come_from_the_caller_then_the_panel_then_the_default(world: World, mixed: Loaded, tmp_path: Path) -> None:
    fitted = [FittedNumbers(method="ancient_mixture", parameters={"distance_limit": -1.0, "min_sites": FLOOR, "min_alleles": 31}, basis="chosen for this test")]
    panel = counts_panel(tmp_path, world.sites, world.counts, fitted=fitted)
    assert ancient_mixture(mixed, panel).n_sites_usable == 0  # the steppe source has 30 alleles a site
    by_panel = ancient_mixture(mixed, panel, min_alleles=30)
    assert (by_panel.reason, by_panel.distance_limit, by_panel.distance_limit_from) == ("no_fit", -1.0, "panel")
    by_caller = ancient_mixture(mixed, panel, distance_limit=0.5, min_alleles=30)
    assert by_caller and by_caller.distance_limit_from == "caller"
    wrong = panel.model_copy(update={"metadata": panel.metadata.model_copy(update={"fitted": (fitted[0].model_copy(update={"parameters": {"min_sites": "many"}}),)})})
    with pytest.raises(ValueError, match="not a finite number"):
        ancient_mixture(mixed, wrong)
    for never in (float("nan"), float("inf")):
        with pytest.raises(ValueError, match="not a finite number"):
            ancient_mixture(mixed, panel, distance_limit=never)


# --- no answer ---------------------------------------------------------------------------------------------------------


def _nothing(answer: AncientMixture, reason: str) -> AncientMixture:
    assert not answer and answer.reason == reason and answer.detail, answer
    assert (answer.shares, answer.errors, answer.low, answer.high, answer.fit) == (None,) * 5
    assert reason in ANCIENT_MIXTURE_REASONS
    return answer


def test_a_panel_of_bare_frequencies_is_refused_with_that_reason(world: World, mixed: Loaded, tmp_path: Path) -> None:
    sites = world.sites.with_columns(pl.Series(f"af_{t}", ac / an) for t, (ac, an) in world.counts.items())
    write_panel(
        tmp_path, sites, panel="bare", version="1", assembly=ASSEMBLY, method="made up", method_version="1", parameters={},
        sources=[MADE_UP], group_data=GroupData.FREQUENCIES, groups=[group(i, t) for i, t in enumerate(SOURCES, start=1)],
    )
    _nothing(ancient_mixture(mixed, load_panel(tmp_path, "bare", ASSEMBLY), min_sites=FLOOR), "frequencies_only")


def test_a_missing_source_another_assembly_and_no_assembly(world: World, mixed: Loaded) -> None:
    assert "caucasus" in _nothing(ancient_mixture(mixed, world.panel, sources=("whg", "caucasus")), "group_missing").detail
    copies = world.person(TRUTH)
    _nothing(ancient_mixture(facet(world.sites, copies, assembly="GRCh37"), world.panel, min_sites=FLOOR), "assembly_mismatch")
    _nothing(ancient_mixture(facet(world.sites, copies, assembly=None), world.panel, min_sites=FLOOR), "assembly_unknown")


def test_too_few_sites_and_too_few_stretches(world: World, mixed: Loaded, tmp_path: Path) -> None:
    few = _nothing(ancient_mixture(mixed, world.panel), "too_few_sites")  # the default floor is above this whole panel
    assert few.n_sites_used == N_SITES
    _nothing(ancient_mixture(mixed, world.panel, min_sites=FLOOR, min_alleles=1_000), "too_few_sites")
    # The same number of sites, packed into three stretches a chromosome less than are needed in all.
    packed = made_sites(N_SITES, 1_000)
    short = _nothing(ancient_mixture(facet(packed, world.person(TRUTH)), counts_panel(tmp_path, packed, world.counts), min_sites=FLOOR), "too_few_blocks")
    assert short.n_blocks == 8 < MIN_BLOCKS and short.n_sites_used == N_SITES


def test_a_list_of_variants_whose_silence_is_unknown_is_refused_and_a_full_list_is_not(world: World) -> None:
    copies = world.person(TRUTH)
    refused = _nothing(ancient_mixture(facet(world.sites, copies, absence="unknown"), world.panel, min_sites=FLOOR), "carriers_only")
    assert refused.n_sites_used == int((copies > 0).sum()) > FLOOR
    # The same person, some sites never looked at, with the reference genotypes written out.
    looked = world.sites.with_columns(copies=pl.Series(copies)).filter(pl.Series(world.rng.random(N_SITES) > 0.4))
    written = facet(looked.drop("copies"), looked["copies"].to_numpy(), absence="unknown", write_reference=True)
    answer = ancient_mixture(written, world.panel, min_sites=FLOOR)
    assert answer and answer.n_sites_used == looked.height < N_SITES
    assert _shares(answer) == pytest.approx(TRUTH, abs=0.07)


def test_a_sample_read_as_one_allele_a_site_is_far_from_every_mixture(world: World) -> None:
    one_read = 2 * world.rng.binomial(1, world.truth @ np.array(TRUTH))
    assert _nothing(ancient_mixture(facet(world.sites, one_read), world.panel, min_sites=FLOOR), "no_fit").heterozygosity_excess < -0.9


def test_arguments_that_make_no_mixture_are_errors(world: World, mixed: Loaded) -> None:
    for given, match in (
        ({"sources": ("whg", "whg")}, "twice"), ({"sources": ("whg",)}, "two sources"), ({"sources": ()}, "two sources"),
        ({"sources": tuple("abcdefghi")}, "at most 8"), ({"min_alleles": 1}, "at least 2"), ({"n_bootstrap": 1}, "at least 2"),
    ):
        with pytest.raises(ValueError, match=match):
            ancient_mixture(mixed, world.panel, **given)


# --- how the facet is read ----------------------------------------------------------------------------------------------


def test_no_calls_and_left_out_regions_leave_the_fit(world: World, tmp_path: Path) -> None:
    copies = world.person(TRUTH)
    unread = world.rng.random(N_SITES) < 0.3
    whole = ancient_mixture(facet(world.sites, copies), world.panel, min_sites=FLOOR)
    part = ancient_mixture(facet(world.sites, np.where(unread, -1, copies)), world.panel, min_sites=FLOOR)
    assert part.n_sites_unusable == int(unread.sum()) and part.n_sites_used == int((~unread).sum())
    assert _shares(part) == pytest.approx(_shares(whole), abs=0.05)
    # Read as reference instead, the unread sites pull the genome away from every mixture and take its heterozygous sites.
    wrong = ancient_mixture(facet(world.sites, np.where(unread, 0, copies)), world.panel, min_sites=FLOOR)
    assert wrong.distance > whole.distance + 0.03 and wrong.heterozygosity_excess < -0.2 < part.heterozygosity_excess

    bed = tmp_path / "regions.bed"
    bed.write_text("chr2\t0\t240000000\n")
    outside = ancient_mixture(facet(world.sites, copies), world.panel, min_sites=FLOOR, exclude_regions=bed)
    on_two = int((world.sites["chrom"] == "2").sum())
    assert (outside.n_sites_excluded_region, outside.n_sites_used) == (on_two, N_SITES - on_two)


def test_a_site_whose_bases_pair_with_each_other_is_never_used(world: World, mixed: Loaded, tmp_path: Path) -> None:
    pairs = pl.DataFrame({"ref": list("ATCGACGT"), "alt": list("TAGCCATG")})
    sites = pl.concat([world.sites.select("chrom", "pos"), pl.concat([pairs] * (N_SITES // 8))], how="horizontal")
    answer = ancient_mixture(mixed, counts_panel(tmp_path, sites, world.counts), min_sites=1, n_bootstrap=2)
    assert answer.n_sites_panel == N_SITES and answer.n_sites_usable == N_SITES // 2


def test_the_order_of_the_panels_rows_changes_nothing(world: World, mixed: Loaded) -> None:
    first = ancient_mixture(mixed, world.panel, min_sites=FLOOR)
    assert ancient_mixture(mixed, world.panel, min_sites=FLOOR) == first
    shuffled = world.panel.model_copy(update={"table": world.panel.table.sample(fraction=1.0, shuffle=True, seed=4)})
    assert not shuffled.table.equals(world.panel.table)
    assert ancient_mixture(mixed, shuffled, min_sites=FLOOR) == first
    assert ancient_mixture(mixed, world.panel, min_sites=FLOOR, seed=1).low != first.low


def test_blocks_follow_the_genome_and_stop_at_a_chromosome() -> None:
    sites = pl.DataFrame({"chrom": ["1", "1", "1", "2", "2", "10"], "pos": [1, 5_000_000, 5_000_001, 5_000_001, 9_000_000, 9_000_000]})
    assert genome_blocks(sites).tolist() == [0, 0, 1, 2, 2, 3]


# --- the solver and the result ------------------------------------------------------------------------------------------


def test_the_solver_finds_the_inside_and_the_corner_of_the_simplex() -> None:
    a = np.diag([1.0, 2.0, 3.0])
    inside = np.array([0.2, 0.3, 0.5])
    assert solve_on_simplex(a, a @ inside) == pytest.approx(inside)  # the minimum of (q - t)'A(q - t)
    assert solve_on_simplex(a, a @ np.array([1.4, -0.2, -0.2])) == pytest.approx([1.0, 0.0, 0.0])


def test_the_solver_against_a_search_of_the_whole_simplex() -> None:
    rng = np.random.default_rng(2)
    steps = np.array([(i, j, 100 - i - j) for i in range(101) for j in range(101 - i)]) / 100
    for _ in range(20):
        root = rng.normal(size=(3, 3))
        a, b = root @ root.T, rng.normal(size=3)
        q = solve_on_simplex(a, b)
        assert q.min() >= 0 and q.sum() == pytest.approx(1.0)
        searched = np.einsum("ni,ij,nj->n", steps, a, steps) - 2 * steps @ b
        assert q @ a @ q - 2 * b @ q <= searched.min() + 1e-9


def test_without_the_noise_term_the_thinnest_source_loses(world: World) -> None:
    """What the correction is worth: counts scaled up a thousandfold have the same frequencies and next to no noise."""
    ac, an = world.matrices()
    block = genome_blocks(world.sites)
    people = [world.person(TRUTH) for _ in range(6)]
    corrected = np.mean([moment_fit(y, ac, an, block, 2, 0).q for y in people], axis=0) - TRUTH
    exact = np.mean([moment_fit(y, ac * 1_000, an * 1_000, block, 2, 0).q for y in people], axis=0) - TRUTH
    assert np.abs(corrected).max() < 0.015 and exact[SOURCES.index("steppe")] < -0.04


def test_a_result_holds_an_answer_or_a_reason() -> None:
    known = {"panel": "p", "panel_version": "1", "panel_sha256": "0" * 64, "panel_assembly": ASSEMBLY, "facet_id": "f", "sources": ("a", "b")}
    both = {"a": 0.5, "b": 0.5}
    answered = {"shares": both, "errors": both, "low": both, "high": both, "fit": "inside"}
    assert AncientMixture(**known, **answered) and not AncientMixture(**known, reason="no_fit")
    assert MIXTURE_FITS == {"inside", "edge"}
    for wrong in ({}, {"reason": "no_fit", **answered}, {"reason": "no_fit", "low": both}, {"reason": "tired"}, {**answered, "errors": None}, {**answered, "fit": "good"}):
        with pytest.raises(ValueError):
            AncientMixture(**known, **wrong)
