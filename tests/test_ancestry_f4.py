"""The f4 ratio (RM395): a known share recovered within its error, and every unknown answer.

Truth is the simulation's own parameter: each allele of a person comes from the source's population with probability
`share`, else from the baseline's. The error's formula has its own tests in `tests/test_jackknife.py`.
"""

import zlib
from pathlib import Path

import numpy as np
import polars as pl
import pytest

pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import ASSEMBLY, MADE_UP, counts_panel, drift, facet, group, made_sites, write_gvcf  # noqa: E402

from just_vcf import Loaded, load  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    F4_RATIO_REASONS,
    F4Ratio,
    FittedNumbers,
    GroupData,
    f4_ratio,
    write_panel,
)
from just_vcf.ancestry import f4  # noqa: E402
from just_vcf.ancestry._counts_reading import MIN_BLOCKS, genome_blocks, read_counts_panel  # noqa: E402
from just_vcf.ancestry.f4 import ratio_fit  # noqa: E402

N_SITES = 40_000
FLOOR = 1_000
AFRICANS = 60
ROLES = {"source": "vindija", "sister": "altai", "outgroup": "chimp", "baseline": "africa"}


class World:
    """An ancestor, the archaic line and the modern one split from it, and two genomes drifted from the archaic line."""

    def __init__(self, panel_dir: Path, seed: int = 7) -> None:
        self.rng = np.random.default_rng(seed)
        ancestor = self.rng.uniform(0.02, 0.98, N_SITES)
        self.africa = drift(self.rng, ancestor, 0.10)
        archaic = drift(self.rng, ancestor, 0.35)
        self.altai, self.vindija = drift(self.rng, archaic, 0.05), drift(self.rng, archaic, 0.05)
        self.other = drift(self.rng, ancestor, 0.10)
        draw = self.rng.binomial
        two = np.full(N_SITES, 2)
        self.sites = made_sites(N_SITES, 10_000)
        self.counts = {
            "altai": (draw(2, self.altai), two),
            "vindija": (draw(2, self.vindija), two),
            "chimp": (draw(1, ancestor), np.ones(N_SITES, dtype=np.int64)),
            "africa": (draw(2 * AFRICANS, self.africa), np.full(N_SITES, 2 * AFRICANS)),
            "other": (draw(2 * AFRICANS, self.other), np.full(N_SITES, 2 * AFRICANS)),
        }
        self.panel = counts_panel(panel_dir, self.sites, self.counts)

    def person(self, share: float) -> np.ndarray:
        return self.rng.binomial(2, (1 - share) * self.africa + share * self.vindija)


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> World:
    return World(tmp_path_factory.mktemp("f4"))


@pytest.fixture(scope="module")
def tenth(world: World) -> Loaded:
    return facet(world.sites, np.random.default_rng(1).binomial(2, 0.90 * world.africa + 0.10 * world.vindija))


@pytest.fixture(autouse=True)
def _own_draws(world: World, request: pytest.FixtureRequest) -> None:
    """Each test draws its people from its own name, so none depends on which tests ran before it on its worker."""
    world.rng = np.random.default_rng(zlib.crc32(request.node.name.encode()))


def _check_share(world: World, counts: dict[str, tuple[np.ndarray, np.ndarray]], share: float) -> None:
    """The mean of twelve people lies within one person's error of the truth, and they scatter by about that error."""
    groups = [np.divide(*counts[ROLES[role]]) for role in ("source", "sister", "outgroup", "baseline")]
    fits = [ratio_fit(world.person(share), *groups, genome_blocks(world.sites)) for _ in range(12)]
    assert all(fit.share is not None for fit in fits), fits[0]
    shares, errors = (np.array([getattr(fit, name) for fit in fits]) for name in ("share", "error"))
    assert abs(shares.mean() - share) < errors.mean(), (shares.mean(), errors.mean())
    assert 0.4 < shares.std(ddof=1) / errors.mean() < 1.8


@pytest.mark.parametrize("share", [0.0, 0.02, 0.10, 0.50, 1.0])
def test_a_known_share_is_found_within_its_own_error(world: World, share: float) -> None:
    _check_share(world, world.counts, share)


@pytest.mark.parametrize("swap", [("vindija", "africa"), ("altai", "africa"), ("altai", "chimp"), ("vindija", "chimp")])
def test_labels_shuffled_among_the_groups_fail_the_same_check(world: World, swap: tuple[str, str]) -> None:
    """The control: two groups named for each other, every number left as it was."""
    one, two = swap
    with pytest.raises(AssertionError):
        _check_share(world, world.counts | {one: world.counts[two], two: world.counts[one]}, 0.10)


def test_the_answer_says_what_it_rests_on(world: World, tenth: Loaded) -> None:
    answer = f4_ratio(tenth, world.panel, **ROLES, min_sites=FLOOR)
    assert answer and abs(answer.share - 0.10) < 3 * answer.error
    altai, chimp = (np.divide(*world.counts[g]) for g in ("altai", "chimp"))
    assert answer.n_sites_usable == answer.n_sites_used == int((altai != chimp).sum()) < N_SITES == answer.n_sites_panel
    assert answer.low == pytest.approx(answer.share - 1.96 * answer.error) and answer.high == pytest.approx(answer.share + 1.96 * answer.error)
    assert {role: getattr(answer, role) for role in ROLES} == ROLES
    assert answer.n_sites_absent_as_reference > 0 and answer.n_blocks > MIN_BLOCKS and answer.separation > 10


def test_the_ratio_is_two_f4_statistics_and_the_error_is_the_plain_jackknife_on_equal_blocks() -> None:
    """Written out here with loops and no code shared with the library's: 30 stretches of 40 sites."""
    rng = np.random.default_rng(1)
    n, size = 30, 40
    source, sister, outgroup, baseline = rng.uniform(0, 1, (4, n * size))
    source = np.clip(baseline + 0.8 * (sister - outgroup), 0, 1)
    copies = rng.binomial(2, 0.5 * baseline + 0.5 * source)
    block = np.repeat(np.arange(n), size)

    def f4(x: np.ndarray, keep: np.ndarray) -> float:
        return float(np.mean([(sister[i] - outgroup[i]) * (x[i] - baseline[i]) for i in np.flatnonzero(keep)]))

    def ratio(keep: np.ndarray) -> float:
        return f4(copies / 2, keep) / f4(source, keep)

    left_out = [ratio(block != j) for j in range(n)]
    error = np.sqrt((n - 1) / n * sum((r - np.mean(left_out)) ** 2 for r in left_out))
    fit = ratio_fit(copies, source, sister, outgroup, baseline, block)
    assert fit.share == pytest.approx(ratio(block >= 0)) and fit.error == pytest.approx(error)


def test_the_order_of_the_panels_rows_changes_nothing(world: World, tenth: Loaded) -> None:
    shuffled = world.panel.model_copy(update={"table": world.panel.table.sample(fraction=1.0, shuffle=True, seed=4)})
    assert f4_ratio(tenth, shuffled, **ROLES, min_sites=FLOOR) == f4_ratio(tenth, world.panel, **ROLES, min_sites=FLOOR)


# --- no answer ---------------------------------------------------------------------------------------------------------


def _nothing(answer: F4Ratio, reason: str) -> F4Ratio:
    assert not answer and answer.reason == reason and answer.detail, answer
    assert (answer.share, answer.error, answer.low, answer.high) == (None,) * 4
    assert reason in F4_RATIO_REASONS
    return answer


def test_a_source_no_nearer_the_sister_than_the_baseline_is_not_separated(world: World, tenth: Loaded) -> None:
    """`other` split from the ancestor as Africa did: the denominator is about 0, and a ratio over it would be any number."""
    answer = _nothing(f4_ratio(tenth, world.panel, **ROLES | {"source": "other"}, min_sites=FLOOR), "source_not_separated")
    assert abs(answer.separation) < 3


def test_a_denominator_above_nought_by_chance_alone_gives_no_ratio() -> None:
    """Forty stretches of one site. The source leans 0.4 and -0.2 by turns: 0.1 on average, about two errors from 0, and
    still above 0 whichever stretch is left out. Leaning 0.4 and 0 it is clear of 0."""
    copies, one, block = np.ones(40), np.ones(40), np.arange(40)
    for low, answered in ((-0.2, False), (0.0, True)):
        lean = np.tile([0.4, low], 20)
        fit = ratio_fit(copies, 0.5 + lean, one, 0 * one, 0.5 * one, block)
        assert fit.separation == pytest.approx(lean.mean() / (lean.std(ddof=1) / np.sqrt(40)))
        assert (fit.share is not None) == answered and (fit.separation > 3) == answered and fit.separation > 2


def test_a_missing_group_too_few_sites_and_too_few_stretches(world: World, tenth: Loaded, tmp_path: Path) -> None:
    assert "denisova" in _nothing(f4_ratio(tenth, world.panel, **ROLES | {"source": "denisova"}), "group_missing").detail
    _nothing(f4_ratio(tenth, world.panel, **ROLES), "too_few_sites")  # the default floor
    _nothing(f4_ratio(tenth, world.panel, **ROLES, min_sites=FLOOR, min_baseline_alleles=2 * AFRICANS + 1), "too_few_sites")
    packed = made_sites(N_SITES, 1_000)
    short = f4_ratio(facet(packed, world.person(0.1)), counts_panel(tmp_path, packed, world.counts), **ROLES, min_sites=FLOOR)
    assert _nothing(short, "too_few_blocks").n_blocks < MIN_BLOCKS


def test_the_panels_own_floors_are_read(world: World, tenth: Loaded, tmp_path: Path) -> None:
    fitted = [FittedNumbers(method="f4_ratio", parameters={"min_sites": FLOOR}, basis="chosen for this test")]
    assert f4_ratio(tenth, counts_panel(tmp_path / "sites", world.sites, world.counts, fitted=fitted), **ROLES)
    fitted = [FittedNumbers(method="f4_ratio", parameters={"min_sites": FLOOR, "min_baseline_alleles": 2 * AFRICANS + 1}, basis="chosen for this test")]
    _nothing(f4_ratio(tenth, counts_panel(tmp_path / "alleles", world.sites, world.counts, fitted=fitted), **ROLES), "too_few_sites")


def test_assemblies_bare_frequencies_and_a_list_of_variants(world: World, tenth: Loaded, tmp_path: Path) -> None:
    copies = world.person(0.10)
    _nothing(f4_ratio(facet(world.sites, copies, assembly="GRCh37"), world.panel, **ROLES), "assembly_mismatch")
    _nothing(f4_ratio(facet(world.sites, copies, assembly=None), world.panel, **ROLES), "assembly_unknown")
    _nothing(f4_ratio(facet(world.sites, copies, absence="unknown"), world.panel, **ROLES, min_sites=FLOOR), "carriers_only")
    sites = world.sites.with_columns(pl.Series(f"af_{t}", ac / an) for t, (ac, an) in world.counts.items())
    bare = write_panel(
        tmp_path, sites, panel="bare", version="1", assembly=ASSEMBLY, method="made up", method_version="1", parameters={},
        sources=[MADE_UP], group_data=GroupData.FREQUENCIES, groups=[group(i, t) for i, t in enumerate(world.counts, start=1)],
    )
    _nothing(f4_ratio(tenth, bare, **ROLES, min_sites=FLOOR), "frequencies_only")


@pytest.fixture(scope="module")
def rare(tmp_path_factory: pytest.TempPathFactory) -> World:
    """The same line of descent where the living seldom carry `alt` and the archaic people and the chimpanzee mostly do,
    as at the sites such a panel is chosen for: the four groups' mean predicts far fewer reference sites than anyone has."""
    world = World.__new__(World)
    world.rng = np.random.default_rng(406)
    draw, two = world.rng.binomial, np.full(N_SITES, 2)
    world.africa = drift(world.rng, np.full(N_SITES, 0.12), 0.10)
    archaic = drift(world.rng, np.full(N_SITES, 0.75), 0.20)
    world.altai, world.vindija = drift(world.rng, archaic, 0.05), drift(world.rng, archaic, 0.05)
    world.sites = made_sites(N_SITES, 10_000)
    world.counts = {
        "altai": (draw(2, world.altai), two),
        "vindija": (draw(2, world.vindija), two),
        "chimp": (draw(1, 0.6, N_SITES), np.ones(N_SITES, dtype=np.int64)),
        "africa": (draw(2 * AFRICANS, world.africa), np.full(N_SITES, 2 * AFRICANS)),
    }
    world.panel = counts_panel(tmp_path_factory.mktemp("rare"), world.sites, world.counts)
    return world


@pytest.mark.parametrize(("written", "answered"), [(1.0, True), (0.5, False), (0.25, False)])
def test_a_gvcf_lacking_many_of_the_reference_sites_gets_no_ratio(
    rare: World, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, written: float, answered: bool
) -> None:
    """RM406: predicted from the mean of the four groups, such a file passed however many of its reference sites it lacked."""
    rng = np.random.default_rng(1)
    copies = rng.binomial(2, 0.98 * rare.africa + 0.02 * rare.vindija)
    # One silent site in the complete file too: with none the check has nothing to look at.
    keep = (copies > 0) | (rng.random(N_SITES) < written)
    altai, chimp = (np.divide(*rare.counts[g]) for g in ("altai", "chimp"))
    usable = np.flatnonzero((copies == 0) & (altai != chimp))
    keep[usable[0]] = False
    loaded = load(write_gvcf(tmp_path / "part.g.vcf", ASSEMBLY, rare.sites, copies, keep))
    answer = f4_ratio(loaded, rare.panel, **ROLES, min_sites=FLOOR)
    assert (bool(answer), answer.reason) == ((True, None) if answered else (False, "carriers_only")), answer.detail

    def from_all_four(*args: object, resembled: str | None = None, **given: object) -> object:
        return read_counts_panel(*args, **given)

    monkeypatch.setattr(f4, "read_counts_panel", from_all_four)
    assert f4_ratio(loaded, rare.panel, **ROLES, min_sites=FLOOR), "the control: the mean of the four lets each of these files pass"


def test_a_person_far_from_the_baseline_is_told_both_causes(rare: World, tmp_path: Path) -> None:
    """The price of predicting from the baseline: a complete file with one silent site is refused where the person has much of
    the source's ancestry. With every site written the check has nothing to ask about and the share is given."""
    copies = np.random.default_rng(2).binomial(2, 0.7 * rare.africa + 0.3 * rare.vindija)
    altai, chimp = (np.divide(*rare.counts[g]) for g in ("altai", "chimp"))
    keep = np.ones(N_SITES, dtype=bool)
    whole = f4_ratio(load(write_gvcf(tmp_path / "whole.g.vcf", ASSEMBLY, rare.sites, copies, keep)), rare.panel, **ROLES, min_sites=FLOOR)
    assert abs(whole.share - 0.3) < 3 * whole.error
    keep[np.flatnonzero((copies == 0) & (altai != chimp))[0]] = False
    answer = f4_ratio(load(write_gvcf(tmp_path / "one.g.vcf", ASSEMBLY, rare.sites, copies, keep)), rare.panel, **ROLES, min_sites=FLOOR)
    assert _nothing(answer, "carriers_only").detail.endswith("or the person is far from africa")


def test_regions_left_out_leave_the_ratio(world: World, tenth: Loaded, tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text("chr2\t0\t240000000\n")
    whole = f4_ratio(tenth, world.panel, **ROLES, min_sites=FLOOR)
    part = f4_ratio(tenth, world.panel, **ROLES, min_sites=FLOOR, exclude_regions=bed)
    assert part.n_sites_excluded_region > 0 and part.n_sites_used == whole.n_sites_used - part.n_sites_excluded_region
    assert part.share != whole.share


def test_the_four_groups_must_be_four(world: World, tenth: Loaded) -> None:
    with pytest.raises(ValueError, match="four different"):
        f4_ratio(tenth, world.panel, **ROLES | {"source": "altai"})
    with pytest.raises(ValueError, match="at least 1"):
        f4_ratio(tenth, world.panel, **ROLES, min_baseline_alleles=0)


def test_a_result_holds_an_answer_or_a_reason() -> None:
    known = {"panel": "p", "panel_version": "1", "panel_content_sha256": "0" * 64, "panel_assembly": ASSEMBLY, "facet_id": "f", **ROLES}
    answered = {"share": 0.0, "error": 0.1, "low": -0.1, "high": 0.1}
    assert F4Ratio(**known, **answered), "a share of 0 is an answer"
    assert not F4Ratio(**known, reason="too_few_sites")
    for wrong in ({}, {"reason": "too_few_sites", **answered}, {"reason": "no_fit"}, {**answered, "error": None}):
        with pytest.raises(ValueError):
            F4Ratio(**known, **wrong)
