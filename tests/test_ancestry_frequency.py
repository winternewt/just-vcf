"""The frequency classifier and the group mixture (RM394), on synthetic panels whose truth is known here.

Three reference groups are drawn from frequencies made up with a fixed seed, their people genotyped, and a counts
panel built from them (`build_counts_panel`). Test people are then drawn from the same frequencies and written as
real VCFs, so what each estimator should say follows from the fixture and not from the code under test. The
classifier's probabilities are recomputed here from the beta-binomial through `math.lgamma`, which is another road
to the same numbers than the module's algebra.

Two controls that must fail stand beside them (`test_control_*`): a panel whose group labels are shuffled among its
reference people, and a person drawn from a population the panel does not hold. Both were watched failing with the
positive assertion (the shuffled panel naming the true group, the outsider fitted as nearly one group) before they
were written in the form below.
"""

import math
from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

import numpy  # noqa: E402
from threadpoolctl import threadpool_info, threadpool_limits  # noqa: E402

from just_vcf import FACETS, Loaded, load  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    AF_FLOOR,
    ANCESTRY_REASONS,
    ANCIENT_MIXTURE_REASONS,
    DEFAULT_PRIOR_ALLELES,
    DEFAULT_TEMPERATURE,
    F4_RATIO_REASONS,
    FREQUENCY_METHOD,
    MIXTURE_ERROR_REASONS,
    MIXTURE_METHOD,
    PANEL_ANSWER_REASONS,
    UNASSIGNED_BROAD_GROUP,
    AncestryPanel,
    AncientMixture,
    F4Ratio,
    FittedNumbers,
    FrequencyClassification,
    GroupData,
    GroupMixture,
    PanelGroup,
    PanelSource,
    build_counts_panel,
    classify_frequency,
    group_mixture,
    write_panel,
)
from just_vcf.ancestry import frequency  # noqa: E402
from just_vcf.ancestry._counts_reading import MIN_BLOCKS  # noqa: E402
from just_vcf.assembly import ASSEMBLY_LENGTHS  # noqa: E402

SEED = 394
ASSEMBLY = "GRCh37"
CONTIGS = ("1", "2", "3")
SITES_PER_CONTIG = 400
SPACING = 200_000
PEOPLE_PER_GROUP = {"ireland": 60, "japan": 60, "sardinia": 12}
"""Sardinia is small on purpose: the prior has something to pull."""
BROAD = {"ireland": "EUR", "japan": "EAS", "sardinia": "EUR"}
SOURCE = PanelSource(name="made up for this test", version=None, url=None, sha256=None, licence=None, licence_reviewed=False)
ALLELES = (("A", "G"), ("C", "T"), ("G", "C"), ("T", "A"))
GT_TEXT = {0: "0/0", 1: "0/1", 2: "1/1"}


class Made:
    """Sites, each group's true ALT frequencies, and a reference cohort drawn from them."""

    def __init__(self, seed: int = SEED) -> None:
        rng = numpy.random.default_rng(seed)
        n = len(CONTIGS) * SITES_PER_CONTIG
        pairs = [ALLELES[i] for i in rng.integers(0, len(ALLELES), n)]
        self.sites = pl.DataFrame(
            {
                "chrom": [c for c in CONTIGS for _ in range(SITES_PER_CONTIG)],
                "pos": [100_000 + SPACING * i for _ in CONTIGS for i in range(SITES_PER_CONTIG)],
                "ref": [r for r, _ in pairs],
                "alt": [a for _, a in pairs],
            }
        )
        base = rng.uniform(0.05, 0.5, n)
        self.freqs: dict[str, numpy.ndarray] = {}
        for group in PEOPLE_PER_GROUP:
            freq = base.copy()
            redrawn = rng.choice(n, n // 3, replace=False)
            freq[redrawn] = rng.uniform(0.05, 0.95, redrawn.size)
            self.freqs[group] = freq
        # A fourth population, never in a panel: the control's person comes from it.
        outside = base.copy()
        redrawn = rng.choice(n, n // 2, replace=False)
        outside[redrawn] = rng.uniform(0.02, 0.98, redrawn.size)
        self.freqs_outside = outside
        self.people = pl.DataFrame(
            {
                "iid": [f"{g}{i:03d}" for g, count in PEOPLE_PER_GROUP.items() for i in range(count)],
                "population": [g for g, count in PEOPLE_PER_GROUP.items() for _ in range(count)],
                "pseudo_haploid": [False] * sum(PEOPLE_PER_GROUP.values()),
            }
        )
        columns = {
            f"{g}{i:03d}": rng.binomial(2, self.freqs[g])
            for g, count in PEOPLE_PER_GROUP.items()
            for i in range(count)
        }
        self.genotypes = self.sites.with_columns(pl.Series(name, values, dtype=pl.Int8) for name, values in columns.items())

    def groups_frame(self, labels: dict[str, str] | None = None) -> pl.DataFrame:
        order = sorted(PEOPLE_PER_GROUP)
        return pl.DataFrame(
            {
                "population": order,
                "source_label": [g.title() for g in order],
                "ancestry": [(labels or BROAD)[g] for g in order],
            }
        )

    def panel(
        self, panel_dir: Path, *, people: pl.DataFrame | None = None, fitted: tuple[FittedNumbers, ...] = (), sites: pl.DataFrame | None = None
    ) -> AncestryPanel:
        listed = self.people if people is None else people
        genotypes = self.genotypes if sites is None else self.genotypes.join(sites, on=["chrom", "pos", "ref", "alt"], how="semi")
        return build_counts_panel(
            genotypes.select("chrom", "pos", "ref", "alt", *listed["iid"]),
            listed,
            self.groups_frame(),
            panel="synth",
            version="1",
            assembly=ASSEMBLY,
            panel_dir=panel_dir,
            sources=[SOURCE],
            fitted=fitted,
        )

    def person(self, group: str, seed: int) -> numpy.ndarray:
        """One person's copies of ALT, drawn from a group's own frequencies."""
        return numpy.random.default_rng(seed).binomial(2, self.freqs[group]).astype(numpy.int8)

    def child(self, first: str, second: str, seed: int) -> numpy.ndarray:
        """A person with one allele from each group's frequencies at every site: half and half."""
        rng = numpy.random.default_rng(seed)
        return (rng.binomial(1, self.freqs[first]) + rng.binomial(1, self.freqs[second])).astype(numpy.int8)

    def outsider(self, seed: int) -> numpy.ndarray:
        return numpy.random.default_rng(seed).binomial(2, self.freqs_outside).astype(numpy.int8)

    def carriers(self, path: Path, copies: numpy.ndarray, *, assembly: str = ASSEMBLY) -> Path:
        """The same person as a file listing the sites they carry ALT at and no other, as an exome, a lifted or an
        imputed file does. Its silence is unknown (the loader's reading of such a file), never reference."""
        return self.vcf(path, copies, assembly=assembly, keep=copies > 0)

    def vcf(self, path: Path, copies: numpy.ndarray, *, assembly: str = ASSEMBLY, keep: numpy.ndarray | None = None) -> Path:
        lengths = {c: next(iter(ASSEMBLY_LENGTHS[assembly][c])) for c in CONTIGS}
        lines = ["##fileformat=VCFv4.2"]
        lines += [f"##contig=<ID={c},length={length}>" for c, length in lengths.items()]
        lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
        lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"]))
        for i, ((chrom, pos, ref, alt), copy) in enumerate(zip(self.sites.iter_rows(), copies.tolist(), strict=True)):
            if keep is not None and not keep[i]:
                continue
            lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{GT_TEXT[int(copy)]}")
        path.write_text("\n".join(lines) + "\n")
        return path


@pytest.fixture(scope="module")
def made() -> Made:
    return Made()


@pytest.fixture(scope="module")
def panel(made: Made, tmp_path_factory: pytest.TempPathFactory) -> AncestryPanel:
    return made.panel(tmp_path_factory.mktemp("panel"))


def loaded_person(made: Made, path: Path, copies: numpy.ndarray, *, sites: pl.DataFrame | None = None, **given: object):
    if sites is not None:
        keep = made.sites.join(sites.with_columns(wanted=True), on=["chrom", "pos", "ref", "alt"], how="left")["wanted"].fill_null(False)
        given = {**given, "keep": keep.to_numpy()}
    return load(made.vcf(path, copies, **given))


def expected_shares(panel: AncestryPanel, truth: numpy.ndarray) -> tuple[dict[str, float], dict[str, float]]:
    """What the mixture should give a person drawn from the frequencies `truth`, and one person's standard deviation.

    The shares that maximise the *expected* log-likelihood over the panel's own (sampled, so noisy) frequencies, found by
    a search of the whole simplex and not by the module's EM; and the sandwich variance of a maximum-likelihood fit about
    that point. A small group's frequencies are far from its true ones, so its own people are expected to give some of
    their share away: that is the panel's sampling noise, and here is how much.
    """
    f = numpy.clip(panel.frequencies(), AF_FLOOR, 1 - AF_FLOOR)

    def best(grid: numpy.ndarray) -> numpy.ndarray:
        mixed = f @ grid.T
        return grid[numpy.argmax(truth @ numpy.log(mixed) + (1 - truth) @ numpy.log1p(-mixed))]

    steps = numpy.arange(101) / 100
    q = best(numpy.array([(a, b, max(1 - a - b, 0.0)) for a in steps for b in steps if a + b <= 1 + 1e-9]))
    near = numpy.arange(-10, 11) / 1000
    fine = numpy.array([(q[0] + a, q[1] + b, 1 - q[0] - q[1] - a - b) for a in near for b in near])
    q = best(numpy.clip(fine[(fine > -1e-9).all(axis=1)], 0, 1))
    p, along = f @ q, f[:, :2] - f[:, 2:]
    bend = numpy.linalg.inv((along * (2 * truth / p**2 + 2 * (1 - truth) / (1 - p) ** 2)[:, None]).T @ along)
    spread = bend @ ((along * (2 * truth * (1 - truth) / (p * (1 - p)) ** 2)[:, None]).T @ along) @ bend
    variance = [spread[0, 0], spread[1, 1], spread.sum()]
    return dict(zip(panel.groups, q.tolist(), strict=True)), dict(zip(panel.groups, numpy.sqrt(variance).tolist(), strict=True))


# --- the classifier ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("group", sorted(PEOPLE_PER_GROUP))
def test_each_group_is_named_for_a_person_drawn_from_it(made: Made, panel: AncestryPanel, tmp_path: Path, group: str) -> None:
    """A person drawn from one group's own frequencies is named that group, and the counts of what was read
    match the fixture: every site observed, none absent, none unusable."""
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person(group, seed=1))
    answer = classify_frequency(loaded, panel)
    assert answer and answer.reason is None
    assert answer.estimate == group
    assert answer.method == FREQUENCY_METHOD
    assert set(answer.probabilities) == set(PEOPLE_PER_GROUP)
    assert answer.probabilities[group] > 0.99 and answer.margin > 0.98
    assert sum(answer.probabilities.values()) == pytest.approx(1.0)
    assert (answer.n_sites_panel, answer.n_sites_used, answer.n_sites_observed) == (made.sites.height,) * 3
    assert answer.n_sites_absent_as_reference == 0 and answer.n_sites_unusable == 0
    assert answer.coverage == 1.0
    assert answer.panel == "synth" and answer.panel_version == "1" and answer.panel_assembly == ASSEMBLY
    assert answer.panel_content_sha256 == panel.metadata.content_sha256
    assert answer.group_to_continental == BROAD
    assert classify_frequency(loaded, panel) == answer, "the same call twice gives the same answer"


def _beta_binomial_log_likelihoods(panel: AncestryPanel, copies: numpy.ndarray, prior_alleles: float) -> dict[str, float]:
    """The same quantity by another road: the beta-binomial through `math.lgamma`, site by site in Python."""
    counts = panel.counts()
    frequency = (counts.ac + 0.5) / (counts.an + 1.0)
    prior_mean = frequency.mean(axis=1)
    totals = {group: 0.0 for group in panel.groups}
    for site, copy in enumerate(copies.tolist()):
        if copy < 0:
            continue
        for k, group in enumerate(panel.groups):
            a = counts.ac[site, k] + prior_alleles * prior_mean[site]
            b = (counts.an[site, k] - counts.ac[site, k]) + prior_alleles * (1 - prior_mean[site])
            log_beta = lambda x, y: math.lgamma(x) + math.lgamma(y) - math.lgamma(x + y)  # noqa: E731
            totals[group] += (
                math.log(math.comb(2, int(copy))) + log_beta(a + copy, b + 2 - copy) - log_beta(a, b)
            )
    return totals


def test_the_log_likelihoods_are_the_beta_binomial_ones(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    """Recomputed here from the panel's counts through lgamma, and the probabilities from them by hand."""
    copies = made.person("sardinia", seed=7)
    answer = classify_frequency(loaded_person(made, tmp_path / "p.vcf", copies), panel)
    expected = _beta_binomial_log_likelihoods(panel, copies, DEFAULT_PRIOR_ALLELES)
    for group, value in expected.items():
        assert answer.log_likelihoods[group] == pytest.approx(value, rel=1e-9)
    largest = max(expected.values())
    weights = {g: math.exp((v - largest) / DEFAULT_TEMPERATURE) for g, v in expected.items()}
    total = sum(weights.values())
    for group, weight in weights.items():
        assert answer.probabilities[group] == pytest.approx(weight / total, abs=1e-12)


def test_the_prior_shrinks_the_small_group_furthest_and_a_huge_one_erases_the_groups(
    made: Made, panel: AncestryPanel, tmp_path: Path
) -> None:
    """What the prior does, in two readings. In the panel's own counts, the frequency the classifier scores with
    moves furthest for Sardinia, the group of 12 people, and least for the two of 60 (computed here from the
    counts). Through the classifier, a heavier prior makes the groups harder to tell apart, and a prior so heavy
    that every group is the mean leaves nothing between them to read."""
    counts = panel.counts()
    raw = counts.ac / counts.an
    prior_mean = ((counts.ac + 0.5) / (counts.an + 1.0)).mean(axis=1)
    moved = {}
    for k, group in enumerate(panel.groups):
        a = counts.ac[:, k] + 500.0 * prior_mean
        b = (counts.an[:, k] - counts.ac[:, k]) + 500.0 * (1 - prior_mean)
        moved[group] = float(numpy.abs(a / (a + b) - raw[:, k]).mean())
    assert moved["sardinia"] > moved["ireland"] and moved["sardinia"] > moved["japan"]

    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=11))
    light = classify_frequency(loaded, panel, prior_alleles=5.0)
    heavy = classify_frequency(loaded, panel, prior_alleles=500.0)
    huge = classify_frequency(loaded, panel, prior_alleles=1e8)
    spread = lambda answer: max(answer.log_likelihoods.values()) - min(answer.log_likelihoods.values())  # noqa: E731
    assert spread(heavy) < spread(light), "shrinking toward one mean makes the groups harder to tell apart"
    assert spread(huge) < 0.01 * spread(light), "every group at the mean: nothing left between them"
    assert (light.prior_alleles, light.fitted_from) == (5.0, "caller")


def test_a_higher_temperature_only_flattens_the_probabilities(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("japan", seed=3))
    plain = classify_frequency(loaded, panel)
    warm = classify_frequency(loaded, panel, temperature=5_000.0)
    assert warm.estimate == plain.estimate == "japan"
    assert warm.log_likelihoods == plain.log_likelihoods
    assert warm.probabilities["japan"] < plain.probabilities["japan"]
    assert warm.temperature == 5_000.0 and warm.temperature_fitted is False


def test_the_fitted_numbers_come_from_the_panel_when_it_carries_them(made: Made, tmp_path: Path) -> None:
    """A panel's own entry for the method supplies the prior and the temperature, and the result says where they
    came from and what they were measured on; a caller's argument overrides it."""
    fitted = FittedNumbers(
        method=FREQUENCY_METHOD,
        parameters={"prior_alleles": 40.0, "temperature": 12.5},
        basis="chosen for this test, measured on nothing",
    )
    panel = made.panel(tmp_path / "panel", fitted=(fitted,))
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=5))
    answer = classify_frequency(loaded, panel)
    assert (answer.prior_alleles, answer.temperature) == (40.0, 12.5)
    assert answer.fitted_from == "panel" and answer.temperature_fitted is True
    assert answer.fitted_basis == fitted.basis
    mixed = classify_frequency(loaded, panel, temperature=1.0)
    assert (mixed.prior_alleles, mixed.temperature) == (40.0, 1.0)
    assert mixed.fitted_from == "caller" and mixed.temperature_fitted is False

    # Each fitted number is one finite number, as just-dna-compiler stores a fitted row; a panel that gives one as
    # anything else is refused by name, never passed over for the default.
    worded = FittedNumbers(method=FREQUENCY_METHOD, parameters={"temperature": "warm"}, basis="not a number")
    with pytest.raises(ValueError, match="not a finite number"):
        classify_frequency(loaded, made.panel(tmp_path / "worded", fitted=(worded,)))
    nought = FittedNumbers(method=FREQUENCY_METHOD, parameters={"temperature": 0.0}, basis="no temperature")
    with pytest.raises(ValueError, match="above 0"):
        classify_frequency(loaded, made.panel(tmp_path / "nought", fitted=(nought,)))


@pytest.mark.parametrize("name", ["temperature", "prior_alleles"])
@pytest.mark.parametrize("value", [0.0, -1.0, math.nan, math.inf])
def test_a_number_that_gives_no_probabilities_is_an_error(made: Made, panel: AncestryPanel, tmp_path: Path, name: str, value: float) -> None:
    """A temperature or a prior of 0 answered with NaN probabilities and a named group before this was refused."""
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=5))
    with pytest.raises(ValueError, match=name):
        classify_frequency(loaded, panel, **{name: value})


@pytest.mark.parametrize("estimator", [classify_frequency, group_mixture], ids=["classifier", "mixture"])
def test_a_panel_of_one_group_is_an_error_with_words(made: Made, panel: AncestryPanel, tmp_path: Path, estimator) -> None:
    """Nothing to choose between: both met an IndexError here before."""
    group = next(g for g in panel.metadata.groups if g.population == "ireland")
    alone = write_panel(
        tmp_path / "one", panel.table.select("chrom", "pos", "ref", "alt", "ac_ireland", "an_ireland"), panel="one", version="1",
        assembly=ASSEMBLY, method="made up", method_version="1", parameters={}, sources=[SOURCE], group_data=GroupData.COUNTS,
        groups=[PanelGroup(population_index=1, population=group.population, source_label=group.source_label, ancestry=group.ancestry)],
    )
    with pytest.raises(ValueError, match="at least two groups"):
        estimator(loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=5)), alone)


@pytest.mark.parametrize("n_bootstrap", [1, -1])
def test_a_bootstrap_of_one_draw_is_an_error(made: Made, panel: AncestryPanel, tmp_path: Path, n_bootstrap: int) -> None:
    """One draw has no spread, and its error was NaN."""
    with pytest.raises(ValueError, match="at least 2"):
        group_mixture(loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=5)), panel, n_bootstrap=n_bootstrap)


def test_the_two_frequency_modules_share_their_words() -> None:
    """RM394's and RM395's answers name the panel, its refusals and a number's source alike."""
    assert PANEL_ANSWER_REASONS & ANCIENT_MIXTURE_REASONS <= ANCESTRY_REASONS & F4_RATIO_REASONS
    for field in ("panel", "panel_version", "panel_content_sha256", "panel_assembly", "facet_assembly"):
        for model in (FrequencyClassification, GroupMixture, AncientMixture, F4Ratio):
            assert field in model.model_fields, (model.__name__, field)


def test_a_subset_of_the_groups_can_be_asked_for(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("japan", seed=9))
    two = classify_frequency(loaded, panel, groups=["ireland", "sardinia"])
    assert set(two.probabilities) == {"ireland", "sardinia"} and two.groups_read == ("ireland", "sardinia")
    assert two.estimate in {"ireland", "sardinia"}, "the nearest of the groups asked for, never the one left out"
    # A group the panel lacks is an answer with its reason, as `ancient_mixture` and `f4_ratio` answer it: which
    # groups a panel holds is read from the panel, never known by the caller beforehand.
    for estimator in (classify_frequency, group_mixture):
        missing = estimator(loaded, panel, groups=["ireland", "atlantis"])
        assert not missing and missing.reason == "group_missing" and missing.estimate is None
        assert "has no group atlantis" in missing.detail and missing.groups_read == ("ireland", "atlantis")
    with pytest.raises(ValueError, match="at least two groups"):
        classify_frequency(loaded, panel, groups=["ireland"])


# --- the mixture ------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("group", sorted(PEOPLE_PER_GROUP))
def test_a_person_of_one_group_is_fitted_as_that_group(made: Made, panel: AncestryPanel, tmp_path: Path, group: str) -> None:
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person(group, seed=2))
    answer = group_mixture(loaded, panel)
    assert answer and answer.estimate == group
    assert answer.method == MIXTURE_METHOD and answer.proportion_method == MIXTURE_METHOD
    expected, deviation = expected_shares(panel, made.freqs[group])
    for name, share in answer.proportions.items():
        assert abs(share - expected[name]) <= 3 * deviation[name], (name, share, expected[name], deviation[name])
    assert sum(answer.proportions.values()) == pytest.approx(1.0)
    assert answer.converged and answer.n_sites_group_unknown == 0
    assert answer.proportion_errors is None and answer.error_method is None, "no bootstrap was asked for"
    assert group_mixture(loaded, panel) == answer


def test_half_of_each_group_is_fitted_near_half(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    """A person with one allele drawn from Ireland's frequencies and one from Japan's at every site: the truth is
    0.5 and 0.5, which is the fixture's, not the estimator's."""
    loaded = loaded_person(made, tmp_path / "p.vcf", made.child("ireland", "japan", seed=4))
    answer = group_mixture(loaded, panel)
    assert answer.proportions["japan"] == pytest.approx(0.5, abs=0.07)
    assert answer.proportions["ireland"] + answer.proportions["sardinia"] == pytest.approx(0.5, abs=0.07)


def test_the_bootstrap_is_seeded_and_its_errors_are_positive(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    loaded = loaded_person(made, tmp_path / "p.vcf", made.child("ireland", "japan", seed=6))
    answer = group_mixture(loaded, panel, n_bootstrap=40, seed=394)
    assert answer.error_method == "block_bootstrap" and answer.n_bootstrap == 40 and answer.bootstrap_seed == 394
    assert set(answer.proportion_errors) == set(panel.groups)
    assert all(error > 0 for error in answer.proportion_errors.values())
    for group, share in answer.proportions.items():
        assert answer.proportion_low[group] <= share + 1e-9 <= answer.proportion_high[group] + 2e-9
    assert group_mixture(loaded, panel, n_bootstrap=40, seed=394) == answer, "one seed, one answer"
    other = group_mixture(loaded, panel, n_bootstrap=40, seed=395)
    assert other.proportions == answer.proportions and other.proportion_low != answer.proportion_low


def _plain_fit(copies, freqs, weights, start, tolerance, max_iterations, *, rounds_from_the_last_point: bool = False):
    """`frequency._fit` with every product written out where it is used and nothing carried from one line to the next:
    what the fit was before RM403. `rounds_from_the_last_point` is the control: each round's first update divides by
    the site probabilities of the round before, the mistake a carried-over array invites."""
    held = [None]

    def likelihood(q):
        p = freqs @ q
        return float(numpy.sum(weights * (copies * numpy.log(p) + (2.0 - copies) * numpy.log1p(-p))))

    def step(q, p=None):
        p = freqs @ q if p is None else p
        counts = q * (freqs.T @ (weights * copies / p) + (1.0 - freqs).T @ (weights * (2.0 - copies) / (1.0 - p)))
        return counts / counts.sum()

    q = start / start.sum()
    current = likelihood(q)
    for iteration in range(1, max_iterations + 1):
        q1 = step(q, held[0] if rounds_from_the_last_point else None)
        held[0] = freqs @ q
        q2 = step(q1)
        r, v = q1 - q, (q2 - q1) - (q1 - q)
        candidate, value = q2, likelihood(q2)
        if numpy.any(v != 0):
            alpha = min(-1.0, -numpy.sqrt(r @ r) / numpy.sqrt(v @ v))
            further = q - 2 * alpha * r + alpha * alpha * v
            for _ in range(8):
                if numpy.all(further > 0):
                    break
                alpha = (alpha - 1.0) / 2.0
                further = q - 2 * alpha * r + alpha * alpha * v
            if numpy.all(further > 0):
                further = step(further / further.sum())
                if likelihood(further) >= value:
                    candidate, value = further, likelihood(further)
        moved, gained = float(numpy.max(numpy.abs(candidate - q))), value - current
        q, current = candidate, value
        if moved < tolerance or gained < 1e-6:
            held_back = (step(q) / q) > 1 + 1e-3
            if not held_back.any():
                return q, current, iteration, True
            q = numpy.where(held_back, numpy.maximum(q, 1e-2), q)
            q = q / q.sum()
            current = likelihood(q)
    return q, current, max_iterations, False


@pytest.mark.parametrize("order", ["C", "F"])
@pytest.mark.parametrize("truth", [(1.0, 0.0, 0.0, 0.0), (0.8, 0.17, 0.03, 0.0), (0.25, 0.25, 0.25, 0.25)], ids=["one", "uneven", "even"])
def test_the_fit_keeps_every_bit_of_the_formulas_written_out(order: str, truth: tuple[float, ...]) -> None:
    """RM403: what a round carries over (a point's site probabilities, the other allele's frequencies, the arrays it
    writes into) changes no bit of the shares, the likelihood or the number of rounds, unweighted and with a
    bootstrap's block weights. The control, a round that reads the point before, does not give those bits."""
    rng = numpy.random.default_rng(7)
    base = rng.uniform(0.05, 0.95, (6_000, 1))
    freqs = numpy.asarray(numpy.clip(base + rng.normal(0, 0.08, (6_000, 4)), 1e-3, 1 - 1e-3), order=order)
    copies = rng.binomial(2, freqs @ numpy.array(truth)).astype(numpy.float64)
    even = numpy.full(4, 0.25)
    for weights in (numpy.ones(6_000), rng.integers(1, 5, 6_000).astype(numpy.float64)):
        q, likelihood, rounds, converged = frequency._fit(copies, freqs, weights, even)
        with threadpool_limits(limits=1, user_api="blas"):
            plain = _plain_fit(copies, freqs, weights, even, 1e-7, 2000)
            stale = _plain_fit(copies, freqs, weights, even, 1e-7, 2000, rounds_from_the_last_point=True)
        assert (q.tobytes(), likelihood, rounds, converged) == (plain[0].tobytes(), *plain[1:])
        assert converged and rounds > 2
        assert q.tobytes() != stale[0].tobytes()


def test_the_fit_runs_at_one_blas_thread_and_gives_the_callers_setting_back(monkeypatch: pytest.MonkeyPatch) -> None:
    """RM403: a second thread only waits between a round's small products, on a busy machine for a scheduler's turn."""
    seen: set[int] = set()
    em_step = frequency._Mixture.em_step

    def watched(self, q, p):
        seen.update(pool["num_threads"] for pool in threadpool_info() if pool["user_api"] == "blas")
        return em_step(self, q, p)

    monkeypatch.setattr(frequency._Mixture, "em_step", watched)
    rng = numpy.random.default_rng(2)
    freqs = rng.uniform(0.1, 0.9, (500, 3))
    with threadpool_limits(limits=2, user_api="blas"):
        before = [pool["num_threads"] for pool in threadpool_info() if pool["user_api"] == "blas"]
        frequency._fit(rng.binomial(2, 0.5, 500), freqs)
        after = [pool["num_threads"] for pool in threadpool_info() if pool["user_api"] == "blas"]
    assert seen == {1}
    assert before == after and set(before) != {1}


def test_the_answer_does_not_move_with_the_callers_blas_threads() -> None:
    """RM403: several threads split a product's sums, so the fit's last digits moved with the thread count of the machine
    it ran on. The control is the products themselves, which still do."""
    rng = numpy.random.default_rng(7)
    freqs = numpy.ascontiguousarray(rng.uniform(0.05, 0.95, (60_000, 8)))
    copies = rng.binomial(2, freqs @ numpy.full(8, 1 / 8))
    fits, products = set(), set()
    for threads in (1, 3):
        with threadpool_limits(limits=threads, user_api="blas"):
            q, likelihood, rounds, _ = frequency._fit(copies, freqs, tolerance=1e-4)
            fits.add((q.tobytes(), likelihood, rounds))
            products.add((freqs.T @ copies.astype(numpy.float64)).tobytes())
    assert len(fits) == 1
    if max(pool["num_threads"] for pool in threadpool_info() if pool["user_api"] == "blas") >= 3:
        assert len(products) == 2


def test_the_blocks_are_the_stretches_of_the_genome_the_sites_fall_in(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    """`n_blocks` is counted here from the fixture's own positions, and the bootstrap draws that many."""
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=8))
    answer = group_mixture(loaded, panel, n_bootstrap=5, block_bp=5_000_000)
    expected = made.sites.select((pl.col("chrom") + ":" + (pl.col("pos") // 5_000_000).cast(pl.String)).alias("b")).n_unique()
    assert answer.n_blocks == expected and answer.block_bp == 5_000_000
    assert group_mixture(loaded, panel, n_bootstrap=5, block_bp=50_000_000).n_blocks < expected


def test_the_broad_shares_sum_the_groups_and_their_interval_comes_from_the_summed_draws(
    made: Made, panel: AncestryPanel, tmp_path: Path
) -> None:
    """Ireland and Sardinia both fold onto EUR, so the European share is their sum, and its interval is narrower
    than the two groups' interval ends added: a draw that gives one of them more gives the other less."""
    loaded = loaded_person(made, tmp_path / "p.vcf", made.child("ireland", "sardinia", seed=10))
    answer = group_mixture(loaded, panel, n_bootstrap=60, seed=1)
    assert set(answer.broad_shares) == {"EUR", "EAS"}
    assert answer.broad_shares["EUR"] == pytest.approx(answer.proportions["ireland"] + answer.proportions["sardinia"])
    assert sum(answer.broad_shares.values()) == pytest.approx(1.0)
    assert answer.broad_of_group == BROAD
    members = answer.broad_high["EUR"] - answer.broad_low["EUR"]
    added = sum(answer.proportion_high[g] - answer.proportion_low[g] for g in ("ireland", "sardinia"))
    assert members < added


def test_a_group_that_folds_onto_no_broad_group_is_summed_apart(made: Made, tmp_path: Path) -> None:
    labels = {"ireland": "EUR", "japan": "EAS", "sardinia": None}
    sites = made.genotypes
    panel = build_counts_panel(
        sites, made.people,
        made.groups_frame().with_columns(pl.Series("ancestry", [labels[g] for g in sorted(PEOPLE_PER_GROUP)])),
        panel="synth", version="1", assembly=ASSEMBLY, panel_dir=tmp_path / "panel", sources=[SOURCE],
    )
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("sardinia", seed=12))
    answer = group_mixture(loaded, panel)
    assert UNASSIGNED_BROAD_GROUP in answer.broad_shares
    assert answer.broad_shares[UNASSIGNED_BROAD_GROUP] == pytest.approx(answer.proportions["sardinia"])
    assert answer.group_to_continental["sardinia"] is None, "an empty fold is an answer, never guessed from the name"


def test_the_mixture_runs_on_a_panel_of_bare_frequencies(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    """Only the frequencies are read, so a frequency-only panel fits the mixture; it gives the same shares as the
    counts panel it was made from, while the classifier refuses it."""
    frequencies = panel.frequencies()
    table = panel.table.select("chrom", "pos", "ref", "alt").with_columns(
        pl.Series(f"af_{group}", frequencies[:, k]) for k, group in enumerate(panel.groups)
    )
    bare = write_panel(
        tmp_path / "bare", table, panel="bare", version="1", assembly=ASSEMBLY, method="copied from the counts panel",
        method_version="1", parameters={}, sources=[SOURCE], group_data=GroupData.FREQUENCIES,
        groups=[
            PanelGroup(population_index=i + 1, population=g, source_label=g.title(), ancestry=BROAD[g], n_people=None)
            for i, g in enumerate(panel.groups)
        ],
    )
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("japan", seed=13))
    from_counts = group_mixture(loaded, panel)
    from_frequencies = group_mixture(loaded, bare)
    for group in panel.groups:
        assert from_frequencies.proportions[group] == pytest.approx(from_counts.proportions[group], abs=1e-6)
    refused = classify_frequency(loaded, bare)
    assert not refused and refused.reason == "frequencies_only"
    assert "frequencies_only" in PANEL_ANSWER_REASONS and refused.reason in ANCESTRY_REASONS
    assert not bare.carries_counts() and bare.carries_counts().reason == "frequencies_only"


# --- the unknown answers ----------------------------------------------------------------------------------------


@pytest.mark.parametrize("estimator", [classify_frequency, group_mixture], ids=["classifier", "mixture"])
def test_too_few_sites_read_is_unknown_with_its_numbers(made: Made, panel: AncestryPanel, tmp_path: Path, estimator) -> None:
    """A file listing a tenth of the panel's sites: unknown by the site floor, and unknown again by the coverage
    floor when the count floor is lowered. The counts of what was read are in the answer either way."""
    keep = numpy.zeros(made.sites.height, dtype=bool)
    keep[::10] = True
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=14), keep=keep)
    answer = estimator(loaded, panel)
    assert not answer and answer.reason == "too_few_sites" and answer.estimate is None
    assert answer.n_sites_used == int(keep.sum()) and "below the floor" in answer.detail
    assert answer.n_sites_panel == made.sites.height
    by_share = estimator(loaded, panel, min_sites=1, coverage_floor=0.5)
    assert by_share.reason == "too_few_sites" and f"{by_share.coverage:.3f}" in by_share.detail
    assert estimator(loaded, panel, min_sites=1, coverage_floor=0.05).reason is None


@pytest.mark.parametrize("estimator", [classify_frequency, group_mixture], ids=["classifier", "mixture"])
def test_a_facet_on_another_assembly_is_never_matched(made: Made, panel: AncestryPanel, tmp_path: Path, estimator) -> None:
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=15), assembly="GRCh38")
    answer = estimator(loaded, panel)
    assert not answer and answer.reason in {"assembly_mismatch", "assembly_unknown"}
    assert answer.panel_assembly == ASSEMBLY and answer.estimate is None


@pytest.mark.parametrize("estimator", [classify_frequency, group_mixture], ids=["classifier", "mixture"])
def test_a_panel_of_loadings_alone_is_refused_by_both(made: Made, panel: AncestryPanel, tmp_path: Path, estimator) -> None:
    from just_vcf.ancestry import PanelAxis

    table = panel.table.select("chrom", "pos", "ref", "alt").with_columns(
        mean=pl.lit(1.0), std=pl.lit(0.5), load_1=pl.lit(0.1), load_2=pl.lit(-0.2)
    )
    loadings = write_panel(
        tmp_path / "loadings", table, panel="loadings", version="1", assembly=ASSEMBLY, method="made up",
        method_version="1", parameters={}, sources=[SOURCE],
        axes=[PanelAxis(axis_index=i, singular_value=2.0, correction=None) for i in (1, 2)],
    )
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=16))
    answer = estimator(loaded, loadings)
    assert not answer and answer.reason == "no_group_data"
    assert "no_group_data" in PANEL_ANSWER_REASONS and answer.reason in ANCESTRY_REASONS


@pytest.mark.parametrize(("estimator", "method"), [(classify_frequency, FREQUENCY_METHOD), (group_mixture, MIXTURE_METHOD)], ids=["classifier", "mixture"])
def test_the_site_floor_comes_from_the_caller_then_the_panel(made: Made, tmp_path: Path, estimator, method: str) -> None:
    """The panel states a floor one above its own sites, so only a caller's lower one lets it answer."""
    floor = FittedNumbers(method=method, parameters={"min_sites": made.sites.height + 1}, basis="chosen for this test")
    panel = made.panel(tmp_path / "panel", fitted=(floor,))
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=22))
    assert estimator(loaded, panel).reason == "too_few_sites"
    assert estimator(loaded, panel, min_sites=made.sites.height).estimate == "ireland"


def test_the_bootstrap_draws_blocks_in_genome_order(made: Made, panel: AncestryPanel, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The blocks the bootstrap is given are numbered along the genome: as text, `1:10` would come before `1:2`."""
    seen = []
    real = frequency._bootstrap
    monkeypatch.setattr(frequency, "_bootstrap", lambda copies, freqs, blocks, *rest: seen.append(blocks) or real(copies, freqs, blocks, *rest))
    group_mixture(loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=23)), panel, n_bootstrap=2)
    stretches = [(c, (pos - 1) // 5_000_000) for c, pos in made.sites.select("chrom", "pos").iter_rows()]
    number = {stretch: i for i, stretch in enumerate(dict.fromkeys(stretches))}
    assert seen[0].tolist() == [number[stretch] for stretch in stretches]


def test_the_errors_are_withheld_where_the_sites_lie_in_too_few_stretches(made: Made, tmp_path: Path) -> None:
    """A bootstrap over fewer than `MIN_BLOCKS` stretches of the genome draws from the same few stretches every time,
    so its spread says nothing: the shares answer and the errors are unknown with their reason, never 0 (invariant 9).
    The fixture's panel, whose sites sit 200 kb apart, is cut here to one 5 Mb stretch of each contig."""
    one_each = made.sites.with_columns(pl.int_range(pl.len()).over("chrom").alias("rank")).filter(pl.col("rank") < 24).drop("rank")
    narrow = made.panel(tmp_path / "narrow", sites=one_each)
    assert narrow.table.height == 72
    loaded = loaded_person(made, tmp_path / "p.vcf", made.person("ireland", seed=21), sites=one_each)
    answer = group_mixture(loaded, narrow, n_bootstrap=50, min_sites=50)
    assert answer and answer.n_blocks < MIN_BLOCKS and answer.n_bootstrap == 50
    assert answer.error_reason == "too_few_blocks" and answer.error_reason in MIXTURE_ERROR_REASONS
    assert answer.proportion_errors is None and answer.proportion_low is None and answer.proportion_high is None
    assert answer.broad_low is None and answer.broad_high is None and answer.error_method is None
    assert sum(answer.proportions.values()) == pytest.approx(1.0), "the shares themselves still answer"

    wide = group_mixture(loaded_person(made, tmp_path / "w.vcf", made.person("ireland", seed=21)), made.panel(tmp_path / "wide"), n_bootstrap=50)
    assert wide.n_blocks >= MIN_BLOCKS and wide.error_reason is None and wide.proportion_errors is not None
    assert group_mixture(loaded, narrow, min_sites=50).error_reason == "not_requested"


# --- a file read only where the person carries ALT -----------------------------------------------------------------


@pytest.mark.parametrize("estimator", [classify_frequency, group_mixture], ids=["classifier", "mixture"])
def test_a_file_read_only_where_the_person_carries_alt_is_refused(made: Made, panel: AncestryPanel, tmp_path: Path, estimator) -> None:
    """Both estimators weigh the genotypes read against the groups' frequencies, so a file read at carrier sites alone
    leans towards ALT at every site and the comparison means nothing: `carriers_only`, the check RM395 brought, shared
    by both families and no second rule for absent sites. The panel predicts about `sum (1 - f)^2` homozygous-reference
    sites among those read, and such a file holds none.

    What it must not refuse: the same person listed whole, and the same short list where the facet's `absence_means`
    says the silence is reference (an array), where nothing leans.

    Measured on this fixture before the check was shared (docs/ANCESTRY_PANELS.md): the classifier named the wrong one
    of two close groups for 16 of 20 people, and the mixture's share of the wrong group rose from 0.14 to 0.55.
    """
    copies = made.person("ireland", seed=20)
    # Under half the panel's sites are carried, so the site floor is lowered to let the real refusal be seen.
    floor = {"min_sites": 500, "coverage_floor": 0.1}
    refused = estimator(load(made.carriers(tmp_path / "c.vcf", copies)), panel, **floor)
    assert not refused and refused.reason == "carriers_only" and refused.estimate is None
    assert "lists mostly variants" in refused.detail and f"of the {refused.n_sites_used} read 0 are" in refused.detail
    assert refused.n_sites_used == int((copies > 0).sum()) > floor["min_sites"], "not a refusal for want of sites"
    assert refused.n_sites_absent_as_reference == 0 and refused.coverage < 1.0

    whole = estimator(loaded_person(made, tmp_path / "w.vcf", copies), panel)
    assert whole.reason is None and whole.estimate == "ireland"
    silence_read = load(made.vcf(tmp_path / "s.vcf", copies, keep=copies > 0))
    silence_read = Loaded(
        facets=silence_read.facets.with_columns(absence_means=pl.lit("weak_reference").cast(FACETS["absence_means"])),
        calls=silence_read.calls,
        blocks=silence_read.blocks,
    )
    answered = estimator(silence_read, panel, **floor)
    assert answered.reason is None and answered.estimate == "ireland", "its silence is reference, so nothing leans"
    assert answered.n_sites_absent_as_reference == int((copies == 0).sum())


# --- the controls, which must fail -------------------------------------------------------------------------------


TRIALS = 90
"""Shuffles, each read by one fresh person: 30 from each population."""


def _binomial_interval(n: int, p: float, tail: float = 0.0005) -> tuple[int, int]:
    """The counts a binomial leaves at most `tail` below and `tail` above."""
    chances = [math.comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(n + 1)]
    low = next(k for k in range(n + 1) if sum(chances[: k + 1]) > tail)
    return low, next(k for k in range(n, -1, -1) if sum(chances[k:]) > tail)


def test_control_shuffled_group_labels_leave_only_chance(made: Made, tmp_path: Path) -> None:
    """The control: the reference people keep their genotypes and their group labels are shuffled.

    One shuffle does not empty the labels: each still holds a few more of one population than another does, and over
    hundreds of sites that is real signal, which an estimator reports. But it points at a random label. With groups of one
    size every way of dealing the labels is as likely as the same one with the names swapped, so for a person outside the
    panel each name comes up with probability exactly 1 in 3, and the mean share under any name is exactly 1/3. Each trial
    is a new shuffle and a new person, so the trials are independent and the number named right is binomial.
    """
    reference = made.people.group_by("population", maintain_order=True).head(min(PEOPLE_PER_GROUP.values()))
    sites = made.sites.filter(pl.int_range(pl.len()).over("chrom") < 150)
    floor = {"min_sites": sites.height}
    true_panel = made.panel(tmp_path / "true", people=reference, sites=sites)
    rng = numpy.random.default_rng(SEED)
    named, own = {"true": 0, "shuffled": 0}, {"true": [], "shuffled": []}
    for trial in range(TRIALS):
        group = sorted(PEOPLE_PER_GROUP)[trial % 3]
        loaded = loaded_person(made, tmp_path / "p.vcf", made.person(group, seed=10_000 + trial), sites=sites)
        labels = pl.Series("population", rng.permutation(reference["population"].to_numpy()))
        shuffled = made.panel(tmp_path / f"s{trial}", people=reference.with_columns(labels), sites=sites)
        for which, panel in (("true", true_panel), ("shuffled", shuffled)):
            named[which] += classify_frequency(loaded, panel, **floor).estimate == group
            own[which].append(group_mixture(loaded, panel, **floor).proportions[group])

    low, high = _binomial_interval(TRIALS, 1 / 3)
    assert low <= named["shuffled"] <= high, (named, low, high)
    assert named["true"] > high, "the same count on the true labels must fail that check"
    away = {which: (numpy.mean(shares) - 1 / 3) / (numpy.std(shares, ddof=1) / math.sqrt(TRIALS)) for which, shares in own.items()}
    assert abs(away["shuffled"]) <= 3 < away["true"], away


def test_control_a_person_from_outside_the_panel(made: Made, panel: AncestryPanel, tmp_path: Path) -> None:
    """The control: a person drawn from a fourth population the panel does not hold. The estimators still answer —
    they are told to place a genome among these groups — but the mixture spreads the person over them instead of
    giving one group nearly everything, which is what "like this reference group" means. Watched failing with the
    assertion that the outsider is fitted as one group, as a person of a panel group is."""
    inside = group_mixture(loaded_person(made, tmp_path / "in.vcf", made.person("japan", seed=18)), panel)
    outside = group_mixture(loaded_person(made, tmp_path / "out.vcf", made.outsider(seed=19)), panel)
    expected, deviation = expected_shares(panel, made.freqs["japan"])
    least = expected["japan"] - 3 * deviation["japan"]
    assert inside.proportions["japan"] >= least, "one of the group's own people"
    assert max(outside.proportions.values()) < least, "no group is given what it gives its own people"
    assert outside.estimate is not None, "the nearest groups are named; no membership is claimed"
