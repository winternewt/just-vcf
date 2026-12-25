"""The honesty and information marks (RM366; TEST-PROTOCOL sections 2 and 3) on synthetic people whose answer is known.

A synthetic person's true genotypes are drawn from the very chances stated for them, so honest chances are honest by
construction; the controls state something else than what was drawn, and must not pass.
"""

import numpy as np
import pytest

from just_vcf.imputation.marks import (
    GROUP_STARTS_PER_MILLE, MIN_PEOPLE, OpenReason, Question, Tally, Verdict, group_starts, judge, merged_groups, tally, toward_rarer, worst,
)

PLACES = 5_000


def draw(rng: np.random.Generator, chances: np.ndarray) -> np.ndarray:
    return (rng.random((len(chances), 1)) > np.cumsum(chances, axis=1)).sum(axis=1).clip(0, 2)


def from_frequency(q: np.ndarray) -> np.ndarray:
    return np.stack([(1 - q) ** 2, 2 * q * (1 - q), q**2], axis=1)


def person(rng: np.random.Generator, *, stated: str = "honest", places: int = PLACES, decimals: int = 3) -> Tally:
    """`honest`: sure chances that come true as stated. `inflated`: the same truth, the chances pushed towards certainty.
    `frequency`: nothing but what the allele's frequency gives. `another_truth`: honest chances, someone else's genome."""
    q = rng.uniform(0.05, 0.5, places)
    chances = from_frequency(q) if stated == "frequency" else rng.dirichlet([0.2, 0.2, 0.2], places)
    copies = draw(rng, from_frequency(q) if stated == "another_truth" else chances)
    if stated == "inflated":
        chances = chances**4 / (chances**4).sum(axis=1, keepdims=True)
    return tally(np.round(chances, decimals), copies, {"panel": q}, decimals=decimals)


def crowd(stated: str, people: int, seed: int = 5) -> list[Tally]:
    rng = np.random.default_rng(seed)
    return [person(rng, stated=stated) for _ in range(people)]


def test_honest_and_informed_chances_meet_both_marks() -> None:
    """Section 3: chances that come true as stated pass, for both questions, and the table of sure genotypes agrees."""
    marks = judge(crowd("honest", 20), seed=1)
    assert marks.met
    assert set(marks.honesty) == set(Question)
    assert all(group.mark.verdict is Verdict.MET for groups in marks.honesty.values() for group in groups)
    assert marks.people == 20 and marks.pairs == 20 * PLACES
    assert all(sum(group.pairs for group in groups) == marks.pairs for groups in marks.honesty.values())


def test_inflated_chances_miss_the_honesty_mark() -> None:
    """The control: the same truths with chances pushed towards certainty are caught, though they still inform."""
    marks = judge(crowd("inflated", 20), seed=1)
    assert marks.honesty_verdict is Verdict.MISSED and not marks.met
    assert any(group.mark.verdict is Verdict.MISSED for group in marks.confidence)


def test_population_frequency_alone_scores_no_information() -> None:
    """Section 3: a step that only repeats the frequency is honest and says nothing."""
    marks = judge(crowd("frequency", 20), seed=1)
    assert marks.honesty_verdict is Verdict.MET
    assert abs(marks.lowest_information) < 0.01
    assert marks.information_verdict is Verdict.MISSED and not marks.met


def test_another_persons_genome_fails() -> None:
    """The control the gate runs: sure chances held against somebody else's genotypes are worse than a guess."""
    marks = judge(crowd("another_truth", 20), seed=1)
    assert marks.lowest_information < 0
    assert marks.information_verdict is Verdict.MISSED and marks.honesty_verdict is Verdict.MISSED


@pytest.mark.parametrize("stated", ["honest", "inflated"])
def test_two_people_leave_every_mark_open(stated: str) -> None:
    """Two people's places are many pairs and a narrow interval, and still only two people: neither a pass nor a failure."""
    marks = judge(crowd(stated, 2), seed=1)
    assert {marks.honesty_verdict, marks.information_verdict} == {Verdict.OPEN} and not marks.met
    assert {mark.open_reason for mark in marks.information.values()} == {OpenReason.TOO_FEW_PEOPLE}
    # The floor does it, not the interval: without it the honest two would pass.
    if stated == "honest":
        assert judge(crowd(stated, 2), seed=1, min_people=1).met


def test_the_interval_is_over_people_not_places() -> None:
    """Half the people honest and half inflated: the places are as many as with everyone alike, the interval is far wider."""
    alike = judge(crowd("honest", 2 * MIN_PEOPLE), seed=1).information["panel"]
    mixed = judge(crowd("honest", MIN_PEOPLE) + crowd("another_truth", MIN_PEOPLE), seed=1).information["panel"]
    assert mixed.high - mixed.low > 10 * (alike.high - alike.low)


def test_the_same_seed_gives_the_same_marks_and_another_seed_the_same_values() -> None:
    people = crowd("honest", 12)
    first, again, other = judge(people, seed=1), judge(people, seed=1), judge(people, seed=2)
    assert first == again
    assert first.information["panel"].value == other.information["panel"].value
    assert first.information["panel"].low != other.information["panel"].low


def test_the_stricter_frequency_decides() -> None:
    """Information is measured against each frequency given, and the verdict is the worse one's."""
    rng = np.random.default_rng(7)
    people = []
    for _ in range(12):
        own = np.where(rng.random(PLACES) < 0.5, 0.02, 0.98)
        chances = from_frequency(own)
        people.append(tally(np.round(chances, 3), draw(rng, chances), {"panel": np.full(PLACES, 0.5), "best_group": own}, decimals=3))
    marks = judge(people, seed=1)
    assert marks.information["panel"].verdict is Verdict.MET
    assert marks.information["best_group"].verdict is Verdict.MISSED
    assert marks.information_verdict is Verdict.MISSED
    assert marks.lowest_information == marks.information["best_group"].value


@pytest.mark.parametrize("decimals", [0, 1, 2, 3, 4])
def test_no_group_can_hold_a_single_printed_value(decimals: int) -> None:
    """Section 3: every group spans at least two values the engine can print, and its edge is one of the protocol's."""
    starts, top = group_starts(decimals), 10**decimals
    ends = [*starts[1:], top + 1]
    assert starts[0] == 0
    if decimals:
        assert all(end - start >= 2 for start, end in zip(starts, ends, strict=True))
    allowed = {-(-edge * top // 1000) for edge in GROUP_STARTS_PER_MILLE}
    assert set(starts) <= allowed


def test_two_decimals_split_the_top_group_at_99_percent_and_three_at_999_per_mille() -> None:
    """Proposal section 3: as far as the printed decimals allow."""
    assert group_starts(2)[-2:] == (90, 99)
    assert group_starts(3)[-3:] == (900, 990, 999)
    assert group_starts(2)[:2] == (0, 5), "0.00 is the only value under 1%, so that group joins the next"


def test_a_chance_on_an_edge_falls_in_the_group_that_starts_there() -> None:
    """A chance is one less another as printed: in single precision 1 - 0.95 is below 0.05, and must not slip under the edge."""
    none = np.array([0.95, 0.9, 0.8, 0.01, 0.0], dtype=np.float32)
    chances = np.stack([none, 1 - none, np.zeros(5, dtype=np.float32)], axis=1)
    one = tally(chances, np.zeros(5, dtype=int), {"panel": np.full(5, 0.3)}, decimals=2)
    counts = dict(zip(group_starts(2), one.groups[Question.AT_LEAST_ONE][:, 0].astype(int), strict=True))
    assert {start: n for start, n in counts.items() if n} == {5: 1, 10: 1, 20: 1, 99: 2}


def test_small_groups_join_their_smaller_neighbour_until_each_is_large_enough() -> None:
    assert merged_groups([5_000, 10, 2_000, 5_000], min_pairs=1_000) == ((0, 1), (1, 3), (3, 4))
    assert merged_groups([10, 20, 30], min_pairs=1_000) == ((0, 3),)
    assert merged_groups([5_000, 5_000], min_pairs=1_000) == ((0, 1), (1, 2))
    rng = np.random.default_rng(3)
    for _ in range(50):
        pairs = rng.integers(0, 3_000, 14)
        ranges = merged_groups(pairs, min_pairs=1_000)
        assert [edge for low, high in ranges for edge in range(low, high)] == list(range(14))
        assert all(pairs[low:high].sum() >= 1_000 for low, high in ranges) or len(ranges) == 1


def test_too_few_places_are_open_and_say_so() -> None:
    rng = np.random.default_rng(3)
    marks = judge([person(rng, places=20) for _ in range(15)], seed=1)
    assert marks.honesty_verdict is Verdict.OPEN and marks.information_verdict is Verdict.OPEN
    assert {mark.open_reason for mark in marks.information.values()} == {OpenReason.TOO_FEW_PAIRS}


def test_nobody_with_a_place_is_open_not_a_pass() -> None:
    """A check that had nothing to look at did not pass: empty people give no value, no interval and no verdict."""
    empty = tally(np.empty((0, 3)), np.empty(0, dtype=int), {"panel": np.empty(0)}, decimals=2)
    marks = judge([empty] * 12, seed=1)
    assert marks.lowest_information is None and marks.widest_gap is None and not marks.met
    assert marks.honesty_verdict is Verdict.OPEN and marks.information_verdict is Verdict.OPEN
    assert worst([]) is Verdict.OPEN


def test_a_mark_that_straddles_its_limit_is_open() -> None:
    people = crowd("honest", 12)
    value = judge(people, seed=1).information["panel"]
    marks = judge(people, seed=1, min_information=value.value)
    assert marks.information["panel"].open_reason is OpenReason.CROSSES_LIMIT


def test_the_rarer_allele_is_the_panels_and_everything_else_follows_it() -> None:
    """Section 2: where the reference is the rarer allele panel-wide, chances turn round and copies and frequencies are the reference's own."""
    chances = np.array([[0.7, 0.2, 0.1], [0.1, 0.2, 0.7], [1.0, 0.0, 0.0]])
    turned, copies, frequencies = toward_rarer(
        chances, np.array([1, 2, 0]), np.array([1, 0, 0]),
        {"panel": np.array([0.2, 0.9, 0.6]), "best_group": np.array([0.6, 0.4, 0.6])}, {"panel": np.array([0.8, 0.1, 0.3]), "best_group": np.array([0.4, 0.6, 0.2])}, panel="panel",
    )
    assert turned.tolist() == [[0.7, 0.2, 0.1], [0.7, 0.2, 0.1], [0.0, 0.0, 1.0]]
    assert copies.tolist() == [1, 0, 0], "no copy of the alternate is not two of the reference where a third allele stands"
    assert frequencies["panel"] == pytest.approx([0.2, 0.1, 0.3]) and frequencies["best_group"] == pytest.approx([0.6, 0.6, 0.2])


def test_unreadable_input_is_refused_without_naming_a_value() -> None:
    good, q = np.array([[0.5, 0.25, 0.25]]), {"panel": np.array([0.3])}
    for chances, copies, frequency, decimals in (
        (np.array([[0.5, np.nan, 0.5]]), [0], q, 2),
        (good, [3], q, 2),
        (good, [0], {"panel": np.array([np.nan])}, 2),
        (good, [0, 1], q, 2),
        (good, [0], q, 1),
    ):
        with pytest.raises(ValueError) as error:
            tally(chances, np.array(copies), frequency, decimals=decimals)
        assert "0.25" not in str(error.value) and "nan" not in str(error.value)
    with pytest.raises(ValueError):
        judge([], seed=1)
    with pytest.raises(ValueError):
        judge([tally(good, np.array([0]), q, decimals=2), tally(good, np.array([0]), q, decimals=3)], seed=1)


def test_chances_that_do_not_sum_to_one_are_refused() -> None:
    """Audit B: with every heterozygote's three chances saved as zero, "at least one copy" reads as certain and right, so ten
    people passed both marks with no gap and information 1. A damaged row must stop the score, whatever it would score."""
    rng = np.random.default_rng(3)
    copies = rng.integers(0, 3, PLACES)
    chances = np.eye(3)[copies]
    q = {"panel": np.full(PLACES, 0.5)}
    assert judge([tally(chances, copies, q, decimals=2)] * 10, seed=1).met
    zeroed = np.where((copies == 1)[:, None], 0.0, chances)
    for damaged in (zeroed, np.where((copies == 1)[:, None], 1.0, chances)):
        with pytest.raises(ValueError, match="sum"):
            tally(damaged, copies, q, decimals=2)


def test_rounding_alone_does_not_refuse_a_chance() -> None:
    """Three values rounded to two decimals can miss 1 by 1.5 units; thirds are printed 0.33, 0.33, 0.33."""
    tally(np.array([[0.33, 0.33, 0.33], [0.34, 0.34, 0.33]], dtype=np.float32), np.array([0, 1]), {"panel": np.array([0.3, 0.3])}, decimals=2)
    with pytest.raises(ValueError, match="sum"):
        tally(np.array([[0.33, 0.33, 0.32]]), np.array([0]), {"panel": np.array([0.3])}, decimals=2)


def test_chances_without_decimals_sum_to_one_exactly() -> None:
    """Audit C: rounding leaves whole numbers alone, so the tolerance of printed decimals must not let three zeros through."""
    q = {"panel": np.array([0.3])}
    tally(np.array([[0.0, 1.0, 0.0]]), np.array([1]), q, decimals=0)
    for off in ([0.0, 0.0, 0.0], [1.0, 1.0, 0.0]):
        with pytest.raises(ValueError, match="sum"):
            tally(np.array([off]), np.array([1]), q, decimals=0)
