"""Do stated chances come true, and do they say more than population frequency does (RM366).

Two marks over pairs of a person and an imputed place whose true genotype is known. Everything is asked of the
**rarer** allele of a place, by the panel-wide frequency, so a place where the reference is the rarer allele is turned
round first (`toward_rarer`).

- **Honesty gap**: pairs are put into groups by the chance stated, and in each group the mean chance is compared with the
  share that came true. Asked twice, of "at least one copy" and of "two copies" (`Question`).
- **Information**: one less the ratio of two mean squared errors, the stated chance's over that of a guess made from an
  allele frequency alone. A step that only repeats the frequency scores about 0, and a worse one below 0. It may be asked
  against several frequencies (the panel's, a super-population's); the stricter answer counts.

A third table, `confidence`, reports how often the best genotype is wrong where it is stated as nearly sure. It decides nothing.

**Groups follow what the engine prints.** A chance is binned as a whole number of its last printed decimal, never as a
float, so a chance that is one less another lands on the right side of an edge. A group that could hold a single printed
value is merged with the next one; that depends on the decimals alone. Then a group of fewer than `MIN_PAIRS` pairs is
merged with its smaller neighbour, once, over all people: a redraw never moves a group.

**The interval is over people**, not pairs: one person's places are read by one run from one chip and err together. People are
redrawn with replacement and the middle 95% of each mark is kept. A redraw of very few people says little about people not
drawn, and two alike would give a narrow interval; so below `MIN_PEOPLE` people a mark is `open`, whatever its interval.

`tally` reduces one person to sums, `judge` marks a set of tallies. No genotype is kept in either result.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from enum import Enum

from pydantic import BaseModel, ConfigDict

try:
    import numpy as np
except ImportError as error:
    raise ImportError(
        "just_vcf.imputation.marks needs numpy, which comes with the `imputation` extra: "
        "`uv add 'just-vcf[imputation]'` or `pip install 'just-vcf[imputation]'`"
    ) from error

GROUP_STARTS_PER_MILLE = (0, 10, 50, 100, 200, 300, 400, 500, 600, 700, 800, 900, 990, 999)
"""Where each group of stated chance begins, in thousandths; the last one includes certainty."""
CONFIDENT_FROM_PER_MILLE = 900
"""`confidence` reports the groups of the best genotype's chance from here up."""

MAX_HONESTY_GAP = 0.05
MIN_INFORMATION = 0.5
MAX_WRONG_RATIO = 2.0
"""How many times the promised share of wrong genotypes `confidence` lets pass."""
MIN_PAIRS = 1_000
MIN_PEOPLE = 10
REDRAWS = 1_000
INTERVAL = (0.025, 0.975)
MAX_DECIMALS = 6
SUM_UNITS = 1.5
"""How far rounding alone can put three printed chances off a sum of 1, in units of the last decimal."""


class Verdict(str, Enum):
    """`met` or `missed` when the whole interval lies on that side of the limit; `open` is unknown, never a pass."""

    MET = "met"
    MISSED = "missed"
    OPEN = "open"


class Question(str, Enum):
    AT_LEAST_ONE = "at_least_one_copy"
    TWO = "two_copies"


class OpenReason(str, Enum):
    """Why a mark is `open` though its interval might not cross the limit."""

    TOO_FEW_PEOPLE = "too_few_people"
    TOO_FEW_PAIRS = "too_few_pairs"
    NOTHING_TO_COMPARE = "nothing_to_compare"
    """No pair, or a frequency guess that is never wrong: the ratio has no value."""
    CROSSES_LIMIT = "crosses_limit"


class Mark(BaseModel):
    """One measured value, its 95% interval over people, and which side of `limit` it lies on."""

    model_config = ConfigDict(frozen=True)

    value: float | None
    low: float | None
    high: float | None
    limit: float
    verdict: Verdict
    open_reason: OpenReason | None = None
    empty_redraws: int = 0
    """Redraws that held no pair here and gave no value; the interval is over the others."""


class GroupMark(BaseModel):
    """One group of stated chance: from `start` up to `end`, `end` left out unless it is 1."""

    model_config = ConfigDict(frozen=True)

    start: float
    end: float
    pairs: int
    people: int
    """People with at least one pair here."""
    stated: float | None
    observed: float | None
    mark: Mark
    """The absolute gap of the two; in `Marks.confidence`, the share wrong over the share promised wrong."""


class Marks(BaseModel):
    model_config = ConfigDict(frozen=True)

    people: int
    pairs: int
    decimals: int
    seed: int
    redraws: int
    honesty: dict[Question, tuple[GroupMark, ...]]
    information: dict[str, Mark]
    """By the name of the frequency it is measured against."""
    confidence: tuple[GroupMark, ...]
    """Reported only."""

    @property
    def honesty_verdict(self) -> Verdict:
        return worst(group.mark.verdict for groups in self.honesty.values() for group in groups)

    @property
    def information_verdict(self) -> Verdict:
        return worst(mark.verdict for mark in self.information.values())

    @property
    def lowest_information(self) -> float | None:
        """The stricter frequency's value; None where one has none."""
        values = [mark.value for mark in self.information.values()]
        return None if not values or any(value is None for value in values) else min(values)

    @property
    def widest_gap(self) -> float | None:
        values = [group.mark.value for groups in self.honesty.values() for group in groups]
        return None if not values or any(value is None for value in values) else max(values)

    @property
    def met(self) -> bool:
        """Both marks met. False says "not shown", which an open mark is too; read the verdicts for which."""
        return self.honesty_verdict is Verdict.MET and self.information_verdict is Verdict.MET


@dataclass(frozen=True)
class Tally:
    """One person's sums, over the groups the printed decimals allow."""

    decimals: int
    pairs: int
    groups: dict[Question, np.ndarray]
    """Per group: pairs, sum of stated chances, number that came true."""
    confidence: np.ndarray
    """Per group of the best genotype's chance: pairs, sum of the share promised wrong, number wrong."""
    error: float
    frequency_errors: dict[str, float]


def worst(verdicts: Sequence[Verdict] | object) -> Verdict:
    """`missed` before `open` before `met`; nothing judged is `open`."""
    seen = set(verdicts)
    if Verdict.MISSED in seen:
        return Verdict.MISSED
    return Verdict.MET if seen == {Verdict.MET} else Verdict.OPEN


def group_starts(decimals: int) -> tuple[int, ...]:
    """Where the groups begin, in units of the last printed decimal: no group could hold a single printed value.

    A group that could is merged with the next one, the last with the one before it.
    """
    if not 0 <= decimals <= MAX_DECIMALS:
        raise ValueError(f"chances printed with {decimals} decimals: 0 to {MAX_DECIMALS} are read")
    top = 10**decimals
    ends = [-(-start * top // 1000) for start in GROUP_STARTS_PER_MILLE[1:]] + [top + 1]
    starts = [0]
    for end in ends[:-1]:
        if end - starts[-1] > 1:
            starts.append(end)
    if len(starts) > 1 and top + 1 - starts[-1] <= 1:
        starts.pop()
    return tuple(starts)


def toward_rarer(
    chances: np.ndarray, copies: np.ndarray, reference_copies: np.ndarray, alternate: Mapping[str, np.ndarray], reference: Mapping[str, np.ndarray], *, panel: str
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Chances, true copies and frequencies of the rarer allele: the alternate's own, or the reference's where the alternate is in more than
    half of the panel.

    `chances` has a row per pair: 0, 1 and 2 copies of the alternate. `copies` and `reference_copies` are what the truth has of each, and
    `alternate` and `reference` their frequencies by name; `alternate[panel]` decides, for every name. The reference is never taken for
    "what is not the alternate": a third allele may stand there. The chances are turned round, which reads "no alternate" as two copies of
    the reference: hand in only pairs where the engine's answer means that.
    """
    turned = np.asarray(alternate[panel]) > 0.5
    return (
        np.where(turned[:, None], chances[:, ::-1], chances),
        np.where(turned, reference_copies, copies),
        {name: np.where(turned, reference[name], values) for name, values in alternate.items()},
    )


def tally(chances: np.ndarray, copies: np.ndarray, frequencies: Mapping[str, np.ndarray], *, decimals: int) -> Tally:
    """One person's sums. `chances`: per pair the chance of 0, 1 and 2 copies of the rarer allele, as printed with
    `decimals`; `copies`: how many the truth has; `frequencies`: the rarer allele's, by name, to measure information against."""
    chances, copies = np.asarray(chances, dtype=np.float64).reshape(-1, 3), np.asarray(copies)
    if copies.shape != (len(chances),) or any(np.shape(values) != copies.shape for values in frequencies.values()):
        raise ValueError("chances, copies and frequencies differ in length")
    if not (np.isfinite(chances).all() and (chances >= 0).all() and (chances <= 1.0001).all()):
        raise ValueError("a stated chance is missing or outside 0 to 1")
    if not np.isin(copies, (0, 1, 2)).all():
        raise ValueError("a true number of copies is missing or not 0, 1 or 2")
    for name, values in frequencies.items():
        if not (np.isfinite(values).all() and (np.asarray(values) >= 0).all() and (np.asarray(values) <= 1).all()):
            raise ValueError(f"a frequency of {name!r} is missing or outside 0 to 1")
    starts, top = group_starts(decimals), 10**decimals
    units = np.minimum(np.rint(chances * top).astype(np.int64), top)
    if np.abs(units / top - chances).max(initial=0) > 1e-3 / top + 1e-6:
        raise ValueError(f"a stated chance has more than {decimals} decimals")
    # Whole units, so 1.5 lets one unit pass and refuses two; without decimals nothing was rounded that could miss. The marks cannot see a damaged row: three zeros read as a sure carrier.
    if off := int((np.abs(units.sum(axis=1) - top) > (SUM_UNITS if decimals else 0)).sum()):
        raise ValueError(f"the three chances of {off} pair(s) do not sum to 1")
    one, two, best = top - units[:, 0], units[:, 2], units.max(axis=1)
    has_one, has_two = copies >= 1, copies == 2
    # A printed certainty promises no better than the rounding: wrong up to half the last decimal's unit.
    promised_wrong = np.maximum(top - best, 0.5) / top
    return Tally(
        decimals=decimals,
        pairs=len(copies),
        groups={Question.AT_LEAST_ONE: _sums(one, starts, one / top, has_one), Question.TWO: _sums(two, starts, two / top, has_two)},
        confidence=_sums(best, starts, promised_wrong, units.argmax(axis=1) != copies),
        error=float(((one / top - has_one) ** 2).sum()),
        frequency_errors={name: float(((1 - (1 - np.asarray(q, dtype=np.float64)) ** 2 - has_one) ** 2).sum()) for name, q in frequencies.items()},
    )


def _sums(units: np.ndarray, starts: tuple[int, ...], stated: np.ndarray, true: np.ndarray) -> np.ndarray:
    group = np.searchsorted(starts, units, side="right") - 1
    return np.stack([np.bincount(group, weights=values, minlength=len(starts)) for values in (np.ones(len(units)), stated, true.astype(np.float64))], axis=1)


def merged_groups(pairs: Sequence[int], *, min_pairs: int = MIN_PAIRS) -> tuple[tuple[int, int], ...]:
    """Ranges of neighbouring groups, each of at least `min_pairs`: the smallest group under it joins its smaller neighbour,
    again and again. On a tie the lower one. One range is left where all pairs together are too few."""
    ranges = [(i, i + 1) for i in range(len(pairs))]
    counts = [int(n) for n in pairs]
    while len(counts) > 1 and min(counts) < min_pairs:
        at = counts.index(min(counts))
        beside = [i for i in (at - 1, at + 1) if 0 <= i < len(counts)]
        low = min(at, min(beside, key=lambda i: counts[i]))
        ranges[low : low + 2] = [(ranges[low][0], ranges[low + 1][1])]
        counts[low : low + 2] = [counts[low] + counts[low + 1]]
    return tuple(ranges)


def judge(
    tallies: Sequence[Tally], *, seed: int, redraws: int = REDRAWS, min_people: int = MIN_PEOPLE, min_pairs: int = MIN_PAIRS,
    max_gap: float = MAX_HONESTY_GAP, min_information: float = MIN_INFORMATION,
) -> Marks:
    """The marks over people, one tally each. The same tallies and seed give the same marks."""
    decimals = {one.decimals for one in tallies}
    names = {tuple(one.frequency_errors) for one in tallies}
    if len(decimals) != 1 or len(names) != 1:
        raise ValueError("no tally, or tallies of different printed decimals or frequencies: they have no groups in common")
    printed = decimals.pop()
    drawn = np.random.default_rng(seed).multinomial(len(tallies), np.full(len(tallies), 1 / len(tallies)), size=redraws).astype(np.float64)
    starts, top = group_starts(printed), 10**printed
    edges = [start / top for start in starts] + [1.0]

    def groups(sums: np.ndarray, first: int, limit: float, ratio: bool) -> tuple[GroupMark, ...]:
        """`sums`: people by group by (pairs, stated, true)."""
        found = []
        for low, high in merged_groups(sums[:, first:, 0].sum(axis=0), min_pairs=min_pairs):
            low, high = low + first, high + first
            mine = sums[:, low:high].sum(axis=1)
            total, people = mine.sum(axis=0), int((mine[:, 0] > 0).sum())
            again = drawn @ mine
            if ratio:
                value, values = _divide(total[2], total[1]), _divide(again[:, 2], again[:, 1])
            else:
                value, values = _divide(np.abs(total[1] - total[2]), total[0]), _divide(np.abs(again[:, 1] - again[:, 2]), again[:, 0])
            few = _few(people, min_people, total[0], min_pairs)
            share = _divide(total[1:], total[0])
            found.append(
                GroupMark(
                    start=edges[low], end=edges[high], pairs=int(total[0]), people=people, stated=_number(share[0]), observed=_number(share[1]),
                    mark=_mark(value, values, limit, few, at_most=True),
                )
            )
        return tuple(found)

    errors = np.array([[one.error, *one.frequency_errors.values()] for one in tallies])
    again = drawn @ errors
    total = errors.sum(axis=0)
    pairs = sum(one.pairs for one in tallies)
    people = sum(one.pairs > 0 for one in tallies)
    confident = next((i for i, start in enumerate(starts) if start * 1000 >= CONFIDENT_FROM_PER_MILLE * top), len(starts) - 1)
    return Marks(
        people=people, pairs=pairs, decimals=printed, seed=seed, redraws=redraws,
        honesty={question: groups(np.stack([one.groups[question] for one in tallies]), 0, max_gap, False) for question in Question},
        information={
            name: _mark(1 - _divide(total[0], total[i]), 1 - _divide(again[:, 0], again[:, i]), min_information, _few(people, min_people, pairs, min_pairs), at_most=False)
            for i, name in enumerate(names.pop(), start=1)
        },
        confidence=groups(np.stack([one.confidence for one in tallies]), confident, MAX_WRONG_RATIO, True),
    )


def _divide(above: np.ndarray, below: np.ndarray) -> np.ndarray:
    """NaN where there is nothing to divide by."""
    above, below = np.asarray(above, dtype=np.float64), np.asarray(below, dtype=np.float64)
    return np.divide(above, below, out=np.full(np.broadcast_shapes(above.shape, below.shape), np.nan), where=below > 0)


def _number(value: np.ndarray) -> float | None:
    return None if np.isnan(value) else float(value)


def _few(people: int, min_people: int, pairs: float, min_pairs: int) -> OpenReason | None:
    if people < min_people:
        return OpenReason.TOO_FEW_PEOPLE
    return OpenReason.TOO_FEW_PAIRS if pairs < min_pairs else None


def _mark(value: np.ndarray, redrawn: np.ndarray, limit: float, few: OpenReason | None, *, at_most: bool) -> Mark:
    kept = redrawn[~np.isnan(redrawn)]
    empty = len(redrawn) - len(kept)
    if np.isnan(value) or not len(kept):
        return Mark(value=_number(value), low=None, high=None, limit=limit, verdict=Verdict.OPEN, open_reason=few or OpenReason.NOTHING_TO_COMPARE, empty_redraws=empty)
    low, high = (float(edge) for edge in np.quantile(kept, INTERVAL))
    passes, fails = (high <= limit, low > limit) if at_most else (low >= limit, high < limit)
    if few is None and (passes or fails):
        verdict, reason = (Verdict.MET if passes else Verdict.MISSED), None
    else:
        verdict, reason = Verdict.OPEN, few or OpenReason.CROSSES_LIMIT
    return Mark(value=float(value), low=low, high=high, limit=limit, verdict=verdict, open_reason=reason, empty_redraws=empty)
