"""TQ1 (Q1, Q3), D1 and the frequency bands: the numbers computed from an engine's printed probabilities.

Every expected value is worked out here in decimal arithmetic from the text an engine would print, never with the
expressions under test. The tolerance is what Float32 columns and a base-10 logarithm need, far below one printed unit.
"""

import math
from decimal import Decimal
from itertools import product

import polars as pl
import pytest

from just_vcf.imputation.contract import FrequencyBand
from just_vcf.imputation.quality import chance_of, frequency_band, phred, q_cap

P = {"p0": pl.Float32, "p1": pl.Float32, "p2": pl.Float32}


def printed(decimals: int, steps: int = 20) -> list[tuple[Decimal, Decimal, Decimal]]:
    """Genotype probabilities as text would hold them, summing to 1: a grid, and the values nearest certainty."""
    unit = Decimal(1).scaleb(-decimals)
    grid = {(Decimal(a) / steps, Decimal(b) / steps) for a, b in product(range(steps + 1), repeat=2) if a + b <= steps}
    grid |= {(k * unit, Decimal(0)) for k in range(4)} | {(1 - k * unit, Decimal(0)) for k in range(4)}
    kept = {(a, b) for a, b in grid if a.quantize(unit) == a and b.quantize(unit) == b}
    return [(a, b, 1 - a - b) for a, b in sorted(kept)]


def q_frame(rows: list[tuple], decimals: int) -> pl.DataFrame:
    frame = pl.DataFrame([[None if p is None else float(p) for p in row] for row in rows], schema=P, orient="row")
    value, at_least = phred(pl.col("p0"), pl.col("p1"), pl.col("p2"), decimals)
    return frame.select(value.alias("q"), at_least.alias("at_least"))


@pytest.mark.parametrize("decimals", [2, 3, 4])
def test_q_is_the_chance_of_being_wrong_at_every_printed_value(decimals: int) -> None:
    """TQ1."""
    rows = printed(decimals)
    out = q_frame(rows, decimals)
    for row, q, at_least in zip(rows, out["q"], out["at_least"], strict=True):
        wrong = 1 - max(row)
        unit = Decimal(1).scaleb(-decimals)
        assert at_least is (wrong <= unit)
        expected = float(-10 * max(wrong, unit).log10())
        assert q == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize("decimals", [0, 1, 2, 3, 6])
def test_a_certain_genotype_reads_at_least_the_cap_and_never_infinity(decimals: int) -> None:
    """Q3: the cap is where one unit of the last printed place is left: Q20 with two decimals."""
    out = q_frame([(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, None)], decimals)
    assert out["at_least"].to_list() == [True] * 4
    assert out["q"].is_finite().all()
    for q in out["q"]:
        assert 10 ** (-q / 10) == pytest.approx(10.0**-decimals)
    assert q_cap(2) == 20


def test_at_least_holds_for_a_printed_certainty_however_the_engine_rounds() -> None:
    """Q3: why the cap is a whole unit. Rounded up, 0.9901 is printed as 1: half a unit would claim too much of it."""
    given = q_frame([(1, 0, 0)], 2)["q"].item()
    true = [0.99 + step / 10_000 for step in range(1, 100)]
    nearest, up = [p for p in true if round(p, 2) == 1], [p for p in true if math.ceil(p * 100) == 100]
    assert nearest and len(up) == len(true)
    assert all(-10 * math.log10(1 - p) >= given for p in (*nearest, *up))
    assert any(-10 * math.log10(1 - p) < given + 10 * math.log10(2) for p in up)


def test_every_value_that_is_not_at_least_lies_below_the_cap() -> None:
    out = q_frame(printed(2), 2)
    assert out.filter(~pl.col("at_least"))["q"].max() < q_cap(2) == out.filter("at_least")["q"].min()


def test_more_printed_decimals_raise_the_cap_and_change_no_other_value() -> None:
    rows = printed(2)
    two, three = q_frame(rows, 2), q_frame(rows, 3)
    sure = two["at_least"]
    certain = pl.Series([max(row) == 1 for row in rows])
    assert three["at_least"].equals(certain) and (sure | ~certain).all() and sure.sum() > certain.sum()
    assert (three.filter(certain)["q"] > two.filter(certain)["q"]).all()
    assert (three.filter(~sure)["q"] - two.filter(~sure)["q"]).abs().max() < 1e-9


def test_a_one_copy_place_takes_the_better_of_its_two_chances() -> None:
    out = q_frame([(Decimal("0.9"), Decimal("0.1"), None), (Decimal("0.2"), Decimal("0.8"), None)], 2)
    assert out["q"].to_list() == pytest.approx([10.0, -10 * math.log10(0.2)], abs=1e-3)


def test_missing_probabilities_have_no_q_and_no_chance() -> None:
    """C2: unknown stays unknown, and is not the lowest value."""
    out = q_frame([(None, None, None), (None, 1, 0), (1, None, 0)], 2)
    assert out["q"].null_count() == out["at_least"].null_count() == 3
    alternate, reference = chance_of(pl.col("p0"), pl.col("p1"), pl.col("p2"))
    chances = pl.DataFrame([[None, None, None]], schema=P, orient="row").select(alternate.alias("a"), reference.alias("r"))
    assert chances.row(0) == (None, None)


def test_a_negative_number_of_decimals_is_refused() -> None:
    with pytest.raises(ValueError, match="decimals"):
        phred(pl.col("p0"), pl.col("p1"), pl.col("p2"), -1)


def test_the_chance_of_an_allele_is_one_minus_the_chance_of_no_copy() -> None:
    """D1, for either allele of a record, and for a place with one copy."""
    rows = [*printed(2), (Decimal("0.7"), Decimal("0.3"), None), (Decimal(0), Decimal(1), None)]
    frame = pl.DataFrame([[None if p is None else float(p) for p in row] for row in rows], schema=P, orient="row")
    alternate, reference = chance_of(pl.col("p0"), pl.col("p1"), pl.col("p2"))
    out = frame.select(alternate.alias("a"), reference.alias("r"))
    for (p0, p1, p2), a, r in zip(rows, out["a"], out["r"], strict=True):
        with_alternate = p1 if p2 is None else p1 + p2
        with_reference = p0 if p2 is None else p0 + p1
        assert a == pytest.approx(float(with_alternate), abs=1e-6)
        assert r == pytest.approx(float(with_reference), abs=1e-6)


def test_the_band_follows_the_rarer_allele_and_holds_its_own_edge() -> None:
    counts = [(an, ac) for an in (40, 100, 1000, 6404) for ac in range(0, an + 1, 1 if an <= 1000 else 7)]
    frame = pl.DataFrame({"ac": [ac for _, ac in counts], "an": [an for an, _ in counts]}, schema={"ac": pl.UInt32, "an": pl.UInt32})
    bands = frame.select(frequency_band(pl.col("ac"), pl.col("an")).alias("band"))["band"].to_list()
    for (an, ac), band in zip(counts, bands, strict=True):
        rarer = Decimal(min(ac, an - ac)) / an
        expected = FrequencyBand.COMMON if rarer >= Decimal("0.05") else FrequencyBand.LOW if rarer >= Decimal("0.01") else FrequencyBand.RARE
        assert band == expected.value
    assert set(bands) == {band.value for band in FrequencyBand}


def test_a_place_nobody_was_counted_at_has_no_band() -> None:
    frame = pl.DataFrame({"ac": [0, None, 3], "an": [0, 10, None]}, schema={"ac": pl.UInt32, "an": pl.UInt32})
    assert frame.select(frequency_band(pl.col("ac"), pl.col("an")).alias("band"))["band"].null_count() == 3
