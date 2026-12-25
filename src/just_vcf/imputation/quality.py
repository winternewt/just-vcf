"""The numbers read off an engine's printed probabilities: a Q, the chance of an allele, a frequency band.

Everything here is a polars expression over columns the caller names. The probabilities themselves are never
changed and never replaced by what is computed from them (C1, Q1). A one-copy place has no `p2`: it is null there,
and `p0` and `p1` are the chances of the single copy being the reference and the alternate.

**The cap (Q3) is one unit of the last printed decimal**: Q20 with two decimals, Q30 with three. A best genotype
printed within one unit of 1 (1 or 0.99 with two decimals) reads "at least" the cap, every other one its own Q. Half a unit
would claim 3 more, and only for an engine known to round to the nearest value. A whole unit is true of a printed 1 whether an engine
rounds to the nearest, up or down, so no adapter has to prove how its engine does it. A printed 0.99 is no finer than its last digit,
as every Q below the cap is.
"""

import polars as pl

from just_vcf.imputation.contract import FrequencyBand

_BANDS = pl.Enum([band.value for band in FrequencyBand])


def q_cap(decimals: int) -> float:
    """The highest Q that `decimals` printed decimals can support: what "at least" is said of."""
    if decimals < 0:
        raise ValueError(f"decimals is {decimals}; a probability is printed with 0 or more")
    return 10.0 * decimals


def phred(p0: pl.Expr, p1: pl.Expr, p2: pl.Expr, decimals: int) -> tuple[pl.Expr, pl.Expr]:
    """`-10 log10(1 - P(best genotype))` as Float64, and whether it reads "at least" (Q1, Q3).

    `p2` null means a one-copy place: the best of the two that are there. Both answers are null where `p0` or
    `p1` is. Never infinite: the module docstring has the cap. The values are first rounded to the printed `decimals`,
    so a Float32 that holds 0.98 as 0.98000002 gives the Q of 0.98.
    """
    cap = q_cap(decimals)
    unit = 10.0**-decimals
    best = pl.max_horizontal(p.cast(pl.Float64).round(decimals) for p in (p0, p1, p2))
    wrong = pl.when(p0.is_not_null() & p1.is_not_null()).then(1.0 - best)
    capped = wrong < 1.5 * unit  # one unit or none: the values are whole units, up to float noise
    # `clip` keeps the branch not taken finite as well: polars computes both.
    value = pl.when(capped).then(pl.lit(cap)).otherwise(-10.0 * wrong.clip(lower_bound=unit).log(10.0))
    return pl.when(wrong.is_not_null()).then(value), capped


def chance_of(p0: pl.Expr, p1: pl.Expr, p2: pl.Expr) -> tuple[pl.Expr, pl.Expr]:
    """The chance of at least one copy of the alternate, and of the reference, as Float64: for each, 1 minus the
    chance of no copy of it. At a one-copy place (`p2` null) no copy of the reference is `p1`. "Reference" here is
    whatever is not this record's alternate, which is the reference itself only where no third allele can stand there:
    `view.joined_view` holds it back elsewhere. Null where `p0` or `p1` is."""
    p0, p1, p2 = (p.cast(pl.Float64) for p in (p0, p1, p2))
    known = p0.is_not_null() & p1.is_not_null()
    return pl.when(known).then(1.0 - p0), pl.when(known).then(1.0 - pl.coalesce(p2, p1))


def frequency_band(ac: pl.Expr, an: pl.Expr) -> pl.Expr:
    """The `FrequencyBand` of a record by its rarer allele: the alternate, or everything else where that is rarer.
    Compared in whole numbers, so exactly 5% and exactly 1% fall in the band they name. Null where nothing was counted."""
    ac, an = ac.cast(pl.Int64), an.cast(pl.Int64)
    rarer = pl.min_horizontal(ac, an - ac)
    return (
        pl.when(ac.is_null() | an.is_null() | (an <= 0))
        .then(None)
        .when(rarer * 20 >= an)
        .then(pl.lit(FrequencyBand.COMMON.value))
        .when(rarer * 100 >= an)
        .then(pl.lit(FrequencyBand.LOW.value))
        .otherwise(pl.lit(FrequencyBand.RARE.value))
        .cast(_BANDS)
    )
