"""The numbers read off an engine's printed probabilities: a Q, the chance of an allele, a frequency band.

Everything here is a polars expression over columns the caller names. The probabilities themselves are never
changed and never replaced by what is computed from them (C1, Q1). A one-copy place has no `p2`: it is null there,
and `p0` and `p1` are the chances of the single copy being the reference and the alternate.

**The cap (Q3).** A probability printed with `d` decimals stands for anything within half a unit of its last
place. So a best genotype printed as 1 says only that the chance of being wrong is at most `0.5 * 10**-d`, and its Q
is *at least* `-10 log10(0.5 * 10**-d)`: 23.0 with two decimals, 33.0 with three, 13.0 with one. That is the value
given, with the flag set. Every other printed value is at least one unit below 1, and gives a Q below the cap (20.0
at most with two decimals), with the flag clear.
"""

import math

import polars as pl

from just_vcf.imputation.contract import FrequencyBand

_BANDS = pl.Enum([band.value for band in FrequencyBand])


def q_cap(decimals: int) -> float:
    """The highest Q that `decimals` printed decimals can support: what "at least" is said of."""
    if decimals < 0:
        raise ValueError(f"decimals is {decimals}; a probability is printed with 0 or more")
    return -10.0 * math.log10(0.5 * 10.0**-decimals)


def phred(p0: pl.Expr, p1: pl.Expr, p2: pl.Expr, decimals: int) -> tuple[pl.Expr, pl.Expr]:
    """`-10 log10(1 - P(best genotype))` as Float64, and whether it reads "at least" (Q1, Q3).

    `p2` null means a one-copy place: the best of the two that are there. Both answers are null where `p0` or
    `p1` is. Never infinite: the module docstring has the cap. The values are first rounded to the printed `decimals`,
    so a Float32 that holds 0.99 as 0.98999999 gives the Q of 0.99.
    """
    cap = q_cap(decimals)
    unit = 10.0**-decimals
    best = pl.max_horizontal(p.cast(pl.Float64).round(decimals) for p in (p0, p1, p2))
    wrong = pl.when(p0.is_not_null() & p1.is_not_null()).then(1.0 - best)
    capped = wrong < unit / 2
    # `clip` keeps the branch not taken finite as well: polars computes both.
    value = pl.when(capped).then(pl.lit(cap)).otherwise(0.0 - 10.0 * wrong.clip(lower_bound=unit / 2).log(10.0))
    return pl.when(wrong.is_not_null()).then(value), capped


def chance_of(p0: pl.Expr, p1: pl.Expr, p2: pl.Expr) -> tuple[pl.Expr, pl.Expr]:
    """The chance of at least one copy of the alternate, and of the reference, as Float64: for each, 1 minus the
    chance of no copy of it. At a one-copy place (`p2` null) no copy of the reference is `p1`. "Reference" means
    every allele but this record's alternate, where a position holds several records. Null where `p0` or `p1` is."""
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
