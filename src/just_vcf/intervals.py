"""Which intervals cover a position, where intervals may overlap one another (internal).

A gVCF's blocks and CGI's tile the genome, so the block over a position is the last one starting at or
before it, which an as-of join finds. A lifted facet's blocks do not tile: two source regions a chain
sends to one place give overlapping blocks, which `liftover` keeps (charter 8; a lifted WGS gVCF carries
hundreds of thousands), so an outer block can cover a position past an inner one's end, and several
can cover one position. `covering` finds every covering interval either way, at the as-of join's cost
where nothing overlaps; `nearest_block` picks the one block that answers for a position, and
`span_blocks` reads that block at every base of a span (an allele's REF longer than a base), the one
rule `concordance`, `consensus` and `query` read a span by.
`contig_join` pairs the rows of two frames on one contig by inequalities alone, as the range joins
here do.
"""

from collections.abc import Iterable, Mapping, Sequence
from enum import Enum

import polars as pl

from just_vcf.schema import BlockKind

_REACHES = "_reaches_next"


def covering(probes: pl.LazyFrame | pl.DataFrame, intervals: pl.LazyFrame, contigs: Iterable[str], *, at: str, start: str, end: str) -> pl.DataFrame:
    """Every pair of a `probes` row and an `intervals` row on the same contig (`chrom`) whose closed span
    `start..end` holds the probe's `at` (all three Int64): the probe's columns, then the interval's
    without its `chrom`. A probe nothing covers is left out; only `contigs` are searched. Read now;
    past the read only the covering pairs and the overlapping intervals are kept.

    Per contig in start order, an interval that reaches its successor's start is one a later interval
    may lie inside or cross; only those go through a range join (an IEJoin per contig). The others
    cannot overlap any interval (each ends before the next one starts), so one of them covers a
    position only as the last interval starting at or before it, which an as-of join over all of them
    finds; a match on a reaching interval is left to the range join. A tiled frame has no interval of
    the first kind, so it costs the as-of join alone.

    One pass over `intervals`: the as-of join and the reaching intervals are collected together, so
    polars reads and sorts the frame once for both. The range joins then run in memory against the
    reaching intervals. A lazy range join per contig over the frame itself re-read the frame per contig
    (a facet loaded with one scan per source contig, F27), and in parallel held more than 45 GB on a
    9.5-million-block gVCF where the as-of join alone holds 6 GB.
    """
    contigs = sorted(set(contigs))
    ordered = (
        intervals.filter(pl.col("chrom").is_in(contigs))
        .sort("chrom", start, end)
        .with_columns((pl.col(end) >= pl.col(start).shift(-1).over("chrom")).fill_null(False).alias(_REACHES))
    )
    tiled = (
        probes.lazy().sort("chrom", at)
        .join_asof(ordered, left_on=at, right_on=start, by="chrom", strategy="backward", check_sortedness=False)
        .filter(pl.col(start).is_not_null() & ~pl.col(_REACHES) & (pl.col(at) <= pl.col(end)))
        .drop(_REACHES)
    )  # fmt: skip
    tiled, reaching = pl.collect_all([tiled, ordered.filter(pl.col(_REACHES)).drop(_REACHES)])
    probes = probes.lazy().collect()
    # One range join per contig: two inequalities and no equality run as an IEJoin, where an equality on
    # `chrom` beside them would make it a filtered cross join.
    inside = [
        probes.filter(pl.col("chrom") == contig).join_where(
            reaching.filter(pl.col("chrom") == contig).drop("chrom"), pl.col(at) >= pl.col(start), pl.col(at) <= pl.col(end)
        )
        for contig in contigs
    ]
    return pl.concat([tiled, *inside], how="diagonal_relaxed")


def contig_join(left: pl.DataFrame, right: pl.DataFrame, left_chrom: str, right_chrom: str, *inequalities: pl.Expr) -> pl.DataFrame:
    """Every pair of a `left` row and a `right` row on one contig (`left_chrom` equal to `right_chrom`)
    that holds `inequalities`: `left`'s columns, then `right`'s, as `join_where` gives them. A null
    contig pairs with nothing.

    One join per contig with the inequalities alone, which polars runs as an IEJoin. An equality on the
    contig beside them makes polars 1.44 join on the contig and filter after, holding every pair of rows
    on a contig at once: 25.7 GB for 20,000 breakend records on 22 contigs, for 23,578 pairs kept.
    """
    contigs = sorted(set(left[left_chrom].drop_nulls().to_list()) & set(right[right_chrom].drop_nulls().to_list()))
    parts = [
        left.filter(pl.col(left_chrom) == contig).join_where(right.filter(pl.col(right_chrom) == contig), *inequalities)
        for contig in contigs
    ]
    # The empty frames' join gives the schema when no contig is shared.
    return pl.concat([left.clear().join_where(right.clear(), *inequalities), *parts])


def nearest_block(
    hits: pl.DataFrame, key: str | Sequence[str], *, start: str, end: str, kind: str = "kind", then: Sequence[str | pl.Expr] = ()
) -> pl.DataFrame:
    """One row per `key` of `hits` (`covering`'s blocks over each probe): the block `reference_support`
    answers with where several cover a position. The latest starting, then the shortest, then a
    `no_call` block before a `ref` one (a reference statement does not hide a no-call stated over the
    same base), then by `then` ascending (columns or expressions over them), nulls last, so no tie
    depends on the order a join emits rows."""
    keys = [key] if isinstance(key, str) else list(key)
    is_ref = (pl.col(kind).cast(pl.String) == BlockKind.REF.value).fill_null(True)
    return (
        hits.with_columns(is_ref.alias("_is_ref"))
        .sort([*keys, start, end, "_is_ref", *then], descending=[*([False] * len(keys)), True, False, False, *([False] * len(then))], nulls_last=True, maintain_order=True)
        .unique(keys, keep="first", maintain_order=True)
        .drop("_is_ref")
    )


class SpanReading(str, Enum):
    """How a facet's blocks read over every base of an allele's REF span (`span_blocks`)."""

    REF = "ref"
    """Every base's block is a `ref` block: one block or several tiling the span."""
    NO_CALL = "no_call"
    """A base's block is a `no_call` block."""
    GAP = "gap"
    """No base's block is a `no_call` block, and a base has no block over it while another has one."""
    NONE = "none"
    """No base has a block over it. `query` asks of spans no block may reach. `concordance` and
    `consensus` ask only where a `ref` block covers the first base, so they meet it only where that
    block is a probe-shaped one-base block `one_base_ref_silent` leaves out: `consensus` never sends
    such an allele, and `concordance` has already read it `class_not_carried`."""


SPAN = "_span"
"""`span_blocks`' column: a `SpanReading` value."""

NO_CALL_REACHES = "_no_call_reaches"
"""`span_blocks`' column with `no_call_reaching`: whether a `no_call` block covers a base of the span,
whether or not it is the block `nearest_block` picks there."""


def span_blocks(
    probes: pl.DataFrame,
    blocks: pl.LazyFrame,
    *,
    key: str,
    at: str,
    last: str,
    start: str,
    end: str,
    kind: str,
    one_base_ref_silent: bool = False,
    then: Sequence[str | pl.Expr] = (),
    weakest: pl.Expr | None = None,
    carry: Mapping[str, str] | None = None,
    no_call_reaching: bool = False,
    alone: Mapping[str, str] | None = None,
    least: Mapping[str, str] | None = None,
) -> pl.DataFrame:
    """One row per `key` of `probes` (`chrom`, and the closed span `at..last`, Int64): `SPAN`, how
    `blocks` read over every base of it (RM329). Each base is read as a position is, by the one block
    `nearest_block` picks over it (`then` breaking its last ties); the span reads `ref` only where every
    base does. A deletion or an MNV replaces every base of its REF, so a block over its first bases says
    nothing of the rest: `consensus` and `concordance` ask this of a silent allele whose REF is longer
    than a base and whose position a `ref` block covers, and read `ref_block` only on `ref`. With
    `one_base_ref_silent` (a facet whose blocks are probe-shaped, `callset.blocks_per_probe`) a one-base
    `ref` block speaks for no base: it looked at its base for an SNV only, and an allele of a longer span
    is never one.

    With `weakest`, an expression over a block's columns giving the confidence in hom-ref it is graded
    by (lower is weaker, null where the block withholds the number), the `carry` columns (`{column:
    alias}`) of the weakest `ref` block picked over the span's bases, as the grade of the whole span
    (RM339): a span is as sure as its least sure base. A block withholding the number is weakest of
    all, so the span withholds it too; ties go to the block over the earliest base. Read where `SPAN` is
    `ref`; elsewhere what they hold says nothing.

    `query`'s `carries` reads the span with two facts more, each over every block reaching it rather
    than the one picked per base, so its answers stay what they were before it read the span here
    (RM339): with `no_call_reaching`, `NO_CALL_REACHES`; with `alone`, the columns (`{column: alias}`)
    of the one `ref` block that covers every base of the span by itself, null where none or several do.

    With `least` (`{column: alias}`), the least value of each column over the `ref` blocks picked over the
    span's bases, nulls aside: the N-way reading's `block_gq`, the lowest GQ a block over the span states,
    which the weakest block by the block rule need not hold (RM323).

    One base per row, so the cost is the spans' summed length, read through `covering` like the
    positions themselves."""
    carry, alone, least = dict(carry or {}), dict(alone or {}), dict(least or {})
    out_schema = {key: probes.schema[key], SPAN: pl.String, **({NO_CALL_REACHES: pl.Boolean} if no_call_reaching else {})}
    kinds = pl.col(kind).cast(pl.String)
    keep = [*carry, *alone, *least, *[name for item in then if isinstance(item, pl.Expr) for name in item.meta.root_names()], *[item for item in then if isinstance(item, str)]]
    if weakest is not None:
        keep += weakest.meta.root_names()
    keep = [name for name in dict.fromkeys(keep) if name not in ("chrom", start, end, kind)]
    if probes.is_empty():
        schema = blocks.collect_schema()
        return pl.DataFrame(schema={**out_schema, **{alias: schema[column] for named in (carry, alone, least) for column, alias in named.items()}})
    bases = probes.select(key, "chrom", *([at, last] if alone else []), pl.int_ranges(pl.col(at), pl.col(last) + 1, dtype=pl.Int64).alias("_base")).explode("_base", empty_as_null=False)
    if one_base_ref_silent:
        blocks = blocks.filter(~((kinds == BlockKind.REF.value) & (pl.col(start) == pl.col(end))))
    hits = covering(bases, blocks.select("chrom", start, end, kind, *keep), bases["chrom"].unique().to_list(), at="_base", start=start, end=end)
    chosen = nearest_block(hits, [key, "_base"], start=start, end=end, kind=kind, then=then)
    per = chosen.group_by(key).agg((kinds == BlockKind.NO_CALL.value).any().alias("_no_call"), (kinds == BlockKind.REF.value).sum().alias("_ref_bases"))
    read = probes.select(key, (pl.col(last) - pl.col(at) + 1).alias("_bases")).join(per, on=key, how="left")
    if no_call_reaching:
        read = read.join(hits.group_by(key).agg((kinds == BlockKind.NO_CALL.value).any().alias(NO_CALL_REACHES)), on=key, how="left")
    read = (
        read.select(
            key,
            pl.when(pl.col("_no_call").fill_null(False)).then(pl.lit(SpanReading.NO_CALL.value))
            .when(pl.col("_ref_bases") == pl.col("_bases")).then(pl.lit(SpanReading.REF.value))
            .when(pl.col("_ref_bases").is_null()).then(pl.lit(SpanReading.NONE.value))
            .otherwise(pl.lit(SpanReading.GAP.value)).alias(SPAN),
            *([pl.col(NO_CALL_REACHES).fill_null(False)] if no_call_reaching else []),
        )
    )  # fmt: skip
    if alone:
        # A block over every base covers the first; each block over it is one row of `hits` there, an
        # exact repeat included, so counting them there counts the blocks.
        whole = (
            hits.filter((pl.col("_base") == pl.col(at)) & (kinds == BlockKind.REF.value) & (pl.col(end) >= pl.col(last)))
            .group_by(key)
            .agg(pl.len().alias("_alone"), *[pl.col(column).first().alias(alias) for column, alias in alone.items()])
        )
        read = read.join(whole, on=key, how="left", maintain_order="left").with_columns(
            *[pl.when(pl.col("_alone") == 1).then(pl.col(alias)).alias(alias) for alias in alone.values()]
        ).drop("_alone")
    if least:
        lowest = chosen.filter(kinds == BlockKind.REF.value).group_by(key).agg(*[pl.col(column).min().alias(alias) for column, alias in least.items()])
        read = read.join(lowest, on=key, how="left", maintain_order="left")
    if weakest is None or not carry:
        return read
    graded = (
        chosen.filter(kinds == BlockKind.REF.value)
        .with_columns(weakest.alias("_weakness"))
        .sort([key, "_weakness", "_base"], nulls_last=False, maintain_order=True)
        .unique(key, keep="first", maintain_order=True)
        .select(key, *[pl.col(column).alias(alias) for column, alias in carry.items()])
    )
    return read.join(graded, on=key, how="left", maintain_order="left")
