"""When a stored phase quality still speaks for the row it is on (docs/SCHEMA.md Decision 2, "The phase quality").

`calls.phase_quality` (FORMAT PQ) is about a join: this row's phase against the place before it in its phase
set. A step that drops, moves, splits or joins rows can change which place that is, and the value would then
speak for a join it was never measured on. So one rule, here, for every such step: **a quality stays only while
the place before it is still the place before it, else it is null.** It is never moved to another row or
combined with another quality.

- **A set** is a PS set or a chromosome's implicit one, keyed by chromosome and value. A row in a VCF 4.5 PSL
  set or phased by a CGI hapLink has no phase quality.
- **A place** is a row of the set whose genotype tells the haplotypes apart: two different called alleles. A
  homozygous row is none, whichever way it is dropped or moved. The rows of one split site (`split_signal`)
  at one position are one place, and one of them counts though a slot is uncalled: the other row holds it.

`marked` notes each row's place and the one before it, in frame order, before a step changes anything;
`settled` compares, on the rows the step made, in the order they will stand in. A load is such a step too: it
sorts the file's records and may share them between callers' facets (`file_order_losses`). The step carries the two
helper columns (`MARKS`) between. A frame with no phase quality is never marked, so it costs one null check.
"""

import polars as pl

from just_vcf.schema import PhaseSetKind, canonical_order

MARKS: dict[str, pl.DataType] = {"_pq_place": pl.Int64(), "_pq_before": pl.Int64()}
"""The helper columns: the row's own place, and the place before it in its phase set (`_FIRST`: none)."""

_FIRST = -1

SELECTED = "_pq_selected"
"""On a merge's share as it is staged: true on the share's own rows, false on the sample's other records, which
are there to say which place is before which (`file_order_losses`)."""

READ = ("chrom", "pos", "gt_alleles", "phase_sets", "phase_set_kinds", "split_signal", "phase_quality")
"""The `calls` columns the rule reads."""


def marks_in(names: list[str]) -> list[str]:
    """The helper columns present among `names`: what a step's `select` keeps beside the schema's columns."""
    return [name for name in MARKS if name in names]


def in_ps_set() -> pl.Expr:
    """True on a row in a PS set or its chromosome's implicit one, with no slot in a PSL or hapLink set."""
    kinds = pl.col("phase_set_kinds")
    named = [kinds.list.contains(kind.value).fill_null(False) for kind in (PhaseSetKind.PSL, PhaseSetKind.CGI_HAPLINK)]
    return kinds.list.contains(PhaseSetKind.PS.value).fill_null(False) & ~pl.any_horizontal(named)


def _tells_haplotypes_apart() -> pl.Expr:
    called = pl.col("gt_alleles").list.drop_nulls()
    split_half = pl.col("split_signal").is_not_null() & (called.list.len() > 0) & (called.list.len() < pl.col("gt_alleles").list.len())
    return ((called.list.n_unique() > 1) | split_half).fill_null(False)


def _before(rows: pl.DataFrame) -> pl.Series:
    """Per row, the nearest earlier place of its set that is not its own (`_FIRST` where there is none)."""
    key = ["chrom", "_in", "_set"]
    work = rows.select(
        "chrom",
        "_pq_place",
        in_ps_set().alias("_in"),
        pl.col("phase_sets").list.drop_nulls().list.first().alias("_set"),
        _tells_haplotypes_apart().alias("_tells"),
    ).with_columns((pl.col("_tells") & pl.col("_in")).alias("_tells"))
    work = work.with_columns(pl.when(pl.col("_tells")).then(pl.col("_pq_place")).alias("_at"))
    work = work.with_columns(pl.col("_at").shift(1).forward_fill().over(key).alias("_last"))
    # Null where the nearest earlier place is the row's own (another row of its split site): that row's answer is its too.
    work = work.with_columns(
        pl.when(pl.col("_last").is_null())
        .then(pl.lit(_FIRST, dtype=pl.Int64))
        .when(pl.col("_last") != pl.col("_pq_place"))
        .then(pl.col("_last"))
        .alias("_known")
    )
    work = work.with_columns(pl.when(pl.col("_tells")).then(pl.col("_known")).alias("_site"))
    work = work.with_columns(pl.col("_site").forward_fill().over(key).alias("_site"))
    return work.select(pl.coalesce("_known", "_site").alias("_pq_before")).to_series()


def marked(rows: pl.DataFrame) -> pl.DataFrame:
    """`rows` (one facet's, in frame order) with `MARKS`, or as they are where none has a phase quality."""
    if rows["phase_quality"].null_count() == rows.height:
        return rows
    row = pl.int_range(pl.len(), dtype=pl.Int64)
    split = pl.col("split_signal").is_not_null()
    rows = rows.with_columns(row.alias("_pq_place"))
    rows = rows.with_columns(
        pl.when(split).then(pl.col("_pq_place").min().over("chrom", "pos", split)).otherwise(pl.col("_pq_place")).alias("_pq_place")
    )
    return rows.with_columns(_before(rows))


def settled(rows: pl.DataFrame) -> tuple[pl.DataFrame, int]:
    """`rows`, in the order they will stand in, without `MARKS`, each phase quality null where the place before
    it is not the one `marked` noted or the row is in no PS set; and how many rows still in a set lost theirs."""
    if "_pq_place" not in rows.columns:
        return rows, 0
    now = _before(rows)
    same = pl.col("_pq_before") == now
    lost = rows.select((pl.col("phase_quality").is_not_null() & in_ps_set() & ~same).sum()).item()
    return rows.with_columns(pl.when(in_ps_set() & same).then(pl.col("phase_quality")).alias("phase_quality")).drop(*MARKS), lost


def marked_lazily(calls: pl.LazyFrame) -> pl.LazyFrame:
    """`calls` with `MARKS`, read from the columns the rule needs alone, or as it is where no row has a phase quality."""
    if not calls.select(pl.col("phase_quality").is_not_null().any()).collect().item():
        return calls
    marks = marked(calls.select(READ).collect()).select(*MARKS).with_row_index("_pq_row")
    return calls.with_row_index("_pq_row").join(marks.lazy(), on="_pq_row", how="left", maintain_order="left").drop("_pq_row")


LOST = "had their phase_quality set to null"
"""What every `lost_warning` line says, so a step reading a reused spill's warnings knows it."""


def file_order_losses(rows: pl.DataFrame) -> pl.Series:
    """Which of a load's rows (`_pq_row`), given in the file's order with `READ`, canonical order's keys and
    `SELECTED`, hold a quality measured against a place that is not the one before them in the facet: canonical
    order puts the records of one position otherwise than the file did, or the place is not among the selected."""
    kept = marked(rows).filter(pl.col(SELECTED))
    before = kept.select("_pq_row", pl.col("phase_quality").alias("_was"))
    after, _ = settled(canonical_order(kept.lazy()).collect())
    both = before.join(after.select("_pq_row", "phase_quality"), on="_pq_row", how="left", maintain_order="left")
    return both.filter(pl.col("_was").is_not_null() & pl.col("phase_quality").is_null())["_pq_row"]


def lost_warning(rows: int, cause: str) -> str:
    """The one line a step gives for the qualities `settled` nulled."""
    return f"{rows} row(s) {LOST}: {cause}, so the place it was measured against is no longer the one before it"


def kept_by(calls: pl.LazyFrame, keep: pl.Expr) -> tuple[pl.LazyFrame, int]:
    """`calls` with each phase quality null that would not hold in the facet of the rows `keep` alone (a
    writer's: the rows it writes with their phase), and how many of the rows kept lose theirs. Every row stays."""
    if not calls.select(pl.col("phase_quality").is_not_null().any()).collect().item():
        return calls, 0
    narrow = marked(calls.select(*READ, keep.fill_null(False).alias("_pq_keep")).collect()).with_row_index("_pq_row")
    rows, lost = settled(narrow.filter(pl.col("_pq_keep")))
    stands = rows.filter(pl.col("phase_quality").is_not_null()).select("_pq_row", pl.lit(True).alias("_pq_stands"))
    held = calls.with_row_index("_pq_row").join(stands.lazy(), on="_pq_row", how="left", maintain_order="left")
    return held.with_columns(pl.when(pl.col("_pq_stands")).then(pl.col("phase_quality")).alias("phase_quality")).drop("_pq_row", "_pq_stands"), lost
