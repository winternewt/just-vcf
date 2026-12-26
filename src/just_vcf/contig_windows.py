"""A contig read in windows of positions, for the N-way reading (`readings`, RM385) and `consensus` (RM386).

Both read every facet at every allele any of them states on a contig, alleles met by VRS id, each facet read by
`consensus._readings`. Read whole, a contig held about 1.35 KB a reading (F46: 28.6 GB for chr1 over RM322's twelve
HG002 facets). Here each facet's graded rows on the contig are written once, with its blocks there, to a working
copy, and the contig is read a window at a time (`_contig_windows`). A window is cut where nothing a window reads
crosses the cut (`_windows`), so each window reads exactly what the whole contig would over its positions: its
alleles are the contig's alleles there, spelled and keyed alike, in their order. The callers' frames, one window
after another, are the whole contig's.

This module imports neither caller: `readings` imports `consensus`, and both import the windows from here.
"""

import shutil
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import NamedTuple

import polars as pl

from just_vcf.loading import Loaded, sink_parquets

_WINDOW_READINGS = 500_000
"""Readings (alleles × facets) a window of a contig aims at (RM385, F46): `_windows` cuts a contig about every
`_WINDOW_READINGS // facets` record positions, at the first clean cut after. The tests set it to 1 to cut at every
clean cut, and past a contig's size to read it in one window."""

_WORK_ROW_GROUP = 50_000
"""Row groups of a contig's working copies (`_contig_windows`), so a window's read skips the others by their `pos`
statistics."""

_BLOCK_COLUMNS = ("chrom", "pos", "end_pos", "kind", "gl", "gq")
"""The block columns `consensus._readings` reads, all a window's copy of a facet's blocks carries."""


class _Window(NamedTuple):
    """One window of a contig: `start..end`, 1-based and closed (`end` None for the last); each facet's graded rows
    that start in it (`evidence`, in the facet's file order on the contig); and the facets with their blocks over
    the window (`pieces`)."""

    start: int
    end: int | None
    evidence: list[pl.DataFrame]
    pieces: list[Loaded]


def _contig_windows(pieces: list[Loaded], chrom: str, grade: Callable[[Loaded], pl.DataFrame], *, work: Path) -> Iterator[_Window]:
    """The windows of `chrom`, in order (RM385). `grade` gives a facet's graded rows on the contig
    (`consensus._evidence`); each facet's are written once, with its blocks there, to a working copy under `work`,
    removed when the contig is done. A window reads its facets' rows that start inside it and their blocks that
    overlap it (`_blocks_in`)."""
    work.mkdir(parents=True, exist_ok=True)
    try:
        evidence = []
        for slot, piece in enumerate(pieces):
            path = work / f"evidence-{slot:03d}.parquet"
            # `_row`, the facet's file order on the contig, is numbered by `grade`, before any window, so ties read alike.
            grade(piece).write_parquet(path, row_group_size=_WORK_ROW_GROUP)
            evidence.append(path)
        blocks = [work / f"blocks-{slot:03d}.parquet" for slot in range(len(pieces))]
        sink_parquets([(piece.blocks.filter(pl.col("chrom") == chrom).select(list(_BLOCK_COLUMNS)), path, _WORK_ROW_GROUP) for piece, path in zip(pieces, blocks)])
        for start, end in _windows(evidence, len(pieces)):
            inside = pl.col("pos") >= start if end is None else pl.col("pos").is_between(start, end)
            frames = [pl.scan_parquet(path).filter(inside).collect() for path in evidence]
            windowed = [piece.model_copy(update={"blocks": pl.scan_parquet(path).filter(_blocks_in(start, end))}) for piece, path in zip(pieces, blocks)]
            yield _Window(start, end, frames, windowed)
    finally:
        if work.exists():
            shutil.rmtree(work)


def _blocks_in(start: int, end: int | None) -> pl.Expr:
    """The blocks a window `start..end` reads: every block overlapping it, one that starts before it included,
    since a block is read at each position and each base of a REF span it covers."""
    reaches = pl.coalesce("end_pos", "pos") >= start
    return reaches if end is None else reaches & (pl.col("pos") <= end)


def _windows(evidence: list[Path], facets: int) -> list[tuple[int, int | None]]:
    """The windows `_contig_windows` reads a contig in: `(start, end)`, 1-based and closed, the last open (`end`
    None), tiling the contig from position 0 in order.

    A cut at `c` (a window starting there) is clean when nothing a window reads lies on both sides of it:
    no facet's record (`pos` to the further of `end_pos` and its REF's last base) starts before `c` and
    reaches it, so a record inside another (`covered`) and a REF span read over blocks stay within one window;
    and no allele's stating rows lie on both sides, so the rows a VRS id joins, at two places of a repeat (RM361),
    meet in one window and its spelling is the least over all of them. The second is read from each VRS id's
    rows, from the first's start to the last's end; a row without an id meets the allele by its minimal spelling,
    inside its own span, so the rows it meets overlap it. Blocks need no rule: a window reads those overlapping it.
    Cuts are taken about every `_WINDOW_READINGS // facets` record positions, at the first clean one after."""
    start = pl.col("pos").cast(pl.Int64)
    end = pl.max_horizontal(pl.coalesce("end_pos", "pos").cast(pl.Int64), start + pl.col("_ref_key").str.len_chars().cast(pl.Int64) - 1)
    scans = [pl.scan_parquet(path) for path in evidence]
    records = pl.concat([scan.select(start.alias("_s"), end.alias("_e")) for scan in scans])
    by_id = (
        pl.concat([scan.select(start.alias("_s"), end.alias("_e"), pl.col("vrs_allele_ids").list.slice(1).alias("_id")) for scan in scans])
        .explode("_id", empty_as_null=False)
        .drop_nulls("_id")
        .group_by("_id")
        .agg(pl.col("_s").min(), pl.col("_e").max())
        .select("_s", "_e")
    )
    spans = pl.concat([records, by_id]).group_by("_s").agg(pl.col("_e").max()).sort("_s").collect(engine="streaming")
    if spans.is_empty():
        return [(0, None)]
    # A record position is a clean cut where every span starting before it ends before it.
    reach = pl.col("_e").cum_max().shift(1)
    clean = spans.with_columns(reach.alias("_reach")).with_row_index("_i").filter(pl.col("_reach").is_null() | (pl.col("_reach") < pl.col("_s")))
    bucket = pl.col("_i") // max(1, _WINDOW_READINGS // max(1, facets))
    starts = clean.filter((bucket != bucket.shift(1)).fill_null(True))["_s"].to_list()
    starts[0] = 0
    return [(a, b - 1) for a, b in zip(starts, starts[1:])] + [(starts[-1], None)]
