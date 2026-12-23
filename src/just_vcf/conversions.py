"""Liftover whose positions come from pyliftover: the `conversions` extra (RM328, D4).

Behind the `[conversions]` extra (pyliftover). `just_vcf` itself never imports this module; import it as
`just_vcf.conversions`. It runs beside the core's `liftover` and `lift_positions`, which stay under their
names, so the two can be compared on the same input:

- `liftover_pyliftover(loaded, chain, reference)` lifts a facet as `liftover` does, and returns the same
  `Lifted`. Only the positions differ in origin: every base of a row's REF span, and each end of a symbolic
  SV or a breakend and its mate, is looked up with pyliftover's `LiftOver.convert_coordinate` over the same
  chain file. Everything after that is `liftover`'s own code, shared, not written again: the chain checked
  against both assemblies by its contig sizes, REF read on the target from the local gtars refget store
  (charter 10), a swap re-indexing the genotype, a lifted row whose REF fits no allele left behind, and the
  same reasons and counts.
- `lift_positions_pyliftover(positions, chain)` lifts bare positions as `lift_positions` does, and returns
  the same `LiftedPositions`.

A position pyliftover sends to more than one place stays behind (`multiple_targets`), never one of them
picked (charter 8): its hits are read as distinct places, so a block a chain file repeats (F14) is one place
given twice, as the core reads it. A position with no hit stays behind with the core's reason.

Two things the core does from the chain's blocks that pyliftover's point lookups cannot give, so they are
left behind here, each counted with its own reason (`CONVERSION_REASONS`):

- a REF span whose two ends each have one target but which crosses a gap or block edge between them
  (`across_chain_gap`): `liftover` lifts some of those across a gap of one chain (its step 2b);
- the `blocks` frame of a gVCF (`blocks_not_lifted`): `liftover` cuts each block at the chain's gaps and edges,
  and leaves out each `ref` base the target writes otherwise than the source (RM335).

A third goes unseen: an indel in a repeat whose length differs between the assemblies (a gap of one chain where
it could equally sit) is judged by `liftover` from its haplotypes against the target (its step 2c, RM335), but
pyliftover gives no gaps, so here it is carried across as an indel elsewhere is, and may state the person's
difference on top of the assemblies' own (RM336).

The chain file is opened here, never by pyliftover: compression is told by magic bytes (pyliftover goes by a
`.gz` name), a UTF-8 BOM is dropped (pyliftover would skip the first chain), and pyliftover's download path
(a `to_db` name) is never used. pyliftover refuses a chain file that gives one contig name two sizes;
`liftover` and `lift_positions` read such a file and leave the rows it touches behind.

The reference is local only: a seqrepo served over REST is never a source here, since each lookup would send
a position of a person's genome off the machine (docs/TRUST.md).
"""

import codecs
import gzip
import hashlib
import io
from bisect import bisect_right
from dataclasses import dataclass, field
from importlib.metadata import version
from itertools import accumulate
from pathlib import Path

import polars as pl

try:
    from pyliftover import LiftOver
except ImportError as error:
    raise ImportError(
        "just_vcf.conversions needs pyliftover, which comes with the `conversions` extra: "
        "`uv add 'just-vcf[conversions]'` or `pip install 'just-vcf[conversions]'`"
    ) from error

from just_vcf.liftover import BLOCK_COLUMNS, LIFT_VERSION, Chain, Lifted, _lift, _Positions
from just_vcf.loading import Loaded
from just_vcf.positions import _PLACED, LiftedPositions, _lift_positions
from just_vcf.reference import ReferenceStore
from just_vcf.schema import canonical_chrom

__all__ = [
    "CONVERSIONS_LIFT_VERSION",
    "CONVERSION_REASONS",
    "PyliftoverChain",
    "lift_positions_pyliftover",
    "liftover_pyliftover",
    "read_pyliftover_chain",
]

CONVERSIONS_LIFT_VERSION = 1
"""Part of the derived `facet_id` of a facet `liftover_pyliftover` lifted, beside `liftover.LIFT_VERSION`
(whose rules it shares): bumped whenever this module changes what it emits."""

CONVERSION_REASONS: dict[str, str] = {
    "across_chain_gap": (
        "its REF span's first and last bases each have one target, but the span crosses a gap or block edge between them; "
        "pyliftover gives points only, so it is not carried across a gap (liftover's step 2b does that from the chain's blocks)"
    ),
    "blocks_not_lifted": (
        "a reference or no-call block on a contig the chain covers: pyliftover gives points only, so the block is not cut at the "
        "chain's gaps and edges (liftover does that from the chain's blocks)"
    ),
}
"""The reasons `liftover_pyliftover` adds to `liftover.UNLIFTED_REASONS`, each with its meaning."""

_PYLIFTOVER = version("pyliftover")


@dataclass(frozen=True)
class PyliftoverChain:
    """A chain file as pyliftover reads it (`read_pyliftover_chain`)."""

    lifter: LiftOver
    """pyliftover's reading of the file."""
    chain: Chain
    """The file's name and sha256 and each side's contig sizes, taken from pyliftover's chains; it has no
    blocks, so nothing places a position from it. The lift checks the chain against both assemblies by it."""
    source_names: dict[str, tuple[str, ...]]
    """The chain's own source contig names by canonical name (`chrM` and `MT` are one contig)."""
    spans: dict[str, tuple[tuple[int, ...], tuple[int, ...]]] = field(repr=False)
    """Per canonical source contig: the chains' 0-based starts, sorted, and the furthest end of the chains up
    to each, so a base inside a chain's span but in no block (`chain_gap`) is told from one outside every chain."""


def read_pyliftover_chain(path: Path | str) -> PyliftoverChain:
    """Read a UCSC chain file (plain or gzipped, by magic bytes; a UTF-8 BOM dropped) with pyliftover.

    Raises pyliftover's own `Exception` for a file it refuses, a contig name given two sizes among them."""
    path = Path(path)
    data = path.read_bytes()
    text = gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data
    text = text.removeprefix(codecs.BOM_UTF8)
    lifter = LiftOver(io.BytesIO(text))
    chains = lifter.chain_file.chains
    source_sizes: dict[str, set[int]] = {}
    target_sizes: dict[str, set[int]] = {}
    names: dict[str, set[str]] = {}
    ranges: dict[str, list[tuple[int, int]]] = {}
    for one in chains:
        chrom = canonical_chrom(one.source_name)
        source_sizes.setdefault(chrom, set()).add(one.source_size)
        target_sizes.setdefault(one.target_name, set()).add(one.target_size)
        names.setdefault(chrom, set()).add(one.source_name)
        ranges.setdefault(chrom, []).append((one.source_start, one.source_end))
    spans = {}
    for chrom, found in ranges.items():
        found.sort()
        spans[chrom] = (tuple(start for start, _ in found), tuple(accumulate((end for _, end in found), max)))
    chain = Chain(
        name=path.name,
        sha256=hashlib.sha256(data).hexdigest(),
        blocks=pl.DataFrame(schema=BLOCK_COLUMNS),
        source_sizes=source_sizes,
        target_sizes=target_sizes,
    )
    return PyliftoverChain(lifter=lifter, chain=chain, source_names={chrom: tuple(sorted(found)) for chrom, found in names.items()}, spans=spans)


def _hits(chain: PyliftoverChain, chrom: str, s0: int) -> frozenset[tuple[str, int, bool]]:
    """The distinct places pyliftover gives 0-based base `s0` of canonical source contig `chrom`, over each of
    the chain's names for it: (the chain's target name, 0-based forward position, on the minus strand)."""
    found: set[tuple[str, int, bool]] = set()
    for name in chain.source_names.get(chrom, ()):
        for target, at, strand, _ in chain.lifter.convert_coordinate(name, s0) or ():
            found.add((target, at, strand == "-"))
    return frozenset(found)


def _span_fate(found: list[frozenset[tuple[str, int, bool]]]) -> tuple[str | None, tuple[str, int, bool] | None]:
    """A REF span's (reason, place) from each of its bases' places, in order: `liftover._place`'s ladder,
    read base by base. The place is (the chain's target name, 0-based forward start, minus). A span has at
    least one base: `resolve_ref` anchors an insertion point's empty REF, or leaves its REF unread
    (`ref_unread`, which no placement sees)."""
    if any(len(places) > 1 for places in found):
        return "multiple_targets", None
    if all(found):
        ((name, at, minus),) = found[0]
        step = -1 if minus else 1
        if all(places == {(name, at + step * i, minus)} for i, places in enumerate(found)):
            return None, (name, at - (len(found) - 1) if minus else at, minus)
    if found[0] and found[-1]:
        return "across_chain_gap", None
    return ("split_across_blocks" if any(found) else "no_chain_block"), None


@dataclass(frozen=True)
class _PyliftoverPositions:
    """`liftover`'s `_Positions`, from pyliftover's lookups."""

    chain: PyliftoverChain
    keyed: dict[str, object] = field(default_factory=lambda: {"positions": "pyliftover", "positions_version": CONVERSIONS_LIFT_VERSION})
    spill_keyed: dict[str, object] = field(default_factory=lambda: {"pyliftover": _PYLIFTOVER})
    step: str = "liftover_pyliftover"
    step_version: str = f"{LIFT_VERSION}.{CONVERSIONS_LIFT_VERSION}"
    across_gaps: bool = False
    blocks_reason: str | None = "blocks_not_lifted"
    reason_text: dict[str, str] = field(default_factory=lambda: dict(CONVERSION_REASONS))
    note: str = f", positions from pyliftover {_PYLIFTOVER}"

    def covers(self, chrom: str) -> bool:
        return chrom in self.chain.source_names

    def place(self, rows: pl.DataFrame, chrom: str) -> pl.DataFrame:
        looked: dict[int, frozenset[tuple[str, int, bool]]] = {}
        out: dict[str, list] = {"_row": [], "_reason2": [], "_q_chrom": [], "_q0": [], "_minus": []}
        for row, s0, e0 in rows.select("_row", "_s0", "_e0").iter_rows():
            for x in range(s0, e0):
                if x not in looked:
                    looked[x] = _hits(self.chain, chrom, x)
            reason, place = _span_fate([looked[x] for x in range(s0, e0)])
            out["_row"].append(row)
            out["_reason2"].append(reason)
            out["_q_chrom"].append(None if place is None else canonical_chrom(place[0]))
            out["_q0"].append(None if place is None else place[1])
            out["_minus"].append(None if place is None else place[2])
        placed = pl.DataFrame(out, schema={"_row": rows.schema["_row"], "_reason2": pl.String, "_q_chrom": pl.String, "_q0": pl.Int64, "_minus": pl.Boolean})
        return rows.join(placed, on="_row", how="left", maintain_order="left")


def liftover_pyliftover(
    loaded: Loaded,
    chain: PyliftoverChain | Path | str,
    reference: ReferenceStore | Path | str | None = None,
    *,
    target: str | None = None,
) -> Lifted:
    """The facet lifted to another assembly through `chain`, as `liftover` lifts it, its positions from
    pyliftover; a `Lifted` with `liftover`'s report and reasons, and `CONVERSION_REASONS`' two besides.

    `chain` is a `read_pyliftover_chain` result or a chain file's path; `loaded`, `reference` and `target`
    are `liftover`'s. The derived facet's `facet_id` is its own, never `liftover`'s for the same input, and
    its link names the step `liftover_pyliftover`. The input is not changed.
    """

    def chain_positions() -> tuple[Chain, _Positions]:
        read = chain if isinstance(chain, PyliftoverChain) else read_pyliftover_chain(chain)
        return read.chain, _PyliftoverPositions(read)

    return _lift(loaded, chain_positions, reference, target)


def _place_positions(chain: PyliftoverChain, rows: pl.DataFrame, t_chrom: str) -> pl.DataFrame:
    """`positions._place_contig`'s frame (`_PLACED`) from pyliftover: each row's place, or why it has none."""
    starts, ends = chain.spans.get(t_chrom, ((), ()))
    out: dict[str, list] = {name: [] for name in _PLACED}
    for row, name, s0 in rows.select("_row", "_name", "_s0").iter_rows():
        places = _hits(chain, t_chrom, s0)
        index = bisect_right(starts, s0) - 1
        place = next(iter(places)) if len(places) == 1 else (None, None, None)
        unplaced = "multiple_targets" if len(places) > 1 else None if places else "chain_gap" if index >= 0 and ends[index] > s0 else "outside_chains"
        for column, value in zip(_PLACED, (row, name, *place, unplaced), strict=True):
            out[column].append(value)
    return pl.DataFrame(out, schema=_PLACED)


def lift_positions_pyliftover(
    positions: pl.DataFrame | pl.LazyFrame, chain: PyliftoverChain | Path | str, *, chrom: str = "chrom", pos: str = "pos"
) -> LiftedPositions:
    """Where `chain` sends each of `positions`, as `lift_positions` says it, each position looked up with
    pyliftover. `chain` is a `read_pyliftover_chain` result or a chain file's path; the rest is
    `lift_positions`' (its columns, its reasons, the caller's contig spelling, nothing checked)."""
    read = chain if isinstance(chain, PyliftoverChain) else read_pyliftover_chain(chain)
    return _lift_positions(positions, read.chain, lambda rows, t_chrom: _place_positions(read, rows, t_chrom), chrom, pos)
