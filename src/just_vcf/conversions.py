"""Liftover whose positions come from pyliftover: the `conversions` extra (RM328, D4).

Behind the `[conversions]` extra (pyliftover). `just_vcf` itself never imports this module; import it as
`just_vcf.conversions`. It runs beside the core's `liftover` and `lift_positions`, which stay under their
names, so the two can be compared on the same input:

- `liftover_pyliftover(loaded, chain, reference)` lifts a facet as `liftover` does, and returns the same
  `Lifted`. Only the chain's reading differs in origin: every base of a row's REF span, and each end of a
  symbolic SV or a breakend and its mate, is looked up with pyliftover's `LiftOver.convert_coordinate` over
  the same chain file, and the chain's blocks, which the steps that read gaps and edges take, are
  pyliftover's own parse of the file (each `LiftOverChain`'s `blocks`). Everything after that is
  `liftover`'s own code, shared, not written again: the chain checked against both assemblies by its contig
  sizes, a REF span carried across a gap of one chain (step 2b), an indel in a repeat the assemblies differ
  in judged by its haplotypes (step 2c), a gVCF's blocks cut at the chain and at each base the assemblies
  differ at, REF read on the target from the local gtars refget store (charter 10), a swap re-indexing the
  genotype, a lifted row whose REF fits no allele left behind, and the same reasons and counts.
- `lift_positions_pyliftover(positions, chain)` lifts bare positions as `lift_positions` does, and returns
  the same `LiftedPositions`.

A position pyliftover sends to more than one place stays behind (`multiple_targets`), never one of them
picked (charter 8): its hits are read as distinct places, so a block a chain file repeats (F14) is one place
given twice, as the core reads it. A position with no hit stays behind with the core's reason. A span whose
bases do not all run on in one place is `split_across_blocks`, which hands it to step 2b and 2c as the core's
placement does; those read the chain's gaps from pyliftover's blocks (RM336). pyliftover's point lookups give
no gaps, so its blocks are the one way to them short of a chain reader of our own; that the two parsers agree
block for block is tested.

Positions are looked up one base at a time in Python, about 68 µs a base on UCSC's hg19ToHg38, half of it in
pyliftover's `convert_coordinate` (RM336, docs/SCHEMA.md): a lift places call rows some fifty times slower than
`liftover`. A gVCF's blocks are not looked up base by base: they are cut on the axis of pyliftover's blocks,
as `liftover` cuts them.

The chain file is opened here, never by pyliftover: compression is told by magic bytes (pyliftover goes by a
`.gz` name), a UTF-8 BOM is dropped (pyliftover would skip the first chain), and pyliftover's download path
(a `to_db` name) is never used. pyliftover refuses a chain file that gives one contig name two sizes;
`liftover` and `lift_positions` read such a file and leave the rows it touches behind (RM336: kept, since
reading past pyliftover's refusal takes its private methods or a header parser of our own; none of UCSC's
hg19ToHg38, hg38ToHg19, hg38ToHs1 and hs1ToHg38 gives a contig two sizes).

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
    "PyliftoverChain",
    "lift_positions_pyliftover",
    "liftover_pyliftover",
    "read_pyliftover_chain",
]

CONVERSIONS_LIFT_VERSION = 2
"""Part of the derived `facet_id` of a facet `liftover_pyliftover` lifted, beside `liftover.LIFT_VERSION`
(whose rules it shares): bumped whenever this module changes what it emits. 2 (RM336): steps 2b and 2c and
the cutting of `blocks` run, on pyliftover's blocks; `across_chain_gap` and `blocks_not_lifted` are gone."""

_PYLIFTOVER = version("pyliftover")


@dataclass(frozen=True)
class PyliftoverChain:
    """A chain file as pyliftover reads it (`read_pyliftover_chain`)."""

    lifter: LiftOver
    """pyliftover's reading of the file."""
    chain: Chain
    """The file's name and sha256, each side's contig sizes and the blocks, all taken from pyliftover's chains
    (`LiftOverChain.blocks`, in the file's order). The lift checks the chain against both assemblies by its
    sizes, and steps 2b and 2c and the cutting of `blocks` read its gaps from the blocks; a row's span and
    each SV end and breakend are placed by pyliftover's lookups."""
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
    columns: dict[str, list] = {name: [] for name in BLOCK_COLUMNS.names() if name != "block"}
    for index, one in enumerate(chains):
        chrom = canonical_chrom(one.source_name)
        source_sizes.setdefault(chrom, set()).add(one.source_size)
        target_sizes.setdefault(one.target_name, set()).add(one.target_size)
        names.setdefault(chrom, set()).add(one.source_name)
        ranges.setdefault(chrom, []).append((one.source_start, one.source_end))
        # pyliftover keeps each block as (source start, source end, target start), the target counted on the
        # chain's strand of it, as the chain file writes it and `Chain.blocks` holds it.
        minus = one.target_strand == "-"
        for start, end, q_start in one.blocks:
            for name, value in zip(columns, (chrom, start, end, one.target_name, q_start, one.target_size, minus, index), strict=True):
                columns[name].append(value)
    spans = {}
    for chrom, found in ranges.items():
        found.sort()
        spans[chrom] = (tuple(start for start, _ in found), tuple(accumulate((end for _, end in found), max)))
    blocks = pl.DataFrame(columns, schema={name: dtype for name, dtype in BLOCK_COLUMNS.items() if name != "block"}).with_row_index("block")
    chain = Chain(name=path.name, sha256=hashlib.sha256(data).hexdigest(), blocks=blocks, source_sizes=source_sizes, target_sizes=target_sizes)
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
    (`ref_unread`, which no placement sees). A span some of whose bases have a place, but not one running
    place for all, is `split_across_blocks`, which `liftover`'s steps 2b and 2c then read from the blocks."""
    if any(len(places) > 1 for places in found):
        return "multiple_targets", None
    if all(found):
        ((name, at, minus),) = found[0]
        step = -1 if minus else 1
        if all(places == {(name, at + step * i, minus)} for i, places in enumerate(found)):
            return None, (name, at - (len(found) - 1) if minus else at, minus)
    return ("split_across_blocks" if any(found) else "no_chain_block"), None


@dataclass(frozen=True)
class _PyliftoverPositions:
    """`liftover`'s `_Positions`, from pyliftover's lookups."""

    chain: PyliftoverChain
    keyed: dict[str, object] = field(default_factory=lambda: {"positions": "pyliftover", "positions_version": CONVERSIONS_LIFT_VERSION})
    spill_keyed: dict[str, object] = field(default_factory=lambda: {"pyliftover": _PYLIFTOVER})
    step: str = "liftover_pyliftover"
    step_version: str = f"{LIFT_VERSION}.{CONVERSIONS_LIFT_VERSION}"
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
    """The facet lifted to another assembly through `chain`, as `liftover` lifts it, its positions and the
    chain's blocks from pyliftover; a `Lifted` with `liftover`'s report, reasons and block reasons.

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
