"""An N-way reading: what each facet of one person says at every allele any of them states (RM323;
charter invariants 7 and 8).

`concordance` compares two facets; thirty-nine facets are 741 runs of it. `consensus` already reads every
facet at every allele, per contig, and folds the readings into a posterior. `readings(person)` gives
those readings out instead, one row per allele and facet, and weighs nothing: no winner is picked
(charter 8) and no state is folded into a boolean (charter 7). The rules are in docs/SCHEMA.md ("An
N-way reading"); in short:

1. **The alleles** are every sequence ALT any facet states in any row, filtered and no-call rows
   included, as `concordance` takes them. One allele per VRS id where a stating row carries one (the
   id in its ALT's slot of `vrs_allele_ids`), so two spellings of one indel are one allele; a row with
   no id joins the allele whose id a row of the same spelling carries, else it is an allele of its
   spelling alone. The allele's own spelling, the one a facet that does not state it is read at, is
   the least `(pos, REF, ALT)` of the rows stating it, each trimmed to its minimal spelling first
   (`consensus._minimal_spelling`, RM361), so a facet that pads it with a base does not move it.
2. **Each facet is read** by `consensus`'s rule (its `_readings`): a row stating the allele (`stated`),
   its one row at the position over the same REF span (`site`), a `ref` block over the whole REF span
   (`ref_block`), its silence where `absence_is_reference` reads it as reference (`absence`), or a
   reason it says nothing (`ReadingKind`). The genotype of the row read is read for copies of the allele
   as `concordance` reads it (`concordance._read`): held, null, or unreadable per haplotype.
3. **The state** (`ReadingState`) follows from the reading and the genotype, every input kept beside it
   in the row: the genotype, the copies, the filters, the grade and the block's GQ.
4. **The frame is long and lazy**: written a window of positions at a time to a spill under the cache
   (`readings/`, `just_vcf.cache`), never collected whole, not even a contig's (RM385): a window is cut where
   no record of any facet and no allele's stating rows cross the cut, so it reads exactly what the whole
   contig would. `Readings.rows` scans it. Each run writes it again and the generation is named by its
   bytes, as `load`'s spill is.
5. **Summaries** count agreement patterns (`summarize_readings`): per allele, the states of each group
   of facets that share a library, a route and a caller (or any grouping asked for), counted over the
   alleles. `Readings.pairs` counts, for every pair of facets, the alleles both state and those only one
   states, and warns of a pair that states the same alleles with the same copies throughout: one run
   read twice, which nothing else tells apart when no library is stated.
"""

import hashlib
import json
import logging
import shutil
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from enum import Enum
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf import cache
from just_vcf.cache import cache_dir
from just_vcf.concordance import _declared_contigs
from just_vcf.concordance import _read as _read_genotype
from just_vcf.consensus import CONSENSUS_VERSION, GpReading, _allele_sites, _assembly, _evidence, _parents, _passes, _readings, _refuse_mixed_ids, _shared_libraries, _stated_alleles
from just_vcf.evidence import BlockGrade, GradeBasis
from just_vcf.loading import SPILL_PART_ROWS, Loaded, sink_parquets
from just_vcf.person import Person
from just_vcf.reference import ReferenceStore
from just_vcf.schema import CONTIG_RANK, SCHEMA_VERSION, VariantClass, enum_dtype

logger = logging.getLogger(__name__)

__all__ = [
    "READINGS",
    "READINGS_VERSION",
    "READING_FACETS",
    "READING_PAIRS",
    "READING_PATTERNS",
    "SUMMARY_BY",
    "ReadingKind",
    "ReadingState",
    "Readings",
    "reading_groups",
    "readings",
    "summarize_readings",
]

READINGS_VERSION = 3
"""The reading rule's version, a key of its spill's manifest: bumped whenever the rule changes what a row says (2: an
allele inside another record of a facet, `covered`, is in that record's state, RM361; 3: an allele's own spelling is
the least of its stating rows' minimal spellings, RM361)."""

_WINDOW_READINGS = 500_000
"""Readings (rows of the frame, alleles × facets) a window of a contig aims at (RM385, F46): `_windows` cuts a
contig about every `_WINDOW_READINGS // facets` record positions, at the first clean cut after. A contig used
to be read whole, about 1.35 KB a row (28.6 GB for chr1 over RM322's twelve HG002 facets); a window bounds it.
The tests set it to 1 to cut at every clean cut, and past a contig's size to read it in one window."""

_WORK_ROW_GROUP = 50_000
"""Row groups of a contig's working copies (`_contig`), so a window's read skips the others by their `pos`
statistics."""

_BLOCK_COLUMNS = ("chrom", "pos", "end_pos", "kind", "gl", "gq")
"""The block columns `consensus._readings` reads, all a window's copy of a facet's blocks carries."""


class ReadingState(str, Enum):
    """What a facet says about one allele. The inputs stay in the row beside it (`READINGS`)."""

    CARRIES = "carries"
    """The genotype read holds the allele on at least one haplotype (`1/.` included)."""
    REFERENCE = "reference"
    """Called reference: a genotype every haplotype of which is REF; a `ref` block over the allele's
    whole REF span, at whatever confidence it states (its GQ in `block_gq`, 0 included); silence the
    facet's absence rule reads as reference (`absence`); or a passing call of REF on every haplotype by a
    record spanning the allele's whole REF span (`covered`)."""
    OTHER = "other"
    """Called something else: a genotype fully called with no copy of the allele and some haplotype not
    REF (another ALT of the site); or a row there that holds no allele of this span (`several_rows`,
    `other_span`, `ref_unstated`), or a passing record spanning the position that calls another allele
    (`covered`: a deletion held)."""
    NO_CALL = "no_call"
    """The row read calls no copy of the allele and leaves some haplotype uncalled (`./.`, `0/.`), or has
    no genotype; or a `no_call` block over the position or over a base of the REF span; or a passing
    record spanning the position with a haplotype uncalled (`covered`)."""
    UNREADABLE = "unreadable"
    """The genotype holds another allele of its row whose change, of another length, covers this one's
    span, and no haplotype holds it: whether it holds the allele cannot be read (`concordance`'s F21)."""
    FILTERED = "filtered"
    """The row read failed a filter, or the record spanning the position does (`covered`: DeepVariant's
    `RefCall`). Its genotype, copies and filters are in the row all the same."""
    NOT_LOOKED = "not_looked"
    """Nothing the facet wrote speaks for the allele: its silence says nothing (`unknown`), it carries
    no allele of the allele's class (`class_not_carried`), or the record spanning the position calls REF
    over only part of the allele's REF span (`covered`)."""


class ReadingKind(str, Enum):
    """Where a facet's reading of an allele came from (`consensus`'s readings, docs/SCHEMA.md)."""

    STATED = "stated"
    """A row of the facet states the allele (by VRS id, or by spelling where it has none)."""
    SITE = "site"
    """The facet's one row at the allele's position over the same REF span, not stating it."""
    REF_BLOCK = "ref_block"
    """A `ref` block over the position, and over every base of a longer REF span (RM329)."""
    ABSENCE = "absence"
    """No row and no block; `absence_is_reference` reads the facet's silence as reference."""
    COVERED = "covered"
    """Inside another record that starts before the position and spans it (a deletion): its state is that
    record's (RM361), and the record's position, genotype, filters and grade are given."""
    SEVERAL_ROWS = "several_rows"
    """Several rows at the position, none stating the allele."""
    OTHER_SPAN = "other_span"
    """One row at the position over another REF span."""
    REF_UNSTATED = "ref_unstated"
    """One row there whose source REF states no base and which spells a sequence ALT (F23)."""
    CLASS_NOT_CARRIED = "class_not_carried"
    """The facet carries no allele of the allele's class (RM300, RM303)."""
    NO_CALL_BLOCK = "no_call_block"
    """A `no_call` block over the position, or over a base of the REF span (RM329)."""
    UNKNOWN = "unknown"
    """No row and no block, and the facet's silence says nothing; or a base of the REF span nothing covers."""


READINGS = pl.Schema(
    {
        "chrom": pl.String,
        "pos": pl.UInt32,
        "ref": pl.String,
        "alt": pl.String,
        "variant_class": enum_dtype(VariantClass),
        "vrs_allele_id": pl.String,
        "facet_id": pl.String,
        "state": enum_dtype(ReadingState),
        "reading": enum_dtype(ReadingKind),
        "facet_pos": pl.UInt32,
        "facet_ref": pl.String,
        "facet_alt": pl.String,
        "gt_alleles": pl.List(pl.String),
        "copies": pl.UInt8,
        "ploidy": pl.UInt8,
        "filters": pl.List(pl.String),
        "grade_basis": enum_dtype(GradeBasis),
        "confidence": pl.Float64,
        "copy_probabilities": pl.List(pl.Float64),
        "block_gq": pl.UInt16,
        "derived": pl.Boolean,
    }
)
"""`Readings.rows`: one row per allele and facet, in canonical order (contig, `pos`, `ref`, `alt`), the
facets in `facet_id` order within an allele. `pos`, `ref` (upper-cased) and `alt` are the allele's own
spelling (module docstring, 1); `facet_pos`, `facet_ref`, `facet_alt` are where and how the facet wrote
it, where it states it (`facet_pos` alone, its row's, for `site`, and the spanning record's for `covered`).
`gt_alleles` and `filters` are the row read's (`stated`, `site`, and the spanning record's for `covered`),
`copies` the haplotypes of its genotype holding the allele, null where one is
uncalled or unreadable, and null for a block or an absence, which hold no genotype; `ploidy` the
genotype's haplotypes, or a block's from its likelihoods. `grade_basis` and `confidence` grade the row
read as `genotype_evidence` does (a phred of its called genotype), a `ref` block by the block rule (its
phred of hom-ref; the weakest block's over a REF span, RM339), and an absence as `absent_reference`, with
no number. `copy_probabilities` is the distribution over 0..ploidy copies of the allele where the
reading states one (a row's likelihoods or posterior, a block's likelihoods, or its GQ spread evenly
over the other copies where its ploidy is known), else null. `block_gq` is the GQ of the `ref` block
read; over a longer REF span, the least GQ of the `ref` blocks over its bases, which need not be the block
`confidence` grades by (the weakest by the block rule: under the default, its likelihoods). `derived` is True where
the row read (`stated` or `site`) is one `liftover` derived (`evidence_basis` in `DERIVED_EVIDENCE`): the facet's
reference block or `0/0` record (RM355), or its silence (RM367), re-spelled against the target, read with its
method's silence error by `consensus`; False for the facet's own record; null for a block, an absence or no row."""

READING_FACETS = pl.Schema(
    {
        "slot": pl.UInt32,
        "facet_id": pl.String,
        "caller": pl.String,
        "caller_version": pl.String,
        "stated_library": pl.String,
        "stated_aligner": pl.String,
        "stated_route": pl.String,
        "reads_alike": pl.List(pl.String),
    }
)
"""`Readings.facets`: one row per facet read, in `facet_id` order (`slot`). `reads_alike` names the other
facets that state exactly the same alleles as this one with the same copies at each (`Readings.pairs`):
one run read twice, or one callset in two files."""

READING_PAIRS = pl.Schema(
    {
        "a_facet_id": pl.String,
        "b_facet_id": pl.String,
        "both_state": pl.UInt64,
        "only_a": pl.UInt64,
        "only_b": pl.UInt64,
        "same_copies": pl.UInt64,
        "copies_differ": pl.UInt64,
    }
)
"""`Readings.pairs`: one row per pair of facets (`a` before `b` in `facet_id` order): the alleles both state
(`reading = stated`), those only one states, and of those both state, how many with the same `copies`
(two nulls alike) and how many with other copies."""

READING_PATTERNS = pl.Schema({"variant_class": enum_dtype(VariantClass), "pattern": pl.List(pl.String), "alleles": pl.UInt64})
"""What `summarize_readings` returns: alleles per agreement pattern. `pattern` has one entry per group of
facets (`reading_groups`, in its order): the states of the group's facets at the allele, as
`state=count` in `ReadingState` order, joined by `,` (`carries=2,reference=1`). Sorted by class, then
the most alleles first, then the pattern."""

SUMMARY_BY: tuple[str, ...] = ("stated_library", "stated_route", "caller")
"""`Readings.summary`'s grouping: facets that state one library and one route and have one caller are one
group (a null, not stated, is a value of its own: facets that state nothing are one group, never one each)."""

_GROUPABLE = ("facet_id", "caller", "caller_version", "stated_library", "stated_aligner", "stated_route")


class Readings(BaseModel):
    """What `readings` returns: a measurement over N facets, not a facet."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    rows: pl.LazyFrame
    """`READINGS`, a scan over the spill."""
    facets: pl.DataFrame
    """`READING_FACETS`."""
    summary: pl.DataFrame
    """`READING_PATTERNS` by `SUMMARY_BY` (`summarize_readings(self)`), its groups in `groups`."""
    groups: pl.DataFrame
    """`reading_groups(self, SUMMARY_BY)`."""
    pairs: pl.DataFrame
    """`READING_PAIRS`."""
    warnings: tuple[str, ...] = ()


def readings(
    person: Person | Loaded | Iterable[Loaded],
    *,
    gq_on_reference: bool = False,
    block_grade: BlockGrade | str = BlockGrade.LIKELIHOODS,
    force: bool = False,
    reference: "ReferenceStore | Path | str | None" = None,
) -> Readings:
    """What each facet of one person says at every allele any of them states (module docstring,
    docs/SCHEMA.md "An N-way reading").

    `person` is a `Person` or `Loaded`s of one subject, two facets or more, on one assembly by
    `consensus`'s rule (`reference` names the store holding their collections where they differ). Facets
    whose lineages meet (one made from another, two from one ancestor) are read side by side with a
    warning, since nothing is weighed; consensus facets are refused. `gq_on_reference` and `block_grade`
    grade rows and blocks as `genotype_evidence` and `consensus` do; `force` is `absence_is_reference`'s.

    Warns, by facet id and never by label: facets that share a stated library (RM324), facets that state
    none, a pair that states the same alleles with the same copies throughout, facets none of which carries
    VRS ids (indels meet by spelling only), alleles a minted facet stated without one (withheld), and `ref`
    blocks read at a GQ of 0. Refuses (`ValueError`) facets some of which carry VRS ids where one carrying
    none states an indel or an MNV (RM361): run `mint_vrs_ids` on it first.
    """
    return _read_all(person, meet="vrs", gq_on_reference=gq_on_reference, block_grade=BlockGrade(block_grade), force=force, reference=reference)


def _read_all(
    person: Person | Loaded | Iterable[Loaded], *, meet: str, gq_on_reference: bool, block_grade: BlockGrade, force: bool, reference: "ReferenceStore | Path | str | None"
) -> Readings:
    """`readings`, with how alleles meet: `vrs` (the rule, `consensus`'s too since RM361), or `spelling` (the
    tests' control, where two spellings of one indel are two alleles)."""
    pieces, _links, warnings = _parents(person, refuse_lineage=False, what="an N-way reading", one="one N-way reading")
    rows = [piece.facets.collect().row(0, named=True) for piece in pieces]
    ids = [row["facet_id"] for row in rows]
    warnings += _shared_libraries(rows)
    if all(row["stated_library"] is None for row in rows):
        warnings.append(
            f"none of the {len(rows)} facets states a library: which of them share reads is unknown, and every pattern counts each "
            "as evidence of its own; Readings.pairs and reads_alike name facets that state the same alleles with the same copies"
        )
    _label, _digest, shared = _assembly(rows, reference, warnings)
    if meet == "vrs":
        _refuse_mixed_ids(pieces, rows, "an N-way reading")
    contigs = sorted(
        {chrom for piece in pieces for chrom in piece.calls.select(pl.col("chrom").unique()).collect()["chrom"].to_list()},
        key=lambda c: (CONTIG_RANK.get(c, len(CONTIG_RANK)), c),
    )
    if shared is not None:
        left_out = [chrom for chrom in contigs if chrom not in shared]
        if left_out:
            warnings.append(f"{len(left_out)} contig(s) carrying calls not read, their sequence not shared by every collection: {', '.join(left_out)}")
        contigs = [chrom for chrom in contigs if chrom in shared]
    declared = {row["facet_id"]: _declared_contigs(piece, row) for piece, row in zip(pieces, rows)}
    facets = _facet_frame(rows)
    groups = reading_groups(facets, SUMMARY_BY)

    options = {"meet": meet, "gq_on_reference": gq_on_reference, "block_grade": block_grade.value, "force": force}
    # The reading rule is `consensus`'s (`_readings`), so its version is the spill's too.
    versions = {"READINGS_VERSION": READINGS_VERSION, "CONSENSUS_VERSION": CONSENSUS_VERSION, "SCHEMA_VERSION": SCHEMA_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT}
    cache.sweep_stale(cache.READINGS_SPILL, versions)
    entry = hashlib.sha256(json.dumps({"facets": ids, "options": options}, sort_keys=True).encode()).hexdigest()[:32]
    origin = cache.Origin(
        source_sha256=None,
        source_path=None,
        source_sha256s=tuple(sorted({row["source_sha256"] for row in rows if row["source_sha256"]})),
        source_paths=tuple(sorted({row["source_path"] for row in rows if row["source_path"]})),
    )
    counts = _Counts(len(ids))
    patterns: list[pl.DataFrame] = []
    with cache.spilling(cache_dir() / "readings" / entry, cache.READINGS_SPILL, versions, origin, ("rows",)) as spill:
        parts: list[Path] = []
        held: list[pl.DataFrame] = []

        def flush() -> None:
            if held:
                part = spill.stage / f"rows-{len(parts):05d}.parquet"
                pl.concat(held).write_parquet(part)
                parts.append(part)
                held.clear()

        work = spill.stage / "_work"
        for chrom in contigs:
            for frame in _contig(chrom, pieces, rows, declared, work=work, meet=meet, gq_on_reference=gq_on_reference, block_grade=block_grade, force=force, counts=counts):
                patterns.append(_pattern_plan(frame.lazy(), groups).collect())
                if held and sum(f.height for f in held) + frame.height > SPILL_PART_ROWS:
                    flush()
                held.append(frame)
                # A window at the bound is a part of its own: written now, not held while the next is read.
                if frame.height >= SPILL_PART_ROWS:
                    flush()
            # A contig's windows' patterns are one frame from here: the counts are sums, so merging early changes nothing.
            patterns = [_merge_patterns(patterns)] if patterns else []
        flush()
        if not parts:
            part = spill.stage / "rows-00000.parquet"
            pl.DataFrame(schema=READINGS).write_parquet(part)
            parts.append(part)
        warnings += counts.warnings(ids, meet)
        pairs = counts.pairs(ids)
        alike = _alike(pairs)
        for a, b, both in alike:
            warnings.append(
                f"facets {a} and {b} state the same {both} allele(s) with the same copies at each: one run read twice (a gVCF and its VCF) or one "
                "callset in two files? Each is a slot of every pattern, and consensus weighs them as independent evidence"
            )
        generation = spill.key(parts, {"facets": ids, "options": options})
        done = spill.find(generation) or spill.commit(generation, {"rows": parts}, warnings)
    facets = facets.with_columns(
        pl.col("facet_id").map_elements(lambda f: sorted({b if a == f else a for a, b, _ in alike if f in (a, b)}), return_dtype=pl.List(pl.String)).alias("reads_alike")
    ) if alike else facets
    for line in warnings:
        logger.warning("readings: %s", line)
    return Readings(
        rows=pl.scan_parquet(done.files("rows")),
        facets=facets.select(READING_FACETS.names()).cast(dict(READING_FACETS)),
        summary=_merge_patterns(patterns),
        groups=groups,
        pairs=pairs,
        warnings=tuple(warnings),
    )


def _facet_frame(rows: list[dict]) -> pl.DataFrame:
    return pl.DataFrame(
        [{"slot": i, **{name: row[name] for name in _GROUPABLE}, "reads_alike": []} for i, row in enumerate(rows)],
        schema=READING_FACETS,
    )


class _Counts:
    """What the per-window passes add up (`_window`): per facet, alleles stated with and without a VRS id, readings
    of a `ref` block at GQ 0, duplicate rows and part-span readings; per pair, `READING_PAIRS`' counts."""

    def __init__(self, n: int) -> None:
        self.n = n
        self.with_vid: Counter[int] = Counter()
        self.without_vid: Counter[int] = Counter()
        self.gq0: Counter[int] = Counter()
        self.duplicates: Counter[str] = Counter()
        self.part_spans: Counter[str] = Counter()
        self.pair: Counter[tuple[int, int, str]] = Counter()

    def warnings(self, ids: list[str], meet: str) -> list[str]:
        lines = []
        for facet, count in sorted(self.duplicates.items()):
            if count:
                lines.append(f"facet {facet}: {count} allele(s) stated by several rows; the first row in file order was read")
        for facet, count in sorted(self.part_spans.items()):
            if count:
                lines.append(
                    f"facet {facet}: {count} deletion or MNV allele(s) lie in a ref block over part of their REF span only; read no_call_block or unknown"
                )
        if meet == "vrs":
            unminted = [ids[i] for i in range(self.n) if self.without_vid[i] and not self.with_vid[i]]
            if len(unminted) == self.n:
                lines.append("no facet carries VRS ids: indels meet by spelling only; run mint_vrs_ids to meet them by identity")
            for i in range(self.n):
                if self.with_vid[i] and self.without_vid[i]:
                    lines.append(f"facet {ids[i]}: {self.without_vid[i]} stated allele(s) carry no VRS id (withheld by mint_vrs_ids); they meet the others by spelling")
        for i in range(self.n):
            if self.gq0[i]:
                lines.append(
                    f"facet {ids[i]}: {self.gq0[i]} allele(s) read as reference from a ref block of GQ 0 (a stated zero confidence; block_gq says which), "
                    "counted as reference in every pattern"
                )
        return lines

    def pairs(self, ids: list[str]) -> pl.DataFrame:
        names = ("both_state", "only_a", "only_b", "same_copies", "copies_differ")
        out = [
            {"a_facet_id": ids[i], "b_facet_id": ids[j], **{name: self.pair[(i, j, name)] for name in names}}
            for i in range(self.n)
            for j in range(i + 1, self.n)
        ]
        return pl.DataFrame(out, schema=READING_PAIRS)


def _alike(pairs: pl.DataFrame) -> list[tuple[str, str, int]]:
    """Pairs that state the same alleles, every one with the same copies."""
    same = pairs.filter((pl.col("both_state") > 0) & (pl.col("only_a") == 0) & (pl.col("only_b") == 0) & (pl.col("copies_differ") == 0))
    return [(row["a_facet_id"], row["b_facet_id"], row["both_state"]) for row in same.iter_rows(named=True)]


_GENOTYPED = (ReadingKind.STATED.value, ReadingKind.SITE.value)
_OTHER_ROWS = (ReadingKind.SEVERAL_ROWS.value, ReadingKind.OTHER_SPAN.value, ReadingKind.REF_UNSTATED.value)


def _contig(chrom: str, pieces: list[Loaded], rows: list[dict], declared: dict[str, set[str]], *, work: Path, meet: str, gq_on_reference: bool,
            block_grade: BlockGrade, force: bool, counts: _Counts) -> Iterator[pl.DataFrame]:  # fmt: skip
    """`READINGS` for one contig, a window of positions at a time, in canonical order (RM385); adds to `counts`.

    Each facet's rows on the contig are graded once (`consensus._evidence`) and written, with its blocks there, to a
    working copy under `work`, removed when the contig is done. `_windows` cuts the contig where nothing a window
    reads crosses the cut, so each window's frame is the whole contig's frame over the window's positions: its
    alleles are the contig's alleles there, spelled and keyed alike, and its sites' order is theirs. A window reads
    its facets' rows that start inside it and their blocks that overlap it. The frames, one after another, are
    the whole contig's frame row for row; a window in which no facet states an allele gives none."""
    work.mkdir(parents=True, exist_ok=True)
    try:
        evidence = []
        for slot, piece in enumerate(pieces):
            path = work / f"evidence-{slot:03d}.parquet"
            # `_row`, the facet's file order on the contig, is numbered here, before any window, so ties read alike.
            _evidence(piece, chrom, gq_on_reference, vrs=True).write_parquet(path, row_group_size=_WORK_ROW_GROUP)
            evidence.append(path)
        blocks = [work / f"blocks-{slot:03d}.parquet" for slot in range(len(pieces))]
        sink_parquets([(piece.blocks.filter(pl.col("chrom") == chrom).select(list(_BLOCK_COLUMNS)), path, _WORK_ROW_GROUP) for piece, path in zip(pieces, blocks)])
        for start, end in _windows(evidence, len(pieces)):
            inside = pl.col("pos") >= start if end is None else pl.col("pos").is_between(start, end)
            frames = [pl.scan_parquet(path).filter(inside).collect() for path in evidence]
            windowed = [piece.model_copy(update={"blocks": pl.scan_parquet(path).filter(_blocks_in(start, end))}) for piece, path in zip(pieces, blocks)]
            frame = _window(chrom, frames, windowed, rows, declared, meet=meet, gq_on_reference=gq_on_reference, block_grade=block_grade, force=force, counts=counts)
            if frame is not None:
                yield frame
    finally:
        if work.exists():
            shutil.rmtree(work)


def _blocks_in(start: int, end: int | None) -> pl.Expr:
    """The blocks a window `start..end` reads: every block overlapping it, one that starts before it included,
    since a block is read at each position and each base of a REF span it covers."""
    reaches = pl.coalesce("end_pos", "pos") >= start
    return reaches if end is None else reaches & (pl.col("pos") <= end)


def _windows(evidence: list[Path], facets: int) -> list[tuple[int, int | None]]:
    """The windows `_contig` reads a contig in: `(start, end)`, 1-based and closed, the last open (`end` None),
    tiling the contig from position 0 in order.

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


def _window(chrom: str, evidence: list[pl.DataFrame], pieces: list[Loaded], rows: list[dict], declared: dict[str, set[str]], *, meet: str,
            gq_on_reference: bool, block_grade: BlockGrade, force: bool, counts: _Counts) -> pl.DataFrame | None:  # fmt: skip
    """`READINGS` for one window of a contig (`_contig`), from each facet's graded rows there (`evidence`) and its
    blocks over it (`pieces`' `blocks`), or None where no facet states an allele in it; adds to `counts`."""
    stated = [_stated_alleles(frame) for frame in evidence]
    for i, frame in enumerate(stated):
        counts.with_vid[i] += frame.filter(pl.col("_vid").is_not_null()).height
        counts.without_vid[i] += frame.filter(pl.col("_vid").is_null()).height
    if all(frame.is_empty() for frame in stated):
        return None
    sites, keyed = _allele_sites(stated, chrom, meet=meet)
    per_facet = []
    for slot, (piece, row, frame, own) in enumerate(zip(pieces, rows, evidence, stated)):
        reading = _readings(
            sites, frame, keyed(own), piece, row, chrom, declared[row["facet_id"]], pass_only=True, gp_as=GpReading.CALL, force=force,
            duplicates=counts.duplicates, part_spans=counts.part_spans, block_grade=block_grade, detail=True,
        )  # fmt: skip
        per_facet.append(reading.with_columns(pl.lit(slot, dtype=pl.UInt32).alias("_slot"), pl.lit(row["facet_id"]).alias("facet_id")))
    long = pl.concat(per_facet).drop("_vid").join(sites.select("_site", "chrom", "pos", "_ref_key", "alt", "variant_class", "_vid"), on="_site", how="left")
    long = long.with_columns(pl.coalesce("_fref", "_ref_key").alias("_rref"), pl.coalesce("_falt", "alt").alias("_ralt"))
    long, (held, null, unread, ploidy) = _read_genotype(long, "_gt", "_rref", "_ralt", "x")
    widest = long.select(pl.col("_gt").list.len().max()).item() or 0
    refs = pl.sum_horizontal(
        [(pl.col("_gt").list.get(i, null_on_oob=True).str.to_uppercase() == pl.col("_rref")).fill_null(False).cast(pl.Int32) for i in range(widest)]
    ) if widest else pl.lit(0)  # fmt: skip
    c, n, u, p = (pl.col(name) for name in (held, null, unread, ploidy))
    kind = (
        pl.when(pl.col("_part") == "stated").then(pl.lit(ReadingKind.STATED.value))
        .when((pl.col("_part") == "site") & pl.col("_reading").is_in(["site", "derived", "filtered", "no_call"])).then(pl.lit(ReadingKind.SITE.value))
        .otherwise(pl.col("_reading"))
    )  # fmt: skip
    genotype_state = (
        pl.when(c > 0).then(pl.lit(ReadingState.CARRIES.value))
        .when(u > 0).then(pl.lit(ReadingState.UNREADABLE.value))
        .when((n > 0) | (p == 0)).then(pl.lit(ReadingState.NO_CALL.value))
        .when(refs == p).then(pl.lit(ReadingState.REFERENCE.value))
        .otherwise(pl.lit(ReadingState.OTHER.value))
    )  # fmt: skip
    k = pl.col("reading")
    state = (
        pl.when(k.is_in(list(_GENOTYPED))).then(pl.when(~_passes(pl.col("_filters"))).then(pl.lit(ReadingState.FILTERED.value)).otherwise(genotype_state))
        .when(k.is_in([ReadingKind.REF_BLOCK.value, ReadingKind.ABSENCE.value])).then(pl.lit(ReadingState.REFERENCE.value))
        .when(k == ReadingKind.NO_CALL_BLOCK.value).then(pl.lit(ReadingState.NO_CALL.value))
        .when(k == ReadingKind.COVERED.value).then(pl.col("_cover_state"))
        .when(k.is_in(list(_OTHER_ROWS))).then(pl.lit(ReadingState.OTHER.value))
        .otherwise(pl.lit(ReadingState.NOT_LOOKED.value))
    )  # fmt: skip
    spread, P = pl.col("_spread"), pl.col("_ploidy").cast(pl.Float64)
    probabilities = (
        pl.when(pl.col("_q0").is_not_null() & pl.col("_q2").is_null()).then(pl.concat_list("_q0", "_q1"))
        .when(pl.col("_q0").is_not_null()).then(pl.concat_list("_q0", "_q1", "_q2"))
        .when(spread.is_not_null() & (pl.col("_ploidy") == 1)).then(pl.concat_list(1.0 - spread, spread))
        .when(spread.is_not_null() & (pl.col("_ploidy") == 2)).then(pl.concat_list(1.0 - spread, spread / P, spread / P))
    )  # fmt: skip
    genotyped = k.is_in(list(_GENOTYPED)) & pl.col("_gt").is_not_null()
    out = (
        long.with_columns(kind.alias("reading"))
        .with_columns(
            state.alias("state"),
            pl.when(genotyped & (n == 0) & (u == 0) & (p > 0)).then(c).alias("copies"),
            pl.when(genotyped & (p > 0)).then(p).otherwise(pl.when(~genotyped).then(pl.col("_ploidy"))).alias("ploidy"),
            probabilities.alias("copy_probabilities"),
            # `consensus` reads a derived row as `derived` (RM355), whichever part answered; a filtered one as filtered.
            pl.when(k.is_in(list(_GENOTYPED))).then(pl.col("_derived_row").fill_null(False)).alias("derived"),
        )
        .sort("_site", "_slot")
    )
    for slot, count in out.filter((pl.col("reading") == ReadingKind.REF_BLOCK.value) & (pl.col("_bgq") == 0)).group_by("_slot").len().iter_rows():
        counts.gq0[slot] += count
    _count_pairs(out, counts)
    return out.select(
        "chrom", pl.col("pos"), pl.col("_ref_key").alias("ref"), "alt", "variant_class", pl.col("_vid").alias("vrs_allele_id"),
        "facet_id", "state", "reading", pl.col("_fpos").alias("facet_pos"), pl.col("_fref").alias("facet_ref"), pl.col("_falt").alias("facet_alt"),
        pl.col("_gt").alias("gt_alleles"), "copies", "ploidy", pl.col("_filters").alias("filters"), pl.col("_basis").alias("grade_basis"),
        pl.col("_conf").alias("confidence"), "copy_probabilities", pl.col("_bgq").alias("block_gq"), "derived",
    ).cast(dict(READINGS))  # fmt: skip


def _count_pairs(out: pl.DataFrame, counts: _Counts) -> None:
    """Add one window's `READING_PAIRS` counts: each facet's column of alleles (one row per allele per
    facet, sorted by allele then facet), compared pair by pair."""
    stated = (pl.col("reading") == ReadingKind.STATED.value)
    columns = {}
    for slot in range(counts.n):
        own = out.filter(pl.col("_slot") == slot)
        columns[f"s{slot}"] = own.select(stated)["reading"]
        columns[f"c{slot}"] = own["copies"]
    wide = pl.DataFrame(columns)
    exprs = []
    for i in range(counts.n):
        for j in range(i + 1, counts.n):
            si, sj, ci, cj = pl.col(f"s{i}"), pl.col(f"s{j}"), pl.col(f"c{i}"), pl.col(f"c{j}")
            both = si & sj
            same = both & ci.eq_missing(cj)
            exprs += [
                both.sum().alias(f"{i}|{j}|both_state"), (si & ~sj).sum().alias(f"{i}|{j}|only_a"), (~si & sj).sum().alias(f"{i}|{j}|only_b"),
                same.sum().alias(f"{i}|{j}|same_copies"), (both & ~same).sum().alias(f"{i}|{j}|copies_differ"),
            ]  # fmt: skip
    if not exprs:
        return
    for name, value in wide.select(exprs).row(0, named=True).items():
        i, j, what = name.split("|")
        counts.pair[(int(i), int(j), what)] += int(value)


def reading_groups(source: Readings | pl.DataFrame, by: Sequence[str] = SUMMARY_BY) -> pl.DataFrame:
    """The groups a pattern's entries stand for: the facets (`READING_FACETS`, or a `Readings`' own)
    grouped by the `by` columns (any of `facet_id`, `caller`, `caller_version`, `stated_library`,
    `stated_aligner`, `stated_route`), one row per group in order of its values, nulls last, with
    `group` (its index in a pattern) and its `facet_ids`. A null, not stated, is a value of its own."""
    facets = source.facets if isinstance(source, Readings) else source
    by = list(by)
    unknown = [name for name in by if name not in _GROUPABLE]
    if not by or unknown:
        raise ValueError(f"by names one or more of {', '.join(_GROUPABLE)}; not {', '.join(unknown) or 'nothing'}")
    return (
        facets.group_by(by)
        .agg(pl.col("facet_id").sort().alias("facet_ids"))
        .sort(by, nulls_last=True)
        .with_row_index("group")
        .with_columns(pl.col("group").cast(pl.UInt32))
    )


def _pattern_plan(rows: pl.LazyFrame, groups: pl.DataFrame) -> pl.LazyFrame:
    """Alleles per (class, pattern) over `rows`, by `groups`. Streams: per row one indicator per group and
    state, summed per allele, so no aggregation sorts or holds a list (polars 1.44 runs those in memory)."""
    states = [state.value for state in ReadingState]
    members = [list(ids) for ids in groups["facet_ids"].to_list()]
    indicators = [
        (pl.col("facet_id").is_in(ids) & (pl.col("state") == state)).cast(pl.UInt32).alias(f"_n{g}_{s}")
        for g, ids in enumerate(members)
        for s, state in enumerate(states)
    ]
    sums = [pl.col(f"_n{g}_{s}").sum() for g in range(len(members)) for s in range(len(states))]
    cells = [
        pl.concat_str(
            [pl.when(pl.col(f"_n{g}_{s}") > 0).then(pl.format(f"{state}={{}}", pl.col(f"_n{g}_{s}"))) for s, state in enumerate(states)],
            separator=",", ignore_nulls=True,
        )
        for g in range(len(members))
    ]  # fmt: skip
    return (
        rows.select("chrom", "pos", "ref", "alt", "variant_class", "facet_id", "state")
        .with_columns(indicators)
        .group_by("chrom", "pos", "ref", "alt", "variant_class")
        .agg(sums)
        .select("variant_class", pl.concat_list(cells).alias("pattern"))
        .group_by("variant_class", "pattern")
        .agg(pl.len().cast(pl.UInt64).alias("alleles"))
    )


def _merge_patterns(parts: list[pl.DataFrame]) -> pl.DataFrame:
    if not parts:
        return pl.DataFrame(schema=READING_PATTERNS)
    merged = pl.concat(parts).group_by("variant_class", "pattern").agg(pl.col("alleles").sum())
    return (
        merged.with_columns(pl.col("pattern").list.join("|").alias("_text"))
        .sort(["variant_class", "alleles", "_text"], descending=[False, True, False])
        .select(READING_PATTERNS.names())
        .cast(dict(READING_PATTERNS))
    )


def summarize_readings(source: Readings, by: Sequence[str] = SUMMARY_BY) -> pl.DataFrame:
    """Alleles per agreement pattern over `source.rows`, by facets grouped as `reading_groups(source, by)`
    (`READING_PATTERNS`). Read from the spill in Polars' streaming engine. `by=("facet_id",)` gives each
    facet a slot of its own: the exact pattern. To count by another state, replace `source.rows` first
    (`source.model_copy(update={"rows": ...})`); every allele must keep a row per facet."""
    groups = reading_groups(source, by)
    return _merge_patterns([_pattern_plan(source.rows, groups).collect(engine="streaming")])
