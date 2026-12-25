"""Coverage as a facet: what was callable, read from depth summaries or computed over alignments (RM278).

A coverage facet says how deep the reads were, interval by interval. It is evidence for absence: a
whole-genome callset that wrote no variant at a position the reads covered well says more than one
that wrote none where no read landed. It is read two ways:

- **`read_coverage(path)`** reads what a depth tool already wrote: mosdepth's `.per-base.bed.gz`,
  `.regions.bed.gz`, `.quantized.bed.gz`, `.thresholds.bed.gz` and `.mosdepth.summary.txt`, and
  `samtools depth` and `samtools coverage` output. The kind is told from the content, never from the
  file name, and compression from the magic bytes. A thresholds file counts bases at or above each
  threshold per region; those counts are not depths, so they go to `Coverage.thresholds` and no depth
  column of `intervals` holds them.
- **`alignment_coverage(path)`** runs polars-bio's `depth()` over a BAM or CRAM (charter: alignment
  processing is the substrate's, used as is; just-vcf walks no CIGAR of its own) and folds its
  per-base depth into fixed windows while it streams, so the result is a few million rows for a
  human genome whatever the depth.

Both return a `Coverage`: a `CoverageFacet` (what was read and how) and `intervals`, a lazy frame in
the shape `COVERAGE_INTERVALS`. A position no interval covers is unknown, never zero: a file can be a
region cut, and `samtools depth` leaves zero-depth bases out unless asked not to. The one source whose
silence is measured zero is polars-bio's depth over a BAM, whose header names every contig; its
windows tile those contigs with the zeros filled in.

`callable_sites` and `callable_at` turn a coverage facet into evidence per position: `True` when the
interval's depth bounds show at least `min_depth` reads at every base of it, `False` when they show
fewer at every base, `None` with a reason otherwise. A mean over an interval bounds no single base, so
a regions file or a contig summary answers `None` for every position: what was callable cannot be
read from an average.

polars-bio 0.36's `depth()` writes its depth as Int16 by a wrapping cast from a 32-bit count, so a
base deeper than 32,767 reads comes out negative (and one deeper than 65,535 as a small positive
number, which cannot be told apart). Negative depths are left out of every window, counted in
`unreadable_bases` and in a warning. Its accumulator holds a 32-bit array the length of every contig
it touched for the whole file before it emits anything, about 4 bytes per base of the genome, so the
peak is bounded by the genome, not by a window: 13.3 GB on a 27 GB GRCh38 BAM (docs/ROADMAP.md
RM278). `depth()` takes no region and drops pushed-down filters, so a smaller bound cannot be set
from here. Its run-length block mode is not used: it builds every contig's batches before emitting
the first, so its peak also grows with the reads, and it drops the depth of a contig whose reads
reach its last base.
"""

import gzip
import hashlib
import io
import json
import logging
import re
from collections import Counter
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from enum import Enum
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path

import polars as pl
import polars_bio as pb
from pydantic import BaseModel, ConfigDict

from just_vcf import cache
from just_vcf.assembly import infer_assembly
from just_vcf.cache import cache_dir
from just_vcf.schema import CONTIG_RANK, AssemblyLabelBasis, canonical_chrom, canonical_chrom_expr, past_autosomes_warning

logger = logging.getLogger(__name__)

COVERAGE_VERSION = 3
"""Bumped when the same input would give different intervals; part of every `facet_id` and of the
cache key of `alignment_coverage`'s spill. 2: rows of another width read as their leading fields or with
nulls (RM289), an empty quantized label counted unbounded (RM291), quotes read as text (RM293), a BOM and
a block of blank lines counted as the read sees them (audit 17). 3: contigs 23 to 26 kept as named, not
read as PLINK's X, Y, XY and MT (RM357): a spill keyed by the header alone holds the old names."""

POLARS_BIO_VERSION = version("polars-bio")
"""The polars-bio whose `depth()` computed a spill: part of its cache key and its manifest, so a
spill one release wrote is never served under another (a fix to the Int16 wrap changes the windows
without a `COVERAGE_VERSION` bump here)."""

DEFAULT_WINDOW = 1_000
"""Window size for per-base sources folded into windows: 3.1 million rows for a human genome."""

DEFAULT_FILTER_FLAG = 1796
"""Reads `alignment_coverage` leaves out: unmapped, secondary, QC-failed, duplicate. mosdepth's and
polars-bio's default, so a depth computed here and a mosdepth file read here count the same reads."""

DEFAULT_MIN_MAPPING_QUALITY = 0
"""mosdepth's and polars-bio's default: every mapping quality counts."""

COVERAGE_INTERVALS: dict[str, pl.DataType] = {
    "chrom": pl.String(),
    "pos": pl.UInt32(),
    "end_pos": pl.UInt32(),
    "depth_mean": pl.Float32(),
    "depth_min": pl.UInt32(),
    "depth_max": pl.UInt32(),
    "bases": pl.UInt32(),
    "label": pl.String(),
}
"""The `intervals` frame of a `Coverage`. `pos` and `end_pos` are 1-based and inclusive, as in
`calls` and `blocks`; `chrom` is canonical (Decision 7).

- `depth_mean`: mean depth over the interval's described bases; null where the source gives none (a
  quantized bin).
- `depth_min`, `depth_max`: the lowest and highest depth at any described base. Null where the source
  does not bound them (a regions mean); `depth_max` is also null for an open-ended bin (`4:inf`).
- `bases`: how many of the interval's bases the source described. Fewer than the interval's length
  means a window only partly described (a `samtools depth` file without zero rows, a wrapped depth
  left out), and its bounds then speak only for the described bases.
- `label`: a quantized bin's or a named region's label, verbatim; null otherwise.
"""

COVERAGE_THRESHOLDS: dict[str, pl.DataType] = {
    "chrom": pl.String(),
    "pos": pl.UInt32(),
    "end_pos": pl.UInt32(),
    "label": pl.String(),
    "threshold": pl.UInt32(),
    "bases_at_or_above": pl.UInt32(),
}
"""The `thresholds` frame of a thresholds facet (mosdepth `--thresholds`): one row per region and
threshold, sorted by contig rank, `pos`, `end_pos`, then `threshold`. `pos`, `end_pos` and `label` are
the region's, as in `intervals`. `bases_at_or_above` is how many of the region's bases mosdepth counted
at a depth of `threshold` or more: a count of bases, never a depth, so nothing reading depth reads it.
"""


class CoverageFormat(str, Enum):
    """What a coverage facet was read from. Told by shape, so a name covers every tool writing it."""

    PER_BASE_BED = "per_base_bed"
    """BED4 runs of one depth: mosdepth `.per-base.bed.gz`, bedtools `genomecov -bg`."""
    REGIONS_BED = "regions_bed"
    """BED4 or BED5 with a mean depth last: mosdepth `.regions.bed.gz` (`--by`)."""
    QUANTIZED_BED = "quantized_bed"
    """BED4 runs of a depth bin: mosdepth `.quantized.bed.gz` (`--quantize`)."""
    THRESHOLDS_BED = "thresholds_bed"
    """A BED of regions with one count of bases per depth threshold, under a `#chrom start end region
    1X 10X ...` header: mosdepth `.thresholds.bed.gz` (`--thresholds`, which needs `--by`)."""
    MOSDEPTH_SUMMARY = "mosdepth_summary"
    """mosdepth `.mosdepth.summary.txt`: length, bases, mean, min and max per contig."""
    SAMTOOLS_DEPTH = "samtools_depth"
    """`samtools depth` of one alignment file: contig, 1-based position, depth."""
    SAMTOOLS_COVERAGE = "samtools_coverage"
    """`samtools coverage`: one row per contig or region, with its mean depth."""
    ALIGNMENT_DEPTH = "alignment_depth"
    """polars-bio `depth()` over a BAM or CRAM, folded into windows here."""


class Resolution(str, Enum):
    """What one interval states about the bases inside it."""

    BASE = "base"
    """Every interval has one depth, exact at each of its bases."""
    WINDOW = "window"
    """Fixed windows with the mean, min and max over each, folded here from per-base depth."""
    BIN = "bin"
    """Runs whose depth falls in one bin: bounds, no mean."""
    REGION = "region"
    """A mean over each interval, no bounds; mosdepth's summary adds the bounds per contig."""
    THRESHOLDS = "thresholds"
    """Regions with the count of their bases at or above each depth threshold (`Coverage.thresholds`):
    no mean and no bound in `intervals`."""


class CoverageFacet(BaseModel):
    """What a coverage facet was read from and how. just-vcf's own shape (charter 2)."""

    model_config = ConfigDict(frozen=True)

    facet_id: str
    """Deterministic: the source's digest (for an indexed alignment file, its header, index and size),
    the format, the options and `COVERAGE_VERSION`."""
    format_id: CoverageFormat
    source_path: str
    """A label, not identity."""
    source_sha256: str | None
    """The source bytes' sha256. Null for an indexed alignment file: hashing tens of gigabytes to name
    what `depth()` read would double the cost, and `facet_id` uses its header, index and size instead.
    An alignment file with no index is hashed: its header and size alone do not tell two files apart."""
    assembly_label: str | None
    assembly_label_basis: AssemblyLabelBasis | None
    """`stated` when the caller passed it, `inferred` from contig lengths (an alignment header,
    mosdepth's summary). Null when nothing says."""
    contig_lengths: list[dict] | None
    """`{source, chrom, length}` per contig, where the source states lengths; else null."""
    resolution: Resolution
    window: int | None
    """The window size where intervals were folded into windows here."""
    options: dict[str, int]
    """The depth options `alignment_coverage` ran with (`filter_flag`, `min_mapping_quality`); empty
    for a file, whose options the file does not record."""
    zero_filled: bool
    """True when a base inside a listed contig and outside every source interval was measured as
    zero depth and is written so (alignment depth). False: such a base is unknown."""
    dropped_fields: list[str]
    """Source columns no interval column carries (`samtools coverage`'s `numreads`, …)."""
    warnings: list[str]
    subject: str | None = None
    """The caller's label for the person whose reads these are (`subject=`), as `load` writes
    `facets.subject` (RM273): supplied, never inferred. Not identity: `facet_id` does not digest it, and
    `alignment_coverage`'s cache spill does not key on it. `Person.of(..., coverage=...)` groups by it."""
    thresholds: list[int] | None = None
    """A thresholds facet's depth thresholds, ascending, as its header names them (`1X` is 1); null for
    every other resolution."""
    quantize: list[int | None] | None = None
    """The bin edges a quantized facet was cut at here (`alignment_coverage(quantize=...)`), None as
    the open top. Null for a file, which does not record its bins, and for every other resolution."""


class Coverage(BaseModel):
    """A coverage facet and its intervals (`COVERAGE_INTERVALS`), sorted by contig rank and `pos`.

    `thresholds` (`COVERAGE_THRESHOLDS`) holds a thresholds facet's counts per region and threshold;
    null for every other resolution. `quantized` is the quantized facet `alignment_coverage(quantize=...)`
    computed from the same depth pass as these windows; null otherwise."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    facet: CoverageFacet
    intervals: pl.LazyFrame
    thresholds: pl.LazyFrame | None = None
    quantized: "Coverage | None" = None


class UnsupportedCoverageError(ValueError):
    """The file is not a coverage output this module reads, or reading it would mean guessing.

    The message names the kind of input, never its path: a path is a label and can carry a person's
    name (as `DamagedBgzfError`)."""


# --- Reading depth tools' outputs --------------------------------------------------------------

_CHUNK_BYTES = 64 << 20

_RAGGED: dict[str, str] = {"extra_columns": "ignore", "missing_columns": "insert"} if int(pl.__version__.split(".", 1)[0]) >= 2 else {}
"""What makes a headerless `read_csv` given a `schema` take a first row wider or narrower than it, on the
installed polars: polars 2.x checks the schema against the first row and refuses either without these,
polars 1.x has neither option and takes both (RM289). `truncate_ragged_lines` covers every later row on
both. `atlas.read_bed` passes them too (RM292). Drop the gate, and pass these always, once the floor is polars 2."""

_MOSDEPTH_SUMMARY_HEADER = ["chrom", "length", "bases", "mean", "min", "max"]
_SAMTOOLS_COVERAGE_HEADER = ["#rname", "startpos", "endpos", "numreads", "covbases", "coverage", "meandepth", "meanbaseq", "meanmapq"]
_BIN_LABEL = re.compile(r"^(\d+):(\d+|inf)$")
_THRESHOLDS_HEADER = "#chrom\tstart\tend\tregion"
"""The start of the header mosdepth writes on a thresholds file (`write_header` in mosdepth.nim), one
`<n>X` column per threshold after it."""
_THRESHOLD_COLUMN = re.compile(r"^(\d+)X$")


def read_coverage(
    path: Path | str,
    *,
    window: int | None = DEFAULT_WINDOW,
    assembly_label: str | None = None,
    kind: CoverageFormat | None = None,
    subject: str | None = None,
) -> Coverage:
    """Read a depth tool's output into a coverage facet (module docstring for the formats).

    `window` folds per-base sources (`per_base_bed`, `samtools_depth`) into fixed windows while they
    stream, so a whole genome's runs never sit in memory; None keeps each source row as an interval,
    read whole, for small or targeted files. The other formats keep their own intervals.
    `assembly_label` states the build where the file cannot (no format but mosdepth's summary gives
    contig lengths); a stated label disagreeing with the lengths is kept, with a warning.
    `kind` states the format where the content cannot tell it (a headerless three-column file whose
    rows read as intervals is refused without it).
    `subject` is the caller's label for the person the reads are of (`CoverageFacet.subject`).
    """
    path = Path(path)
    _check_subject(subject)
    if window is not None and window < 1:
        raise ValueError("window must be a positive number of bases, or None")
    if kind is CoverageFormat.ALIGNMENT_DEPTH:
        raise ValueError("alignment depth is computed by alignment_coverage, not read from a file")
    lines = _head_lines(path)
    kind = kind or _coverage_kind(lines)
    sha256 = _sha256(path)
    warnings: list[str] = []
    dropped: list[str] = []
    lengths: list[dict] | None = None
    counts: pl.DataFrame | None = None
    thresholds: list[int] | None = None
    widths = _RowWidths()
    folded = window if kind in (CoverageFormat.PER_BASE_BED, CoverageFormat.SAMTOOLS_DEPTH) else None

    if kind is CoverageFormat.MOSDEPTH_SUMMARY:
        intervals, lengths, skipped = _read_summary(path, widths)
        if skipped:
            warnings.append(f"{skipped:,} summary row(s) for the total or for --by regions carry no interval and were left out")
        resolution = Resolution.REGION
    elif kind is CoverageFormat.SAMTOOLS_COVERAGE:
        intervals = _read_samtools_coverage(path, widths)
        dropped = ["numreads", "covbases", "coverage", "meanbaseq", "meanmapq"]
        resolution = Resolution.REGION
    elif kind is CoverageFormat.REGIONS_BED:
        intervals = _read_regions(path, widths, named=len(lines[0].split("\t")) >= 5)
        resolution = Resolution.REGION
    elif kind is CoverageFormat.QUANTIZED_BED:
        intervals, unbounded = _read_quantized(path, widths)
        if unbounded:
            warnings.append(f"{unbounded:,} quantized interval(s) carry a bin label that names no depth range (a renamed bin); their depth is unknown")
        resolution = Resolution.BIN
    elif kind is CoverageFormat.THRESHOLDS_BED:
        intervals, counts, thresholds = _read_thresholds(path, lines[0], widths)
        resolution = Resolution.THRESHOLDS
    elif folded is not None:
        partial = _fold_chunks(_depth_chunks(path, kind, widths), folded)
        intervals = _finish_windows(partial, folded, lengths=None, zero_filled=False)
        resolution = Resolution.WINDOW
    else:
        intervals = _read_runs(path, kind, widths)
        resolution = Resolution.BASE

    warnings += _width_warnings(widths, kind)
    # A coverage file names its contigs as its alignments did: a contig 23 stays 23 (RM357).
    named = [entry["chrom"] for entry in lengths] if lengths is not None else intervals.select(canonical_chrom_expr("chrom").unique())["chrom"].drop_nulls().to_list()
    if (past := past_autosomes_warning(named)) is not None:
        warnings.append(past)

    label, basis, label_warnings = _assembly(assembly_label, lengths)
    warnings += label_warnings
    for line in warnings:
        logger.warning("%s: %s", kind.value, line)
    options: dict[str, int] = {}
    facet = CoverageFacet(
        facet_id=_facet_id({"sha256": sha256, "format": kind.value, "window": folded, "assembly_label": assembly_label}),
        format_id=kind,
        source_path=str(path),
        source_sha256=sha256,
        assembly_label=label,
        assembly_label_basis=basis,
        contig_lengths=lengths,
        resolution=resolution,
        window=folded,
        options=options,
        zero_filled=False,
        dropped_fields=dropped,
        warnings=warnings,
        subject=subject,
        thresholds=thresholds,
    )
    return Coverage(
        facet=facet,
        intervals=_ordered(intervals).lazy(),
        # A region's thresholds stay together, regions sharing coordinates in the file's order.
        thresholds=None if counts is None else _ordered(counts, COVERAGE_THRESHOLDS, ("region_row", "threshold")).lazy(),
    )


def _check_subject(subject: str | None) -> None:
    """`load`'s rule for the label: a non-empty one, or None."""
    if subject is not None and not subject.strip():
        raise ValueError("subject must be a non-empty label, or None for no subject")


def _open_text(path: Path) -> io.BufferedIOBase:
    """The file's bytes, decompressed when the magic bytes say gzip (BGZF included)."""
    with path.open("rb") as handle:
        magic = handle.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else path.open("rb")  # type: ignore[return-value]


def _head_lines(path: Path, count: int = 50) -> list[str]:
    """The file's first `count` non-empty lines, decompressed, for `_coverage_kind` and the header a
    thresholds read takes its thresholds from. A UTF-8 BOM opening the text is dropped, as the reads drop
    it (`read_csv`, `_field_counts`), so a `#` comment or a header line is one here too (RM297)."""
    lines: list[str] = []
    with _open_text(path) as handle:
        for number, raw in enumerate(handle):
            if number == 0:
                raw = raw.removeprefix(b"\xef\xbb\xbf")
            text = raw.decode("utf-8", errors="replace").rstrip("\r\n")
            if text:
                lines.append(text)
            if len(lines) >= count:
                break
    if not lines:
        raise UnsupportedCoverageError("the coverage input is an empty file")
    return lines


def _is_int(value: str) -> bool:
    return value.isdigit()


def _is_number(value: str) -> bool:
    try:
        float(value)
    except ValueError:
        return False
    return True


def _coverage_kind(lines: list[str]) -> CoverageFormat:
    """Which coverage output `lines` (the file's first non-empty lines) come from."""
    first = lines[0].split("\t")
    if first == _MOSDEPTH_SUMMARY_HEADER:
        return CoverageFormat.MOSDEPTH_SUMMARY
    if first == _SAMTOOLS_COVERAGE_HEADER:
        return CoverageFormat.SAMTOOLS_COVERAGE
    body = [line.split("\t") for line in lines if not line.startswith("#")]
    if not body:
        raise UnsupportedCoverageError("no data rows in the first lines")
    widths = {len(fields) for fields in body}
    if len(widths) != 1:
        raise UnsupportedCoverageError(f"rows of different widths ({sorted(widths)}) in the first lines")
    width = widths.pop()
    if lines[0].startswith("#CHROM\tPOS") or (width == 3 and all(_is_int(f[1]) and _is_int(f[2]) for f in body)):
        if width != 3:
            raise UnsupportedCoverageError(
                f"samtools depth output with {width - 2} depth columns: one alignment file per facet; "
                "run samtools depth on one file, or read each column as its own file"
            )
        if not lines[0].startswith("#CHROM") and all(int(f[2]) > int(f[1]) for f in body):
            raise UnsupportedCoverageError(
                "three columns without a header whose third always exceeds the second: a BED3 of intervals "
                "or a samtools depth output, the rows cannot tell; pass kind=CoverageFormat.SAMTOOLS_DEPTH if it is one"
            )
        return CoverageFormat.SAMTOOLS_DEPTH
    if lines[0].startswith(_THRESHOLDS_HEADER):
        return CoverageFormat.THRESHOLDS_BED
    if not all(_is_int(f[1]) and _is_int(f[2]) for f in body):
        raise UnsupportedCoverageError("not a BED of depths: the second and third columns are not all positions")
    last = [f[-1] for f in body]
    if width == 4 and all(_is_int(v) for v in last):
        return CoverageFormat.PER_BASE_BED
    if width == 5 and all(_is_int(v) for v in last):
        # mosdepth writes a region's mean with decimals (`12.50`); whole numbers after a name are what a
        # thresholds file with one threshold holds once its header is gone (tabix drops it without -h).
        raise UnsupportedCoverageError(
            "five columns without a header whose last is always a whole number: a regions file of whole-number means "
            "or a mosdepth thresholds file without its header line, the rows cannot tell; pass kind=CoverageFormat.REGIONS_BED "
            "if it is the first, or keep the thresholds file's header (tabix -h)"
        )
    if width in (4, 5) and all(_is_number(v) for v in last):
        return CoverageFormat.REGIONS_BED
    if width == 4:
        return CoverageFormat.QUANTIZED_BED
    if all(_is_int(v) for f in body for v in f[4:]):
        raise UnsupportedCoverageError(
            f"a BED of {width} columns whose fifth and later are whole numbers: a mosdepth thresholds file without its "
            "header line, which names the thresholds (tabix drops it without -h)"
        )
    raise UnsupportedCoverageError(f"a BED of {width} columns whose last is not a depth")


@dataclass
class _RowWidths:
    """The rows of one file whose field count is not its format's, summed over every block read (RM291)."""

    columns: int = 0
    """The format's fields: how many names the reads were given."""
    fields: Counter[int] = field(default_factory=Counter)
    """Rows by their field count, for every count other than `columns`; a blank line holds none (0)."""


def _read_tsv(path: Path, names: list[str], dtypes: list[pl.DataType], widths: _RowWidths, *, skip_header: bool) -> pl.DataFrame:
    with _open_text(path) as handle:
        data = handle.read()
    return _read_fields(data, names, dtypes, widths, skip_header=skip_header)


def _read_fields(data: bytes, names: list[str], dtypes: list[pl.DataType], widths: _RowWidths, *, skip_header: bool) -> pl.DataFrame:
    """Tab-separated rows as their first `len(names)` fields, typed `dtypes`: a row's fields past them are
    not read, and a field a row lacks is null, whatever the width of the first row (RM289). Lines that
    start with `#` are comments, unless `skip_header` skips the first line instead. The rows of another
    width than the names' are added to `widths` (RM291), for the facet's warnings. A double quote is text, as
    it is to that count: no coverage format quotes a field, and a quote must not join tabs or lines the
    count sees apart (RM293).

    No rows at all (a header alone, comments alone) is an empty frame of the schema: polars 2.x reads it
    so, polars 1.x raises `NoDataError` for it."""
    schema = dict(zip(names, dtypes))
    try:
        frame = pl.read_csv(
            data,
            separator="\t",
            has_header=False,
            skip_rows=1 if skip_header else 0,
            comment_prefix=None if skip_header else "#",
            quote_char=None,
            schema=schema,
            truncate_ragged_lines=True,
            **_RAGGED,
        )
    except pl.exceptions.NoDataError:
        return pl.DataFrame(schema=schema)
    widths.columns = len(names)
    widths.fields.update(_field_counts(data, len(names), skip_header=skip_header))
    return frame


def _field_counts(data: bytes, columns: int, *, skip_header: bool) -> Counter[int]:
    """How many of the lines `_read_fields` reads as rows hold each field count other than `columns`, a
    blank line holding none: the same bytes split into lines by `scan_lines`, about 30 ms a 64 MB block
    against about 50 ms for the parse (polars 2.1 and 1.44, measured 2026-11-17). A blank line is a row
    of nulls to `read_csv` on both, so it is counted, under a reason of its own. A UTF-8 BOM opening `data`
    is dropped first, as `read_csv` drops it: `scan_lines` keeps it on the first line, which then is no
    `#` comment to the count where it is one to the read."""
    lines = pl.scan_lines(data.removeprefix(b"\xef\xbb\xbf"), name="line")
    lines = lines.slice(1) if skip_header else lines.filter(~pl.col("line").str.starts_with("#"))
    line = pl.col("line")
    count = pl.when((line == "") | (line == "\r")).then(0).otherwise(line.str.count_matches("\t", literal=True) + 1)
    counts = lines.select(fields=count).filter(pl.col("fields") != columns).group_by("fields").len().collect()
    return Counter(dict(counts.iter_rows()))


def _width_warnings(widths: _RowWidths, kind: CoverageFormat) -> list[str]:
    """One line per reason for the rows `_read_fields` cut or padded: past the format's fields, short of
    them, blank. In a `samtools depth` file the fields past the third are the depth columns of further
    alignment files, so that line says how many there were and that the first was read. Counts only:
    a header there names the alignment files, which can carry a person's name."""
    columns = widths.columns
    wide = {count: rows for count, rows in widths.fields.items() if count > columns}
    short = {count: rows for count, rows in widths.fields.items() if 0 < count < columns}
    blank = widths.fields.get(0, 0)
    warnings: list[str] = []
    if wide and kind is CoverageFormat.SAMTOOLS_DEPTH:
        fewest, most = min(wide) - 2, max(wide) - 2
        depths = f"{fewest}" if fewest == most else f"{fewest} to {most}"
        warnings.append(
            f"{sum(wide.values()):,} row(s) carry {depths} depth columns, one per alignment file samtools depth was given; "
            "the first was read, the others were not"
        )
    elif wide:
        warnings.append(
            f"{sum(wide.values()):,} row(s) carry more than the format's {columns} fields (up to {max(wide)}); "
            f"the fields past the first {columns} were not read"
        )
    if short:
        warnings.append(
            f"{sum(short.values()):,} row(s) carry fewer than the format's {columns} fields (as few as {min(short)}); "
            "the fields they lack read as null"
        )
    if blank:
        warnings.append(f"{blank:,} blank line(s) read as row(s) whose every field is null")
    return warnings


def _read_summary(path: Path, widths: _RowWidths) -> tuple[pl.DataFrame, list[dict], int]:
    frame = _read_tsv(path, _MOSDEPTH_SUMMARY_HEADER, [pl.String(), pl.UInt64(), pl.UInt64(), pl.Float64(), pl.UInt32(), pl.UInt32()], widths, skip_header=True)
    contigs = frame.filter((pl.col("chrom") != "total") & ~pl.col("chrom").str.ends_with("_region"))
    skipped = frame.height - contigs.height
    lengths = [{"source": row["chrom"], "chrom": canonical_chrom(row["chrom"]), "length": int(row["length"])} for row in contigs.iter_rows(named=True)]
    intervals = contigs.select(
        chrom=pl.col("chrom"),
        pos=pl.lit(1, dtype=pl.UInt32),
        end_pos=pl.col("length").cast(pl.UInt32),
        depth_mean=pl.col("mean").cast(pl.Float32),
        depth_min=pl.col("min"),
        depth_max=pl.col("max"),
        bases=pl.col("length").cast(pl.UInt32),
        label=pl.lit(None, dtype=pl.String),
    )
    return intervals, lengths, skipped


def _read_samtools_coverage(path: Path, widths: _RowWidths) -> pl.DataFrame:
    names = ["chrom", "startpos", "endpos", "numreads", "covbases", "coverage", "meandepth", "meanbaseq", "meanmapq"]
    frame = _read_tsv(path, names, [pl.String(), pl.UInt32(), pl.UInt32(), pl.UInt64(), pl.UInt64(), pl.Float64(), pl.Float64(), pl.Float64(), pl.Float64()], widths, skip_header=True)
    return frame.select(
        chrom=pl.col("chrom"),
        pos=pl.col("startpos"),
        end_pos=pl.col("endpos"),
        depth_mean=pl.col("meandepth").cast(pl.Float32),
        depth_min=pl.lit(None, dtype=pl.UInt32),
        depth_max=pl.lit(None, dtype=pl.UInt32),
        bases=(pl.col("endpos") - pl.col("startpos") + 1).cast(pl.UInt32),
        label=pl.lit(None, dtype=pl.String),
    )


def _read_regions(path: Path, widths: _RowWidths, *, named: bool) -> pl.DataFrame:
    names = ["chrom", "start", "end", "name", "mean"] if named else ["chrom", "start", "end", "mean"]
    dtypes: list[pl.DataType] = [pl.String(), pl.UInt32(), pl.UInt32(), pl.String(), pl.Float64()] if named else [pl.String(), pl.UInt32(), pl.UInt32(), pl.Float64()]
    frame = _read_tsv(path, names, dtypes, widths, skip_header=False)
    return frame.select(
        chrom=pl.col("chrom"),
        pos=(pl.col("start") + 1).cast(pl.UInt32),
        end_pos=pl.col("end"),
        depth_mean=pl.col("mean").cast(pl.Float32),
        depth_min=pl.lit(None, dtype=pl.UInt32),
        depth_max=pl.lit(None, dtype=pl.UInt32),
        bases=(pl.col("end") - pl.col("start")).cast(pl.UInt32),
        label=pl.col("name") if named else pl.lit(None, dtype=pl.String),
    )


def _read_quantized(path: Path, widths: _RowWidths) -> tuple[pl.DataFrame, int]:
    """mosdepth's bins are `lower:upper`, half-open (`0:1` is depth 0, `4:inf` four or more). The count is of
    the intervals whose label names no range, one written empty included; a row short of its label field
    (or blank) is not in it, since `widths` counts it with the short rows."""
    frame = _read_tsv(path, ["chrom", "start", "end", "label"], [pl.String(), pl.UInt32(), pl.UInt32(), pl.String()], widths, skip_header=False)
    parts = pl.col("label").str.extract_groups(_BIN_LABEL.pattern)
    out = frame.with_columns(parts.alias("bin")).select(
        chrom=pl.col("chrom"),
        pos=(pl.col("start") + 1).cast(pl.UInt32),
        end_pos=pl.col("end"),
        depth_mean=pl.lit(None, dtype=pl.Float32),
        depth_min=pl.col("bin").struct.field("1").cast(pl.UInt32),
        depth_max=pl.when(pl.col("bin").struct.field("2") != "inf").then(pl.col("bin").struct.field("2").cast(pl.UInt32, strict=False) - 1),
        bases=(pl.col("end") - pl.col("start")).cast(pl.UInt32),
        label=pl.col("label"),
    )
    short = sum(rows for count, rows in widths.fields.items() if count < widths.columns)
    return out, out["depth_min"].null_count() - short


def _read_thresholds(path: Path, header: str, widths: _RowWidths) -> tuple[pl.DataFrame, pl.DataFrame, list[int]]:
    """mosdepth's thresholds file: the regions as intervals with no depth, and the counts in long form.

    mosdepth (`write_thresholds`) writes `chrom, start, end` of each `--by` region (0-based, half-open),
    its name or `unknown` when the region has none, then per threshold the number of the region's bases
    at a depth of that threshold or more. The thresholds are sorted ascending (`threshold_args`)."""
    columns = header.split("\t")
    if not header.startswith(_THRESHOLDS_HEADER) or len(columns) < 5:
        raise UnsupportedCoverageError("a thresholds file must start with mosdepth's header line, which names the thresholds")
    matched = [_THRESHOLD_COLUMN.match(name) for name in columns[4:]]
    if not all(matched):
        raise UnsupportedCoverageError("a thresholds header whose columns after `region` are not all `<n>X` thresholds")
    thresholds = [int(m.group(1)) for m in matched if m is not None]
    if any(b <= a for a, b in pairwise(thresholds)):
        raise UnsupportedCoverageError("a thresholds header whose thresholds do not rise strictly, as mosdepth writes them")
    names = [f"t{i}" for i in range(len(thresholds))]
    frame = _read_tsv(
        path, ["chrom", "start", "end", "region", *names], [pl.String(), pl.UInt32(), pl.UInt32(), pl.String(), *[pl.UInt32()] * len(names)], widths, skip_header=True
    )
    length = pl.col("end").cast(pl.Int64) - pl.col("start").cast(pl.Int64)
    over = frame.filter(pl.any_horizontal([pl.col(n).cast(pl.Int64) > length for n in names]) | (length <= 0)).height
    rising = frame.filter(pl.any_horizontal([pl.col(b) > pl.col(a) for a, b in pairwise(names)])).height if len(names) > 1 else 0
    if over or rising:
        raise UnsupportedCoverageError(
            f"a thresholds file with {over:,} row(s) counting more bases than their region holds (or an empty region) and "
            f"{rising:,} counting more bases at a higher threshold than at a lower one: not what mosdepth writes"
        )
    intervals = frame.select(
        chrom=pl.col("chrom"),
        pos=(pl.col("start") + 1).cast(pl.UInt32),
        end_pos=pl.col("end"),
        depth_mean=pl.lit(None, dtype=pl.Float32),
        depth_min=pl.lit(None, dtype=pl.UInt32),
        depth_max=pl.lit(None, dtype=pl.UInt32),
        bases=(pl.col("end") - pl.col("start")).cast(pl.UInt32),
        label=pl.col("region"),
    )
    counts = pl.concat(
        [
            frame.select(
                chrom=pl.col("chrom"),
                pos=(pl.col("start") + 1).cast(pl.UInt32),
                end_pos=pl.col("end"),
                label=pl.col("region"),
                threshold=pl.lit(threshold, dtype=pl.UInt32),
                bases_at_or_above=pl.col(name),
                region_row=pl.int_range(pl.len(), dtype=pl.UInt64),
            )
            for name, threshold in zip(names, thresholds)
        ]
    )
    return intervals, counts, thresholds


def _read_runs(path: Path, kind: CoverageFormat, widths: _RowWidths) -> pl.DataFrame:
    """Every source row as one interval of one depth (`window=None`)."""
    chunks = list(_depth_chunks(path, kind, widths))
    runs = pl.concat(chunks) if chunks else pl.DataFrame(schema={"chrom": pl.String, "pos": pl.Int64, "end_pos": pl.Int64, "depth": pl.Int64})
    return runs.select(
        chrom=pl.col("chrom"),
        pos=pl.col("pos").cast(pl.UInt32),
        end_pos=pl.col("end_pos").cast(pl.UInt32),
        depth_mean=pl.col("depth").cast(pl.Float32),
        depth_min=pl.col("depth").cast(pl.UInt32),
        depth_max=pl.col("depth").cast(pl.UInt32),
        bases=(pl.col("end_pos") - pl.col("pos") + 1).cast(pl.UInt32),
        label=pl.lit(None, dtype=pl.String),
    )


def _depth_chunks(path: Path, kind: CoverageFormat, widths: _RowWidths) -> Iterator[pl.DataFrame]:
    """A per-base source as runs `chrom, pos, end_pos, depth` (1-based, inclusive), chunk by chunk. Every
    chunk of whole lines is read, one of blank or whitespace lines alone included, so its rows and its
    counted lines are what one read of the file gives wherever a chunk ends."""
    if kind is CoverageFormat.PER_BASE_BED:
        names, dtypes = ["chrom", "start", "end", "depth"], [pl.String(), pl.Int64(), pl.Int64(), pl.Int64()]
    else:
        names, dtypes = ["chrom", "pos", "depth"], [pl.String(), pl.Int64(), pl.Int64()]
    with _open_text(path) as handle:
        tail = b""
        while True:
            block = handle.read(_CHUNK_BYTES)
            data = tail + block
            if not block:
                cut = len(data)
            else:
                cut = data.rfind(b"\n") + 1
                if cut == 0:
                    tail = data
                    continue
            tail = data[cut:]
            if cut:
                frame = _read_fields(data[:cut], names, dtypes, widths, skip_header=False)
                if kind is CoverageFormat.PER_BASE_BED:
                    yield frame.select("chrom", pos=pl.col("start") + 1, end_pos=pl.col("end"), depth=pl.col("depth"))
                else:
                    yield frame.select("chrom", "pos", end_pos=pl.col("pos"), depth=pl.col("depth"))
            if not block:
                return


# --- Windows ------------------------------------------------------------------------------------

_PARTIAL_AGG = ("depth_sum", "bases", "depth_min", "depth_max", "unreadable_bases")


def _window_partials(runs: pl.LazyFrame | pl.DataFrame, window: int) -> pl.LazyFrame:
    """Runs (`chrom, pos, end_pos, depth`, 1-based inclusive) folded into partial window sums.

    A run crossing window edges is cut at them. A negative depth (polars-bio's Int16 wrap) is left out
    of the sums and bounds and counted in `unreadable_bases`."""
    lf = runs.lazy()
    first = (pl.col("pos") - 1) // window
    last = (pl.col("end_pos") - 1) // window
    pieces = (
        lf.with_columns(window=pl.int_ranges(first, last + 1, dtype=pl.Int64))
        .explode("window", empty_as_null=False)
        .with_columns(
            n=pl.min_horizontal(pl.col("end_pos"), (pl.col("window") + 1) * window)
            - pl.max_horizontal(pl.col("pos"), pl.col("window") * window + 1)
            + 1,
            readable=pl.col("depth") >= 0,
        )
    )
    return pieces.group_by("chrom", "window").agg(
        depth_sum=(pl.col("depth") * pl.col("n")).filter(pl.col("readable")).sum().cast(pl.Int64),
        bases=pl.col("n").filter(pl.col("readable")).sum().cast(pl.Int64),
        depth_min=pl.col("depth").filter(pl.col("readable")).min().cast(pl.Int64),
        depth_max=pl.col("depth").filter(pl.col("readable")).max().cast(pl.Int64),
        unreadable_bases=pl.col("n").filter(~pl.col("readable")).sum().cast(pl.Int64),
    )


def _combine(partials: pl.DataFrame) -> pl.DataFrame:
    return partials.group_by("chrom", "window").agg(
        pl.col("depth_sum").sum(),
        pl.col("bases").sum(),
        pl.col("depth_min").min(),
        pl.col("depth_max").max(),
        pl.col("unreadable_bases").sum(),
    )


def _fold_chunks(chunks: Iterator[pl.DataFrame], window: int) -> pl.DataFrame:
    """Fold chunk after chunk into window sums, re-combining as they come so memory stays bounded."""
    folded: pl.DataFrame | None = None
    for chunk in chunks:
        part = _window_partials(chunk, window).collect()
        folded = part if folded is None else _combine(pl.concat([folded, part]))
    if folded is None:
        return pl.DataFrame(schema={"chrom": pl.String, "window": pl.Int64, **dict.fromkeys(_PARTIAL_AGG, pl.Int64)})
    return folded


def _finish_windows(partial: pl.DataFrame, window: int, *, lengths: list[dict] | None, zero_filled: bool) -> pl.DataFrame:
    """Window sums as `COVERAGE_INTERVALS` rows, source contig names made canonical.

    With `lengths`, every window of every listed contig is written and the last one ends at the
    contig's end; with `zero_filled`, a base no run described is depth zero. Without lengths only the
    windows a run reached are written, each `window` bases long."""
    if lengths is not None:
        tiles = pl.DataFrame(
            {"chrom": [c["source"] for c in lengths], "length": [c["length"] for c in lengths]},
            schema={"chrom": pl.String, "length": pl.Int64},
        ).with_columns(window=pl.int_ranges(0, (pl.col("length") + window - 1) // window, dtype=pl.Int64)).explode("window", empty_as_null=False)
        frame = tiles.join(partial, on=["chrom", "window"], how="left").with_columns(
            pl.col("bases", "depth_sum", "unreadable_bases").fill_null(0)
        )
        end = pl.min_horizontal((pl.col("window") + 1) * window, pl.col("length"))
    else:
        frame = partial
        end = (pl.col("window") + 1) * window
    frame = frame.with_columns(pos=pl.col("window") * window + 1, end_pos=end)
    if zero_filled:
        missing = pl.col("end_pos") - pl.col("pos") + 1 - pl.col("bases") - pl.col("unreadable_bases")
        frame = frame.with_columns(
            depth_min=pl.when(missing > 0).then(pl.lit(0, dtype=pl.Int64)).otherwise(pl.col("depth_min")),
            depth_max=pl.col("depth_max").fill_null(pl.when(missing > 0).then(pl.lit(0, dtype=pl.Int64))),
            bases=pl.col("bases") + missing,
        )
    return frame.select(
        chrom=canonical_chrom_expr("chrom"),
        pos=pl.col("pos").cast(pl.UInt32),
        end_pos=pl.col("end_pos").cast(pl.UInt32),
        depth_mean=pl.when(pl.col("bases") > 0).then(pl.col("depth_sum") / pl.col("bases")).cast(pl.Float32),
        depth_min=pl.col("depth_min").cast(pl.UInt32),
        depth_max=pl.col("depth_max").cast(pl.UInt32),
        bases=pl.col("bases").cast(pl.UInt32),
        label=pl.lit(None, dtype=pl.String),
        unreadable_bases=pl.col("unreadable_bases"),
    )


def _ordered(intervals: pl.DataFrame, shape: dict[str, pl.DataType] = COVERAGE_INTERVALS, then: tuple[str, ...] = ()) -> pl.DataFrame:
    """Canonical chrom, then contig rank, `pos`, `end_pos` and `then` (charter 12), in `shape`. The sort is
    stable, so rows equal in every key keep the source's order."""
    frame = intervals.with_columns(chrom=canonical_chrom_expr("chrom"))
    rank = pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16)
    return frame.sort([rank, pl.col("chrom"), pl.col("pos"), pl.col("end_pos"), *(pl.col(name) for name in then)], maintain_order=True).select(
        [pl.col(name).cast(dtype) for name, dtype in shape.items()]
    )


# --- Depth over alignments (polars-bio) ------------------------------------------------------------


def alignment_coverage(
    path: Path | str,
    *,
    window: int = DEFAULT_WINDOW,
    min_mapping_quality: int = DEFAULT_MIN_MAPPING_QUALITY,
    filter_flag: int = DEFAULT_FILTER_FLAG,
    assembly_label: str | None = None,
    subject: str | None = None,
    quantize: Sequence[int | None] | None = None,
) -> Coverage:
    """Depth over a BAM or CRAM by polars-bio's `depth()`, in fixed windows (module docstring).

    The per-base rows `depth(per_base=True)` streams are folded into `window`-base windows by
    Polars' streaming engine and never held whole; the windows tile every contig the header names, with uncovered bases as
    zero (`zero_filled`). The read filters are `depth()`'s own and are recorded in `options`. A CRAM
    needs its reference where htslib-style lookup finds it; polars-bio is given none here.

    `quantize` takes bin edges, as mosdepth's `--quantize` does (`0:1:4:` is `(0, 1, 4, None)`, None
    the open top), and adds `Coverage.quantized`: runs of bases whose depth falls in one bin, from the
    same depth pass, so the file is still read once. The runs are what `read_coverage` gives for the
    `.quantized.bed.gz` mosdepth writes with those edges (mosdepth's labels, docs/SCHEMA.md "Coverage
    facets"): a bin is `[lower, upper)`, and a base below the first edge or at or above a closed top
    has no run.

    The windows are spilled to the cache (`coverage/` under `JUST_VCF_CACHE_DIR`, `just_vcf.cache`), so
    the file is read once: a later call with the same file, `window`, `min_mapping_quality`,
    `filter_flag` and `quantize`, under the same `COVERAGE_VERSION` and polars-bio, reads the spill. The file is known
    by what names it in `facet_id`: its header, index and size, or, with no index beside it, the sha256
    of its bytes (one more read of the file on every call, spill or not; a header and size alone would
    serve one file's spill to another written with other reads). `assembly_label` is left out of the
    key, since no window depends on it. A spill made with other parameters or versions is never served.

    `subject` is the caller's label for the person the reads are of (`CoverageFacet.subject`); it is
    carried on the facet and keys nothing.
    """
    path = Path(path)
    _check_subject(subject)
    if window < 1:
        raise ValueError("window must be a positive number of bases")
    edges = _quantize_edges(quantize) if quantize is not None else None
    versions = {"COVERAGE_VERSION": COVERAGE_VERSION, "POLARS_BIO_VERSION": POLARS_BIO_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT}
    cache.sweep_stale(cache.COVERAGE_SPILL, versions)
    kind = _alignment_kind(path)
    scan = pb.scan_cram(str(path)) if kind == "cram" else pb.scan_bam(str(path))
    header = {key: value for key, value in pb.get_metadata(scan).get("header", {}).items() if not key.startswith("_")}
    references = json.loads(header.get("reference_sequences") or "[]")
    if not references:
        raise UnsupportedCoverageError(f"the {kind.upper()} header lists no reference sequence, so no window can be placed")
    lengths = [{"source": ref["name"], "chrom": canonical_chrom(ref["name"]), "length": int(ref["length"])} for ref in references]
    index = _index_sha256(path)
    # No index: the header and size do not tell a file from one rewritten with other reads, so its bytes name it.
    sha256 = _sha256(path) if index is None else None
    options = {"filter_flag": filter_flag, "min_mapping_quality": min_mapping_quality}
    source = {"format": CoverageFormat.ALIGNMENT_DEPTH.value, "kind": kind, "size": path.stat().st_size, "header": header, "index": index,
              "options": options, "window": window, **({"sha256": sha256} if sha256 is not None else {})}
    facet_id = _facet_id({**source, "assembly_label": assembly_label})
    # The bins key the spill only when given, so a spill written before `quantize` existed is still served.
    binned = {"quantize": edges} if edges is not None else {}
    key = _facet_id({**source, "polars_bio": POLARS_BIO_VERSION, **binned})
    groups = ("intervals", "quantized") if edges is not None else ("intervals",)
    origin = cache.Origin(source_sha256=sha256, source_path=str(path.resolve()), facet_id=facet_id)
    with cache.spilling(cache_dir() / "coverage" / key, cache.COVERAGE_SPILL, versions, origin, groups) as spill:
        generation = spill.key([], {"key": key})
        done = spill.find(generation)
        if done is None:
            finished, runs, depth_warnings = _alignment_pass(path, window, filter_flag, min_mapping_quality, lengths, edges)
            parts = {"intervals": [spill.stage / "intervals.parquet"]}
            finished.write_parquet(parts["intervals"][0])
            if runs is not None:
                parts["quantized"] = [spill.stage / "quantized.parquet"]
                runs.write_parquet(parts["quantized"][0])
            done = spill.commit(generation, parts, depth_warnings)
    warnings = list(done.warnings)
    if (past := past_autosomes_warning([entry["chrom"] for entry in lengths])) is not None:
        warnings.append(past)
    label, basis, label_warnings = _assembly(assembly_label, lengths)
    warnings += label_warnings
    for line in warnings:
        logger.warning("alignment depth: %s", line)
    quantized = None
    if edges is not None:
        # The runs depend on no window, so the quantized facet's id leaves it out.
        quantized_facet = CoverageFacet(
            facet_id=_facet_id({**{k: v for k, v in source.items() if k != "window"}, **binned, "assembly_label": assembly_label}),
            format_id=CoverageFormat.ALIGNMENT_DEPTH,
            source_path=str(path),
            source_sha256=sha256,
            assembly_label=label,
            assembly_label_basis=basis,
            contig_lengths=lengths,
            resolution=Resolution.BIN,
            window=None,
            options=options,
            zero_filled=False,
            dropped_fields=[],
            warnings=list(warnings),
            subject=subject,
            quantize=list(edges),
        )
        quantized = Coverage(facet=quantized_facet, intervals=pl.scan_parquet(done.files("quantized")))
    facet = CoverageFacet(
        facet_id=facet_id,
        format_id=CoverageFormat.ALIGNMENT_DEPTH,
        source_path=str(path),
        source_sha256=sha256,
        assembly_label=label,
        assembly_label_basis=basis,
        contig_lengths=lengths,
        resolution=Resolution.WINDOW,
        window=window,
        options=options,
        zero_filled=True,
        dropped_fields=[],
        warnings=warnings,
        subject=subject,
    )
    return Coverage(facet=facet, intervals=pl.scan_parquet(done.files("intervals")), quantized=quantized)


def _quantize_labels(edges: Sequence[int | None]) -> list[str]:
    """mosdepth's label for each bin between `edges` (`make_lookup`): `lower:upper`, `lower:inf` for an
    open top. mosdepth's `MOSDEPTH_Q<n>` renaming is not read: a renamed bin bounds no depth."""
    checked = _quantize_edges(edges)
    return [f"{low}:{'inf' if high is None else high}" for low, high in pairwise(checked)]


def _quantize_edges(edges: Sequence[int | None]) -> list[int | None]:
    """The edges as given, checked: two or more whole numbers, none negative, strictly rising, None only last."""
    values = list(edges)
    if len(values) < 2:
        raise ValueError("quantize needs two or more bin edges, as mosdepth's --quantize 0:1:4: is (0, 1, 4, None)")
    finite = values[:-1] if values[-1] is None else values
    if any(value is None or isinstance(value, bool) or not isinstance(value, int) or value < 0 for value in finite):
        raise ValueError("quantize edges are whole numbers of reads, not negative, with None only as the last (an open top)")
    if any(high <= low for low, high in pairwise(finite)):
        raise ValueError("quantize edges must rise strictly")
    return values


def _base_partials(bases: pl.LazyFrame, window: int) -> pl.LazyFrame:
    """Per-base depth rows (`contig, pos, coverage`) summed into window partials (`_PARTIAL_AGG`). A
    negative depth (polars-bio's Int16 wrap) is left out of the sums and bounds and counted."""
    readable = pl.col("coverage") >= 0
    depth = pl.when(readable).then(pl.col("coverage").cast(pl.Int64))
    return bases.group_by(chrom=pl.col("contig"), window=(pl.col("pos").cast(pl.Int64) - 1) // window).agg(
        depth_sum=depth.sum().cast(pl.Int64),
        bases=readable.sum().cast(pl.Int64),
        depth_min=depth.min(),
        depth_max=depth.max(),
        unreadable_bases=(~readable).sum().cast(pl.Int64),
    )


_OUTSIDE_BINS = -1
"""A run key: bases whose depth lies below the first edge or at or above a closed top (no run)."""
_UNREADABLE = -2
"""A run key: bases polars-bio's Int16 wrap made negative (no run; their bin is unknown)."""

_BATCH_ROWS = 1_000_000
"""Rows per batch of the quantizing pass: about 3,100 batches for a human genome, each a few tens of
megabytes (a contig name, an Int32 and an Int16 per base), small beside `depth()`'s own dense arrays.
Stated rather than left to Polars so the Python work per batch is bounded. A batch edge changes no
window and no run (runs of one bin meeting across it are joined)."""


def _bin_key(depth: pl.Expr, edges: list[int | None]) -> pl.Expr:
    """The index of the bin `depth` falls in (`[edges[i], edges[i + 1])`), or a negative key."""
    top = edges[-1]
    inside = depth >= edges[0] if top is None else (depth >= edges[0]) & (depth < top)
    index = pl.sum_horizontal([(depth >= edge).cast(pl.Int64) for edge in edges[1:] if edge is not None] or [pl.lit(0, dtype=pl.Int64)])
    return pl.when(depth < 0).then(pl.lit(_UNREADABLE, dtype=pl.Int64)).when(~inside).then(pl.lit(_OUTSIDE_BINS, dtype=pl.Int64)).otherwise(index)


def _merge_runs(runs: pl.DataFrame, *, by_key: bool = True) -> pl.DataFrame:
    """`chrom, start, end, key` runs (1-based, inclusive) with each touching pair of one key joined
    into one; with `by_key=False`, touching runs join whatever their key (the span the source wrote)."""
    ordered = runs.sort("chrom", "start")
    broken = (pl.col("chrom") != pl.col("chrom").shift(1)) | (pl.col("start") != pl.col("end").shift(1) + 1)
    if by_key:
        broken = broken | (pl.col("key") != pl.col("key").shift(1))
    return (
        ordered.with_columns(run=broken.fill_null(True).cum_sum())
        .group_by("run", maintain_order=True)
        .agg(pl.col("chrom").first(), pl.col("start").min(), pl.col("end").max(), pl.col("key").first())
        .drop("run")
    )


def _batch_runs(batch: pl.DataFrame, edges: list[int | None]) -> pl.DataFrame:
    """One batch of per-base rows as runs of one key over consecutive positions."""
    keyed = batch.select(chrom=pl.col("contig"), start=pl.col("pos").cast(pl.Int64), key=_bin_key(pl.col("coverage").cast(pl.Int64), edges))
    return _merge_runs(keyed.with_columns(end=pl.col("start")))


def _quantized_runs(runs: list[pl.DataFrame], edges: list[int | None], lengths: list[dict]) -> pl.DataFrame:
    """The batches' runs as `COVERAGE_INTERVALS` bins over the header's contigs.

    A base `depth()` wrote no row for (a contig no read reached) is depth zero, as the windows read it
    (`zero_filled`), and takes zero's bin. Runs of one bin meeting across a batch edge are joined."""
    schema = {"chrom": pl.String, "start": pl.Int64, "end": pl.Int64, "key": pl.Int64}
    seen = _merge_runs(pl.concat(runs) if runs else pl.DataFrame(schema=schema))
    contigs = pl.DataFrame({"chrom": [c["source"] for c in lengths], "length": [c["length"] for c in lengths]}, schema={"chrom": pl.String, "length": pl.Int64})
    spans = _merge_runs(seen, by_key=False).sort("chrom", "start")
    before = spans.with_columns(gap_start=pl.col("end").shift(1).over("chrom").fill_null(0) + 1).filter(pl.col("start") > pl.col("gap_start"))
    tails = spans.group_by("chrom").agg(pl.col("end").max()).join(contigs, on="chrom").filter(pl.col("end") < pl.col("length"))
    gaps = pl.concat(
        [
            before.select("chrom", start=pl.col("gap_start"), end=pl.col("start") - 1),
            tails.select("chrom", start=pl.col("end") + 1, end=pl.col("length")),
            contigs.join(spans, on="chrom", how="anti").select("chrom", start=pl.lit(1, dtype=pl.Int64), end=pl.col("length")),
        ]
    )
    zero = pl.DataFrame({"z": [0]}).select(key=_bin_key(pl.col("z").cast(pl.Int64), edges))["key"][0]
    merged = _merge_runs(pl.concat([seen, gaps.with_columns(key=pl.lit(zero, dtype=pl.Int64))]))
    labels = _quantize_labels(edges)
    bins = pl.DataFrame(
        {
            "key": list(range(len(labels))),
            "label": labels,
            "low": edges[:-1],
            "high": [None if edge is None else edge - 1 for edge in edges[1:]],
        },
        schema={"key": pl.Int64, "label": pl.String, "low": pl.UInt32, "high": pl.UInt32},
    )
    out = merged.join(bins, on="key", how="inner").select(
        chrom=pl.col("chrom"),
        pos=pl.col("start").cast(pl.UInt32),
        end_pos=pl.col("end").cast(pl.UInt32),
        depth_mean=pl.lit(None, dtype=pl.Float32),
        depth_min=pl.col("low"),
        depth_max=pl.col("high"),
        bases=(pl.col("end") - pl.col("start") + 1).cast(pl.UInt32),
        label=pl.col("label"),
    )
    return _ordered(out)


def _alignment_pass(
    path: Path, window: int, filter_flag: int, min_mapping_quality: int, lengths: list[dict], edges: list[int | None] | None
) -> tuple[pl.DataFrame, pl.DataFrame | None, list[str]]:
    """polars-bio's per-base depth over `path`, folded into `COVERAGE_INTERVALS` windows, with the
    quantized runs when `edges` are given, and the warning for wrapped depths: the one full read of the
    file.

    Without `edges` the windows are summed by Polars' streaming engine. With them, the rows are taken
    batch by batch (`collect_batches`, one execution of the source) and each batch is folded into both
    window partials, by the same expressions, and runs of one bin; the batches' partials are combined
    and their runs joined across batch edges at the end."""
    # Per-base rows, not run-length blocks: polars-bio 0.36 builds every contig's block batches before
    # it emits the first, so block mode's peak grows with the reads (22.6 GB on a 27 GB BAM, 33.6 GB on
    # a 48 GB one); per-base mode emits contig by contig from its dense arrays (13.3 GB on the first).
    bases = pb.depth(
        str(path), filter_flag=filter_flag, min_mapping_quality=min_mapping_quality, use_zero_based=False, per_base=True
    )
    runs: pl.DataFrame | None = None
    if edges is None:
        partial = _base_partials(bases, window).collect(engine="streaming")
    else:
        partials: list[pl.DataFrame] = []
        batch_runs: list[pl.DataFrame] = []
        for batch in bases.collect_batches(chunk_size=_BATCH_ROWS, engine="streaming"):
            partials.append(_base_partials(batch.lazy(), window).collect())
            batch_runs.append(_batch_runs(batch, edges))
        empty = pl.DataFrame(schema={"chrom": pl.String, "window": pl.Int64, **dict.fromkeys(_PARTIAL_AGG, pl.Int64)})
        partial = _combine(pl.concat(partials)) if partials else empty
        runs = _quantized_runs(batch_runs, edges, lengths)
    finished = _finish_windows(partial, window, lengths=lengths, zero_filled=True)
    warnings: list[str] = []
    unreadable = int(finished["unreadable_bases"].sum())
    if unreadable:
        windows = int((finished["unreadable_bases"] > 0).sum())
        warnings.append(
            f"{unreadable:,} base(s) in {windows:,} window(s) came back with a negative depth (polars-bio writes depth as Int16, "
            "wrapping past 32,767); they are left out of those windows' depth, which then describe fewer bases"
            + ("; no quantized run covers them, so their bin is unknown" if edges is not None else "")
        )
    return _ordered(finished), runs, warnings


def _alignment_kind(path: Path) -> str:
    """`bam` or `cram`, from the magic bytes (a BAM is BGZF holding `BAM\\1`)."""
    with path.open("rb") as handle:
        magic = handle.read(4)
    if magic == b"CRAM":
        return "cram"
    if magic[:2] == b"\x1f\x8b":
        with gzip.open(path, "rb") as payload:
            if payload.read(4) == b"BAM\x01":
                return "bam"
    raise UnsupportedCoverageError("the alignment input is not a BAM or CRAM by its magic bytes")


def _index_sha256(path: Path) -> str | None:
    for candidate in (Path(f"{path}.bai"), Path(f"{path}.csi"), Path(f"{path}.crai"), path.with_suffix(".bai"), path.with_suffix(".crai")):
        if candidate.is_file():
            return _sha256(candidate)
    return None


# --- Shared ---------------------------------------------------------------------------------------


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _facet_id(key: dict) -> str:
    return hashlib.sha256(json.dumps({**key, "coverage_version": COVERAGE_VERSION}, sort_keys=True, default=str).encode()).hexdigest()[:32]


def _assembly(stated: str | None, lengths: list[dict] | None) -> tuple[str | None, AssemblyLabelBasis | None, list[str]]:
    inferred = infer_assembly([{"name": c["source"], "length": c["length"]} for c in lengths]) if lengths else None
    warnings: list[str] = []
    if stated is not None:
        if inferred and inferred.label != stated:
            warnings.append(f"the stated build {stated} disagrees with the contig lengths, which read {inferred.label}; the stated one is kept")
        return stated, AssemblyLabelBasis.STATED, warnings
    if inferred:
        return inferred.label, AssemblyLabelBasis.INFERRED, warnings
    return None, None, warnings


# --- Callable --------------------------------------------------------------------------------------

CALLABLE_REASONS: frozenset[str] = frozenset({"no_interval", "no_bounds", "straddles", "partly_described"})
"""Why a position's callability is unknown.

- `no_interval`: no interval of the coverage facet covers it.
- `no_bounds`: the interval states a mean, a renamed bin or a thresholds file's region (whose counts
  are kept apart, `Coverage.thresholds`), none of which bounds a single base in the depth columns.
- `straddles`: the interval's lowest depth is under `min_depth` and its highest is not: some of its
  bases reach it and some do not, and the interval does not say which.
- `partly_described`: the bounds clear the threshold, but the source described only some of the
  interval's bases, and the position may be one of the others.
"""


class Callability(BaseModel):
    """Whether the reads covered one position deeply enough. Truthy only when shown callable."""

    model_config = ConfigDict(frozen=True)

    chrom: str
    pos: int
    min_depth: int
    callable: bool | None
    reason: str | None
    """One of `CALLABLE_REASONS` when `callable` is None."""
    depth_min: int | None
    depth_max: int | None
    depth_mean: float | None

    def __bool__(self) -> bool:
        return self.callable is True


def callable_sites(coverage: Coverage, sites: pl.LazyFrame | pl.DataFrame, *, min_depth: int) -> pl.LazyFrame:
    """`sites` (`chrom`, canonical, and 1-based `pos`) with `callable` and `callable_reason` added.

    `callable` is True where the covering interval shows at least `min_depth` reads at every base it
    describes and describes them all, False where it shows fewer at every base, null otherwise with
    `callable_reason` from `CALLABLE_REASONS`. `min_depth` has no default: what depth makes a base
    callable is the caller's choice (GATK CallableLoci, for one, uses a minimum of 4). The depth
    columns of the covering interval come along as `coverage_depth_min`, `_max` and `_mean`.
    """
    if min_depth < 0:
        raise ValueError("min_depth must not be negative")
    intervals = coverage.intervals.select(
        "chrom",
        interval_pos=pl.col("pos").cast(pl.Int64),
        interval_end=pl.col("end_pos").cast(pl.Int64),
        coverage_depth_min=pl.col("depth_min"),
        coverage_depth_max=pl.col("depth_max"),
        coverage_depth_mean=pl.col("depth_mean"),
        interval_bases=pl.col("bases"),
    ).sort("chrom", "interval_pos")
    queried = sites.lazy().with_columns(_site_row=pl.int_range(pl.len(), dtype=pl.UInt64), _pos=pl.col("pos").cast(pl.Int64)).sort("chrom", "_pos")
    joined = queried.join_asof(intervals, left_on="_pos", right_on="interval_pos", by="chrom", strategy="backward", check_sortedness=False)
    inside = pl.col("interval_end").is_not_null() & (pl.col("_pos") <= pl.col("interval_end"))
    whole = pl.col("interval_bases").cast(pl.Int64) >= pl.col("interval_end") - pl.col("interval_pos") + 1
    low, high = pl.col("coverage_depth_min"), pl.col("coverage_depth_max")
    shown_true = low.is_not_null() & (low >= min_depth)
    shown_false = high.is_not_null() & (high < min_depth)
    callable_expr = pl.when(~inside).then(None).when(shown_true & whole).then(True).when(shown_false & whole).then(False).otherwise(None)
    reason = (
        pl.when(~inside)
        .then(pl.lit("no_interval"))
        .when((shown_true | shown_false) & whole)
        .then(None)
        .when(shown_true | shown_false)
        .then(pl.lit("partly_described"))
        .when(low.is_null())
        .then(pl.lit("no_bounds"))
        .otherwise(pl.lit("straddles"))
    )
    return (
        joined.with_columns(
            callable=callable_expr.cast(pl.Boolean),
            callable_reason=reason.cast(pl.String),
            coverage_depth_min=pl.when(inside).then(low),
            coverage_depth_max=pl.when(inside).then(high),
            coverage_depth_mean=pl.when(inside).then(pl.col("coverage_depth_mean")),
        )
        .sort("_site_row")
        .drop("_site_row", "_pos", "interval_pos", "interval_end", "interval_bases")
    )


def callable_at(coverage: Coverage, chrom: str, pos: int, *, min_depth: int) -> Callability:
    """`callable_sites` for one position; `chrom` is made canonical first. A coverage facet names its contigs
    as the BAM or summary does, so `23` is contig 23 here, never PLINK's X (RM357): ask for `X` by name."""
    row = (
        callable_sites(coverage, pl.DataFrame({"chrom": [canonical_chrom(chrom)], "pos": [pos]}, schema={"chrom": pl.String, "pos": pl.Int64}), min_depth=min_depth)
        .collect()
        .row(0, named=True)
    )
    return Callability(
        chrom=row["chrom"],
        pos=pos,
        min_depth=min_depth,
        callable=row["callable"],
        reason=row["callable_reason"],
        depth_min=row["coverage_depth_min"],
        depth_max=row["coverage_depth_max"],
        depth_mean=row["coverage_depth_mean"],
    )

