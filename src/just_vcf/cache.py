"""The loader's cache: what each entry is, sweeping stale versions, and `clear_cache` (RM268).

The cache (`cache_dir()`) holds seven directories of entries:

- `vcf/<key>/`: a rewritten copy of an input polars-bio cannot read as it is (`readable_path`), and a
  `structural/` copy inside it for a file polars-bio refused. Kind `rewrite_copy`.
- `keyvalue/<key>/` and `cgi/<key>/`: the decompressed payload a key=value or Complete Genomics
  loader reads while it spills the rows, removed when the load ends (`work_copy`). Indexed so a copy
  a dead loader left is still traced to its source.
- `frames/<name>/`: the parquet spills the lazy frames read. `<facet_id>-<SCHEMA_VERSION>` is a load's
  spill (`frames_spill`), or a derived facet's under its own id (`rejoin_spill`, `normalize_spill`,
  `lift_spill`);
  `<facet_id>-<SCHEMA_VERSION>-ref-<digest>-<RESOLVE_VERSION>` is `resolve_ref`'s (`resolve_spill`) and
  `…-vrs-<digest>-<MINT_VERSION>` is `mint_vrs_ids`'s (`vrs_spill`). Every spill entry, `load`'s
  included, holds one directory per generation, `<key>/`, named by the content it holds or was
  computed from and by the step's versions and file groups (`Spill`).
- `coverage/<key>/`: `alignment_coverage`'s windows over one BAM or CRAM, and its quantized runs when asked (`coverage_spill`, RM278), so
  an alignment file is read once. `<key>` digests what the windows are computed from: the file's
  header, index and size, the window and read filters, the bin edges when given, `COVERAGE_VERSION` and the polars-bio version.
- `readings/<key>/`: the N-way reading's long frame (`readings`, RM323; kind `readings_spill`): one row per allele
  and facet, of every facet it read, in parts of whole contigs. `<key>` digests the facets' ids and the reading's
  options; each generation is named by the bytes it holds, as `load`'s are, since a filtered `Loaded` keeps its
  facet's id. Its manifest names every parent's root source (`source_sha256s`, `source_paths`), so `clear_cache`
  given any one of those genomes removes it.
  Beside them, `consensus`'s working copy while it reads a contig in windows (RM386, kind `work_copy`): each
  parent's graded rows and blocks on the contig, its files removed when the run ends, its manifest naming the
  parents' root sources as a reading's does.
- `stats/<key>/`: one `scan_stats` result (`stats.json`, kind `scan_stats`), the counts a VCF load's
  warnings and facet take from a polars-bio pass over the records, so a load run again skips that
  pass (F26); a VCF Zarr store's likewise (`loaders.vcf_zarr.stats_key`, RM362). `<key>` digests what the pass depends on: the bytes polars-bio reads, the source, the
  request, the header's shape, the part, the reader's built-in definitions (`READER_DEFINITIONS`),
  `STATS_VERSION`, the polars and polars-bio versions and a digest of the loader's own code
  (`_STATS_CODE`) (`loaders.vcf.stats_key`). The last four are the entry's version keys, and the
  sweep retires an entry whose code digest differs as it does one an older `STATS_VERSION` wrote.

Every generation of a spill records each of its files' size and sha256 in its `result.json` when it is
committed, and a run that finds the generation again checks them before it reuses it (F45): a file whose bytes
changed at rest, as a bit flipped on a disk or in a copy, reads back through polars mostly as other rows with no
error, so it is caught here or not at all. A generation that fails the check is removed and written again. The
digest is read back from the file after it was written, so it covers damage after the write (at rest, in a
copy), not a write that went wrong on its way to the disk. A file is read once per process for the check
(`mismatched`), unless its size, inode or times change. The rewritten copies under `vcf/`, the working copies and
`stats/` results carry no digest of their own.

Reading many genomes in one run: sweep each file's entries as its answer is taken,
`clear_cache(source=path)` (RM415; the pattern is spelled out under `clear_cache`). Nothing else drops them,
and a batch that keeps them all fills the disk (F47). `pressure` reads what the cache holds against what is
free on its filesystem, and the steps that sweep warn once per cache when the free space falls under
`JUST_VCF_CACHE_HEADROOM_BYTES`.

Each entry has two files beside it: `<name>.json`, its manifest (`CacheEntry`: kind, version keys,
the root source's sha256, the facet it holds and the facet it came from, size, created and last
used), and `<name>.lock`, an OS file lock its writer holds for as long as it writes. Nothing else
under the cache dir is ever touched here: the reference store under `reference/` is not a cache of
a genome, nor are the verdicts `ReferenceStore.check_intact` keeps under `reference_checks/` (one small
JSON file per sequence file read back intact, RM374; removing them costs only a read of each sequence
again, and `ReferenceStore.verify` removes the one of a sequence it finds damaged, RM375), and only a directory whose name has an entry's shape is an entry.

An entry without a manifest was written before the index. Its origin is unknown, so `clear_cache`
never removes it; only the stale-version sweep does, and only where its name shows the version: a
`vcf/` entry without a manifest predates `REWRITE_VERSION` 7, the version that brought the index,
so it is stale by construction, and a `keyvalue/` or `cgi/` one predates their index.

Removing an entry a live `Loaded` reads breaks that frame's next `collect`. An older version's frame
can be live: two sessions, or two applications pinned to different just-vcf versions, share one cache
dir, and the newer one's sweep once removed a generation the older one's frame still read
(`FileNotFoundError` on `calls-00000.parquet`, 2026-10-23). So the stale-version sweep removes an
older version's entry only when no writer holds its lock and nothing has used it for the grace period
(`grace_period`, `JUST_VCF_CACHE_GRACE_DAYS`, 7 days by default). Every run of a step that returns a
frame over an entry, writing or reusing a generation, moves its `last_used`; a frame kept open longer
than the grace period without its step running again is not protected, since nothing marks a
`collect`. The sweep never removes a newer install's entry at all. `clear_cache` removes what it is
asked to, live or not, and that is the caller's call. `load` or a derived step run again never
removes anything a frame reads: it reuses the generation an earlier run committed for the same
content, or commits another beside it, and never rewrites or removes a complete one.
"""

import errno
import hashlib
import json
import logging
import math
import os
import re
import shutil
import time
from collections import Counter
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from pathlib import Path

from platformdirs import user_cache_dir
from pydantic import BaseModel, ConfigDict, ValidationError

if os.name == "nt":
    import msvcrt
else:
    import fcntl

logger = logging.getLogger(__name__)

INDEX_VERSION = 1
"""The manifest's own format."""

REWRITE_COPY = "rewrite_copy"
FRAMES_SPILL = "frames_spill"
REJOIN_SPILL = "rejoin_spill"
RESOLVE_SPILL = "resolve_spill"
VRS_SPILL = "vrs_spill"
NORMALIZE_SPILL = "normalize_spill"
LIFT_SPILL = "lift_spill"
WORK_COPY = "work_copy"
COVERAGE_SPILL = "coverage_spill"
SCAN_STATS = "scan_stats"
READINGS_SPILL = "readings_spill"
CACHE_KINDS: frozenset[str] = frozenset(
    {REWRITE_COPY, FRAMES_SPILL, REJOIN_SPILL, RESOLVE_SPILL, VRS_SPILL, NORMALIZE_SPILL, LIFT_SPILL, WORK_COPY, COVERAGE_SPILL, SCAN_STATS, READINGS_SPILL}
)
"""What a cache entry can be. Grows as derived-facet steps that spill land."""

_COPY_DIRS = ("vcf", "keyvalue", "cgi")
"""Directories of copies of a source, each entry named by a 32-hex key that hashes the source."""
_DIRS = (*_COPY_DIRS, "frames", "coverage", "stats", "readings")
_VCF_NAME = re.compile(r"[0-9a-f]{32}")
_FRAMES_NAME = re.compile(
    r"(?P<facet>[0-9a-f]{32})-(?P<schema>[0-9][0-9.]*)(?:-(?P<op>ref|vrs)-(?P<digest>[A-Za-z0-9_-]+)-(?P<step>[0-9]+)|-(?P<lift>lift))?"
)
"""A `frames/` entry's name. `-lift` is only ever a legacy name: `liftover` wrote `<facet_id>-<SCHEMA_VERSION>-lift`
before the index, and now spills under `<facet_id>-<SCHEMA_VERSION>` like the other derived facets."""
_LEGACY_STEP_KEY = {"ref": ("RESOLVE_VERSION", RESOLVE_SPILL), "vrs": ("MINT_VERSION", VRS_SPILL)}

GRACE_DAYS = 7
"""How long an older version's entry is kept after its last use when `JUST_VCF_CACHE_GRACE_DAYS` is unset."""

_WARNED: set[str] = set()
"""Cache dirs this process has already warned about, so the warning fires once per cache, not per load.
Keyed by directory rather than by a flag, so a process that moves `JUST_VCF_CACHE_DIR` is told about the
new one too, and so two tests pointing at different `tmp_path`s do not silence each other."""

_CHAIN_DEPTH = 32
"""How far `_out_of_space` follows an exception's causes; `__context__` can loop."""

HEADROOM_BYTES = 8 * 1024**3
"""How much free space the cache's filesystem should have when `JUST_VCF_CACHE_HEADROOM_BYTES` is unset.

Measured, not guessed (F47, RM415). One load writes about twice its compressed input: reading a 2.13 GB
gzipped VCF left 4.1 GiB behind in three entries (a 2,964 MiB `rewrite_copy`, a 1,238 MiB `frames_spill` and a
`scan_stats`, 2027-01-02). Two of those is the headroom at which a warning still arrives while there is room
for one more genome. A figure for the cache's own size was the other candidate and is the wrong one: the cache
had grown to 8.31 GiB when the disk stopped the run, so any threshold on that number would have fired at the
failure rather than before it. What runs out is the filesystem, which the cache shares with everything else on
it, so that is what is measured.
"""


def cache_dir() -> Path:
    """Where rewritten inputs and spills are kept: `JUST_VCF_CACHE_DIR`, else the platform's user cache."""
    configured = os.environ.get("JUST_VCF_CACHE_DIR")
    return Path(configured) if configured else Path(user_cache_dir("just-vcf"))


def grace_period() -> timedelta:
    """How long the stale-version sweep keeps an older version's entry after its last use:
    `JUST_VCF_CACHE_GRACE_DAYS` (days, a fraction allowed, `0` for none), else `GRACE_DAYS`.

    Read at every sweep. A value that is not a non-negative number is refused with `ValueError`, never
    replaced by the default: a mistyped setting must not quietly change what gets deleted.
    """
    raw = os.environ.get("JUST_VCF_CACHE_GRACE_DAYS", "").strip()
    if not raw:
        return timedelta(days=GRACE_DAYS)
    try:
        days = float(raw)
    except ValueError:
        raise ValueError(f"JUST_VCF_CACHE_GRACE_DAYS must be a number of days, got {raw!r}") from None
    if not math.isfinite(days) or days < 0:
        raise ValueError(f"JUST_VCF_CACHE_GRACE_DAYS must be a non-negative number of days, got {raw!r}")
    return timedelta(days=days)


def headroom() -> int:
    """How much free space the cache's filesystem should have before a warning is due:
    `JUST_VCF_CACHE_HEADROOM_BYTES`, else `HEADROOM_BYTES`. `0` turns the warning off.

    Read at every check. A value that is not a non-negative whole number of bytes is refused with
    `ValueError`, never replaced by the default, as `grace_period` refuses its own: a mistyped setting must
    not quietly change when a caller is told their disk is filling.
    """
    raw = os.environ.get("JUST_VCF_CACHE_HEADROOM_BYTES", "").strip()
    if not raw:
        return HEADROOM_BYTES
    try:
        value = int(raw)
    except ValueError:
        raise ValueError(f"JUST_VCF_CACHE_HEADROOM_BYTES must be a whole number of bytes, got {raw!r}") from None
    if value < 0:
        raise ValueError(f"JUST_VCF_CACHE_HEADROOM_BYTES must be a non-negative number of bytes, got {raw!r}")
    return value


class CacheEntry(BaseModel):
    """The manifest beside one cache entry. Times are ISO-8601 UTC."""

    model_config = ConfigDict(frozen=True)

    index_version: int = INDEX_VERSION
    kind: str
    versions: dict[str, str]
    """The version keys the entry was written under, e.g. `{"SCHEMA_VERSION": "0.0.7"}`."""
    source_sha256: str | None
    """The root source file's sha256: the input itself for a copy, the input a derived facet goes back to."""
    source_path: str | None
    """The root source's resolved path when written, so a source deleted since can still be named."""
    member: str | None = None
    facet_id: str | None = None
    """The facet whose rows the spill holds."""
    parent_facet_id: str | None = None
    """The facet a derived spill was made from."""
    source_sha256s: tuple[str, ...] = ()
    """Of an entry read from several facets (`readings_spill`), every parent's root source sha256, sorted:
    `clear_cache(source=...)` matches any of them. Empty for an entry of one source, which `source_sha256`
    names. An older version reading a manifest with these fields ignores them."""
    source_paths: tuple[str, ...] = ()
    """Beside `source_sha256s`, every parent's root source path, sorted."""
    size_bytes: int | None = None
    """Bytes on disk when the last write finished; null while it is written, or when it never finished."""
    created: datetime
    last_used: datetime
    """When the entry was last written or reused: for a spill, the last run of its step, whether it
    wrote a generation or reused one; for a rewrite copy, also a later load that reused it."""
    # `kind` is checked against CACHE_KINDS where it is written (`writing`), not where it is read: a
    # manifest a newer version wrote, with a kind this one does not know, is read as data and owned by
    # no sweep here.


class Origin(BaseModel):
    """Where an entry's rows come from: what a writer knows when it writes."""

    model_config = ConfigDict(frozen=True)

    source_sha256: str | None
    source_path: str | None
    member: str | None = None
    facet_id: str | None = None
    parent_facet_id: str | None = None
    source_sha256s: tuple[str, ...] = ()
    source_paths: tuple[str, ...] = ()


def derived_origin(facet: dict, facet_id: str) -> Origin:
    """The origin of a spill a derived step writes from `facet` (a `facets` row): its root source,
    carried down every derived facet, and `facet` itself as the parent."""
    return Origin(
        source_sha256=facet["source_sha256"],
        source_path=facet["source_path"],
        member=facet["member"],
        facet_id=facet_id,
        parent_facet_id=facet["facet_id"],
    )


class CacheEntryInfo(BaseModel):
    """One entry as `clear_cache` reports it. It carries no source path: a report may be shown."""

    model_config = ConfigDict(frozen=True)

    path: str
    """Relative to the cache dir, e.g. `frames/<name>`."""
    kind: str | None
    """Null for an entry written before the index (unknown origin)."""
    versions: dict[str, str]
    source_sha256: str | None
    facet_id: str | None
    parent_facet_id: str | None
    bytes: int
    """Measured on disk now."""
    created: datetime | None
    last_used: datetime | None


class CacheClearReport(BaseModel):
    """What `clear_cache` removed, or would remove with `dry_run`, and what it left and why."""

    model_config = ConfigDict(frozen=True)

    dry_run: bool
    removed: tuple[CacheEntryInfo, ...]
    """Removed; with `dry_run`, what would be."""
    being_written: tuple[CacheEntryInfo, ...]
    """Matched, but a writer holds the entry's lock: left alone."""
    unknown_origin: tuple[CacheEntryInfo, ...]
    """Written before the index, so nothing says what they came from: never removed here. The
    stale-version sweep in `load` and the derived steps removes those whose name shows an old version."""
    recently_used: tuple[CacheEntryInfo, ...] = ()
    """`sweep_stale` only: of an older version, but used within the grace period (`grace_period`), so
    an older install's live frame may read it: left alone."""

    @property
    def bytes_removed(self) -> int:
        return sum(entry.bytes for entry in self.removed)


class CachePressure(BaseModel):
    """What the cache holds and what is left on its filesystem, as `pressure` reads it (RM415).

    `bytes` is what the entries' manifests recorded when they were written, not a walk of the disk: a
    figure for every entry costs nothing, and an entry still being written has none yet. `free_bytes` and
    `total_bytes` are the filesystem's, which the cache shares with everything else on it.
    """

    model_config = ConfigDict(frozen=True)

    entries: int
    bytes: int
    """The cache's own, summed from the manifests; entries without a recorded size count as 0."""
    by_kind: dict[str, int]
    """Bytes per kind, for a warning that groups by reason rather than naming every entry."""
    free_bytes: int | None
    """Null when the filesystem could not be read: unknown, never 0."""
    total_bytes: int | None
    headroom_bytes: int
    """What `headroom()` said when this was read; `0` means the warning is off."""

    @property
    def tight(self) -> bool | None:
        """Whether the filesystem is below the headroom, so one more genome may not fit.

        `None` when the free space could not be read, or the warning is off: a check that could not run
        is not a check that passed (CLAUDE.md §5).
        """
        if self.headroom_bytes <= 0 or self.free_bytes is None:
            return None
        return self.free_bytes < self.headroom_bytes


class _Entry:
    """An entry on disk: its directory, manifest and lock paths, and the manifest if there is one."""

    def __init__(self, root: Path, directory: str, name: str) -> None:
        self.root, self.directory, self.name = root, directory, name
        self.relative = f"{directory}/{name}"
        self.path = root / directory / name
        self.manifest_path = root / directory / f"{name}.json"
        self.lock_path = root / directory / f"{name}.lock"
        self.manifest = _read_manifest(self.manifest_path)
        self.unreadable = self.manifest is None and self.manifest_path.is_file()
        """A manifest this version cannot read (a newer one wrote it): kept, never judged stale here."""

    def size(self) -> int:
        return _size(self.path)

    def reread(self) -> "_Entry":
        """The entry as it is on disk now: a writer may have rewritten its manifest since this was read."""
        return _Entry(self.root, self.directory, self.name)

    def last_used(self) -> datetime | None:
        """The manifest's `last_used`; for an entry with no manifest, the newest modification time of
        its directory and files, the only trace of use code before the index left. None when neither
        is there."""
        if self.manifest is not None:
            return self.manifest.last_used
        if not self.path.exists():
            return None
        # A file an older install's writer removes during the scan is skipped (`_stat`).
        times = [found.st_mtime for child in [self.path, *self.path.rglob("*")] if (found := _stat(child)) is not None]
        return datetime.fromtimestamp(max(times), timezone.utc) if times else None

    def info(self) -> CacheEntryInfo:
        m = self.manifest
        return CacheEntryInfo(
            path=self.relative,
            kind=m.kind if m else None,
            versions=m.versions if m else _legacy_versions(self.relative),
            source_sha256=m.source_sha256 if m else None,
            facet_id=m.facet_id if m else None,
            parent_facet_id=m.parent_facet_id if m else None,
            bytes=self.size(),
            created=m.created if m else None,
            last_used=m.last_used if m else None,
        )


@contextmanager
def writing(entry: Path, kind: str, versions: dict[str, object], origin: Origin) -> Iterator[Path]:
    """Hold `entry`'s lock while the caller writes into it, and record its manifest.

    Waits for another writer of the same entry to finish. The manifest is written when the lock is
    taken (so an entry whose writer died can still be traced to its source, with no size) and again
    when the block finishes, with the size and the time. `created` is kept from an earlier manifest of
    the same kind and versions.

    When the write fails because the disk is full, the cache's own state is logged as an error before the
    failure goes on up: how many entries it holds and how many bytes, by kind, and that `clear_cache` frees
    them (RM415). The exception itself is raised unchanged, type and all — polars reports a full disk as a
    parquet `ComputeError` (F47), and a caller catching that must go on catching it. What was missing was
    never the exception; it was any word that the library's own cache is what filled the disk.
    """
    if kind not in CACHE_KINDS:
        raise ValueError(f"unknown cache entry kind {kind!r}; known: {sorted(CACHE_KINDS)}")
    entry.parent.mkdir(parents=True, exist_ok=True)
    manifest_path = entry.parent / f"{entry.name}.json"
    handle = _acquire(entry.parent / f"{entry.name}.lock", blocking=True)
    try:
        stamped = {key: str(value) for key, value in versions.items()}
        previous = _read_manifest(manifest_path)
        now = _now()
        kept = previous is not None and previous.kind == kind and previous.versions == stamped and entry.exists()
        manifest = CacheEntry(
            kind=kind,
            versions=stamped,
            created=previous.created if kept else now,
            last_used=now,
            **origin.model_dump(),
        )
        _write_manifest(manifest_path, manifest)
        yield entry
        _write_manifest(manifest_path, manifest.model_copy(update={"size_bytes": _size(entry), "last_used": _now()}))
    except Exception as error:
        if _out_of_space(error):
            read = pressure()
            logger.error(
                "cache: the disk holding %s is full, so %s could not be written. just-vcf's own cache there "
                "holds %d entr%s, %s (%s), and %s is free. just_vcf.clear_cache() frees them; "
                "clear_cache(source=path) frees one genome's, which is the pattern for reading many files once. "
                "The error below comes from the writer, not from the input.",
                cache_dir(),
                kind,
                read.entries,
                "y" if read.entries == 1 else "ies",
                _human(read.bytes),
                ", ".join(f"{name} {_human(size)}" for name, size in sorted(read.by_kind.items())) or "nothing recorded",
                _human(read.free_bytes),
            )
        raise
    finally:
        _release(handle)


class FileDigest(BaseModel):
    """A written file's size and the sha256 of its bytes, recorded when it was written (F45)."""

    model_config = ConfigDict(frozen=True)

    size: int
    sha256: str


_CHECKED: dict[tuple[int, int, int, int, int], str] = {}
"""The sha256 of every file this process read for a digest, by the file's identity (device, inode, size,
modification and change times): a file read once is not read again while none of them changes. Writing into
a file moves its change time, which no caller can set back, so a file changed since is read again."""


def file_digest(path: Path) -> FileDigest:
    """The size and sha256 of the file at `path`, read now (once per process while it is unchanged, `_CHECKED`)."""
    found = path.stat()
    return FileDigest(size=found.st_size, sha256=_checked_sha256(path, found))


def mismatched(directory: Path, digests: dict[str, FileDigest], *, read: bool = True) -> list[str]:
    """The names in `digests`, relative to `directory`, whose file is missing or differs from its recorded
    digest: in size, or, with `read`, in the sha256 of its bytes. Sorted. A file whose size differs is not read."""
    bad = []
    for name, want in sorted(digests.items()):
        found = _stat(directory / name)
        if found is None or found.st_size != want.size or (read and _checked_sha256(directory / name, found) != want.sha256):
            bad.append(name)
    return bad


def _checked_sha256(path: Path, found: os.stat_result) -> str:
    identity = (found.st_dev, found.st_ino, found.st_size, found.st_mtime_ns, found.st_ctime_ns)
    if identity not in _CHECKED:
        _CHECKED[identity] = file_sha256(path)
    return _CHECKED[identity]


class Generation(BaseModel):
    """`result.json` in one generation of a derived spill: the files its frames read, their digests, and
    the step's own warnings, so a reused generation gives back what the run that wrote it gave."""

    model_config = ConfigDict(frozen=True)

    files: dict[str, tuple[str, ...]]
    """Named groups of file names in the generation, each in the order a frame reads them."""
    warnings: tuple[str, ...] = ()
    digests: dict[str, FileDigest] = {}
    """Every file of `files`, by name: its size and sha256 when the generation was committed (`SPILL_LAYOUT` 3).
    Checked before the generation is reused."""


class Committed:
    """A complete generation on disk: where it is and what `result.json` says it holds."""

    def __init__(self, path: Path, record: Generation) -> None:
        self.path = path
        self.record = record

    def files(self, group: str) -> list[Path]:
        return [self.path / name for name in self.record.files[group]]

    @property
    def warnings(self) -> list[str]:
        return list(self.record.warnings)


class Spill:
    """One run of `load` or a derived step writing into its entry, under the entry's lock (`spilling`).

    The run writes into `stage`, a directory of its own inside the entry, and `commit`s it by renaming
    it to `<entry>/<key>`, the key being the content the result was computed from (`key`). A generation
    is never written into or removed once committed, so a frame an earlier run returned keeps reading
    its files whatever later runs do; a later run with the same content `find`s it and reuses it instead.

    `versions` (the manifest's) and `groups` (the file groups every generation of this step holds) are
    the generation's shape, and `key` covers both: a step that changes either writes a generation of
    its own beside the old one, and never reads one of another shape. Before, the key covered the input
    alone, so a lift run by 0d3599a found a generation 45126a2 wrote at the same `LIFT_VERSION`, without
    the `mate_contigs` group 0d3599a added, and failed on it with a `KeyError`.
    """

    def __init__(self, entry: Path, versions: dict[str, object], groups: tuple[str, ...]) -> None:
        self.entry = entry
        self.versions = {name: str(value) for name, value in versions.items()}
        self.groups = tuple(groups)
        entry.mkdir(parents=True, exist_ok=True)
        for leftover in entry.glob(f"{_STAGING}*"):
            # The entry's lock is held, so a staging directory here is a writer's that died: no frame reads it.
            logger.info("cache: removing %s/%s, left by a writer that did not finish", entry.name, leftover.name)
            shutil.rmtree(leftover, ignore_errors=True)
        self.stage = entry / f"{_STAGING}{os.getpid()}-{os.urandom(4).hex()}"
        self.stage.mkdir()

    def key(self, files: list[Path], facet: dict) -> str:
        """The generation key of a result computed from `files` and `facet` (`content_key`), under this
        step's `versions` and `groups`."""
        return content_key(files, {**facet, "_generation": {"versions": self.versions, "groups": sorted(self.groups)}})

    def find(self, key: str) -> Committed | None:
        """The complete, intact generation under `key`, or None. One that cannot be read whole, holds
        other groups than the step's, or has a file whose size or sha256 differs from what its commit
        recorded (F45) is removed: a frame over it fails already, reads other rows than were written, or
        was never this key's (the key covers the groups), and the run then writes it again."""
        path = self.entry / key
        if not path.is_dir():
            return None
        record = _read_generation(path / _RESULT)
        names = {name for names in record.files.values() for name in names} if record is not None else set()
        if record is not None and set(record.files) != set(self.groups):
            logger.warning("cache: %s/%s holds the groups %s, not this step's %s; written again", self.entry.name, key, sorted(record.files), sorted(self.groups))
        elif record is None or not all((path / name).is_file() for name in names) or set(record.digests) != names:
            logger.warning("cache: %s/%s is incomplete; written again", self.entry.name, key)
        elif bad := mismatched(path, record.digests):
            logger.warning(
                "cache: %s/%s: %d of its %d file(s) do not match the size and sha256 recorded when they were written (%s); written again",
                self.entry.name,
                key,
                len(bad),
                len(names),
                ", ".join(bad),
            )
        else:
            return Committed(path, record)
        shutil.rmtree(path)
        return None

    def commit(self, key: str, files: dict[str, list[Path]], warnings: list[str]) -> Committed:
        """Record what `stage` holds and move it into place as the generation `key`."""
        if set(files) != set(self.groups):
            raise ValueError(f"a generation of {self.entry.name} holds the groups {sorted(self.groups)}; this one has {sorted(files)}")
        named = {group: tuple(path.relative_to(self.stage).as_posix() for path in paths) for group, paths in files.items()}
        record = Generation(
            files=named,
            warnings=tuple(warnings),
            digests={name: file_digest(self.stage / name) for names in named.values() for name in names},
        )
        (self.stage / _RESULT).write_text(record.model_dump_json(indent=1) + "\n")
        target = self.entry / key
        os.rename(self.stage, target)
        return Committed(target, record)

    def discard(self) -> None:
        if self.stage.exists():
            shutil.rmtree(self.stage)


SPILL_LAYOUT = 3
"""How a spill is laid out, a key in its manifest's versions: 3 records each file's size and sha256 in
the generation's `result.json` and checks them before a reuse (F45); 2 is one directory per generation
(`Spill`) with no digests; 1 wrote the files into the entry itself. The key covers the versions, so a run
never finds an older layout's generation, and the sweep retires the entries no run has written into since
(one a run wrote into keeps its older generations beside the new one until `clear_cache`). `load`'s spill and
`liftover`'s took generations after the other derived steps, at layout 2: their manifests before then
carried no `SPILL_LAYOUT` key at all."""

_STAGING = ".staging-"
_RESULT = "result.json"


@contextmanager
def spilling(entry: Path, kind: str, versions: dict[str, object], origin: Origin, groups: tuple[str, ...]) -> Iterator[Spill]:
    """`writing` for a spill: hold the entry's lock, and give the run a `Spill` to stage into, whose
    generations hold `groups`.

    The manifest is updated whether the run commits a new generation or reuses one (`last_used`, size).
    The staging directory goes when the block ends, committed or not.
    """
    with writing(entry, kind, versions, origin):
        spill = Spill(entry, versions, groups)
        try:
            yield spill
        finally:
            spill.discard()


def content_key(files: list[Path], facet: dict) -> str:
    """What a derived result is computed from: the bytes of the staged files and the facet row.

    Under one polars release the same rows sink to the same bytes (measured 2026-10-22: 300,000 rows,
    two processes, two caches), so a run on the same input finds the generation an earlier one wrote.
    After a polars upgrade a run may write a second one beside it, which costs disk, never correctness.
    A run on other rows under the same facet id (a filtered `Loaded`) gets a key of its own: a reuse
    never crosses inputs.
    """
    digest = hashlib.sha256()
    for path in files:
        _digest_file(digest, path)
    digest.update(json.dumps(facet, sort_keys=True, default=str).encode())
    return digest.hexdigest()[:32]


def _read_generation(path: Path) -> Generation | None:
    if not path.is_file():
        return None
    try:
        return Generation.model_validate_json(path.read_bytes())
    except ValidationError:
        return None


def sweep_stale(kind: str, current: dict[str, object], *, digests: frozenset[str] = frozenset()) -> CacheClearReport:
    """Remove the entries of `kind` an older version than `current` wrote and nothing has used for the
    grace period, logging the bytes freed and what was kept.

    Older means no version key ahead of `current` and at least one behind, compared numerically
    (`_older`). An entry a newer version wrote is never removed: two installs of different versions can
    share the platform user cache, and the older one must not remove the newer one's live spills.

    `digests` names keys of `current` that hold a digest (of code, say) rather than a version number.
    A digest has no order, so an entry whose digest differs is behind unless a numbered key puts it
    ahead. That can remove an entry a newer install wrote under the same numbered versions; pass a key
    here only for a kind no frame reads once its step returned, so the cost is a step computed again.
    `scan_stats` passes its loader code digest (`loaders.vcf.STATS_DIGESTS`): its entries are read
    under their lock during a load, and a different digest's entry is never read by this code again.

    An older entry is removed only when (a) no writer holds its lock (`being_written` otherwise; a
    writer that starts waiting on the lock while the sweep holds it finds the lock file gone and writes
    the entry afresh, `_acquire`), and (b) its `last_used` is longer ago than `grace_period()`
    (`recently_used` otherwise). The older install's session may still hold a frame over it, and no
    lock is held once a step returned: (b) is what keeps that frame working. Every run of a step moves
    its entry's `last_used`, so the frame is safe for the grace period after its step last ran. Both
    are judged again under the entry's lock, so a writer that finished between the scan and the removal
    keeps its entry.

    Run by the step that owns the kind, before it writes: `load` for `rewrite_copy`, `work_copy`, `frames_spill` and `scan_stats`,
    `alignment_coverage` for `coverage_spill`, `readings` for `readings_spill`,
    each derived step for its own. An entry with no manifest is judged by its name where the name shows
    its version, and a `vcf/` one is stale by construction (module docstring); its last use is the
    newest modification time in it.
    """
    if kind not in CACHE_KINDS:
        raise ValueError(f"unknown cache entry kind {kind!r}")
    stamped = {key: str(value) for key, value in current.items()}
    grace = grace_period()
    cutoff = _now() - grace

    def removable(entry: _Entry) -> bool:
        used = entry.last_used()
        return _stale(entry, kind, stamped, digests) and (used is None or used < cutoff)

    found = _entries(cache_dir())
    _warn_if_tight(found)
    chosen = [entry for entry in found if _stale(entry, kind, stamped, digests)]
    report = _remove(chosen, dry_run=False, unknown=[], still=removable)
    if report.removed:
        by_kind = Counter(info.kind or "unindexed" for info in report.removed)
        logger.info(
            "cache: removed %d stale entr%s of %s (%s), %d bytes freed",
            len(report.removed),
            "y" if len(report.removed) == 1 else "ies",
            kind,
            ", ".join(f"{count} {name}" for name, count in sorted(by_kind.items())),
            report.bytes_removed,
        )
    if report.being_written:
        logger.info("cache: %d stale %s entr(ies) left alone, being written", len(report.being_written), kind)
    if report.recently_used:
        logger.info(
            "cache: %d older-version %s entr(ies) kept, used within the last %s (JUST_VCF_CACHE_GRACE_DAYS)",
            len(report.recently_used),
            kind,
            grace,
        )
    return report


def clear_cache(
    source: Path | str | None = None,
    older_than: timedelta | None = None,
    dry_run: bool = False,
) -> CacheClearReport:
    """Remove cache entries: those derived from `source`, those not used for `older_than`, or both.

    `source` names a source file: an existing file is hashed, and matches every entry whose root source
    has that sha256 or was read from that path; a 64-character hex string that is not a file is taken
    as the sha256 itself; any other path (a file deleted since) matches the entries read from that
    path. Derived spills (`rejoin_split`, `resolve_ref`, `normalize`, `mint_vrs_ids`) carry their root
    source, so removing a genome's copies removes them too, and so do its cached `scan_stats` results. `older_than` matches entries whose
    `last_used` is longer ago than that. Given both, an entry must match both; given neither, every
    indexed entry matches.

    `dry_run` lists what would go and removes nothing. An entry whose writer holds its lock is left
    alone and reported in `being_written`. An entry written before the index is never removed here
    (`unknown_origin`). An N-way reading (`readings/`) matches `source` when any of its parents' root
    sources does. Only `vcf/`, `keyvalue/`, `cgi/`, `frames/`, `coverage/`, `stats/` and `readings/` entries are
    considered: the reference store is never touched. A coverage spill records no `source_sha256` (an
    alignment file is not hashed), so it matches `source` by path; naming an existing BAM still hashes
    it here, one full read.

    Removing an entry that a live `Loaded` reads breaks that frame's next `collect`: that is the
    caller's call. Reload afterwards.

    **Reading many genomes in one run:** call `clear_cache(source=path)` once each file's answer is taken.
    A batch reads every file once and never comes back, so each genome's rewritten copy and spills are dead
    weight the moment its result is written, and nothing else drops them —
    `JUST_VCF_CACHE_GRACE_DAYS` sweeps only what an *older version* wrote. Swept per file, a batch's
    footprint stays flat at one genome's; unswept, it is the sum of them, which filled a 60 GB disk after 85
    files (F47). Flat is not small: one load can write about twice its compressed input, 4.1 GiB for a 2.13
    GB VCF, so a disk with a few GB free has room for one genome however faithfully it is swept.
    `scripts/exome_share.py` in this repository is the worked example.
    """
    if older_than is not None and older_than < timedelta(0):
        raise ValueError("older_than must not be negative")
    matches_source = _source_matcher(source) if source is not None else None
    cutoff = _now() - older_than if older_than is not None else None
    chosen: list[_Entry] = []
    unknown: list[_Entry] = []
    for entry in _entries(cache_dir()):
        manifest = entry.manifest
        if manifest is None:
            unknown.append(entry)
            continue
        if matches_source is not None and not matches_source(manifest):
            continue
        if cutoff is not None and manifest.last_used >= cutoff:
            continue
        chosen.append(entry)
    report = _remove(chosen, dry_run=dry_run, unknown=unknown)
    logger.info(
        "cache: %s %d entr(ies), %d bytes; %d being written; %d of unknown origin kept",
        "would remove" if dry_run else "removed",
        len(report.removed),
        report.bytes_removed,
        len(report.being_written),
        len(report.unknown_origin),
    )
    return report


def pressure(entries: "list[_Entry] | None" = None) -> CachePressure:
    """What the cache holds and what is free on its filesystem (RM415).

    `entries` is the scan a caller already made (`sweep_stale` has one); without it the cache is scanned
    here. Sizes come from the manifests, so this costs no walk of the entries' files; an entry written by
    a version that recorded none, or one still being written, counts as 0 bytes and is still counted as an
    entry. The filesystem is read at the nearest existing directory at or above the cache dir, since the
    cache dir itself may not be made yet; when none can be read, the two figures are `None` and `tight` is
    `None`, not `False`.
    """
    root = cache_dir()
    found = _entries(root) if entries is None else entries
    by_kind: Counter[str] = Counter()
    for entry in found:
        manifest = entry.manifest
        by_kind[manifest.kind if manifest is not None else "unindexed"] += (manifest.size_bytes or 0) if manifest is not None else 0
    usage = _disk_usage(root)
    return CachePressure(
        entries=len(found),
        bytes=sum(by_kind.values()),
        by_kind=dict(by_kind),
        free_bytes=usage.free if usage is not None else None,
        total_bytes=usage.total if usage is not None else None,
        headroom_bytes=headroom(),
    )


def _disk_usage(root: Path) -> "shutil._ntuple_diskusage | None":
    """The filesystem's usage at `root`, or the nearest existing directory above it; None if none reads."""
    for candidate in [root, *root.parents]:
        found = _stat(candidate)
        if found is None:
            continue
        return shutil.disk_usage(candidate)
    return None


def _warn_if_tight(entries: "list[_Entry]") -> CachePressure:
    """Say once per process that the cache's filesystem is running out, and what the cache holds.

    Once, not once per load: a batch reading hundreds of genomes would otherwise repeat it hundreds of
    times, and the caller acts on it the first time or not at all. Grouped by kind with bytes, never a line
    per entry (CLAUDE.md §5). What it reports is the cache's own share of the disk, which is the part
    `clear_cache` can give back; the rest of the disk is somebody else's and is named only as free space.
    """
    read = pressure(entries)
    root = str(cache_dir())
    if root in _WARNED or read.tight is not True:
        return read
    _WARNED.add(root)
    logger.warning(
        "cache: %s free on the filesystem holding %s, under the %s this build wants (JUST_VCF_CACHE_HEADROOM_BYTES); "
        "just-vcf's own cache there holds %d entr%s, %s (%s). just_vcf.clear_cache() frees them; "
        "clear_cache(source=path) frees one genome's, which is the pattern for reading many files once.",
        _human(read.free_bytes),
        cache_dir(),
        _human(read.headroom_bytes),
        read.entries,
        "y" if read.entries == 1 else "ies",
        _human(read.bytes),
        ", ".join(f"{name} {_human(size)}" for name, size in sorted(read.by_kind.items())) or "nothing recorded",
    )
    return read


def _human(count: int | None) -> str:
    """Bytes as a short decimal figure in binary units, for a message a person reads."""
    if count is None:
        return "an unknown number of bytes"
    size = float(count)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if size < 1024 or unit == "GiB":
            return f"{size:.1f} {unit}" if unit != "B" else f"{int(size)} B"
        size /= 1024
    raise AssertionError("unreachable")


def _out_of_space(error: BaseException) -> bool:
    """Whether `error`, or anything it came from, is the disk being full.

    Read through the chain, because the error a caller sees is rarely the one the kernel raised: polars
    reports `ComputeError: parquet: File out of specification: underlying IO error: No space left on
    device` with no `OSError` of its own (F47). So both are looked for: an `errno` of `ENOSPC`, and that
    sentence in the text. The chain is followed a bounded number of steps, since `__context__` can loop.
    """
    seen: BaseException | None = error
    for _ in range(_CHAIN_DEPTH):
        if seen is None:
            return False
        if isinstance(seen, OSError) and seen.errno == errno.ENOSPC:
            return True
        if "No space left on device" in str(seen):
            return True
        seen = seen.__cause__ or seen.__context__
    return False


def _source_matcher(source: Path | str):
    path = Path(source)
    if path.is_file():
        digest = file_sha256(path)
        resolved = str(path.resolve())
        return lambda m: m.source_sha256 == digest or m.source_path == resolved or digest in m.source_sha256s or resolved in m.source_paths
    if isinstance(source, str) and re.fullmatch(r"[0-9a-f]{64}", source):
        return lambda m: m.source_sha256 == source or source in m.source_sha256s
    resolved = str(path.resolve())
    return lambda m: m.source_path == resolved or resolved in m.source_paths


def _version(value: str) -> tuple[int, ...] | None:
    """A version key's value as numbers: `7` is `(7,)`, `0.0.11` is `(0, 0, 11)`; None when it is not one."""
    parts = value.split(".")
    return tuple(int(part) for part in parts) if all(part.isdigit() for part in parts) else None


def _older(versions: dict[str, str], current: dict[str, str], digests: frozenset[str] = frozenset()) -> bool:
    """Whether an entry's version keys put it behind `current`: none ahead, and at least one behind.

    Compared numerically, so `0.0.9` is behind `0.0.11`. A key `current` has and the entry lacks is
    behind: the entry was written before the key existed (`load`'s spills before `SPILL_LAYOUT`). A
    key the entry has and `current` lacks, or a value that is not a number, cannot be ordered, so the
    entry may be a newer version's and is not behind. Two installs of different versions share the
    platform user cache, and an older one must never remove a newer one's live spills. A key in
    `digests` is compared for equality only: a different value is behind (`sweep_stale` says when a
    caller may ask for that).
    """
    if set(versions) - set(current):
        return False
    behind = False
    for key, now in current.items():
        if key not in versions:
            behind = True
            continue
        if key in digests:
            behind = behind or versions[key] != now
            continue
        mine, theirs = _version(versions[key]), _version(now)
        if mine is None or theirs is None:
            return False
        width = max(len(mine), len(theirs))
        mine, theirs = mine + (0,) * (width - len(mine)), theirs + (0,) * (width - len(theirs))
        if mine > theirs:
            return False
        behind = behind or mine < theirs
    return behind


def _stale(entry: _Entry, kind: str, current: dict[str, str], digests: frozenset[str] = frozenset()) -> bool:
    if entry.manifest is not None:
        return entry.manifest.kind == kind and _older(entry.manifest.versions, current, digests)
    if entry.unreadable or not entry.path.is_dir():
        return False
    if entry.relative.startswith("vcf/"):
        return kind == REWRITE_COPY
    if entry.relative.startswith(("coverage/", "stats/", "readings/")):
        # Every coverage spill, cached stats result and N-way reading is written with a manifest (`writing` records it
        # before the entry exists): a directory here without one says nothing of its version, and is
        # never judged stale.
        return False
    if not entry.relative.startswith("frames/"):
        # `keyvalue/` and `cgi/`: every working copy written since the index has a manifest.
        return kind == WORK_COPY
    match = _FRAMES_NAME.fullmatch(entry.path.name)
    if match["lift"]:
        # Written before the index and before generations: no run of this version reads it.
        return kind == LIFT_SPILL
    if match["op"] is None:
        # Shared by load's, rejoin's and normalize's spills: only the schema version is in the name.
        return kind == FRAMES_SPILL and match["schema"] != current.get("SCHEMA_VERSION")
    key, owner = _LEGACY_STEP_KEY[match["op"]]
    return kind == owner and (match["schema"], match["step"]) != (current.get("SCHEMA_VERSION"), current.get(key))


def _legacy_versions(relative: str) -> dict[str, str]:
    """The versions an unindexed entry's name shows (none for a `vcf/` key, which hashes its version)."""
    match = _FRAMES_NAME.fullmatch(relative.split("/", 1)[1]) if relative.startswith("frames/") else None
    if match is None:
        return {}
    versions = {"SCHEMA_VERSION": match["schema"]}
    if match["op"]:
        versions[_LEGACY_STEP_KEY[match["op"]][0]] = match["step"]
    return versions


def _entries(root: Path) -> list[_Entry]:
    """Every entry under `_DIRS`: a directory or a manifest whose name has an entry's shape."""
    entries = []
    for directory in _DIRS:
        pattern = _FRAMES_NAME if directory == "frames" else _VCF_NAME
        base = root / directory
        if not base.is_dir():
            continue
        names = set()
        for child in base.iterdir():
            name = child.name[: -len(".json")] if child.suffix == ".json" and child.is_file() else child.name
            if (child.is_dir() or child.suffix == ".json") and pattern.fullmatch(name):
                names.add(name)
        entries += [_Entry(root, directory, name) for name in sorted(names)]
    return entries


def _remove(
    chosen: list[_Entry],
    *,
    dry_run: bool,
    unknown: list[_Entry],
    still: Callable[[_Entry], bool] | None = None,
) -> CacheClearReport:
    """Remove each chosen entry whose lock is free. With `still`, the entry is read again under its
    lock and removed only if `still` holds for it then; otherwise it goes to `recently_used`."""
    removed: list[CacheEntryInfo] = []
    busy: list[CacheEntryInfo] = []
    kept: list[CacheEntryInfo] = []
    for entry in chosen:
        handle = _acquire(entry.lock_path, blocking=False)
        if handle is None:
            busy.append(entry.info())
            continue
        try:
            if still is not None:
                entry = entry.reread()
                if not still(entry):
                    kept.append(entry.info())
                    continue
            info = entry.info()
            if not dry_run:
                if entry.path.is_dir():
                    shutil.rmtree(entry.path)
                entry.manifest_path.unlink(missing_ok=True)
                if os.name != "nt":
                    # A writer waiting on this lock finds its file gone and takes a fresh one (`_acquire`).
                    entry.lock_path.unlink(missing_ok=True)
            removed.append(info)
        finally:
            _release(handle)
        if not dry_run and os.name == "nt":
            _unlink_if_free(entry.lock_path)
    return CacheClearReport(
        dry_run=dry_run,
        removed=tuple(removed),
        being_written=tuple(busy),
        unknown_origin=tuple(entry.info() for entry in unknown),
        recently_used=tuple(kept),
    )


def _acquire(lock_path: Path, *, blocking: bool) -> int | None:
    """An open, locked descriptor on `lock_path`, or None when not blocking and another holds it.

    After taking the lock it checks the file is still the one at the path: a remover unlinks the lock
    file with the entry, and a writer that was waiting on the old file must not write unguarded.
    """
    while True:
        handle = os.open(lock_path, os.O_RDWR | os.O_CREAT, 0o644)
        if not _lock(handle, blocking):
            os.close(handle)
            return None
        held = os.fstat(handle)
        current = _stat(lock_path)
        if current is not None and (current.st_dev, current.st_ino) == (held.st_dev, held.st_ino):
            return handle
        _release(handle)


def _stat(path: Path) -> os.stat_result | None:
    try:
        return os.stat(path)
    except FileNotFoundError:
        return None


def _lock(handle: int, blocking: bool) -> bool:
    if os.name == "nt":
        # Untested here: msvcrt locks a byte range, and LK_NBLCK fails at once when it is held.
        while True:
            if _try_msvcrt(handle):
                return True
            if not blocking:
                return False
            time.sleep(0.1)
    try:
        fcntl.flock(handle, fcntl.LOCK_EX if blocking else fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        return False
    return True


def _try_msvcrt(handle: int) -> bool:
    try:
        msvcrt.locking(handle, msvcrt.LK_NBLCK, 1)
    except OSError:
        return False
    return True


def _release(handle: int) -> None:
    if os.name == "nt":
        os.lseek(handle, 0, os.SEEK_SET)
        msvcrt.locking(handle, msvcrt.LK_UNLCK, 1)
    else:
        fcntl.flock(handle, fcntl.LOCK_UN)
    os.close(handle)


def _unlink_if_free(lock_path: Path) -> None:
    """Windows cannot unlink an open file: the lock file goes only when no writer has it open."""
    try:
        lock_path.unlink(missing_ok=True)
    except PermissionError:
        logger.debug("cache: %s is open by a writer; left in place", lock_path.name)


def _read_manifest(path: Path) -> CacheEntry | None:
    """The manifest at `path`; None when there is none, or when this version cannot read it."""
    if not path.is_file():
        return None
    try:
        return CacheEntry.model_validate_json(path.read_bytes())
    except ValidationError as err:
        logger.info("cache: %s is not a manifest this version reads (%d error(s)); entry kept", path.name, err.error_count())
        return None


def _write_manifest(path: Path, manifest: CacheEntry) -> None:
    """Written to a temporary name and moved over, so a reader never sees half a manifest."""
    temporary = path.with_name(f"{path.name}.tmp-{os.getpid()}")
    temporary.write_text(manifest.model_dump_json(indent=1) + "\n")
    os.replace(temporary, path)


def _size(path: Path) -> int:
    if path.is_file():
        return path.stat().st_size
    if not path.is_dir():
        return 0
    return sum(child.stat().st_size for child in path.rglob("*") if child.is_file())


def _now() -> datetime:
    return datetime.now(timezone.utc)


def file_sha256(path: Path) -> str:
    """The sha256 of a file's bytes, hex."""
    digest = hashlib.sha256()
    _digest_file(digest, path)
    return digest.hexdigest()


def _digest_file(digest: "hashlib._Hash", path: Path) -> None:
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
