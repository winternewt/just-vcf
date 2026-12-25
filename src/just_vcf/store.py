"""A durable store of one person's facets on disk: parquet per facet, the links, a manifest (RM276).

`Store.open(path, subject=...)` creates the store in a directory the caller names, or opens the one
there; `store.add(loaded)` adds every facet of a `Loaded`; `store.loaded()` and `store.person()` read
everything in it back, lazily. The layout (docs/SCHEMA.md, "The durable store"):

    <path>/manifest.json                 store layout, schema version, subject, created; per facet its
                                         added time, the warnings its load gave, redacted, and each of
                                         its files' size and sha256
    <path>/facets/<facet_id>/facets.parquet, calls.parquet, blocks.parquet, links.parquet
    <path>/.lock                         the OS file lock every add and migration holds

`facets/` is layout 1's name; a migration moves the facets to `facets-<version>/`, which the manifest
names (layout 2, `StoreManifest.facets_dir`).

The rules, each from the charter or the item:

- **Facets accumulate (charter 5).** A facet's directory is written once, never rewritten or removed.
  Adding a facet the store already holds, by `facet_id`, is a no-op when its rows are the held ones,
  and refused (`StoreConflictError`) when not: `resolve_ref`, `mint_vrs_ids`, `state_imputed_from` and
  a fixed loader all keep the id, so the id alone does not say which rows the store holds. REF state
  (`REF_STATE`) is checked first, for its message; then every frame's rows are compared, by digests
  computed in this process (never stored), but for the columns `COMPARED_WITHOUT` names. Adding one
  never touches another facet's files: the links live per facet (the links ending at the facet and at its ancestors, from
  the `Loaded` it came with), so no file is shared between facets. The manifest is the store's index,
  rewritten whole (temporary name, then `os.replace`) after each facet.
- **One person.** The store holds one subject, named when it is created. A facet with no subject or
  another one is refused with `SubjectError`, naming facet ids, never the subject.
- **The shared schema only.** A `Loaded` whose `calls` carry `extra` (`load`'s `keep_fields`, Decision
  9 B) is refused with `StoreError`, nothing written: `extra`'s shape differs per facet, and `loaded()`
  reads every facet's calls back as one frame, which two shapes cannot be. Stripping it would leave the
  facet's `dropped_fields` saying the kept keys were carried. Load without `keep_fields` to store a file.
- **One schema version.** The store records the `SCHEMA_VERSION` it was created under. A `Loaded` of
  another version is refused, and so is reading a store of another version, with `StoreVersionError`:
  frames of two versions are never mixed, and nothing is migrated on read. `migrate_store(path)`
  rewrites an older store to this version, by the steps in `just_vcf.store_migration`: every facet's
  files are written anew beside the old ones, checked against them, and moved in under the lock to a
  directory no manifest named before, which the new manifest names: replacing the manifest commits the
  migration in one atomic step, so a reader finds either manifest beside the files it describes
  (RM309). The old version's files go once it is committed. A store of a later version is refused (no
  downgrade), and so is one of a version no store was written under. This is the one rewrite of a
  facet's files: the facets and their rows stay what they were, and no old file is overwritten in place.
- **Atomic per facet, safe under concurrent adds.** An add holds the store's lock from its check of
  what is present to its last manifest write. Each facet is sunk into a staging directory, synced, and
  renamed to `<facets_dir>/<facet_id>/`; the manifest written after the rename is the commit. A staging
  directory, or a facet directory the manifest does not name, found under the lock can only be a
  writer's that died (the lock is held for the whole add), so the next add removes it. `open` reports
  one without the lock, so it may be an add still running.
- **Each file's digest is kept and checked (F45).** An add records the size and sha256 of each of a facet's
  four files in the manifest (`StoredFacet.files`), read back once they are synced; a migration records
  the files it writes. `loaded()` checks them (once per process while a file is unchanged,
  `cache.mismatched`) and refuses a facet whose files differ (`StoreDamagedError`): a bit flipped at rest
  reads back through polars mostly as other rows with no error, and a store cannot be rebuilt once its
  sources are gone. A facet added before store layout 3 has no digest and is read unverified, with a
  warning; nothing fills its digest in from the files as they are now. `verify()` reads every file again.
- **Deterministic (charter 12).** The same `Loaded` sinks to the same parquet bytes under one polars
  release. The manifest carries times and differs.

The store is written only where the caller says; nothing here writes into the cache or the repo, and
nothing logs the subject or a path. The warnings the manifest keeps are redacted as `query` returns
them (`query.FacetRedactor`: the facets' sample, source path and member, and anything shaped like a
path), so the one plain-text file of a store quotes no name.
"""

import json
import logging
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict, ValidationError

from just_vcf.cache import FileDigest, _acquire, _release, file_digest, file_sha256, mismatched
from just_vcf.links import LINEAGE_RELATIONS, canonical_links
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, sink_parquets
from just_vcf.person import Person, SameSubjectCheck, SubjectError
from just_vcf.query import FacetRedactor
from just_vcf.schema import BLOCKS, CALLS, EXTRA, FACETS, LINKS, SCHEMA_VERSION, empty
from just_vcf.store_migration import (
    STORE_FIRST_VERSION,
    FilledUnknown,
    MigrationStep,
    StoreMigration,
    is_newer,
    migration_chain,
)

logger = logging.getLogger(__name__)

STORE_LAYOUT = 3
"""The latest store layout this just-vcf reads, recorded in each manifest; a store of a later one is
refused. Layout 1 keeps every facet under `facets/`. Layout 2's manifest names the directory
(`StoreManifest.facets_dir`), and a migration's commit moves the store to a new one (RM309): a just-vcf
reading only layout 1 refuses it, since it would look for the facets under `facets/`, and its next add
would rewrite the manifest without the directory's name. Layout 3 records each facet's files' sizes and
sha256 (`StoredFacet.files`, F45), its facets under `facets/` until a migration moves them to the directory
it names. A store is created at layout 3, and an add that writes a facet moves a store of layout 1 or 2 to
it: a just-vcf reading only layouts 1 and 2 refuses it, since its next add would rewrite the manifest
without the digests."""

FRAMES = ("facets", "calls", "blocks", "links")
"""The parquet files each facet's directory holds, one per frame."""

_MANIFEST = "manifest.json"
_LOCK = ".lock"
_FACETS_DIR = "facets"
_STAGING = ".staging-"
_MIGRATING = ".migrating-"
_PREVIOUS = ".previous-"
_READY = "READY"
_SCHEMAS = dict(zip(FRAMES, (FACETS, CALLS, BLOCKS, LINKS)))


class StoreError(ValueError):
    """The path is not a store and cannot become one, or the store cannot answer what was asked."""


class StoreVersionError(StoreError):
    """A schema version or store layout other than the store's: refused, never mixed."""


class StoreDamagedError(StoreError):
    """A facet's files differ from the size and sha256 the manifest recorded when they were written: damaged
    at rest or in a copy (F45). Its rows are not read."""


class StoreConflictError(StoreError):
    """A facet the store holds, given again with other rows: REF in another state (not read where the
    held one was, or read from another collection, by another `RESOLVE_VERSION` or with other chip
    manifests), or any other difference in its four frames. Its files are never rewritten."""


REF_STATE = ("ref_seqcol_digest", "resolve_version", "resolve_inputs")
"""The facet columns that say how a facet's REF was read: the collection, the rule, and the chip
manifests the rule read rows with. `resolve_ref` keeps the `facet_id`, so a facet id alone does not tell
a held facet's rows from those of the same facet resolved otherwise."""

COMPARED_WITHOUT: dict[str, tuple[str, ...]] = {"facets": ("source_path",)}
"""The columns a re-add of a held facet leaves out of its comparison of rows, per frame. `source_path`
is the path the source was read from, as the caller gave it: a label, not identity (the `facet_id` is
the source's bytes), so the same file read from another directory, or by a relative path from another
working directory, gives the same facet with another `source_path`. No frame holds a time, and no
other column holds a path; everything else, the file names a step records in `derivation_inputs`
included, is compared."""


class StoredFacet(BaseModel):
    """One facet in the manifest."""

    model_config = ConfigDict(frozen=True)

    facet_id: str
    added: datetime
    """When the facet was committed, ISO-8601 UTC."""
    warnings: tuple[str, ...] = ()
    """The warnings of the `Loaded` the facet was added from, redacted as `query` returns them."""
    files: dict[str, FileDigest] | None = None
    """Each of the facet's four files (`calls.parquet`, …): its size and sha256 when it was written (F45).
    Null for a facet added before store layout 3, whose files are read unverified."""


class StoreManifest(BaseModel):
    """`manifest.json`: what the store holds. Times are ISO-8601 UTC."""

    model_config = ConfigDict(frozen=True)

    store_layout: int = 1
    """1 for a store no migration moved, 2 once one did (`STORE_LAYOUT`)."""
    schema_version: str
    subject: str
    """The caller's label for the person, as `facets.subject` holds it."""
    created: datetime
    facets: tuple[StoredFacet, ...] = ()
    """In `facet_id` order."""
    migrations: tuple[StoreMigration, ...] = ()
    """Every migration the store went through, oldest first, with what each filled unknown."""
    facets_dir: str = _FACETS_DIR
    """The directory in the store that holds one directory per facet: `facets` at layout 1, and at
    layout 2 `facets-<schema_version>`, the one the last migration moved the facets to. A directory one
    manifest named never holds another version's files (RM309)."""


class StoreCheck(BaseModel):
    """What `Store.verify` found, facet by facet."""

    model_config = ConfigDict(frozen=True)

    verified: tuple[str, ...] = ()
    """Facet ids whose files all match the digests the manifest recorded."""
    unverified: tuple[str, ...] = ()
    """Facet ids with no digests (added before store layout 3): not checked, so neither intact nor damaged."""
    damaged: dict[str, tuple[str, ...]] = {}
    """Facet id to the files that are missing or differ from their digest."""


class StoreAdded(BaseModel):
    """What `Store.add` did with each facet of the `Loaded` it was given."""

    model_config = ConfigDict(frozen=True)

    added: tuple[str, ...] = ()
    """Facet ids written by this add."""
    present: tuple[str, ...] = ()
    """Facet ids the store already held: nothing written."""


class Store:
    """One person's facets in a directory: `open`, `add`, `loaded`, `person`.

    Every read goes to the manifest on disk, so a store another process added to answers with what it
    holds now. A frame `loaded` returned keeps working after later adds: an add never rewrites or
    removes a file. A migration removes the old version's files once it commits, so a frame read
    before it fails when collected after it; it never reads the new version's files (RM309).
    """

    def __init__(self, path: Path) -> None:
        self.path = path

    @classmethod
    def open(cls, path: Path | str, subject: str | None = None) -> "Store":
        """The store at `path`, created there for `subject` when there is none yet.

        Creating needs `subject` and a directory that is absent or empty: a store is never written
        into a directory holding other files. Opening an existing store with `subject` given checks
        it is the store's (`SubjectError` otherwise, naming no subject). A store of a later layout is
        refused (`StoreVersionError`); one of another schema version opens, so it can be inspected,
        but its frames cannot be read or added to until `migrate_store` brings it to this version.
        """
        where = Path(path)
        manifest_path = where / _MANIFEST
        if not manifest_path.is_file():
            if subject is None:
                raise StoreError("no store here yet; pass subject=... to create one")
            if where.exists() and (not where.is_dir() or any(child.name != _LOCK for child in where.iterdir())):
                raise StoreError("a new store needs an absent or empty directory; this path holds other files")
            where.mkdir(parents=True, exist_ok=True)
            with _locked(where):
                if not manifest_path.is_file():
                    _write_manifest(
                        where,
                        StoreManifest(store_layout=STORE_LAYOUT, schema_version=SCHEMA_VERSION, subject=subject, created=_now()),
                    )
        store = cls(where)
        manifest = store.manifest
        if subject is not None and manifest.subject != subject:
            raise SubjectError("the store at this path holds another subject than the one given")
        orphans = store._orphans(manifest)
        if orphans:
            logger.warning(
                "store: %d facet or staging directory(ies) not in the manifest: an add in progress, or one "
                "that did not finish, whose leftovers the next add removes: %s",
                len(orphans),
                ", ".join(orphans),
            )
        migrating = sorted(child.name for child in where.glob(f"{_MIGRATING}*"))
        if migrating:
            logger.warning(
                "store: a migration in progress, or one that did not finish (%s): migrate_store finishes or "
                "removes it, and the store reads as the version its manifest names until then",
                ", ".join(migrating),
            )
        previous = sorted(child.name for child in where.glob(f"{_PREVIOUS}*"))
        if previous:
            logger.warning(
                "store: the files of a version a migration replaced are kept (%s); nothing reads them, and "
                "removing them is the caller's choice",
                ", ".join(previous),
            )
        return store

    @property
    def manifest(self) -> StoreManifest:
        """The manifest as it is on disk now."""
        return _read_manifest(self.path)

    @property
    def subject(self) -> str:
        return self.manifest.subject

    @property
    def schema_version(self) -> str:
        return self.manifest.schema_version

    @property
    def facet_ids(self) -> tuple[str, ...]:
        """The facets the store holds, in `facet_id` order."""
        return tuple(entry.facet_id for entry in self.manifest.facets)

    def add(self, loaded: Loaded) -> StoreAdded:
        """Add every facet of `loaded` the store does not hold yet; a facet it holds is left as it is.

        Refused, with nothing written: a `Loaded` of another schema version (`StoreVersionError`); one
        whose calls carry `extra` (`keep_fields`), which the store does not hold (`StoreError`); a
        facet with no subject or another subject than the store's (`SubjectError`); one `facet_id`
        twice in `loaded`; a facet the store holds whose REF state (`REF_STATE`: the collection REF was
        read from, the `RESOLVE_VERSION` that read it and the manifests it read rows with, all null
        before `resolve_ref`) differs from the held one's (`StoreConflictError`, naming both states);
        and a facet the store holds whose four frames, as the add would write them, differ in any row
        from the held files (`StoreConflictError`, naming the frames that differ). A held facet is
        never rewritten, so the rows of the same facet read otherwise (resolved otherwise, re-read by a
        fixed loader, with VRS ids minted, or by any other step that keeps the `facet_id`) go into
        another store. A re-add whose rows are the held ones is a no-op (`present`); it reads the held
        files and the given frames once each, streamed, to tell.
        """
        manifest = self.manifest
        _check_version(manifest.schema_version, loaded.schema_version, "the Loaded")
        if EXTRA in loaded.calls.collect_schema():
            raise StoreError(
                "calls carry extra (keep_fields, SCHEMA.md Decision 9 B), whose shape differs per facet, so the store, "
                "which reads every facet's calls back as one frame, does not hold it; load without keep_fields to store it"
            )
        facets, links = pl.collect_all([loaded.facets, loaded.links])
        ids = facets["facet_id"].to_list()
        twice = sorted({facet_id for facet_id in ids if ids.count(facet_id) > 1})
        if twice:
            raise ValueError(f"facet(s) given more than once: {', '.join(twice)}")
        missing = sorted(row["facet_id"] for row in facets.iter_rows(named=True) if row["subject"] is None)
        if missing:
            raise SubjectError(f"facet(s) without a subject: {', '.join(missing)}; load them with subject=...")
        other = sorted(row["facet_id"] for row in facets.iter_rows(named=True) if row["subject"] != manifest.subject)
        if other:
            raise SubjectError(f"facet(s) {', '.join(other)} carry another subject than the store's")

        redact = FacetRedactor(facets.iter_rows(named=True))
        warnings = tuple(redact(line) for line in loaded.warnings)
        added: list[str] = []
        present: list[str] = []
        with _locked(self.path):
            manifest = self.manifest
            _check_version(manifest.schema_version, loaded.schema_version, "the Loaded")
            for orphan in self._orphans(manifest):
                # The lock is held for a whole add, so what an add left here is a dead writer's.
                logger.info("store: removing %s, left by an add that did not finish", orphan)
                shutil.rmtree(self.path / orphan, ignore_errors=True)
            held = {entry.facet_id for entry in manifest.facets}
            again = sorted(held & set(ids))
            # A damaged held facet would read as other rows: say so before comparing.
            _refuse_damaged(self.path, manifest, again, read=True)
            # REF first: its message names the cause, where the rows' says only which frames differ.
            self._check_ref_state(manifest, facets.filter(pl.col("facet_id").is_in(again)))
            self._check_rows(manifest, loaded, links, again)
            for facet_id in sorted(ids):
                if facet_id in held:
                    present.append(facet_id)
                    continue
                files = self._write_facet(manifest, loaded, facet_id, _links_of(links, facet_id))
                entry = StoredFacet(facet_id=facet_id, added=_now(), warnings=warnings, files=files)
                manifest = manifest.model_copy(
                    update={
                        "facets": tuple(sorted((*manifest.facets, entry), key=lambda stored: stored.facet_id)),
                        "store_layout": STORE_LAYOUT,
                    }
                )
                _write_manifest(self.path, manifest)
                added.append(facet_id)
        return StoreAdded(added=tuple(added), present=tuple(present))

    def loaded(self, verify: bool = True) -> Loaded:
        """Every facet in the store as one `Loaded`: lazy scans of its files, in `facet_id` order, and
        the links of all of them, each link once (Decision 12's order). `warnings` are the facets'
        own, in facet order, each line once, then one line for each set of values a migration of the
        store filled unknown (`StoreMigration.filled_unknown`), so a null a migration left is not read
        as one a load wrote, then one line naming the facets with no digests. An empty store gives empty
        frames.

        Each facet's files are checked against the manifest's digests first (F45), and a facet whose files
        differ is refused (`StoreDamagedError`): the sha256 of every file is read once per process while the
        file is unchanged, one read of the store (RM322's 10.5 GB store took 47 to 106 s on a loaded
        machine). `verify=False` checks the sizes only, for a caller that reads little of the store.

        It takes no lock and never waits: the manifest is read once, and the directory it names holds
        the files of its version until a later migration has committed another manifest (RM309)."""
        manifest = self.manifest
        _check_version(manifest.schema_version, SCHEMA_VERSION, "this just-vcf")
        _refuse_damaged(self.path, manifest, [entry.facet_id for entry in manifest.facets], read=verify)
        directories = [self.path / manifest.facets_dir / entry.facet_id for entry in manifest.facets]
        frames = {
            name: pl.concat([pl.scan_parquet(directory / f"{name}.parquet") for directory in directories], how="vertical")
            if directories
            else empty(schema)
            for name, schema in zip(FRAMES, (FACETS, CALLS, BLOCKS, LINKS))
        }
        warnings = list(dict.fromkeys(line for entry in manifest.facets for line in entry.warnings))
        warnings += [_filled_warning(migration, filled) for migration in manifest.migrations for filled in migration.filled_unknown]
        unverified = [entry.facet_id for entry in manifest.facets if entry.files is None]
        if unverified:
            warnings.append(
                f"{len(unverified)} facet(s) added before store layout 3 carry no digest of their files and are read "
                f"unverified: {', '.join(unverified)}"
            )
        return Loaded(
            facets=frames["facets"],
            calls=frames["calls"],
            blocks=frames["blocks"],
            links=canonical_links(frames["links"]),
            warnings=tuple(warnings),
            schema_version=manifest.schema_version,
        )

    def person(self, check: SameSubjectCheck | None = None, verify: bool = True) -> Person:
        """`Person.of` over every facet in the store, with `check` as the relatedness test. Its frames
        are the store's lazy scans, and its `links` those `loaded(verify)` reads back. An empty store has no
        person yet: `StoreError`."""
        if not self.facet_ids:
            raise StoreError("the store holds no facets yet")
        return Person.of(self.loaded(verify=verify), check=check)

    def verify(self) -> StoreCheck:
        """Read every facet's files and compare them with the digests the manifest recorded (F45). Each file
        is read again, whatever this process read before. Takes no lock; reports, never raises on damage."""
        manifest = self.manifest
        directory = self.path / manifest.facets_dir
        verified, unverified, damaged = [], [], {}
        for entry in manifest.facets:
            if entry.files is None:
                unverified.append(entry.facet_id)
            elif bad := [name for name, want in sorted(entry.files.items()) if _fresh_digest(directory / entry.facet_id / name) != want]:
                damaged[entry.facet_id] = tuple(bad)
            else:
                verified.append(entry.facet_id)
        return StoreCheck(verified=tuple(verified), unverified=tuple(unverified), damaged=damaged)

    def _check_ref_state(self, manifest: StoreManifest, given: pl.DataFrame) -> None:
        """Refuse `given`, facet rows the store holds, where one's REF state is not the held one's."""
        if given.is_empty():
            return
        files = [self.path / manifest.facets_dir / facet_id / "facets.parquet" for facet_id in sorted(given["facet_id"].to_list())]
        held = pl.read_parquet(files, columns=["facet_id", *REF_STATE])
        differ = []
        for row in given.select("facet_id", *REF_STATE).sort("facet_id").iter_rows(named=True):
            stored = held.filter(pl.col("facet_id") == row["facet_id"]).row(0, named=True)
            if any(row[name] != stored[name] for name in REF_STATE):
                differ.append(f"{row['facet_id']} (held: {_ref_state(stored)}; given: {_ref_state(row)})")
        if differ:
            raise StoreConflictError(
                f"facet(s) held with REF in another state: {'; '.join(differ)}. A held facet is never rewritten "
                "(resolve_ref keeps its facet_id); add these to a new store, or keep the held rows"
            )

    def _check_rows(self, manifest: StoreManifest, loaded: Loaded, links: pl.DataFrame, facet_ids: list[str]) -> None:
        """Refuse `facet_ids`, facets the store holds, where one's four frames as `_write_facet` would
        write them are not the held files' rows.

        Both sides are digested in one `collect_all`, so in this process and this polars release: each
        frame's row count and an order-free digest of its rows (`_digest`), streamed, never collected
        whole. A digest is never stored, since polars' row hash is not stable across releases. The
        columns `COMPARED_WITHOUT` names are left out. The message names the facets and, per frame that
        differs, the row counts held and given: never a row, a sample or a path."""
        if not facet_ids:
            return
        plans: list[pl.LazyFrame] = []
        for facet_id in facet_ids:
            given = _facet_frames(loaded, facet_id, _links_of(links, facet_id))
            for name in FRAMES:
                columns = _compared(name)
                held = pl.scan_parquet(self.path / manifest.facets_dir / facet_id / f"{name}.parquet")
                plans += [_digest(held, columns), _digest(given[name], columns)]
        digests = iter(pl.collect_all(plans))
        differ = []
        for facet_id in facet_ids:
            frames = []
            for name in FRAMES:
                held, given = next(digests), next(digests)
                if not held.equals(given):
                    frames.append(f"{name}: {held['rows'].item()} row(s) held, {given['rows'].item()} given")
            if frames:
                differ.append(f"{facet_id} ({'; '.join(frames)})")
        if differ:
            raise StoreConflictError(
                f"facet(s) held with other rows: {'; '.join(differ)}. A held facet is never rewritten (a loader "
                "fixed, VRS ids minted, a statement of library, aligner or route given otherwise, or any other step that "
                "keeps the facet_id gives other rows under the same id); add these to a new store, or keep the held rows"
            )

    def _write_facet(self, manifest: StoreManifest, loaded: Loaded, facet_id: str, links: pl.DataFrame) -> dict[str, FileDigest]:
        """Sink one facet's four frames into a staging directory, sync them, and rename it into place.
        Returns each file's digest, read back once synced."""
        stage = self.path / f"{_STAGING}{os.getpid()}-{os.urandom(4).hex()}"
        stage.mkdir()
        try:
            files = _sink_facet(stage, _facet_frames(loaded, facet_id, links))
            target = self.path / manifest.facets_dir / facet_id
            target.parent.mkdir(exist_ok=True)
            os.rename(stage, target)
            _fsync_dir(target.parent)
        except BaseException:
            shutil.rmtree(stage, ignore_errors=True)
            raise
        return files

    def _orphans(self, manifest: StoreManifest) -> list[str]:
        """Staging directories, and facet directories the manifest does not name, relative to the store."""
        held = {entry.facet_id for entry in manifest.facets}
        found = sorted(child.name for child in self.path.glob(f"{_STAGING}*"))
        facets_dir = self.path / manifest.facets_dir
        if facets_dir.is_dir():
            found += sorted(f"{manifest.facets_dir}/{child.name}" for child in facets_dir.iterdir() if child.name not in held)
        return found


def _ref_state(row: dict) -> str:
    if row["ref_seqcol_digest"] is None:
        return "REF not read"
    version = "an unrecorded RESOLVE_VERSION" if row["resolve_version"] is None else f"RESOLVE_VERSION {row['resolve_version']}"
    inputs = "no resolve_inputs recorded" if row["resolve_inputs"] is None else f"resolve_inputs {row['resolve_inputs']}"
    return f"REF read from {row['ref_seqcol_digest']} by {version} with {inputs}"


def _facet_frames(loaded: Loaded, facet_id: str, links: pl.DataFrame) -> dict[str, pl.LazyFrame]:
    """One facet's four frames as its directory holds them: what an add writes and a re-add compares."""
    mine = pl.col("facet_id") == facet_id
    return {
        "facets": loaded.facets.filter(mine),
        "calls": loaded.calls.filter(mine),
        "blocks": loaded.blocks.filter(mine),
        "links": links.lazy(),
    }


def _compared(name: str) -> list[str]:
    """The columns of frame `name` a re-add compares: all of them but `COMPARED_WITHOUT`'s."""
    return [column for column in _SCHEMAS[name].names() if column not in COMPARED_WITHOUT.get(name, ())]


def _links_of(links: pl.DataFrame, facet_id: str) -> pl.DataFrame:
    """The links a facet's directory keeps: those ending at the facet or at one of its lineage
    ancestors, so the facet says how each step made it even when the store holds no ancestor."""
    lineage = links.filter(pl.col("relation").is_in(sorted(LINEAGE_RELATIONS)))
    reached = {facet_id}
    frontier = {facet_id}
    while frontier:
        parents = set(lineage.filter(pl.col("to_facet_id").is_in(sorted(frontier)))["from_facet_id"].to_list())
        frontier = parents - reached
        reached |= parents
    return canonical_links(links.lazy().filter(pl.col("to_facet_id").is_in(sorted(reached)))).collect()


def _refuse_damaged(where: Path, manifest: StoreManifest, facet_ids: list[str], *, read: bool) -> None:
    """Refuse (`StoreDamagedError`) when a file of one of `facet_ids` differs from its digest: in size, or with
    `read` in its sha256 (`cache.mismatched`). Names facets and files, never a path or a row."""
    held = {entry.facet_id: entry for entry in manifest.facets}
    damaged = []
    for facet_id in facet_ids:
        entry = held.get(facet_id)
        if entry is not None and entry.files is not None and (bad := mismatched(where / manifest.facets_dir / facet_id, entry.files, read=read)):
            damaged.append(f"{facet_id} ({', '.join(bad)})")
    if damaged:
        raise StoreDamagedError(
            f"facet(s) whose files do not match the size and sha256 recorded when they were written: {'; '.join(damaged)}. "
            "Damaged at rest or in a copy; their rows are not read. Restore the files from a copy that verifies, or add "
            "the facets to a new store from their sources"
        )


def _fresh_digest(path: Path) -> FileDigest | None:
    """`path`'s digest read now, past `cache.file_digest`'s per-process record; None when it is missing."""
    if not path.is_file():
        return None
    return FileDigest(size=path.stat().st_size, sha256=file_sha256(path))


def _sink_facet(directory: Path, frames: dict[str, pl.LazyFrame]) -> dict[str, FileDigest]:
    """Sink one facet's four frames into `directory` and sync them: an add and a migration write a
    facet's files the same way. Returns each file's digest, read back once synced."""
    sink_parquets(
        [
            (frames["facets"], directory / "facets.parquet", None),
            (frames["calls"], directory / "calls.parquet", SPILL_ROW_GROUP),
            (frames["blocks"], directory / "blocks.parquet", SPILL_ROW_GROUP),
            (frames["links"], directory / "links.parquet", None),
        ]
    )
    for name in FRAMES:
        _fsync(directory / f"{name}.parquet")
    _fsync_dir(directory)
    return {f"{name}.parquet": file_digest(directory / f"{name}.parquet") for name in FRAMES}


def _check_version(store_version: str, other: str, what: str) -> None:
    if store_version == other:
        return
    if other == SCHEMA_VERSION:
        raise StoreVersionError(_version_refusal(store_version, what))
    raise StoreVersionError(f"the store holds schema version {store_version} and {what} is {other}; versions are never mixed")


def _version_refusal(store_version: str, what: str) -> str:
    """Why a store of `store_version` is neither read nor added to by this just-vcf, and what to do."""
    head = (
        f"the store holds schema version {store_version} and {what} is {SCHEMA_VERSION}; versions are never "
        "mixed, and nothing is migrated on read"
    )
    if is_newer(store_version):
        return f"{head}. A later just-vcf wrote the store, and this one does not downgrade it: upgrade just-vcf"
    if migration_chain(store_version) is None:
        return (
            f"{head}. There is no migration from {store_version}: no store was written under it (the store "
            f"shipped under {STORE_FIRST_VERSION}). Load the sources again into a new store"
        )
    return f"{head}. Migrate the store to {SCHEMA_VERSION} first, with just_vcf.migrate_store(path)"


def _filled_warning(migration: StoreMigration, filled: FilledUnknown) -> str:
    return (
        f"store migrated from schema {migration.from_version} to {migration.to_version}: at the step to "
        f"{filled.version}, {filled.frame} {', '.join(filled.columns)} on {len(filled.facet_ids)} facet(s) "
        f"({', '.join(filled.facet_ids)}): {filled.reason}"
    )


def migrate_store(path: Path | str, keep_previous: bool = False) -> StoreMigration:
    """Rewrite the store at `path`, written under an older schema version, to this one.

    The steps of `just_vcf.store_migration` are applied in order from the store's version to
    `SCHEMA_VERSION`, to every facet's four frames. Under the store's lock, each facet is written anew
    into a `.migrating-*` directory beside the old files and checked against them (this version's
    shape, the same rows, the old columns' values unchanged); only when every facet passes is the
    migration marked ready and swapped in: the new facets move to `facets-<this version>/`, a directory
    no manifest named before, and the new manifest, naming it, replaces the old one, which commits the
    migration. Only then do the old manifest and facets go to `.previous-<version>`, to be removed, or
    kept with `keep_previous=True`. A migration cut off before it was ready leaves the store as it was,
    and the next call removes what it wrote; one cut off after finishes on the next call.

    A reader meanwhile takes no lock and is never kept waiting (RM309): until the commit it reads the
    old manifest beside the old files, which this just-vcf refuses by their version, and after it the
    new manifest beside the new files. A frame read before the commit and collected after the old files
    went fails; it never reads the new files under the old version.

    Returns what was done, also recorded in the manifest's `migrations`: the steps, the facets, and
    every value filled unknown (`FilledUnknown`), which `Store.loaded()` repeats as warnings. A call
    that finishes a migration an earlier one committed but did not clean up after returns that
    migration, as the manifest records it. A store already at this version, with nothing left to
    finish, is left as it is (nothing applied, `migrated` null). Refused with `StoreVersionError`: a
    store of a later version (no downgrade), or of one no store was written under.
    """
    where = Path(path)
    _read_manifest(where)
    with _locked(where):
        finished = _finish_migration(where)
        manifest = _read_manifest(where)
        if manifest.schema_version == SCHEMA_VERSION:
            return finished or StoreMigration(from_version=SCHEMA_VERSION, to_version=SCHEMA_VERSION)
        chain = migration_chain(manifest.schema_version)
        if chain is None:
            raise StoreVersionError(_version_refusal(manifest.schema_version, "this just-vcf"))
        # A damaged facet would be migrated as the rows it reads back as: refused first (F45).
        _refuse_damaged(where, manifest, [entry.facet_id for entry in manifest.facets], read=True)
        stage = where / f"{_MIGRATING}{os.getpid()}-{os.urandom(4).hex()}"
        (stage / _FACETS_DIR).mkdir(parents=True)
        try:
            filled, files = _migrate_facets(where, stage, manifest, chain)
            record = StoreMigration(
                from_version=manifest.schema_version,
                to_version=SCHEMA_VERSION,
                migrated=_now(),
                steps=tuple(step.applied() for step in chain),
                facets=tuple(entry.facet_id for entry in manifest.facets),
                filled_unknown=filled,
            )
            _fsync_dir(stage / _FACETS_DIR)
            _write_manifest(
                stage,
                manifest.model_copy(
                    update={
                        "schema_version": SCHEMA_VERSION,
                        "migrations": (*manifest.migrations, record),
                        "store_layout": STORE_LAYOUT,
                        "facets_dir": _versioned_dir(SCHEMA_VERSION),
                        "facets": tuple(entry.model_copy(update={"files": files[entry.facet_id]}) for entry in manifest.facets),
                    }
                ),
            )
            marker = stage / _READY
            ready = {"from_version": manifest.schema_version, "from_dir": manifest.facets_dir, "keep_previous": keep_previous}
            marker.write_text(json.dumps(ready) + "\n")
            _fsync(marker)
            _fsync_dir(stage)
        except BaseException:
            shutil.rmtree(stage, ignore_errors=True)
            raise
        _finish_migration(where)
    logger.info("store: migrated %d facet(s) from schema %s to %s", len(record.facets), record.from_version, record.to_version)
    return record


def _migrate_facets(
    where: Path, stage: Path, manifest: StoreManifest, chain: tuple[MigrationStep, ...]
) -> tuple[tuple[FilledUnknown, ...], dict[str, dict[str, FileDigest]]]:
    """Write every facet of the store, migrated by `chain`, under `stage`, each checked against its old
    files. Returns what the steps filled unknown, step by step, on the facets each applies to, and each
    facet's new files' digests."""
    applies: dict[tuple[int, int], list[str]] = {}
    files: dict[str, dict[str, FileDigest]] = {}
    for entry in manifest.facets:
        old = {name: pl.scan_parquet(where / manifest.facets_dir / entry.facet_id / f"{name}.parquet") for name in FRAMES}
        frames = dict(old)
        for at, step in enumerate(chain):
            # A caveat reads the facet row as the step finds it.
            for which, caveat in enumerate(step.caveats):
                if frames["facets"].filter(caveat.applies).select(pl.len()).collect().item() and (
                    caveat.rows is None or frames[caveat.frame].filter(caveat.rows).select(pl.len()).collect().item()
                ):
                    applies.setdefault((at, which), []).append(entry.facet_id)
            # A step that reads each row's facet reads the facets frame as the step finds it.
            frames = {name: step.apply(name, frame, frames["facets"]) for name, frame in frames.items()}
        target = stage / _FACETS_DIR / entry.facet_id
        target.mkdir()
        files[entry.facet_id] = _sink_facet(target, frames)
        _verify_migrated(entry.facet_id, old, target)
    filled = tuple(
        FilledUnknown(
            version=step.to_version,
            frame=caveat.frame,
            columns=caveat.columns,
            facet_ids=tuple(sorted(applies[(at, which)])),
            reason=caveat.reason,
        )
        for at, step in enumerate(chain)
        for which, caveat in enumerate(step.caveats)
        if (at, which) in applies
    )
    return filled, files


def _verify_migrated(facet_id: str, old: dict[str, pl.LazyFrame], target: Path) -> None:
    """Each migrated file has this version's shape, the old file's row count, and the old columns'
    values unchanged (a digest of every row, the new columns cast back to the old dtypes)."""
    for name in FRAMES:
        new = pl.scan_parquet(target / f"{name}.parquet")
        if new.collect_schema() != _SCHEMAS[name]:
            raise StoreError(f"migrating facet {facet_id}: its {name} frame does not have schema {SCHEMA_VERSION}'s shape")
        before = old[name].collect_schema()
        kept = before.names()
        was, now = pl.collect_all([_digest(old[name], kept), _digest(new.select(pl.col(c).cast(before[c]) for c in kept), kept)])
        if was["rows"].item() != now["rows"].item():
            raise StoreError(
                f"migrating facet {facet_id}: its {name} frame has {now['rows'].item()} rows after, {was['rows'].item()} before"
            )
        if not was.equals(now):
            raise StoreError(f"migrating facet {facet_id}: values of its {name} frame changed")


def _digest(frame: pl.LazyFrame, columns: list[str]) -> pl.LazyFrame:
    """Row count and an order-free digest of `columns`: each row's 64-bit hash, its top and its bottom
    32 bits each summed (so neither sum overflows below four billion rows). One lazy aggregate that
    polars' streaming engine runs without an in-memory fallback, on polars 1.44 and 2.1 alike. Two
    digests compare only within one process: polars' row hash is not stable across releases."""
    row = pl.struct(columns).hash(seed=0)
    return frame.select(pl.len().alias("rows"), (row // (1 << 32)).sum().alias("digest"), (row % (1 << 32)).sum().alias("digest_low"))


def _finish_migration(where: Path) -> StoreMigration | None:
    """Under the store's lock: finish a migration whose files were all written and checked (its `READY`
    marker), and remove one that was cut off before. Returns the migration this call committed, or the
    one an earlier call committed (the live manifest's last) when only its cleanup was left; else None.

    Each move is skipped when it is already done, so a call cut off anywhere finishes on the next. The
    order: the old manifest copied to `.previous-<version>`, the new facets moved to the directory the
    new manifest names, the new manifest moved over the old (the commit), the old facets directory moved
    to `.previous-<version>`, which is then removed unless kept, and the migration's directory last, so
    its marker outlives every step. Until the commit a reader finds the old manifest beside the old
    files, and after it the new manifest beside the new ones: no directory either manifest names
    changes what it holds (RM309).
    """
    finished: StoreMigration | None = None
    for stage in sorted(where.glob(f"{_MIGRATING}*")):
        marker = stage / _READY
        if not marker.is_file():
            logger.info("store: removing %s, a migration cut off before it was ready", stage.name)
            shutil.rmtree(stage, ignore_errors=True)
            continue
        ready = json.loads(marker.read_text())
        # A marker written before RM309 names no directory: its store was at layout 1.
        old_dir = ready.get("from_dir", _FACETS_DIR)
        previous = where / f"{_PREVIOUS}{ready['from_version']}"
        staged_manifest = stage / _MANIFEST
        staged_facets = stage / _FACETS_DIR
        if staged_manifest.is_file():
            previous.mkdir(exist_ok=True)
            if not (previous / _MANIFEST).is_file():
                shutil.copy2(where / _MANIFEST, previous / _MANIFEST)
                _fsync(previous / _MANIFEST)
            staged = _read_manifest(stage)
            if staged.facets_dir == old_dir and staged_facets.is_dir():
                # Staged before RM309, to replace the old facets in place: give the new ones a
                # directory of their own, so no directory the old manifest names changes what it holds.
                staged = staged.model_copy(update={"store_layout": STORE_LAYOUT, "facets_dir": _versioned_dir(staged.schema_version)})
                _write_manifest(stage, staged)
            if staged_facets.is_dir():
                os.rename(staged_facets, where / staged.facets_dir)
                _fsync_dir(where)
            finished = staged.migrations[-1]
            os.replace(staged_manifest, where / _MANIFEST)
            _fsync_dir(where)
        else:
            # Committed by an earlier call cut off before its cleanup: the live manifest records it.
            live = _read_manifest(where)
            if live.migrations and live.migrations[-1].from_version == ready["from_version"]:
                finished = live.migrations[-1]
        if old_dir != _read_manifest(where).facets_dir and (where / old_dir).is_dir():
            previous.mkdir(exist_ok=True)
            # Under its own name, so a kept `.previous-*` reads as the old store did: the manifest copy names it.
            os.rename(where / old_dir, previous / old_dir)
            _fsync_dir(previous)
        if not ready["keep_previous"]:
            shutil.rmtree(previous, ignore_errors=True)
        shutil.rmtree(stage, ignore_errors=True)
    return finished


def _versioned_dir(version: str) -> str:
    """The facets directory a migration to `version` moves the facets to. A store migrates to a version
    at most once (it never goes back), so no manifest of the store named it before."""
    return f"{_FACETS_DIR}-{version}"


class _locked:
    """The store's lock, held for the block (`just_vcf.cache`'s OS file lock)."""

    def __init__(self, path: Path) -> None:
        self.lock_path = path / _LOCK

    def __enter__(self) -> None:
        self.handle = _acquire(self.lock_path, blocking=True)

    def __exit__(self, *_: object) -> None:
        _release(self.handle)


def _read_manifest(path: Path) -> StoreManifest:
    manifest_path = path / _MANIFEST
    if not manifest_path.is_file():
        raise StoreError("no store here: there is no manifest")
    raw = manifest_path.read_bytes()
    try:
        manifest = StoreManifest.model_validate_json(raw)
    except ValidationError as err:
        raise StoreVersionError(
            f"the store's manifest is not one this just-vcf reads ({err.error_count()} error(s)); a later layout?"
        ) from err
    if manifest.store_layout not in range(1, STORE_LAYOUT + 1):
        raise StoreVersionError(f"the store has layout {manifest.store_layout}; this just-vcf reads layouts 1 to {STORE_LAYOUT}")
    # Layout 1 keeps `facets/`, layout 2 the directory its migration named; layout 3 either, by whether one ran.
    allowed = {1: {_FACETS_DIR}, 2: {_versioned_dir(manifest.schema_version)}}.get(
        manifest.store_layout, {_FACETS_DIR, _versioned_dir(manifest.schema_version)}
    )
    if manifest.facets_dir not in allowed:
        raise StoreError(f"the store's manifest names facets directory {manifest.facets_dir!r}, not the one its layout gives")
    return manifest


def _write_manifest(path: Path, manifest: StoreManifest) -> None:
    """Written to a temporary name, synced and moved over, so a reader never sees half a manifest."""
    temporary = path / f"{_MANIFEST}.tmp-{os.getpid()}"
    temporary.write_text(manifest.model_dump_json(indent=1) + "\n")
    _fsync(temporary)
    os.replace(temporary, path / _MANIFEST)
    _fsync_dir(path)


def _fsync(path: Path) -> None:
    handle = os.open(path, os.O_RDONLY)
    try:
        os.fsync(handle)
    finally:
        os.close(handle)


def _fsync_dir(path: Path) -> None:
    """Make a rename in `path` durable. Windows cannot open a directory to sync it; there the rename
    is as durable as the filesystem makes it."""
    if os.name == "nt":
        return
    _fsync(path)


def _now() -> datetime:
    return datetime.now(timezone.utc)
