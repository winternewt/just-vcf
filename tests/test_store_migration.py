"""RM276: migrating a durable store written under an older schema version to this one.

Every old store here is built by hand from docs/SCHEMA.md's history ("Changes since sign-off"), not by
running old code: a store is written now, then each of its files is rewritten as the older version's
loaders wrote it (the columns a later bump added dropped, `phase_set_kinds` cast back to its two
members, the values a later loader fills set as the older one left them), and the manifest names the
older version. The expected migrated frames are the same hand-built frames with the later columns
added null. Every fixture is synthetic; every store is under `tmp_path`.
"""

import json
import logging
import os
import shutil
from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, load, resolve_ref
from just_vcf import store as store_module
from just_vcf.loaders.cgi import FORMATS as CGI_FORMATS
from just_vcf.loading import Loaded
from just_vcf.reference import RESOLVE_VERSION
from just_vcf.schema import BLOCKS, CALLS, FACETS, LINKS, SCHEMA_VERSION
from just_vcf.store import FRAMES, Store, StoreConflictError, StoreError, StoreVersionError, migrate_store
from just_vcf.store_migration import MIGRATIONS, STORE_FIRST_VERSION, migration_chain, version_key
from test_load_cgi import LOCI, var_text
from test_load_cgi import write as write_cgi
from test_imputation_quality import COLUMNS as IMPUTED_COLUMNS
from test_imputation_quality import MINIMAC_META
from test_load_vcf import vcf_text
from test_load_vcf import write as write_vcf_text
from test_person import _array_file
from test_store import GVCF, SUBJECT, _files, _resolved_cgi
from test_sv_claim import LOADED_RECORDS as SV_CLAIM_RECORDS
from test_sv_claim import v45 as sv_claim_vcf
from test_svlen import RECORDS as SVLEN_RECORDS
from test_svlen import v45 as svlen_vcf
from test_unstated_ref import RECORDS
from test_unstated_ref import vcf as unstated_vcf
from test_unstated_ref import write_fasta as unstated_fasta

VERSIONS = ("0.0.14", "0.0.15", "0.0.16", "0.0.17", "0.0.18", "0.0.19", "0.0.20", "0.0.21", "0.0.22", "0.0.23", "0.0.24", "0.0.25", "0.0.26", "0.0.27", "0.0.28", "0.0.29")
"""Every schema version a store can have been written under: the store shipped under 0.0.14 (merge
6830fb7, 2026-10-23, between 0.0.14's merge 04c5db3 and 0.0.15's 8b72a46)."""

ADDED: dict[str, dict[str, tuple[str, ...]]] = {
    "0.0.15": {"calls": ("phase_set_ordinals", "phase_set_qualities")},
    "0.0.16": {"facets": ("reference", "aligner", "aligner_version", "method_steps")},
    "0.0.18": {"facets": ("gl_source",)},
    "0.0.19": {"calls": ("hq",)},
    "0.0.20": {"facets": ("resolve_version",)},
    "0.0.21": {"facets": ("resolve_inputs",)},
    "0.0.23": {"calls": ("imputation_r2", "imputation_empirical_r2")},
    "0.0.24": {"calls": ("sv_claim",)},
    "0.0.25": {"calls": ("svlen",)},
    "0.0.27": {"calls": ("source_ref_read",)},
    "0.0.28": {"facets": ("stated_library", "stated_aligner", "stated_route")},
    "0.0.29": {"calls": ("phase_quality",)},
}
"""The columns each bump since the store shipped added (SCHEMA.md "Changes since sign-off")."""

PROVEN = frozenset({"source_ref_read"})
"""Added columns a step fills from what the stored row proves (0.0.27, RM314) rather than null. On a
facet read from a file, which every fixture here is, the proof is whole: the migrated value is the one a
load today gives, kept from the load by `_nulled`. tests/test_source_ref_read.py covers the facets a
step made."""

KINDS_BEFORE_0017 = pl.List(pl.Enum(["ps", "psl"]))
"""`calls.phase_set_kinds` before 0.0.17 added `cgi_haplink`."""

REF_CHECK_BEFORE_0022 = pl.Enum(["not_run", "match", "mismatch"])
"""`calls.ref_check` before 0.0.22 added `unstated`."""

SCHEMAS = dict(zip(FRAMES, (FACETS, CALLS, BLOCKS, LINKS)))

IMPUTED_RECORDS = [
    "1\t100\t.\tA\tG\t.\tPASS\tAF=0.1;R2=0.95;IMPUTED\tGT:DS\t0|1:1.02",
    "1\t200\t.\tC\tT\t.\tPASS\tAF=0.2;R2=0.88;ER2=0.91;TYPED\tGT:DS\t0|0:0.05",
]

PHASED = [
    "1\t100\t.\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:100",
    "1\t200\t.\tC\tT\t50\tPASS\t.\tGT:PS\t1|0:100",
    "1\t300\t.\tG\tA\t50\tPASS\t.\tGT:PS\t0/1:.",
]


def _key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def _sources(tmp_path: Path) -> list[Loaded]:
    """A gVCF, a PS-phased VCF, an array export and a CGI `var`: every frame and both caveat kinds."""
    gvcf = vcf_text(GVCF, fmt=("GT", "GQ", "MIN_DP", "PL"), info=("END",))
    phased = vcf_text(PHASED, fmt=("GT", "PS"))
    return [
        load(write_vcf_text(tmp_path, gvcf, "sample.g.vcf"), subject=SUBJECT),
        load(write_vcf_text(tmp_path, phased, "phased.vcf"), subject=SUBJECT),
        load(_array_file(tmp_path), subject=SUBJECT),
        load(write_cgi(tmp_path, var_text(LOCI), "var-GS000000001-ASM.tsv.bz2"), subject=SUBJECT),
    ]


def _facet_ids(sources: list[Loaded]) -> dict[str, str]:
    """facet_id → format_id."""
    rows = [loaded.facets.select("facet_id", "format_id").collect() for loaded in sources]
    return {facet_id: format_id for frame in rows for facet_id, format_id in frame.iter_rows()}


def _phased_id(sources: list[Loaded]) -> str:
    return sources[1].facets.collect()["facet_id"].item()


def _as_left(name: str, frame: pl.DataFrame, version: str, cgi: list[str], psl_dropped: list[str]) -> pl.DataFrame:
    """`frame` (this version's shape) with the values an older loader left: CGI rows unphased before
    0.0.17 read hapLink, and the facets in `psl_dropped` listing FORMAT/PSL among their dropped fields
    (a VCF 4.5 file whose PSL the loaders before 0.0.15 left out)."""
    if name == "calls" and _key(version) < _key("0.0.17"):
        frame = frame.with_columns(
            pl.when(pl.col("facet_id").is_in(cgi)).then(None).otherwise(pl.col(column)).alias(column)
            for column in ("phased", "phase_sets", "phase_set_kinds")
        )
    if name == "facets" and psl_dropped:
        frame = frame.with_columns(
            pl.when(pl.col("facet_id").is_in(psl_dropped))
            .then(pl.concat_list(pl.col("dropped_fields"), pl.lit(["FORMAT/PSL"])))
            .otherwise(pl.col("dropped_fields"))
            .alias("dropped_fields")
        )
    return frame


def _shaped(name: str, frame: pl.DataFrame, version: str) -> pl.DataFrame:
    """`frame` in the shape `version`'s loaders wrote: later columns dropped, the enum narrowed."""
    for bump, frames in ADDED.items():
        if _key(version) < _key(bump):
            frame = frame.drop(frames.get(name, ()))
    if name == "calls" and _key(version) < _key("0.0.17"):
        frame = frame.with_columns(pl.col("phase_set_kinds").cast(KINDS_BEFORE_0017))
    if name == "calls" and _key(version) < _key("0.0.22"):
        frame = frame.with_columns(pl.col("ref_check").cast(REF_CHECK_BEFORE_0022))
    return frame


def _nulled(name: str, frame: pl.DataFrame, version: str) -> pl.DataFrame:
    """`frame` with every column a bump after `version` added set null, but a `PROVEN` one, which keeps
    the load's value: what a migration can give."""
    later = [
        column for bump, frames in ADDED.items() if _key(bump) > _key(version) for column in frames.get(name, ()) if column not in PROVEN
    ]
    return frame.with_columns(pl.lit(None, dtype=frame.schema[column]).alias(column) for column in later)


def _old_store(root: Path, version: str, sources: list[Loaded], psl_dropped: list[str] = ()) -> dict[str, pl.DataFrame]:
    """A store at `version`, written as that version would have written it. Returns the frames a
    migration to this version should read back."""
    store = Store.open(root, subject=SUBJECT)
    for loaded in sources:
        store.add(loaded)
    cgi = [facet_id for facet_id, format_id in _facet_ids(sources).items() if format_id in CGI_FORMATS]
    expected: dict[str, list[pl.DataFrame]] = {name: [] for name in FRAMES}
    for facet_id in store.facet_ids:
        for name in FRAMES:
            path = root / "facets" / facet_id / f"{name}.parquet"
            left = _as_left(name, pl.read_parquet(path), version, cgi, list(psl_dropped))
            old = _shaped(name, left, version)
            path.unlink()
            old.write_parquet(path)
            expected[name].append(_nulled(name, left, version))
    manifest = root / "manifest.json"
    manifest.write_text(json.dumps({**json.loads(manifest.read_text()), "schema_version": version}))
    return {name: pl.concat(parts) if parts else pl.DataFrame(schema=SCHEMAS[name]) for name, parts in expected.items()}


def _read_back(store: Store) -> dict[str, pl.DataFrame]:
    loaded = store.loaded()
    return dict(zip(FRAMES, pl.collect_all([loaded.facets, loaded.calls, loaded.blocks, loaded.links])))


def _snapshot(root: Path) -> tuple[dict[str, tuple[str, int]], bytes]:
    return _files(root), (root / "manifest.json").read_bytes()


def test_the_chain_runs_from_the_stores_first_version_to_this_one() -> None:
    assert STORE_FIRST_VERSION == VERSIONS[0] and VERSIONS[-1] == SCHEMA_VERSION, "a new bump needs its step here"
    assert [(step.from_version, step.to_version) for step in MIGRATIONS] == list(zip(VERSIONS, VERSIONS[1:]))
    assert migration_chain(STORE_FIRST_VERSION) == MIGRATIONS
    assert migration_chain(SCHEMA_VERSION) == ()
    frames = {name: _shaped(name, pl.DataFrame(schema=schema), STORE_FIRST_VERSION).lazy() for name, schema in SCHEMAS.items()}
    for step in MIGRATIONS:
        frames = {name: step.apply(name, frame, frames["facets"]) for name, frame in frames.items()}
    for name, schema in SCHEMAS.items():
        assert frames[name].collect_schema() == schema, name


def test_each_steps_added_and_retyped_columns_are_what_it_does() -> None:
    for step in MIGRATIONS:
        before = {name: _shaped(name, pl.DataFrame(schema=schema), step.from_version).schema for name, schema in SCHEMAS.items()}
        facets = pl.LazyFrame(schema=before["facets"])
        after = {name: step.apply(name, pl.LazyFrame(schema=before[name]), facets).collect_schema() for name in FRAMES}
        added = [f"{name}.{column}" for name in FRAMES for column in after[name] if column not in before[name]]
        retyped = [
            f"{name}.{column}" for name in FRAMES for column in before[name] if after[name][column] != before[name][column]
        ]
        assert tuple(added) == step.added and tuple(retyped) == step.retyped, step.to_version


@pytest.mark.parametrize("step", MIGRATIONS, ids=lambda step: f"{step.from_version}-{step.to_version}")
def test_each_step_turns_one_versions_frames_into_the_next(tmp_path: Path, step) -> None:
    sources = _sources(tmp_path)
    cgi = [facet_id for facet_id, format_id in _facet_ids(sources).items() if format_id in CGI_FORMATS]
    current = {name: pl.concat([getattr(loaded, name).collect() for loaded in sources]) for name in FRAMES}
    facets = _shaped("facets", _as_left("facets", current["facets"], step.from_version, cgi, []), step.from_version).lazy()
    for name, frame in current.items():
        left = _as_left(name, frame, step.from_version, cgi, [])
        old = _shaped(name, left, step.from_version)
        want = _shaped(name, _nulled(name, left, step.from_version), step.to_version)
        got = step.apply(name, old.lazy(), facets).collect()
        assert got.schema == want.schema, name
        assert got.equals(want), name
    assert current["calls"]["phase_set_kinds"].explode(empty_as_null=False).drop_nulls().len() > 0, "the enum cast meets values"


@pytest.mark.parametrize("version", VERSIONS[:-1])
def test_a_store_of_each_older_version_migrates_to_this_one(tmp_path: Path, version: str) -> None:
    root = tmp_path / "store"
    sources = _sources(tmp_path)
    expected = _old_store(root, version, sources)
    store = Store.open(root)
    assert store.schema_version == version
    with pytest.raises(StoreVersionError) as refused:
        store.loaded()
    message = str(refused.value)
    assert "migrate_store" in message and version in message and SCHEMA_VERSION in message
    with pytest.raises(StoreVersionError) as refused:
        store.add(sources[0])
    assert "migrate_store" in str(refused.value)

    report = migrate_store(root)
    assert (report.from_version, report.to_version) == (version, SCHEMA_VERSION)
    chain = migration_chain(version)
    assert [(step.from_version, step.to_version) for step in report.steps] == [(s.from_version, s.to_version) for s in chain]
    assert report.facets == store.facet_ids and len(report.facets) == len(sources)
    assert store.schema_version == SCHEMA_VERSION
    got = _read_back(store)
    for name in FRAMES:
        assert got[name].schema == SCHEMAS[name], name
        assert got[name].equals(expected[name]), name
    assert not list(root.glob(".migrating-*")) and not list(root.glob(".previous-*")), "the old files go once verified"
    assert store.manifest.migrations == (report,)
    assert store.add(store.loaded()).present == store.facet_ids, "the migrated store takes adds again"
    held = sources[0].facets.collect()["facet_id"].item()
    if any(held in filled.facet_ids for filled in report.filled_unknown):
        # RM305: the migration left values unknown that a load today writes, so the source loaded again
        # reads otherwise than the held rows, and goes into a new store.
        with pytest.raises(StoreConflictError, match=f"held with other rows: {held}"):
            store.add(sources[0])
    else:
        assert store.add(sources[0]).present == (held,)

    again = migrate_store(root)
    assert again.steps == () and again.from_version == SCHEMA_VERSION, "a current store is left as it is"


def test_the_report_names_what_was_filled_unknown_and_loaded_repeats_it(tmp_path: Path) -> None:
    root = tmp_path / "store"
    sources = _sources(tmp_path)
    formats = _facet_ids(sources)
    phased = _phased_id(sources)
    _old_store(root, STORE_FIRST_VERSION, sources, psl_dropped=[phased])
    report = migrate_store(root)

    vcf = tuple(sorted(facet_id for facet_id, format_id in formats.items() if format_id == "vcf"))
    cgi = tuple(sorted(facet_id for facet_id, format_id in formats.items() if format_id in CGI_FORMATS))
    assert len(vcf) == 2 and len(cgi) == 1
    filled = [(entry.version, entry.frame, entry.facet_ids) for entry in report.filled_unknown]
    assert filled == [
        ("0.0.15", "calls", (phased,)),
        ("0.0.16", "facets", vcf),
        ("0.0.17", "calls", cgi),
        ("0.0.18", "facets", vcf),
        ("0.0.19", "calls", cgi),
    ], "the array facet loses nothing; no masterVarBeta, so no read-count entry"
    assert all("load the source again" in entry.reason for entry in report.filled_unknown)

    warnings = Store.open(root).loaded().warnings
    for entry in report.filled_unknown:
        line = next(line for line in warnings if f"step to {entry.version}, {entry.frame}" in line)
        assert all(facet_id in line for facet_id in entry.facet_ids) and entry.reason in line
    assert SUBJECT not in json.dumps([*warnings, report.model_dump_json()]), "facet ids, never the subject"


def test_a_resolved_facet_migrated_to_0020_has_its_resolve_version_named_unknown(tmp_path: Path) -> None:
    """A 0.0.19 store recorded no rule for the REF it holds: the step to 0.0.20 fills `resolve_version`
    null on a resolved facet, names it, and the store then refuses the facet resolved today, whose
    version is known, as another REF state of it. An unresolved facet loses nothing."""
    loaded, resolved, _ = _resolved_cgi(tmp_path)
    array = load(_array_file(tmp_path), subject=SUBJECT)
    root = tmp_path / "store"
    expected = _old_store(root, "0.0.19", [resolved, array])
    report = migrate_store(root)
    facet_id = resolved.facets.collect()["facet_id"].item()
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.20", "facets", ("resolve_version",), (facet_id,))
    ]
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    with pytest.raises(StoreConflictError, match="unrecorded RESOLVE_VERSION"):
        Store.open(root).add(resolved)


def test_a_facet_with_an_all_n_ref_migrated_to_0022_keeps_mismatch_and_is_named(tmp_path: Path) -> None:
    """A 0.0.21 store's rows whose source REF is only N were compared as bases (RESOLVE_VERSION 12:
    `mismatch`). The step to 0.0.22 widens the enum and keeps those values, never rewrites them: it
    names the facets that hold such rows, and only those, and the store then refuses the facet resolved
    today (`unstated`, RESOLVE_VERSION 13) as another REF state of it."""
    reference = ReferenceStore.open(tmp_path / "unstated-store")
    reference.add_fasta(unstated_fasta(tmp_path / "unstated.fa"))
    cnv = resolve_ref(load(unstated_vcf(tmp_path, RECORDS), subject=SUBJECT), reference)
    all_n = pl.col("source_ref").str.contains(r"^[Nn]+$").fill_null(False)
    # As RESOLVE_VERSION 12 left the facet: the all-N rows compared as bases.
    left = cnv.model_copy(
        update={
            "calls": cnv.calls.with_columns(
                pl.when(pl.col("ref_check") == "unstated").then(pl.lit("mismatch")).otherwise(pl.col("ref_check").cast(pl.String)).cast(CALLS["ref_check"]).alias("ref_check")
            ),
            "facets": cnv.facets.with_columns(pl.lit(RESOLVE_VERSION - 1, dtype=pl.UInt32).alias("resolve_version")),
        }
    )
    left_mismatch = left.calls.filter(all_n & (pl.col("ref_check") == "mismatch")).select(pl.len()).collect().item()
    assert left_mismatch == cnv.calls.filter(pl.col("ref_check") == "unstated").select(pl.len()).collect().item() > 0
    _, cgi, _ = _resolved_cgi(tmp_path)
    root = tmp_path / "store"
    _old_store(root, "0.0.21", [left, cgi])
    facet_id = cnv.facets.collect()["facet_id"].item()

    report = migrate_store(root)
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.22", "calls", ("ref_check",), (facet_id,)),
        # Its copy-number rows are symbolic SVs, whose lengths no store before 0.0.25 kept.
        ("0.0.25", "calls", ("svlen",), (facet_id,)),
    ], "the CGI facet holds no all-N REF and no SV, so it is not named"
    got = Store.open(root).loaded().calls.filter(pl.col("facet_id") == facet_id).collect()
    assert got["ref_check"].dtype == CALLS["ref_check"]
    assert got.filter(all_n & (pl.col("ref_check") == "mismatch")).height == left_mismatch, "kept, not rewritten"
    with pytest.raises(StoreConflictError, match=f"RESOLVE_VERSION {RESOLVE_VERSION - 1}"):
        Store.open(root).add(cnv)


def test_an_imputed_facet_migrated_to_0023_has_its_quality_named_not_read(tmp_path: Path) -> None:
    """A 0.0.22 load left INFO R2 and ER2 out (in `dropped_fields`): the step to 0.0.23 adds the two
    columns null and names that facet, and only it, since a reload reads them; a VCF that never wrote
    them loses nothing."""
    imputed = load(write_vcf_text(tmp_path, "\n".join([*MINIMAC_META, IMPUTED_COLUMNS, *IMPUTED_RECORDS]) + "\n", "minimac.dose.vcf"), subject=SUBJECT)
    assert imputed.calls.select(pl.col("imputation_r2").is_not_null().sum()).collect().item() == len(IMPUTED_RECORDS)
    # As a 0.0.22 load left it: the keys not carried, so listed as dropped.
    left = imputed.model_copy(
        update={"facets": imputed.facets.with_columns(pl.concat_list("dropped_fields", pl.lit(["INFO/ER2", "INFO/R2"])).list.sort().alias("dropped_fields"))}
    )
    plain = load(write_vcf_text(tmp_path, vcf_text(PHASED, fmt=("GT", "PS")), "phased.vcf"), subject=SUBJECT)
    root = tmp_path / "store"
    expected = _old_store(root, "0.0.22", [left, plain])
    facet_id = imputed.facets.collect()["facet_id"].item()

    report = migrate_store(root)
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.23", "calls", ("imputation_r2", "imputation_empirical_r2"), (facet_id,))
    ]
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    assert got["calls"].filter(pl.col("facet_id") == facet_id)["imputation_r2"].null_count() == len(IMPUTED_RECORDS), "not read, never invented"


def test_an_sv_facet_migrated_to_0024_has_its_claims_named_not_read(tmp_path: Path) -> None:
    """A 0.0.23 load left INFO SVCLAIM out (in `dropped_fields`): the step to 0.0.24 adds `sv_claim`
    null and names that facet, and only it; a VCF that never wrote SVCLAIM loses nothing."""
    claims = load(sv_claim_vcf(tmp_path, "claims", SV_CLAIM_RECORDS), subject=SUBJECT)
    held = claims.calls.select(pl.col("sv_claim").is_not_null().sum()).collect().item()
    assert held > 0
    # As a 0.0.23 load left it: the key not carried, so listed as dropped.
    left = claims.model_copy(
        update={"facets": claims.facets.with_columns(pl.concat_list("dropped_fields", pl.lit(["INFO/SVCLAIM"])).list.sort().alias("dropped_fields"))}
    )
    plain = load(write_vcf_text(tmp_path, vcf_text(PHASED, fmt=("GT", "PS")), "phased.vcf"), subject=SUBJECT)
    root = tmp_path / "store"
    expected = _old_store(root, "0.0.23", [left, plain])
    facet_id = claims.facets.collect()["facet_id"].item()

    report = migrate_store(root)
    assert [step.to_version for step in report.steps] == ["0.0.24", "0.0.25", "0.0.26", "0.0.27", "0.0.28", "0.0.29"]
    # Its <DEL> and <DUP> rows are named again by the step to 0.0.25: svlen was not kept before it.
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.24", "calls", ("sv_claim",), (facet_id,)),
        ("0.0.25", "calls", ("svlen",), (facet_id,)),
    ]
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    assert got["calls"].schema["sv_claim"] == CALLS["sv_claim"]
    assert got["calls"]["sv_claim"].is_null().all(), "not read, never invented"


def test_an_sv_facet_migrated_to_0025_has_its_lengths_named_not_kept(tmp_path: Path) -> None:
    """Before 0.0.25 the loader read INFO SVLEN into `end_pos` and kept nothing else: the step adds
    `svlen` null and names the facets holding a symbolic SV row (a length the source stated was not
    kept), and only those; a facet of sequence rows loses nothing."""
    lengths = load(svlen_vcf(tmp_path, "lengths", SVLEN_RECORDS), subject=SUBJECT)
    assert lengths.calls.select(pl.col("svlen").is_not_null().sum()).collect().item() > 0
    plain = load(write_vcf_text(tmp_path, vcf_text(PHASED, fmt=("GT", "PS")), "phased.vcf"), subject=SUBJECT)
    root = tmp_path / "store"
    expected = _old_store(root, "0.0.24", [lengths, plain])
    facet_id = lengths.facets.collect()["facet_id"].item()

    report = migrate_store(root)
    assert [step.to_version for step in report.steps] == ["0.0.25", "0.0.26", "0.0.27", "0.0.28", "0.0.29"]
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.25", "calls", ("svlen",), (facet_id,))
    ]
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    assert got["calls"].schema["svlen"] == CALLS["svlen"]
    assert got["calls"]["svlen"].is_null().all(), "not kept, never invented"
    with pytest.raises(StoreConflictError, match=f"held with other rows: {facet_id}"):
        Store.open(root).add(lengths)


def test_a_newer_store_is_refused_never_downgraded(tmp_path: Path) -> None:
    root = tmp_path / "store"
    Store.open(root, subject=SUBJECT).add(_sources(tmp_path)[0])
    newer = ".".join([*SCHEMA_VERSION.split(".")[:-1], str(int(SCHEMA_VERSION.split(".")[-1]) + 1)])
    manifest = root / "manifest.json"
    manifest.write_text(json.dumps({**json.loads(manifest.read_text()), "schema_version": newer}))
    before = _snapshot(root)
    with pytest.raises(StoreVersionError) as refused:
        Store.open(root).loaded()
    assert "upgrade just-vcf" in str(refused.value) and newer in str(refused.value)
    with pytest.raises(StoreVersionError) as refused:
        migrate_store(root)
    assert "upgrade just-vcf" in str(refused.value)
    assert _snapshot(root) == before


@pytest.mark.parametrize("version", ["0.0.1", "0.0.9", "0.0.13", "x.y"])
def test_a_version_no_store_was_written_under_has_no_migration(tmp_path: Path, version: str) -> None:
    root = tmp_path / "store"
    Store.open(root, subject=SUBJECT).add(_sources(tmp_path)[0])
    manifest = root / "manifest.json"
    manifest.write_text(json.dumps({**json.loads(manifest.read_text()), "schema_version": version}))
    assert migration_chain(version) is None
    for attempt in (lambda: Store.open(root).loaded(), lambda: migrate_store(root)):
        with pytest.raises(StoreVersionError) as refused:
            attempt()
        message = str(refused.value)
        assert "no migration" in message and STORE_FIRST_VERSION in message
        assert "upgrade" not in message, "0.0.9 is older than 0.0.19, not newer"
    assert version_key("0.0.9") < version_key("0.0.19")


def _failing(monkeypatch: pytest.MonkeyPatch, frame: str, broken: Callable[[pl.LazyFrame], pl.LazyFrame]) -> None:
    step = MIGRATIONS[-1]
    if frame in step.by_facet:
        by_facet = step.by_facet[frame]
        monkeypatch.setitem(step.by_facet, frame, lambda lazy, facets: broken(by_facet(lazy, facets)))
        return
    original = step.frames.get(frame, lambda lazy: lazy)
    monkeypatch.setitem(step.frames, frame, lambda lazy: broken(original(lazy)))


def test_a_migration_that_fails_its_check_or_raises_leaves_the_store_as_it_was(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "store"
    expected = _old_store(root, STORE_FIRST_VERSION, _sources(tmp_path))
    before = _snapshot(root)

    with monkeypatch.context() as patch:
        _failing(patch, "calls", lambda lazy: lazy.slice(1))
        with pytest.raises(StoreError) as refused:
            migrate_store(root)
        assert "rows" in str(refused.value)
    assert _snapshot(root) == before and not list(root.glob(".migrating-*"))

    with monkeypatch.context() as patch:
        _failing(patch, "calls", lambda lazy: lazy.with_columns(pl.col("pos") + 1))
        with pytest.raises(StoreError) as refused:
            migrate_store(root)
        assert "values of its calls frame changed" in str(refused.value)
    assert _snapshot(root) == before and not list(root.glob(".migrating-*"))

    seen: list[int] = []

    def raise_on_the_second(lazy: pl.LazyFrame) -> pl.LazyFrame:
        seen.append(1)
        if len(seen) == 2:
            raise RuntimeError("a step that fails midway")
        return lazy

    with monkeypatch.context() as patch:
        _failing(patch, "facets", raise_on_the_second)
        with pytest.raises(RuntimeError):
            migrate_store(root)
    assert _snapshot(root) == before and not list(root.glob(".migrating-*"))

    migrate_store(root)
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)


@pytest.mark.parametrize("call", ["rename", "replace"])
def test_a_migration_cut_off_after_its_check_finishes_on_the_next_call(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture, call: str
) -> None:
    """Cut off as the new facets move in (`rename`), or before the manifest is committed (`replace`):
    the store refuses reads at the old version until the next `migrate_store` finishes the swap."""
    root = tmp_path / "store"
    expected = _old_store(root, STORE_FIRST_VERSION, _sources(tmp_path))
    real = getattr(os, call)

    def cut(source: object, target: object, *args: object, **kwargs: object) -> None:
        moving_in = call == "rename" and Path(str(target)) == root / f"facets-{SCHEMA_VERSION}"
        committing = call == "replace" and Path(str(target)) == root / "manifest.json"
        if moving_in or committing:
            raise OSError("cut off")
        real(source, target, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(os, call, cut)
        with pytest.raises(OSError):
            migrate_store(root)
    with caplog.at_level(logging.WARNING, logger="just_vcf.store"):
        store = Store.open(root)
    assert "migration" in caplog.text
    assert store.schema_version == STORE_FIRST_VERSION
    with pytest.raises(StoreVersionError):
        store.loaded()

    report = migrate_store(root)
    assert report.from_version == STORE_FIRST_VERSION and report.to_version == SCHEMA_VERSION
    got = _read_back(store)
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    assert not list(root.glob(".migrating-*")) and not list(root.glob(".previous-*"))


def test_a_migration_cut_off_after_its_commit_reports_it_on_the_next_call(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Cut off after the new manifest is committed, before the old version's files and the migration's
    directory are removed: the store reads at this version, and the next `migrate_store` removes what
    was left and reports the migration the manifest records, not "nothing applied"."""
    root = tmp_path / "store"
    expected = _old_store(root, STORE_FIRST_VERSION, _sources(tmp_path))
    real = shutil.rmtree

    def cut(path: object, *args: object, **kwargs: object) -> None:
        if Path(str(path)).name.startswith(".previous-"):
            raise OSError("cut off")
        real(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(store_module.shutil, "rmtree", cut)
        with pytest.raises(OSError):
            migrate_store(root)
    store = Store.open(root)
    assert store.schema_version == SCHEMA_VERSION
    assert list(root.glob(".migrating-*")) and list(root.glob(".previous-*"))

    report = migrate_store(root)
    assert (report.from_version, report.to_version) == (STORE_FIRST_VERSION, SCHEMA_VERSION)
    assert report.migrated is not None and report.steps
    assert report == store.manifest.migrations[-1]
    assert not list(root.glob(".migrating-*")) and not list(root.glob(".previous-*"))
    got = _read_back(store)
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    # Once finished, a further call applies nothing and says so.
    again = migrate_store(root)
    assert (again.from_version, again.migrated) == (SCHEMA_VERSION, None)


@pytest.mark.parametrize("layout", ["first", "again"])
def test_keep_previous_keeps_the_old_versions_files(tmp_path: Path, caplog: pytest.LogCaptureFixture, layout: str) -> None:
    """The kept `.previous-*` holds the old manifest and the old facets under the directory that
    manifest names, so it reads as the old store did (RM309)."""
    root = tmp_path / "store"
    old = VERSIONS[-2]
    _old_store_at(root, old, layout, _sources(tmp_path))

    def files(base: Path) -> dict[str, bytes]:
        return {path.relative_to(base).as_posix(): path.read_bytes() for path in sorted(base.rglob("*")) if path.is_file()}

    old_files = {name: data for name, data in files(root).items() if name != ".lock"}
    migrate_store(root, keep_previous=True)
    previous = root / f".previous-{old}"
    assert files(previous) == old_files
    assert _read_as(previous, old) == "consistent"
    with caplog.at_level(logging.WARNING, logger="just_vcf.store"):
        Store.open(root)
    assert "kept" in caplog.text


def test_an_empty_old_store_migrates(tmp_path: Path) -> None:
    root = tmp_path / "store"
    _old_store(root, STORE_FIRST_VERSION, [])
    report = migrate_store(root)
    assert report.facets == () and report.filled_unknown == () and len(report.steps) == len(MIGRATIONS)
    got = _read_back(Store.open(root))
    assert all(got[name].height == 0 and got[name].schema == SCHEMAS[name] for name in FRAMES)


def _read_as(root: Path, version: str) -> str:
    """What a just-vcf whose `SCHEMA_VERSION` is `version` gets from `Store.loaded()` at this moment,
    collected at once: refused, the frames in the shape the version it is stamped with names, or
    something else (files missing, or frames of another version under the stamp)."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(store_module, "SCHEMA_VERSION", version)
        try:
            loaded = Store(root).loaded()
        except StoreVersionError:
            return "refused"
    try:
        frames = pl.collect_all([loaded.facets, loaded.calls, loaded.blocks, loaded.links])
    except (OSError, pl.exceptions.PolarsError):
        return f"stamped {loaded.schema_version}, files missing"
    shapes = {name: _shaped(name, pl.DataFrame(schema=SCHEMAS[name]), loaded.schema_version).schema for name in FRAMES}
    if all(frame.schema == shapes[name] for name, frame in zip(FRAMES, frames)):
        return "consistent"
    return f"stamped {loaded.schema_version}, frames of another version"


def _migrated_before(root: Path, version: str) -> None:
    """Turn the layout-1 store at `root`, at `version`, into what a migration to `version` left: its
    facets under `facets-<version>/`, which its manifest names at layout 2."""
    os.rename(root / "facets", root / f"facets-{version}")
    manifest = root / "manifest.json"
    raw = json.loads(manifest.read_text())
    manifest.write_text(json.dumps({**raw, "store_layout": 2, "facets_dir": f"facets-{version}"}))


def _old_store_at(root: Path, version: str, layout: str, sources: list[Loaded]) -> dict[str, pl.DataFrame]:
    """`_old_store`, at layout 1 (`first`: never migrated) or 2 (`again`: migrated once before)."""
    expected = _old_store(root, version, sources)
    if layout == "again":
        _migrated_before(root, version)
    return expected


@pytest.mark.parametrize("layout", ["first", "again"])
def test_a_reader_during_the_swap_sees_one_version_or_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, layout: str
) -> None:
    """RM309: `loaded()` takes no lock, so a reader may open the store between any two moves of a
    migration's swap. Every move (a rename, the manifest's replace, a removal) is interleaved with two
    readers, one of the old version and one of this, each reading the store at once before and after
    it: each is refused, or reads frames in the shape of the version its `Loaded` is stamped with.
    Before the fix the old version's reader found no facets after the old ones were parked, and this
    version's facets under its own stamp once they were moved in."""
    root = tmp_path / "store"
    old = VERSIONS[-2]
    expected = _old_store_at(root, old, layout, _sources(tmp_path))
    seen: list[tuple[str, str, str, str]] = []

    def observe(when: str, move: str) -> None:
        if list(root.glob(".migrating-*/READY")):
            seen.extend((when, move, version, _read_as(root, version)) for version in (old, SCHEMA_VERSION))

    def interleaved(name: str, real: Callable[..., object]) -> Callable[..., object]:
        def move(source: object, *args: object, **kwargs: object) -> object:
            target = f" -> {Path(str(args[0])).relative_to(root)}" if args and not callable(args[0]) else ""
            label = f"{name} {Path(str(source)).relative_to(root)}{target}"
            observe("before", label)
            result = real(source, *args, **kwargs)
            observe("after", label)
            return result

        return move

    with monkeypatch.context() as patch:
        patch.setattr(os, "rename", interleaved("rename", os.rename))
        patch.setattr(os, "replace", interleaved("replace", os.replace))
        patch.setattr(store_module.shutil, "rmtree", interleaved("rmtree", shutil.rmtree))
        migrate_store(root)

    moves = {move for _, move, _, _ in seen}
    assert any(move.startswith("replace .migrating-") and move.endswith("-> manifest.json") for move in moves), "the commit"
    assert any(move.startswith("rename .migrating-") for move in moves), "the new facets moving in"
    broken = [f"{when} {move}: a {version} reader got {got}" for when, move, version, got in seen if got not in ("refused", "consistent")]
    assert not broken, "\n".join(broken)
    assert _read_as(root, SCHEMA_VERSION) == "consistent" and _read_as(root, old) == "refused"
    got = _read_back(Store(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)


@pytest.mark.parametrize("keep_previous", [False, True])
def test_a_frame_read_before_a_migration_fails_never_reads_the_new_versions_files(tmp_path: Path, keep_previous: bool) -> None:
    """RM309: a `Loaded` is lazy, so a frame an older just-vcf read before a migration is read from disk
    when it is collected. After the migration its files are gone (removed, or kept under
    `.previous-*`), so it fails; before the fix it read the new version's files under the old stamp."""
    root = tmp_path / "store"
    old = VERSIONS[-2]
    _old_store(root, old, _sources(tmp_path))
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(store_module, "SCHEMA_VERSION", old)
        before = Store(root).loaded()
    migrate_store(root, keep_previous=keep_previous)
    with pytest.raises((OSError, pl.exceptions.PolarsError)):
        before.calls.collect()


def test_a_store_migrated_before_migrates_again_into_a_new_directory(tmp_path: Path) -> None:
    """RM309: every migration after a store's first starts from layout 2, its facets under the
    directory the last one wrote. The next moves them to its own and removes the old one; the store
    takes adds there."""
    root = tmp_path / "store"
    sources = _sources(tmp_path)
    old = VERSIONS[-3]
    expected = _old_store_at(root, old, "again", sources)
    report = migrate_store(root)
    assert (report.from_version, report.to_version) == (old, SCHEMA_VERSION)
    store = Store.open(root)
    assert (store.manifest.store_layout, store.manifest.facets_dir) == (2, f"facets-{SCHEMA_VERSION}")
    assert sorted(child.name for child in root.iterdir()) == [".lock", f"facets-{SCHEMA_VERSION}", "manifest.json"]
    got = _read_back(store)
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    added = store.add(load(write_vcf_text(tmp_path, vcf_text(PHASED[:2], fmt=("GT", "PS")), "added.vcf"), subject=SUBJECT))
    assert added.added and (root / f"facets-{SCHEMA_VERSION}" / added.added[0]).is_dir()
    assert store.facet_ids == tuple(sorted((*report.facets, *added.added)))


def test_a_store_created_now_stays_at_layout_1_until_migrated(tmp_path: Path) -> None:
    """A store no migration moved keeps `facets/` and layout 1, so every just-vcf of its schema version
    reads it; a migration's commit writes layout 2, which a just-vcf reading only layout 1 refuses."""
    root = tmp_path / "store"
    _old_store(root, STORE_FIRST_VERSION, _sources(tmp_path))
    raw = json.loads((root / "manifest.json").read_text())
    assert (raw["store_layout"], raw["facets_dir"]) == (1, "facets")
    migrate_store(root)
    raw = json.loads((root / "manifest.json").read_text())
    assert (raw["store_layout"], raw["facets_dir"]) == (2, f"facets-{SCHEMA_VERSION}")
    assert not (root / "facets").exists()


@pytest.mark.parametrize("layout", ["first", "again"])
def test_a_migration_cut_off_after_its_commit_moves_the_old_directory_on_the_next_call(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, layout: str
) -> None:
    """Cut off after the commit, before the old facets directory is parked: the live manifest no longer
    names it, so the next call finds it from the migration's marker and removes it."""
    root = tmp_path / "store"
    old = VERSIONS[-2]
    expected = _old_store_at(root, old, layout, _sources(tmp_path))
    old_dir = "facets" if layout == "first" else f"facets-{old}"
    real = os.rename

    def cut(source: object, target: object, *args: object, **kwargs: object) -> None:
        if Path(str(source)) == root / old_dir:
            raise OSError("cut off")
        real(source, target, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(os, "rename", cut)
        with pytest.raises(OSError):
            migrate_store(root)
    assert Store(root).schema_version == SCHEMA_VERSION and (root / old_dir).is_dir()
    report = migrate_store(root)
    assert (report.from_version, report.to_version) == (old, SCHEMA_VERSION)
    assert sorted(child.name for child in root.iterdir()) == [".lock", f"facets-{SCHEMA_VERSION}", "manifest.json"]
    got = _read_back(Store(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)


def test_a_migration_made_ready_before_rm309_finishes_into_a_directory_of_its_own(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A migration a just-vcf before RM309 made ready and was cut off in: its marker names no old
    directory and its staged manifest no facets directory, since it meant to move the new facets into
    `facets/`. This call moves them to `facets-<version>/` instead, so no reader of the old manifest
    meets them."""
    root = tmp_path / "store"
    expected = _old_store(root, STORE_FIRST_VERSION, _sources(tmp_path))
    real = os.rename

    def cut(source: object, target: object, *args: object, **kwargs: object) -> None:
        if Path(str(target)) == root / f"facets-{SCHEMA_VERSION}":
            raise OSError("cut off")
        real(source, target, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(os, "rename", cut)
        with pytest.raises(OSError):
            migrate_store(root)
    (stage,) = root.glob(".migrating-*")
    marker = json.loads((stage / "READY").read_text())
    (stage / "READY").write_text(json.dumps({key: value for key, value in marker.items() if key != "from_dir"}))
    staged = json.loads((stage / "manifest.json").read_text())
    pre = {key: value for key, value in staged.items() if key != "facets_dir"}
    (stage / "manifest.json").write_text(json.dumps({**pre, "store_layout": 1}))

    report = migrate_store(root)
    assert (report.from_version, report.to_version) == (STORE_FIRST_VERSION, SCHEMA_VERSION)
    store = Store.open(root)
    assert (store.manifest.store_layout, store.manifest.facets_dir) == (2, f"facets-{SCHEMA_VERSION}")
    assert sorted(child.name for child in root.iterdir()) == [".lock", f"facets-{SCHEMA_VERSION}", "manifest.json"]
    got = _read_back(store)
    assert all(got[name].equals(expected[name]) for name in FRAMES)




def test_a_facet_that_dropped_its_pq_is_named_by_the_step_to_0029(tmp_path: Path) -> None:
    """A 0.0.28 load left FORMAT PQ out (in `dropped_fields`): the step adds `phase_quality` null and names that
    facet, and only it, since a reload reads the values; a phased VCF that wrote no PQ loses nothing."""
    records = [line.replace("GT:PS", "GT:PS:PQ") + ":37" for line in PHASED[:2]]
    line = '##FORMAT=<ID=PQ,Number=1,Type=Integer,Description="Phasing quality">'
    held = load(write_vcf_text(tmp_path, vcf_text(records, fmt=("GT", "PS"), extra_meta=(line,)), "pq.vcf"), subject=SUBJECT)
    assert held.calls.collect()["phase_quality"].to_list() == [37, 37]
    left = held.model_copy(
        update={"facets": held.facets.with_columns(pl.concat_list("dropped_fields", pl.lit(["FORMAT/PQ"])).list.sort().alias("dropped_fields"))}
    )
    plain = load(write_vcf_text(tmp_path, vcf_text(PHASED, fmt=("GT", "PS")), "phased.vcf"), subject=SUBJECT)
    root = tmp_path / "store"
    expected = _old_store(root, "0.0.28", [left, plain])
    facet_id = held.facets.collect()["facet_id"].item()

    report = migrate_store(root)
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.29", "calls", ("phase_quality",), (facet_id,))
    ]
    got = _read_back(Store.open(root))
    assert all(got[name].equals(expected[name]) for name in FRAMES)
    assert got["calls"].schema == CALLS and got["calls"]["phase_quality"].is_null().all(), "not read, never invented"
