"""RM320: the sequencing library, the aligner and the alignment route a caller states, on the facet.

They are recorded as stated (`facets.stated_library`, `stated_aligner`, `stated_route`), null where
not stated, never filled from the file and never mixed with what a header says: a header aligner that
is not the stated one is warned about, both kept. Every fixture is synthetic; every store is under
`tmp_path`.
"""

import logging
from pathlib import Path

import polars as pl
import pytest

from just_vcf import STATED_ROUTES, load, load_rows, normalize, rejoin_split
from just_vcf.consensus import consensus
from just_vcf.loading import Loaded
from just_vcf.schema import FACETS, STATED_COLUMNS
from just_vcf.store import Store, StoreConflictError, migrate_store
from test_consensus import TRIANGLE, facet, snv
from test_consensus import store as store  # noqa: F401 (a fixture)
from test_load_fbvs import COLUMNS, FB_ONLY, FB_SHARED, META, VS_ONLY
from test_load_vcf import vcf_text
from test_load_vcf import write as write_vcf_text
from test_person import _array_file, _vcf_file
from test_source import DRAGEN_MAPPED
from test_store import SUBJECT
from test_store_migration import _old_store, _read_back

STATED = {"stated_library": "LIB-A", "stated_aligner": "bwa-mem2", "stated_route": "lifted_reads"}
RECORDS = ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1", "1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t1/1"]


def _stated(loaded: Loaded) -> list[dict]:
    return loaded.facets.select(*STATED_COLUMNS).collect().to_dicts()


def _dragen_vcf(tmp_path: Path) -> Path:
    """A VCF whose header records DRAGEN mapping the reads (`--enable-map-align true`): `aligner` DRAGEN."""
    return write_vcf_text(tmp_path, vcf_text(RECORDS, extra_meta=(DRAGEN_MAPPED,)), "dragen.vcf")


def _caller_split(tmp_path: Path) -> Path:
    return write_vcf_text(tmp_path, "\n".join([*META, f"{COLUMNS}\tSample1", FB_SHARED, FB_ONLY, VS_ONLY]) + "\n", "merge.vcf")


# --- the columns and `load` ------------------------------------------------------------------------


def test_the_stated_columns_sit_beside_the_header_aligner() -> None:
    names = FACETS.names()
    at = names.index("aligner_version") + 1
    assert tuple(names[at : at + 3]) == STATED_COLUMNS
    assert all(FACETS[name] == pl.String for name in STATED_COLUMNS)
    assert STATED_ROUTES == frozenset({"linear", "lifted_reads", "graph_projected"})


@pytest.mark.parametrize("kind", ["array", "vcf"])
def test_stated_values_land_and_nulls_without_them(tmp_path: Path, kind: str) -> None:
    path = _array_file(tmp_path) if kind == "array" else _vcf_file(tmp_path, ["S1"])
    stated, plain = load(path, **STATED), load(path)
    assert _stated(stated) == [STATED]
    assert _stated(plain) == [dict.fromkeys(STATED_COLUMNS)], "nothing is inferred: not stated means null"
    assert stated.facets.collect().schema == FACETS
    # A statement is a claim about the data, as the subject is: the id and the rows are the data's.
    assert stated.facets.collect()["facet_id"].equals(plain.facets.collect()["facet_id"])
    assert stated.calls.collect().equals(plain.calls.collect())


@pytest.mark.parametrize("route", sorted(STATED_ROUTES))
def test_each_route_of_the_vocabulary_is_taken(tmp_path: Path, route: str) -> None:
    assert _stated(load(_array_file(tmp_path), stated_route=route))[0]["stated_route"] == route


def test_one_statement_leaves_the_others_null(tmp_path: Path) -> None:
    assert _stated(load(_array_file(tmp_path), stated_library="LIB-A")) == [
        {"stated_library": "LIB-A", "stated_aligner": None, "stated_route": None}
    ]


def test_every_facet_of_a_multi_facet_load_carries_the_statements(tmp_path: Path) -> None:
    loaded = load(_caller_split(tmp_path), subject=SUBJECT, **STATED)
    facets = loaded.facets.collect()
    assert facets.height == 2, "the fixture must load as two facets (a caller split) for this test to mean anything"
    assert _stated(loaded) == [STATED, STATED]


@pytest.mark.parametrize(
    ("given", "named"),
    [
        ({"stated_route": "lifted"}, "stated_route 'lifted'"),
        ({"stated_route": "Linear"}, "stated_route 'Linear'"),
        ({"stated_route": ""}, "stated_route ''"),
        ({"stated_library": " "}, "stated_library"),
        ({"stated_aligner": ""}, "stated_aligner"),
    ],
)
def test_an_unknown_route_or_a_blank_statement_is_refused_before_the_file_is_read(tmp_path: Path, given: dict, named: str) -> None:
    # The path does not exist: a refusal naming the statement, not a missing file, shows nothing was read.
    with pytest.raises(ValueError, match=named) as refused:
        load(tmp_path / "absent.vcf", **given)
    if "stated_route" in given:
        assert all(route in str(refused.value) for route in STATED_ROUTES), "the refusal lists the vocabulary"


# --- a header that records an aligner -----------------------------------------------------------------


def test_a_header_aligner_that_contradicts_the_stated_one_is_warned_and_both_kept(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    path = _dragen_vcf(tmp_path)
    plain = load(path)
    assert plain.facets.collect()["aligner"].item() == "DRAGEN", "the fixture's header must record an aligner"
    with caplog.at_level(logging.WARNING, logger="just_vcf.loading"):
        stated = load(path, stated_aligner="bwa-mem2")
    facet = stated.facets.collect().row(0, named=True)
    assert (facet["aligner"], facet["stated_aligner"]) == ("DRAGEN", "bwa-mem2"), "neither is chosen over the other"
    added = [line for line in stated.warnings if line not in plain.warnings]
    assert added == [
        "1 facet(s) whose header records the aligner 'DRAGEN', not the stated one: both kept (aligner, stated_aligner), neither chosen"
    ]
    assert any(record.getMessage() == f"{facet['facet_id']}: {added[0]}" for record in caplog.records), "logged under the facet id"


@pytest.mark.parametrize("aligner", ["DRAGEN", "dragen", " Dragen "])
def test_a_stated_aligner_the_header_agrees_with_is_not_warned(tmp_path: Path, aligner: str) -> None:
    path = _dragen_vcf(tmp_path)
    stated = load(path, stated_aligner=aligner)
    assert stated.warnings == load(path).warnings
    assert stated.facets.collect()["stated_aligner"].item() == aligner, "kept as stated, not as the header spells it"


def test_a_header_that_records_no_aligner_does_not_disagree(tmp_path: Path) -> None:
    path = _vcf_file(tmp_path, ["S1"])
    stated = load(path, stated_aligner="bwa-mem2")
    facet = stated.facets.collect().row(0, named=True)
    assert facet["aligner"] is None and facet["stated_aligner"] == "bwa-mem2", "the header's silence is not filled from the statement"
    assert stated.warnings == load(path).warnings


# --- load_rows, derived facets, consensus ---------------------------------------------------------------


def test_load_rows_takes_the_statements() -> None:
    rows = pl.DataFrame({"chrom": ["1"], "pos": [100], "gt_alleles": [["A", "G"]]})
    stated, plain = load_rows(rows, **STATED), load_rows(rows)
    assert _stated(stated) == [STATED] and _stated(plain) == [dict.fromkeys(STATED_COLUMNS)]
    assert stated.facets.collect()["facet_id"].equals(plain.facets.collect()["facet_id"])
    with pytest.raises(ValueError, match="stated_route 'graph'"):
        load_rows(rows, stated_route="graph")


def test_a_derived_facet_inherits_the_statements(tmp_path: Path) -> None:
    parent = load(_array_file(tmp_path), **STATED)
    child = rejoin_split(parent).facets.collect().row(0, named=True)
    assert child["derived_from"] == parent.facets.collect()["facet_id"].item()
    assert {name: child[name] for name in STATED_COLUMNS} == STATED


def test_a_normalized_facet_inherits_the_statements(tmp_path: Path, store) -> None:  # noqa: F811
    parent = facet(tmp_path, "n", "X", "1", [snv("1", 100, "0/1")], store, **STATED)
    child = normalize(parent, store).facets.collect().row(0, named=True)
    assert child["derived_from"] == parent.facets.collect()["facet_id"].item()
    assert {name: child[name] for name in STATED_COLUMNS} == STATED


def test_a_consensus_carries_what_its_parents_state_alike_and_null_where_they_differ(tmp_path: Path, store) -> None:  # noqa: F811
    parents = [
        facet(tmp_path, name, caller, "1", [snv("1", 100, "0/1")], store, stated_library="LIB-A", stated_aligner=aligner, stated_route="linear")
        for name, caller, aligner in (("x", "X", "bwa-mem2"), ("y", "Y", "bwa-mem2"), ("z", "Z", "minimap2"))
    ]
    built = consensus(parents, atlas=TRIANGLE).facets.collect().row(0, named=True)
    assert {name: built[name] for name in STATED_COLUMNS} == {"stated_library": "LIB-A", "stated_aligner": None, "stated_route": "linear"}
    # Built afresh each call: other statements on the same parents give the other row, never a kept one.
    relabelled = [Loaded(facets=p.facets.with_columns(pl.lit("LIB-B").alias("stated_library")), calls=p.calls, blocks=p.blocks, links=p.links) for p in parents]
    assert consensus(relabelled, atlas=TRIANGLE).facets.collect()["stated_library"].item() == "LIB-B"


# --- the store ---------------------------------------------------------------------------------------


def test_the_store_keeps_the_statements(tmp_path: Path) -> None:
    store = Store.open(tmp_path / "store", subject=SUBJECT)
    loaded = load(_vcf_file(tmp_path, ["S1"]), subject=SUBJECT, **STATED)
    store.add(loaded)
    assert _stated(store.loaded()) == [STATED]


def test_a_held_facet_re_added_with_other_statements_is_refused(tmp_path: Path) -> None:
    """The statements do not enter `facet_id`, so a re-add stating otherwise is the held facet with
    another row: never rewritten, as any other row that differs."""
    path = _vcf_file(tmp_path, ["S1"])
    store = Store.open(tmp_path / "store", subject=SUBJECT)
    store.add(load(path, subject=SUBJECT, **STATED))
    facet_id = store.facet_ids[0]
    with pytest.raises(StoreConflictError, match=f"held with other rows: {facet_id} \\(facets: 1 row\\(s\\) held, 1 given\\)"):
        store.add(load(path, subject=SUBJECT, **{**STATED, "stated_route": "linear"}))
    assert store.add(load(path, subject=SUBJECT, **STATED)).present == (facet_id,)


def test_a_store_of_0027_migrates_with_the_statements_null_and_nothing_named_unknown(tmp_path: Path) -> None:
    root = tmp_path / "store"
    path = _vcf_file(tmp_path, ["S1"])
    plain = load(path, subject=SUBJECT)
    expected = _old_store(root, "0.0.27", [plain])
    assert not set(STATED_COLUMNS) & set(pl.read_parquet(next(root.glob("facets/*/facets.parquet"))).columns), "written as 0.0.27 wrote it"

    report = migrate_store(root)
    assert [step.to_version for step in report.steps] == ["0.0.28", "0.0.29", "0.0.30"]
    assert report.steps[0].added == tuple(f"facets.{name}" for name in STATED_COLUMNS)
    assert report.filled_unknown == (), "no load before 0.0.28 could take a statement: null reads as none stated"
    store = Store.open(root)
    got = _read_back(store)["facets"]
    assert got.schema == FACETS and got.equals(expected["facets"])
    assert got.select(*STATED_COLUMNS).to_dicts() == [dict.fromkeys(STATED_COLUMNS)]
    assert store.add(plain).present == store.facet_ids, "a load stating nothing is the held facet"
    with pytest.raises(StoreConflictError, match="held with other rows"):
        store.add(load(path, subject=SUBJECT, **STATED))
