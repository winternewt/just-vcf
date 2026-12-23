"""RM317: `load_rows` makes a facet of a caller's own genotype rows, and nothing about it is guessed.

The oracle is a twin: a synthetic VCF or 23andMe export is loaded, its own rows are handed back to
`load_rows` with what the file states, and every public function that reads a `Loaded` must say the same
of both, or refuse, or answer unknown. docs/SCHEMA.md ("A facet from a caller's rows") has the table.
"""

import random
from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

from just_vcf import (
    FACETS,
    Loaded,
    ReferenceMismatchError,
    ReferenceStore,
    RegionSet,
    Store,
    UnwritableRowsError,
    absence_support,
    chip_absence,
    cis_phased_blocks,
    concordance,
    consensus,
    genotype_evidence,
    genotype_evidence_at,
    learn_probe_sets,
    liftover,
    link_disagreements,
    load,
    load_rows,
    mint_vrs_ids,
    normalize,
    pair_counts,
    people,
    query,
    reference_support,
    relatedness,
    rejoin_split,
    resolve_ref,
    same_person,
    sex_chromosome_evidence,
    state_imputed_from,
    write_vcf,
    write_vcf_zarr,
)
from just_vcf.callset import MIN_FILTER_ALLELES
from just_vcf.schema import CALLS
from just_vcf.site_genotypes import facet_of, panel_sites, read_site_genotypes
from test_liftover import CASES, HEADER, S1, SOURCE, TARGET, chain_text, other, row, write_fasta

LABEL = "GRCh37"  # the synthetic source assembly's label in the store: its sequence is not GRCh37's
STATED = ["chrom", "pos", "end_pos", "ids", "source_ref", "alts", "gt_alleles", "gt"]


def facet(loaded: Loaded) -> dict:
    return loaded.facets.collect().row(0, named=True)


def rows_of(loaded: Loaded, columns: list[str] = STATED) -> pl.DataFrame:
    return loaded.calls.select(columns).collect()


def simple(**columns: list) -> pl.DataFrame:
    """Two stated SNV rows on chromosome 1, with `columns` in place of theirs."""
    given = {"chrom": ["1", "1"], "pos": [100, 200], "source_ref": ["A", "C"], "alts": [["G"], ["T"]], "gt_alleles": [["A", "G"], ["T", "T"]]}
    return pl.DataFrame({**given, **columns})


# --- what is stated, and what is not ----------------------------------------------------------------


def test_what_is_not_stated_is_unknown() -> None:
    loaded = load_rows(simple())
    got = facet(loaded)
    # Every column the rows carry is carried, so nothing is dropped (`[]`, as for a 23andMe file), not "no notion of fields".
    stated = {"facet_id": got["facet_id"], "absence_means": "unknown", "contig_map": [{"source": "1", "chrom": "1"}], "dropped_fields": []}
    assert got == {name: stated.get(name) for name in FACETS}
    assert absence_support(got, "snv").reads_reference is None
    assert loaded.warnings == ()


def test_the_rows_become_calls_as_a_loader_writes_them() -> None:
    calls = load_rows(simple(chrom=["chr2", "chrM"], gt_alleles=[["A", "G"], [None, "T"]])).calls.collect()
    assert calls.schema == CALLS
    assert calls["chrom"].to_list() == ["2", "MT"]
    assert calls["gt"].to_list() == [[0, 1], [None, 1]] and calls["end_pos"].to_list() == [100, 200]
    assert calls["source_ref_read"].all() and calls["ref"].null_count() == 2 and calls["ref_check"].to_list() == ["not_run"] * 2


def test_array_letters_are_observed_alleles_never_ref() -> None:
    rows = pl.DataFrame({"chrom": ["1", "1", "1", "X", "1"], "pos": [10, 20, 30, 40, 50], "gt_alleles": [["G", "A"], ["D", "I"], [None, None], ["T"], None]})
    calls = load_rows(rows, callset_type="array").calls.collect()
    for column in ("ref", "source_ref", "ref_check", "alts", "gt"):
        assert calls[column].null_count() == calls.height, column
    assert calls["source_ref_read"].to_list() == [False] * 5
    assert dict(calls.select("pos", "source_gt").iter_rows()) == {10: "GA", 20: "DI", 30: "--", 40: "T", 50: None}
    assert dict(calls.select("pos", "end_pos").iter_rows()) == {10: 10, 20: None, 30: None, 40: 40, 50: None}


def test_gt_and_gt_alleles_fill_each_other() -> None:
    rows = pl.DataFrame({"chrom": ["1"] * 4, "pos": [1, 2, 3, 4], "source_ref": ["A", "AT", "C", "C"], "alts": [["C", "G"], ["A"], ["T"], []]})
    gt = [[1, 2], [0, None], [1], [0, 0]]
    alleles = [["C", "G"], ["AT", None], ["T"], ["C", "C"]]
    by_gt = load_rows(rows.with_columns(pl.Series("gt", gt))).calls.collect()
    by_alleles = load_rows(rows.with_columns(pl.Series("gt_alleles", alleles))).calls.collect()
    both = load_rows(rows.with_columns(pl.Series("gt", gt), pl.Series("gt_alleles", alleles)))
    for calls in (by_gt, by_alleles, both.calls.collect()):
        assert calls["gt"].to_list() == gt and calls["gt_alleles"].to_list() == alleles
    assert by_gt.equals(by_alleles) and by_gt.equals(both.calls.collect())


def test_an_insertion_point_spans_no_base() -> None:
    """An empty `source_ref` (CGI's native files) covers no reference base: `end_pos` stays null until
    `resolve_ref` anchors it, as `cgi` writes it (SCHEMA.md `end_pos`; audit 21)."""
    rows = simple(source_ref=["", "C"], alts=[["T"], ["T"]], gt_alleles=[["", "T"], ["T", "T"]])
    assert load_rows(rows).calls.collect()["end_pos"].to_list() == [None, 200]
    unsaid = rows.with_columns(end_pos=pl.Series([None, None], dtype=pl.Int64))
    assert load_rows(unsaid).calls.collect()["end_pos"].to_list() == [None, 200], "a null given for it is not filled"


def test_position_0_is_an_insertion_before_the_first_base() -> None:
    """VCF 4.5's telomere: `pos` 0 is the point before a contig's first base, as CGI writes it (SCHEMA.md; audit 21)."""
    calls = load_rows(simple(pos=[0, 200], source_ref=["", "C"], alts=[["T"], ["T"]], gt_alleles=[["", "T"], ["T", "T"]])).calls.collect()
    assert calls.select("pos", "end_pos").rows() == [(0, None), (200, 200)]


def test_a_source_ref_is_bases_as_a_vcf_writes_them() -> None:
    """A, C, G, T and N in either case, as the VCF loader keeps REF as written; an IUPAC code is reduced first (VCF 4.5)."""
    calls = load_rows(simple(source_ref=["acgtN", "c"], gt_alleles=[["acgtN", "G"], ["T", "T"]])).calls.collect()
    assert calls["source_ref"].to_list() == ["acgtN", "c"] and calls["gt"].to_list() == [[0, 1], [1, 1]]


def test_a_gt_index_past_the_alts_is_no_allele_and_counted() -> None:
    loaded = load_rows(simple(gt=[[0, 2], [1, 1]]).drop("gt_alleles"))
    assert loaded.calls.collect()["gt_alleles"].to_list() == [["A", None], ["T", "T"]]
    assert loaded.warnings[0].startswith("1 genotype(s) index an allele past")


def test_no_rows_make_an_empty_facet() -> None:
    for rows in (simple().clear(), pl.DataFrame({"chrom": [], "pos": [], "gt_alleles": []})):
        loaded = load_rows(rows, assembly="GRCh38", absence_means="weak_reference", variant_classes=["snv"])
        assert loaded.calls.collect().is_empty() and loaded.calls.collect_schema() == CALLS
        assert not absence_support(facet(loaded), "snv"), "no row shows the caller looked"


@pytest.mark.parametrize(
    ("rows", "why"),
    [
        (simple(ref=["A", "C"]), "source_ref"),
        (simple(GT=["0/1", "1/1"]), "does not read: GT"),
        (simple().drop("pos"), "no column pos"),
        (simple().drop("gt_alleles"), "gt_alleles or gt"),
        (simple(pos=[1.0, 2.0]), "Float64"),
        (simple(alts=["G", "T"]), "it is a list"),
        (simple(pos=[0, 5]), "1 with a position below 1"),
        (simple(pos=[-1, 5], source_ref=["", "C"], gt_alleles=[["", "G"], ["T", "T"]]), "1 with a position below 1"),
        (pl.DataFrame({"chrom": ["1"], "pos": [0], "gt_alleles": [["A", "G"]]}), "1 with a position below 1"),
        (simple(pos=[None, 5]), "1 with no position"),
        (simple(chrom=[None, "1"]), "1 with no contig name"),
        (simple(chrom=["", " "]), "2 with no contig name"),
        (simple(end_pos=[99, 200]), "1 with an end_pos before pos"),
        (simple(pos=[2**32, 5]), "1 with a position past 4,294,967,295"),
        (simple(end_pos=[2**32, 200]), "1 with a position past 4,294,967,295"),
        (simple(pos=[2**32 - 1, 5], source_ref=["AT", "C"], alts=[["A"], ["T"]], gt_alleles=[["AT", "A"], ["T", "T"]]), "1 with a position past"),
        (simple(source_ref=["AT", "C"], alts=[["A"], ["T"]], gt_alleles=[["AT", "A"], ["T", "T"]], end_pos=[100, 200]), "1 with an end_pos before the last base of source_ref"),
        (simple(gt_alleles=[["A", "C"], ["T", "T"]]), "1 with a called allele that is neither"),
        (simple(gt=[[0, 0], [1, 1]]), "1 with gt and gt_alleles that name different"),
        (simple(gt=[[0, None], [1, 1]]), "1 with gt and gt_alleles that name different"),
        (simple(gt=[[0, -1], [1, 1]]).drop("gt_alleles"), "1 with a gt index below 0"),
        (simple(source_ref=["G", "C"], alts=[["G"], ["T"]], gt_alleles=[["G", "G"], ["T", "T"]]), "1 with an ALT equal to source_ref"),
        (simple(source_ref=[None, "C"]), "1 with ALTs or gt but no source_ref"),
        (simple(source_ref=["Z", "C"], gt_alleles=[["Z", "G"], ["T", "T"]]), "1 with a source_ref of other letters than A, C, G, T and N"),
        (simple(source_ref=["R", "AT C"], alts=[["G"], ["A"]], gt_alleles=[["R", "G"], ["A", "A"]]), "2 with a source_ref of other letters"),
        (simple(alts=[["<DEL>"], ["T"]], gt_alleles=[["A", "<DEL>"], ["T", "T"]]), "1 with a symbolic ALT whose extent"),
        (simple(alts=[["<NON_REF>"], ["T"]], gt_alleles=[["A", "A"], ["T", "T"]], end_pos=[150, 200]), "1 with the shape of a reference block"),
    ],
)  # fmt: skip
def test_rows_that_contradict_themselves_are_refused_by_count(rows: pl.DataFrame, why: str) -> None:
    with pytest.raises(ValueError, match=why):
        load_rows(rows)


@pytest.mark.parametrize(
    ("rows", "why"),
    [
        (simple(gt=[[False, True], [True, True]]).drop("gt_alleles"), r"gt holds List\(Boolean\) in 2 row"),
        (simple(gt=[[0.9, 1.9], [1.0, 1.0]]).drop("gt_alleles"), r"gt holds List\(Float64\) in 2 row"),
        (simple(gt=[["0", "1"], ["1", "1"]]).drop("gt_alleles"), r"gt holds List\(String\) in 2 row"),
        (simple(alts=[[1], [2]]), r"alts holds List\(Int64\) in 2 row"),
        (simple(gt_alleles=[[0, 1], [1, 1]]), r"gt_alleles holds List\(Int64\) in 2 row"),
        (simple(ids=[[1], None]), r"ids holds List\(Int64\) in 1 row"),
    ],
)  # fmt: skip
def test_a_list_of_another_inner_type_is_refused_never_cast(rows: pl.DataFrame, why: str) -> None:
    """`[False, True]` cast to indices reads a not-called/called flag as REF/ALT; `[0.9, 1.9]` truncates (audit 21)."""
    with pytest.raises(ValueError, match=why):
        load_rows(rows)


def test_a_list_of_any_integer_type_or_of_nulls_is_read() -> None:
    narrow = simple(gt=pl.Series([[0, 1], [1, 1]], dtype=pl.List(pl.UInt8))).drop("gt_alleles")
    assert load_rows(narrow).calls.collect()["gt"].to_list() == [[0, 1], [1, 1]]
    nulls = simple(ids=pl.Series([[None], None], dtype=pl.List(pl.Null)))
    assert load_rows(nulls).calls.collect()["ids"].to_list() == [[None], None]


@pytest.mark.parametrize(
    ("stated", "why"),
    [
        ({"absence_means": "weak_reference", "callset_type": "array"}, "contradicts callset_type 'array'"),
        ({"absence_means": "reference", "callset_type": "wes"}, "contradicts callset_type 'wes'"),
        ({"absence_means": "blocks"}, "does not take"),
        ({"absence_means": "hom_ref"}, "hom_ref"),
        ({"variant_classes": ["indel"]}, "2 snv"),
        ({"assembly": " "}, "assembly must be"),
        ({"subject": ""}, "subject must be"),
    ],
)
def test_statements_that_contradict_are_refused(stated: dict, why: str) -> None:
    with pytest.raises(ValueError, match=why):
        load_rows(simple(), **stated)


def test_letters_hold_indel_codes_a_statement_leaves_out() -> None:
    rows = pl.DataFrame({"chrom": ["1", "1"], "pos": [1, 2], "gt_alleles": [["D", "I"], ["A", "G"]]})
    with pytest.raises(ValueError, match="1 indel"):
        load_rows(rows, callset_type="array", variant_classes=["snv"])


def test_letters_no_array_writes_leave_the_genotype_unread() -> None:
    loaded = load_rows(pl.DataFrame({"chrom": ["1"] * 3, "pos": [1, 2, 3], "gt_alleles": [["AT", "A"], ["0", "0"], ["A", "G"]]}))
    assert loaded.calls.collect()["gt_alleles"].to_list() == [None, None, ["A", "G"]]
    assert loaded.warnings[0].startswith("2 row(s)")


# --- identity ---------------------------------------------------------------------------------------


def test_the_id_is_the_rows_and_what_was_stated_of_them() -> None:
    base = {"assembly": "GRCh37", "absence_means": "weak_reference", "variant_classes": ["snv"], "callset_type": "wgs"}
    first = facet(load_rows(simple(), **base))["facet_id"]
    assert first == facet(load_rows(simple().lazy(), **base, subject="someone"))["facet_id"], "the subject is a claim about a person, not the data"
    others = [{**base, name: value} for name, value in (("assembly", "GRCh38"), ("absence_means", None), ("variant_classes", ["snv", "indel"]), ("callset_type", None))]
    rows = [simple(gt_alleles=[["A", "A"], ["T", "T"]]), simple(chrom=["chr1", "1"])]
    ids = [first, *(facet(load_rows(given, **base))["facet_id"] for given in rows), *(facet(load_rows(simple(), **stated))["facet_id"] for stated in others)]
    assert len(set(ids)) == len(ids)


# Every column, nulls, a symbolic ALT, duplicate sites whose rows differ only in genotype or id, letters, an unread genotype.
MIXED = pl.DataFrame(
    [
        ("chr1", 5, None, ["rs1"], "A", ["AT", "G"], ["AT", None], None, None),
        ("chr1", 5, None, ["rs2"], "A", ["AT", "G"], ["AT", None], None, None),
        ("chr1", 5, None, None, "A", ["AT", "G"], ["A", "G"], None, None),
        ("2", 7, 90, None, "C", ["<DEL>"], None, [0, 1], "marker"),
        ("X", 6, None, None, None, None, ["C"], None, None),
        ("X", 6, None, None, None, None, ["G"], None, None),
        ("X", 6, None, None, None, None, ["0"], None, None),
        ("MT", 9, None, None, None, None, None, None, None),
    ],
    schema={"chrom": pl.String, "pos": pl.Int64, "end_pos": pl.Int64, "ids": pl.List(pl.String), "source_ref": pl.String, "alts": pl.List(pl.String),
            "gt_alleles": pl.List(pl.String), "gt": pl.List(pl.Int64), "split_signal": pl.String},
    orient="row",
)  # fmt: skip


def test_the_id_does_not_depend_on_the_polars_release() -> None:
    """Pinned, so the suite's two runs (polars 1.x and 2.x) must agree on it."""
    assert facet(load_rows(MIXED, assembly="GRCh38"))["facet_id"] == "f3e46c4bd965a750c8f834802c5ff69f"


def test_the_order_the_rows_come_in_changes_nothing() -> None:
    first = load_rows(MIXED, assembly="GRCh38")
    rng = random.Random(9)
    orders = [list(range(MIXED.height))[::-1], *(rng.sample(range(MIXED.height), MIXED.height) for _ in range(8))]
    for order in orders:
        again = load_rows(MIXED[order], assembly="GRCh38")
        assert again.calls.collect().equals(first.calls.collect()) and facet(again) == facet(first), order


def test_rows_with_one_id_have_one_set_of_frames() -> None:
    """Letters left unread keep their text in `source_gt`: two texts are two facets, though neither gives a genotype."""
    letters = [pl.DataFrame({"chrom": ["1"], "pos": [1], "gt_alleles": [given]}) for given in (["0", "0"], ["AT", "A"])]
    assert len({facet(load_rows(rows))["facet_id"] for rows in letters}) == 2


def test_a_missing_alt_is_no_alt() -> None:
    calls = load_rows(simple(alts=[["."], ["T"]], gt_alleles=[["A", "A"], ["T", "T"]])).calls.collect()
    assert calls["alts"].to_list() == [[], ["T"]] and calls["gt"].to_list() == [[0, 0], [1, 1]]


def test_two_people_s_rows_are_two_sources() -> None:
    """Neither names a file, which is no shared file: a person's facets are checked against each other."""
    a = load_rows(simple(), assembly="GRCh37", subject="p")
    b = load_rows(simple(gt_alleles=[["A", "A"], ["C", "C"]]), assembly="GRCh37", subject="p")
    assert people(a, b)["p"].checks.select("facet_id", "other_facet_id").height == 1


# --- absence ----------------------------------------------------------------------------------------

PANEL = panel_sites(pl.DataFrame({"chrom": ["1", "1", "1"], "pos": [100, 150, 200], "ref_allele": ["A", "G", "C"], "effect_allele": ["G", "A", "T"]}))


def read_at(loaded: Loaded) -> list[tuple[int | None, str]]:
    return read_site_genotypes(loaded, facet_of(loaded), PANEL).select("count", "basis").rows()


def test_an_absence_reads_as_reference_only_where_the_caller_says_so() -> None:
    assert read_at(load_rows(simple()))[1] == (None, "absent")
    assert read_at(load_rows(simple(), variant_classes=["snv"]))[1] == (None, "absent")
    whole = load_rows(simple(), absence_means="weak_reference", variant_classes=["snv", "indel"])
    assert read_at(whole) == [(1, "observed"), (0, "absent_as_reference"), (2, "observed")]
    assert absence_support(facet(whole), "snv").reason == "whole_genome_silence"
    assert absence_support(facet(whole), "indel").reason == "class_not_called", "stated, but no row shows it"
    assert any("indel" in warning for warning in whole.warnings)


def test_a_row_that_calls_nothing_is_no_absence() -> None:
    """A no-call, a genotype left null and two rows at one site say the caller looked: unknown, never reference."""
    rows = simple(gt_alleles=[[None, None], None])
    assert read_at(load_rows(rows, absence_means="weak_reference", variant_classes=["snv"])) == [(None, "unusable"), (0, "absent_as_reference"), (None, "unusable")]
    twice = pl.DataFrame({"chrom": ["1", "1"], "pos": [100, 100], "gt_alleles": [["A", "A"], ["A", "G"]]})
    assert read_at(load_rows(twice, callset_type="array"))[0] == (None, "unusable")


def test_a_multi_allelic_row_reads_by_its_alleles() -> None:
    rows = simple(alts=[["C", "G"], ["T", "CT"]], gt_alleles=[["A", "G"], ["T", "CT"]])
    assert read_at(load_rows(rows)) == [(1, "observed"), (None, "absent"), (None, "unusable")]


@pytest.mark.parametrize("kind", ["stated", "letters"])
def test_an_absence_is_stated_with_its_classes_or_not_at_all(made, kind: str) -> None:
    """`resolve_ref` counts classes left null, so an absence stated without them would read as reference one step on."""
    store, *_ = made
    ref, alt = S1[200], other(S1[200])
    rows = pl.DataFrame({"chrom": ["1"], "pos": [201], "source_ref": [ref], "alts": [[alt]], "gt_alleles": [[ref, alt]]})
    rows = rows if kind == "stated" else rows.select("chrom", "pos", "gt_alleles")
    with pytest.raises(ValueError, match="needs variant_classes"):
        load_rows(rows, assembly=LABEL, absence_means="weak_reference")
    unsaid = resolve_ref(load_rows(rows, assembly=LABEL), store)
    assert facet(unsaid)["variant_classes"] is not None and absence_support(facet(unsaid), "snv").reads_reference is None
    said = resolve_ref(load_rows(rows, assembly=LABEL, absence_means="weak_reference", variant_classes=["snv", "indel"]), store)
    assert absence_support(facet(said), "snv").reads_reference is True


@pytest.mark.parametrize(("classes", "n", "basis"), [(["snv"], 5, "stated"), (["snv"], MIN_FILTER_ALLELES, "rows"), (["snv", "indel"], MIN_FILTER_ALLELES, "rows")])
def test_rows_of_one_class_are_held_as_a_filtered_genome_is(classes: list[str], n: int, basis: str) -> None:
    """A genome cut to its SNVs answers for an absent SNV only with `force` (Decision 4); a panel read passes it."""
    rows = pl.DataFrame({"chrom": ["1"] * n, "pos": range(1_000, 1_000 + n), "source_ref": ["A"] * n, "alts": [["G"]] * n, "gt": [[0, 1]] * n})
    loaded = load_rows(rows, absence_means="weak_reference", variant_classes=classes)
    got = facet(loaded)
    assert (got["content_filter"], got["content_filter_basis"]) == ("snv_only", basis)
    assert absence_support(got, "snv").reason == "content_filter_held" and absence_support(got, "snv", force=True)
    assert read_at(loaded)[0] == (0, "absent_as_reference")


def test_rows_of_one_class_are_a_filter_though_no_class_was_stated() -> None:
    """SCHEMA.md: rows all but 1% of one class are a `content_filter` "whatever was stated, as for a file" (audit 21)."""
    n = MIN_FILTER_ALLELES
    rows = pl.DataFrame({"chrom": ["1"] * n, "pos": range(1_000, 1_000 + n), "source_ref": ["A"] * n, "alts": [["G"]] * n, "gt": [[0, 1]] * n})
    got = facet(load_rows(rows))
    assert (got["content_filter"], got["content_filter_basis"]) == ("snv_only", "rows")
    assert got["variant_classes"] is None, "left out, the classes wait for resolve_ref"
    assert absence_support(got, "snv", force=True).reads_reference is None, "absence is still unknown"
    assert facet(load_rows(rows.head(n - 1)))["content_filter"] is None, "too few alleles to tell"
    assert facet(load_rows(rows, callset_type="array"))["content_filter"] is None, "a chip's classes are its design (RM303)"
    mixed = rows.with_columns(alts=pl.when(pl.col("pos") % 10 == 0).then(pl.lit(["AT"])).otherwise("alts"))
    assert facet(load_rows(mixed))["content_filter"] is None


def test_one_class_alone_is_a_content_filter() -> None:
    """An indel-only callset's homozygous reference row at a panel SNV says nothing of the SNV (RM302)."""
    rows = simple(alts=[["AT"], ["CT"]], gt_alleles=[["A", "A"], ["C", "CT"]])
    loaded = load_rows(rows, absence_means="weak_reference", variant_classes=["indel"])
    assert (facet(loaded)["content_filter"], facet(loaded)["content_filter_basis"]) == ("indel_only", "stated")
    assert read_at(loaded) == [(None, "class_not_carried"), (None, "absent"), (None, "class_not_carried")]
    silent = load_rows(rows.head(1), absence_means="weak_reference", variant_classes=["indel"])
    assert read_at(silent)[0] == (None, "class_not_carried"), "stated even where no row carries an ALT"


def test_an_array_states_no_filter_and_waits_for_its_classes() -> None:
    letters = pl.DataFrame({"chrom": ["1"], "pos": [100], "gt_alleles": [["A", "G"]]})
    got = facet(load_rows(letters, callset_type="array", variant_classes=["snv"]))
    assert got["variant_classes"] is None and got["content_filter"] is None


def test_rows_split_per_alt_are_flagged_and_read_nothing(tmp_path: Path) -> None:
    """`A>C 0/1` beside `A>G 1/0` is one C/G genotype; read row by row the panel's G would count once."""
    rows = simple(pos=[100, 100], source_ref=["A", "A"], alts=[["C"], ["G"]], gt=[[0, 1], [1, 0]]).drop("gt_alleles")
    loaded = load_rows(rows)
    assert loaded.calls.collect()["split_signal"].to_list() == ["slot_pattern"] * 2
    assert read_at(loaded)[0] == (None, "unusable") and "rejoin_split" in loaded.warnings[0]
    marked = load_rows(rows.head(1).with_columns(split_signal=pl.lit("marker")))
    assert read_at(marked)[0] == (None, "unusable")


# --- twins ------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def made(tmp_path_factory: pytest.TempPathFactory) -> tuple[ReferenceStore, str, Path]:
    """A store with the synthetic source assembly (labelled) and its target, and the chain between them."""
    where = tmp_path_factory.mktemp("made")
    store = ReferenceStore.open(where / "store")
    store.add_fasta(write_fasta(where / "source.fa", SOURCE), assembly_label=LABEL)
    target = store.add_fasta(write_fasta(where / "target.fa", TARGET), assembly_label="GRCh38")
    (where / "made.chain").write_text(chain_text())
    return store, target, where / "made.chain"


def vcf_twins(where: Path) -> tuple[Loaded, Loaded]:
    split = [row(330, S1[329], other(S1[329]), "0/1"), row(330, S1[329], other(S1[329], other(S1[329])), "1/0")]
    path = where / "made.vcf"
    header = [line.replace(">", f",assembly={LABEL}>") if line.startswith("##contig") else line for line in HEADER]
    by_position = sorted([*CASES.values(), *split], key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))
    path.write_text("\n".join([*header, *by_position]) + "\n")
    loaded = load(path, subject="p")
    return loaded, load_rows(rows_of(loaded), assembly=LABEL, variant_classes=["snv", "mnv", "indel", "sv"], subject="p")


def array_twins(where: Path) -> tuple[Loaded, Loaded]:
    rng = random.Random(3)
    lines = ["# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018", "# We are using reference human assembly build 37.", "# rsid\tchromosome\tposition\tgenotype"]
    for i, pos in enumerate(range(101, 1000, 7)):
        base = S1[pos - 1]
        genotype = rng.choice([base * 2, base + other(base), other(base) * 2, "--", "DD", "DI"])
        lines.append(f"rs{i + 1}\t1\t{pos}\t{genotype}")
    path = where / "made.txt"
    path.write_text("\n".join(lines) + "\n")
    loaded = load(path, subject="p")
    return loaded, load_rows(rows_of(loaded, ["chrom", "pos", "ids", "gt_alleles"]), assembly=LABEL, callset_type="array", subject="p")


@pytest.fixture(params=["vcf", "array"])
def twins(request: pytest.FixtureRequest, tmp_path: Path) -> tuple[str, Loaded, Loaded]:
    return (request.param, *(vcf_twins if request.param == "vcf" else array_twins)(tmp_path))


# What a caller cannot state, so what a file's facet holds and its twin does not: no answer below may rest on it unsaid.
NOT_TAKEN = ["facet_id", "source_gt", "source_alleles", "phased", "phase_sets", "phase_set_kinds", "gl", "gp", "dosage", "qual", "filters", "sv_type", "alt_copy_numbers", "svlen"]


def same_calls(a: Loaded, b: Loaded) -> None:
    left, right = a.calls.drop(NOT_TAKEN).collect(), b.calls.drop(NOT_TAKEN).collect()
    assert left.height and left.equals(right)


def test_a_twin_s_rows_are_the_file_s(twins) -> None:
    kind, loaded, twin = twins
    same_calls(loaded, twin)
    assert twin.calls.collect()["source_gt"].to_list() == loaded.calls.collect()["source_gt"].to_list() or kind == "vcf"
    for column in ("assembly_label", "assembly_label_basis", "callset_type", "absence_means", "variant_classes", "content_filter", "subject"):
        assert facet(twin)[column] == facet(loaded)[column], column


STEPS: dict[str, Callable[[Loaded, ReferenceStore, str, Path], Loaded]] = {
    "resolve_ref": lambda x, store, target, chain: resolve_ref(x, store),
    "rejoin_split": lambda x, store, target, chain: rejoin_split(x),
    "normalize": lambda x, store, target, chain: normalize(resolve_ref(x, store), store),
    "mint_vrs_ids": lambda x, store, target, chain: mint_vrs_ids(resolve_ref(x, store), store),
    "liftover": lambda x, store, target, chain: liftover(resolve_ref(x, store), chain, store, target=target).loaded,
    "liftover of a normalized facet": lambda x, store, target, chain: liftover(normalize(resolve_ref(x, store), store), chain, store, target=target).loaded,
}


@pytest.mark.parametrize("step", STEPS)
def test_every_step_gives_the_twin_the_file_s_rows(twins, made, step: str) -> None:
    kind, loaded, twin = twins
    if kind == "array" and step == "rejoin_split":
        pytest.skip("an array has no row split per ALT")
    a, b = STEPS[step](loaded, *made), STEPS[step](twin, *made)
    same_calls(a, b)
    assert facet(a)["variant_classes"] == facet(b)["variant_classes"]
    assert link_disagreements(b.facets.collect(), b.links.collect()) == []


def test_readers_say_the_same_of_the_twin_resolved(twins, made) -> None:
    """The facts a file adds (GQ, likelihoods, FILTER, phase) grade and filter; what the rows say is equal."""
    _, loaded, twin = twins
    store, *_ = made
    a, b = resolve_ref(loaded, store), resolve_ref(twin, store)
    sites = pl.DataFrame({"chrom": ["1"] * 4, "pos": [101, 201, 330, 999]})
    genotype = ["chrom", "pos", "genotype_index", "genotype_alleles"]
    left, right = (genotype_evidence(x).collect() for x in (a, b))
    unstated = left["gl_source"].is_null()
    assert left.filter(unstated).select(genotype).equals(right.filter(unstated).select(genotype))
    assert right["confidence"].null_count() == right.height, "no quality was stated, so none is graded"
    for ask in (genotype_evidence_at, reference_support):
        asked = [ask(x, sites, variant_class="snv").lazy().select("chrom", "pos", pl.col("^(evidence_basis|genotype_index|support|reason)$"), "absence_means").collect() for x in (a, b)]
        assert asked[0].equals(asked[1])
    for by in (["variant_class"], ["genotype_class"], ["ref_check"]):
        assert query(a).counts(by)[0].groups == query(b).counts(by)[0].groups
    assert cis_phased_blocks(b).collect().is_empty()
    assert same_person(a, b) is None, "too few of the panel's sites"


def test_a_facet_and_its_twin_agree_and_count_as_two_sources(twins, made) -> None:
    """Nothing says the rows came from the file, so the two are independent facets of one person."""
    _, loaded, twin = twins
    store, *_ = made
    a, b = resolve_ref(loaded, store), resolve_ref(twin, store)
    compared = concordance(a, b, reference=store)
    assert set(compared.sites.collect()["agreement"].cast(pl.String).to_list()) == {"match"}
    everywhere = RegionSet.from_frames("made", LABEL, {"everywhere": pl.DataFrame({"chrom": ["1", "2"], "pos": [1, 1], "end_pos": [1_000, 1_000]})})
    assert pair_counts(a, b, everywhere, reference=store)["alleles"].sum() > 0
    assert people(a, b)["p"].checks["outcome"].to_list() == ["could_not_tell"]
    fused = consensus([a, b], atlas=None, default_rate=0.01)
    assert fused.links.collect()["from_facet_id"].sort().to_list() == sorted([facet(a)["facet_id"], facet(b)["facet_id"]])


def test_the_twin_is_written_and_stored(twins, made, tmp_path: Path) -> None:
    _, loaded, twin = twins
    store, *_ = made
    a, b = resolve_ref(loaded, store), resolve_ref(twin, store)
    back = []
    for name, x in (("file", a), ("twin", b)):
        write_vcf(x, tmp_path / f"{name}.vcf", sample="S1", resolved_only=True, compress=False)
        back.append(load(tmp_path / f"{name}.vcf"))
        write_vcf_zarr(x, tmp_path / f"{name}.zarr", sample="S1", resolved_only=True)
    same_calls(*back)
    held = Store.open(tmp_path / "person", "p")
    assert len(held.add(b).added) == 1 and len(held.add(b).present) == 1
    assert held.loaded().calls.collect().equals(b.calls.collect())


def test_sex_chromosome_evidence_reads_what_the_caller_stated(twins) -> None:
    _, loaded, twin = twins
    unsaid = {"facet_id", "ploidy_statements"}  # a file's header states none (`[]`); rows have no header (null)
    (a,), (b,) = sex_chromosome_evidence(loaded), sex_chromosome_evidence(twin)
    assert b.model_dump(exclude=unsaid) == a.model_dump(exclude=unsaid)


def test_lineage_can_be_stated_of_the_twin(twins) -> None:
    _, _, twin = twins
    imputed = load_rows(simple(), assembly=LABEL, callset_type="imputed", subject="p")
    stated = state_imputed_from(imputed, twin, tool="made", tool_version=None, panel=None, panel_sha256=None)
    assert facet(stated)["derived_from"] == facet(twin)["facet_id"]


@pytest.mark.parametrize("kind", ["stated", "letters"])
def test_readers_refuse_or_answer_unknown_where_nothing_is_stated(kind: str) -> None:
    """docs/SCHEMA.md's table, its right column: no assembly, no absence, no classes, no callset type."""
    rows = simple() if kind == "stated" else simple().select("chrom", "pos", "gt_alleles")
    a, b = load_rows(rows, subject="p"), load_rows(rows.head(1), subject="p")
    for call in (lambda: concordance(a, b), lambda: consensus([a, b], atlas=None, default_rate=0.01)):
        with pytest.raises(ValueError, match="on one assembly; run resolve_ref"):
            call()
    related = relatedness(a, b)
    assert (related.band.value, related.reason, same_person(a, b)) == ("unknown", "assembly_unknown", None)
    (sex,) = sex_chromosome_evidence(a)
    assert (sex.inferred_karyotypic_sex.value, sex.reason) == ("UNKNOWN_KARYOTYPE", "no_build")
    silent = pl.DataFrame({"chrom": ["1"], "pos": [150]})
    support = reference_support(a, silent, variant_class="snv").collect()
    assert support.select("support", "reason").row(0) == ("none", "callset_type_unknown")
    assert query(a).carries(chrom="1", pos=150, ref="G", alt="A")[0].carried is None
    assert genotype_evidence(a).collect()["confidence"].null_count() == 2


def test_a_facet_whose_ref_is_unread_is_refused_where_ref_is_needed(twins, made, tmp_path: Path) -> None:
    """The same refusals as the file's: nothing is lifted, written or minted from rows no reference was read for."""
    kind, loaded, twin = twins
    store, target, chain = made
    for x in (loaded, twin):
        with pytest.raises(ValueError, match="resolve_ref"):
            liftover(x, chain, store, target=target)
        with pytest.raises(ValueError, match="resolve_ref"):
            normalize(x, store)
        if kind == "array":  # rows that state a REF are written with it, the file's and the caller's alike
            with pytest.raises(UnwritableRowsError, match="ref_un"):
                write_vcf(x, tmp_path / "refused.vcf", compress=False)
    held = Store.open(tmp_path / "person", "p")
    assert held.add(twin).added and held.loaded().calls.collect().equals(twin.calls.collect())


def test_a_lifted_facet_of_rows_is_stored_and_written(twins, made, tmp_path: Path) -> None:
    _, _, twin = twins
    store, target, chain = made
    lifted = liftover(resolve_ref(twin, store), chain, store, target=target).loaded
    held = Store.open(tmp_path / "person", "p")
    held.add(lifted)
    back = held.loaded()
    assert back.calls.collect().equals(lifted.calls.collect()) and back.links.collect().height == 1
    write_vcf(back, tmp_path / "lifted.vcf.gz", sample="S1", resolved_only=True)
    assert load(tmp_path / "lifted.vcf.gz").calls.collect().height > 0


def test_a_silence_no_one_explained_is_never_a_negative(made) -> None:
    store, *_ = made
    ref = S1[599]
    rows = pl.DataFrame({"chrom": ["1"], "pos": [201], "source_ref": [S1[200]], "alts": [[other(S1[200])]], "gt": [[0, 1]]})
    for absence, carried in ((None, None), ("weak_reference", False)):
        loaded = resolve_ref(load_rows(rows, assembly=LABEL, absence_means=absence, variant_classes=["snv", "indel"]), store)
        assert query(loaded).carries(chrom="1", pos=600, ref=ref, alt=other(ref))[0].carried is carried


def test_a_build_left_unsaid_is_never_assumed(made) -> None:
    store, *_ = made
    with pytest.raises(ReferenceMismatchError, match="neither contig lengths nor an assembly"):
        resolve_ref(load_rows(simple()), store)
    with pytest.raises(ReferenceMismatchError, match="GRCh36"):
        resolve_ref(load_rows(simple(), assembly="GRCh36"), store)


def test_chip_readers_refuse_a_facet_that_names_no_export(twins) -> None:
    _, _, twin = twins
    sites = pl.DataFrame({"chrom": ["1"], "pos": [101]})
    answer = chip_absence(twin, sites)
    assert answer.sites["absence_cause"].to_list() == [None] and answer.reason == "the facet is not an array export"
    assert learn_probe_sets([twin], min_exports=1) == []
