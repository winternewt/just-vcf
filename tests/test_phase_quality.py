"""`calls.phase_quality` (FORMAT PQ, schema 0.0.29): read, written, and kept only where it still speaks for its join.

The rule is docs/SCHEMA.md Decision 2, "The phase quality": a quality stays while the place before its row in the phase
set is the same place, else it is null. Each step's test names the places it drops, moves or joins and computes from
them which rows must keep theirs. Everything is synthetic, under tmp_path. RM365 (P3: a confidence per join).
"""

import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Loaded, ReferenceStore, liftover, load, normalize, rejoin_split, resolve_ref, write_vcf, write_vcf_zarr
from just_vcf import phase_quality as rule
from just_vcf.schema import CALLS
from test_load_fbvs import COLUMNS, META

rng = random.Random(365)
_BASES = "".join(rng.choice("ACGT") for _ in range(1000))
RUN = 601
"""1-based first base of a run of ten Ts, a C before it and a G after: a deletion in it moves to `RUN - 1`."""
SOURCE = _BASES[: RUN - 2] + "C" + "T" * 10 + "G" + _BASES[RUN + 10 :]
KEPT, TURNED = (100, 300), (400, 500)
"""0-based source spans the chain covers: the first as it is, the second inverted, both on target contig 1."""


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


TARGET = "ACGTACGTAC" + SOURCE[slice(*KEPT)] + "GATTACA" + revcomp(SOURCE[slice(*TURNED)]) + "CCGGAATT"

PQ_LINE = '##FORMAT=<ID=PQ,Number=1,Type=Integer,Description="Phasing quality">'
PS_LINE = '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">'
GT_LINE = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'


def base(pos: int, length: int = 1) -> str:
    return SOURCE[pos - 1 : pos - 1 + length]


def alts_of(pos: int, count: int = 1) -> list[str]:
    return [b for b in "ACGT" if b != base(pos)][:count]


def snv(pos: int, sample: str, fmt: str = "GT:PS:PQ", alts: int = 1) -> str:
    return f"1\t{pos}\t.\t{base(pos)}\t{','.join(alts_of(pos, alts))}\t50\tPASS\t.\t{fmt}\t{sample}"


def vcf(tmp_path: Path, records: list[str], name: str = "in.vcf", version: str = "VCFv4.2", meta: tuple[str, ...] = (GT_LINE, PS_LINE, PQ_LINE)) -> Path:
    path = tmp_path / name
    columns = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    contigs = [f"##contig=<ID=1,length={len(SOURCE)}>"]
    path.write_text("\n".join([f"##fileformat={version}", *contigs, *meta, columns, *records]) + "\n")
    return path


def qualities(calls: pl.LazyFrame) -> dict[int, int | None]:
    frame = calls.collect()
    assert frame.schema == CALLS, "no helper column is left behind"
    return dict(frame.select("pos", "phase_quality").iter_rows())


def resolved(tmp_path: Path, records: list[str]) -> tuple[Loaded, ReferenceStore]:
    store = ReferenceStore.open(tmp_path / "store")
    for name, bases, label in (("source", SOURCE, "GRCh37"), ("target", TARGET, "GRCh38")):
        fasta = tmp_path / f"{name}.fa"
        fasta.write_text(f">1\n{bases}\n")
        digest = store.add_fasta(fasta, assembly_label=label)
        if name == "source":
            source_digest = digest
    return resolve_ref(load(vcf(tmp_path, records)), store, collection=source_digest), store


# --- reading ------------------------------------------------------------------------------------


@pytest.mark.parametrize("version", ["VCFv4.2", "VCFv4.3", "VCFv4.4", "VCFv4.5"])
def test_pq_is_read_on_a_phased_call_and_each_value_left_out_is_counted_once(tmp_path: Path, version: str) -> None:
    records = [
        snv(110, "0|1:110:30"),
        snv(120, "1|0:.:40"),  # the chromosome's implicit set
        snv(130, "0/1:.:50"),  # no phase for it to speak for
        snv(140, "0/1:.:-3"),  # the same, whatever the value: counted under that reason alone
        snv(150, "0|1:110:-1"),
        snv(160, "0|1:110:65536"),
        snv(170, "0|1:110:65535"),
        snv(180, "0|1:110:."),
    ]
    loaded = load(vcf(tmp_path, records, version=version))
    assert qualities(loaded.calls) == {110: 30, 120: 40, 130: None, 140: None, 150: None, 160: None, 170: 65535, 180: None}
    about = sorted(w for w in loaded.warnings if " PQ " in w)
    assert about == ["2 PQ value(s) on a call with no phased allele left out", "2 PQ value(s) outside 0..65535 set to null"]
    assert "FORMAT/PQ" not in (loaded.facets.collect()["dropped_fields"].to_list()[0] or [])


def test_a_float_pq_keeps_whole_numbers_and_a_version_that_reserves_integer_refuses_it(tmp_path: Path) -> None:
    line = PQ_LINE.replace("Type=Integer", "Type=Float")
    records = [snv(110, "0|1:110:30.0"), snv(120, "0|1:110:30.5")]
    old = load(vcf(tmp_path, records, "old.vcf", meta=(GT_LINE, PS_LINE, line)))
    assert qualities(old.calls) == {110: 30, 120: None}
    assert "1 PQ value(s) not a whole number left out" in old.warnings
    new = load(vcf(tmp_path, records, "new.vcf", "VCFv4.3", meta=(GT_LINE, PS_LINE, line)))
    assert qualities(new.calls) == {110: None, 120: None}
    assert "FORMAT/PQ" in new.facets.collect()["dropped_fields"].to_list()[0]


def test_a_pq_the_header_does_not_declare_is_read(tmp_path: Path) -> None:
    loaded = load(vcf(tmp_path, [snv(110, "0|1:110:30")], meta=(GT_LINE, PS_LINE)))
    assert qualities(loaded.calls) == {110: 30}


def test_a_quality_goes_with_the_phase_an_unread_ps_withholds(tmp_path: Path) -> None:
    loaded = load(vcf(tmp_path, [snv(110, "0|1:-4:30"), snv(120, "0|1:110:31")]))
    assert loaded.calls.collect()["phased"].to_list() == [[None, None], [True, True]]
    assert qualities(loaded.calls) == {110: None, 120: 31}


def test_a_pq_beside_a_psl_set_is_not_read(tmp_path: Path) -> None:
    psl = '##FORMAT=<ID=PSL,Number=P,Type=String,Description="Phase set list">'
    records = [snv(110, "0|1:a,a:30", "GT:PSL:PQ"), snv(120, "0|1:.,.:31", "GT:PSL:PQ")]
    loaded = load(vcf(tmp_path, records, version="VCFv4.5", meta=(GT_LINE, psl, PQ_LINE)))
    assert qualities(loaded.calls) == {110: None, 120: 31}
    assert [w for w in loaded.warnings if " PQ " in w] == [
        "1 PQ value(s) on a call whose PSL names a phase set (PSQ is the quality there) left out"
    ]


# --- the file's order, and a merge's shares ------------------------------------------------------


def at_120(alt: str, sample: str) -> str:
    return f"1\t120\t.\t{base(120)}\t{alt}\t50\tPASS\t.\tGT:PS:PQ\t{sample}"


def tied(swapped: bool) -> list[str]:
    """A, then two records of one position that are no split site, then D and E. Canonical order puts the insertion
    first where the inserted base sorts before the other record's base; `swapped` writes the file the other way."""
    longer, other = sorted([base(120) + "A", next(b for b in "TGC" if b not in base(120) and b > base(120) + "A")])
    pair = [at_120(longer, "0|1:1:20"), at_120(other, "0|1:1:21")]
    return [snv(110, "0|1:1:10"), *(pair[::-1] if swapped else pair), snv(130, "0|1:1:30"), snv(140, "0|1:1:40")]


@pytest.mark.parametrize("swapped", [False, True])
def test_a_quality_measured_against_a_record_the_sort_moves_is_null(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, swapped: bool) -> None:
    """Audit A (P3, P4): a file ordered A-B-C-D whose B and C share a position can stand A-C-B-D in the frame; only
    where the file already has canonical order do the three after A keep theirs."""
    assert base(120) in "AC", "the seeded base leaves a later one to sort after the insertion"
    loaded = load(vcf(tmp_path, tied(swapped)))
    calls = loaded.calls.collect()
    assert calls["alts"].list.first().to_list()[1:3] == sorted(calls["alts"].list.first().to_list()[1:3]), "canonical order"
    want = [10, None, None, None, 40] if swapped else [10, 20, 21, 30, 40]
    assert calls["phase_quality"].to_list() == want and calls.schema == CALLS
    said = [w for w in loaded.warnings if rule.LOST in w]
    assert len(said) == swapped and all(w.startswith("3 row(s) ") for w in said)
    assert load(tmp_path / "in.vcf").warnings == loaded.warnings, "a spill found again says the same"


@pytest.mark.parametrize("swapped", [False, True])
def test_a_store_s_order_is_settled_as_a_vcf_s_is(tmp_path: Path, swapped: bool) -> None:
    loaded = load(vcf(tmp_path, tied(False)))
    order = pl.Series([0, 2, 1, 3, 4] if swapped else [0, 1, 2, 3, 4])
    # The store as its writer measured it: each quality against the record before it in the store.
    calls = loaded.calls.collect()[order].with_columns(pl.Series("phase_quality", [10, 20, 21, 30, 40], dtype=pl.UInt16))
    store = write_vcf_zarr(loaded.model_copy(update={"calls": calls.lazy()}), tmp_path / "out.vcz", variants_chunk_size=2)
    back = load(store.path)
    assert back.calls.collect()["phase_quality"].to_list() == ([10, None, None, None, 40] if swapped else [10, 20, 21, 30, 40])
    assert sum(rule.LOST in w for w in back.warnings) == swapped


def test_a_split_site_s_rows_are_one_place_in_either_order(tmp_path: Path) -> None:
    g, t = alts_of(120, 2)
    records = [snv(110, "0|1:1:10"), at_120(t, "0|1:1:20"), at_120(g, "1|0:1:20"), snv(130, "0|1:1:30")]
    loaded = load(vcf(tmp_path, records))
    assert loaded.calls.collect()["split_signal"].null_count() == 2, "read as one split site"
    assert loaded.calls.collect()["phase_quality"].to_list() == [10, 20, 20, 30]


@pytest.mark.parametrize("columns", [1, 2])
def test_a_quality_against_another_caller_s_record_is_null(tmp_path: Path, columns: int) -> None:
    """One data column holds both callers' records in one phase set, so a caller's facet loses the records between its
    own; with a column per caller each phase set is the caller's own, and nothing between its records was in it."""
    takers = {110: 0, 120: 1, 130: 0, 140: 0, 150: 1, 160: 1, 170: 7, 180: 0}  # 170 names no caller of the merge
    records = []
    for pos, sf in takers.items():
        cells = [f"0|1:1:{pos - 100}"] if columns == 1 else [f"0|1:1:{pos - 100}" if sf == i else "." for i in (0, 1)]
        records.append("\t".join([snv(pos, "").rstrip("\t").replace("PASS\t.", f"PASS\tSF={sf}"), *cells]))
    path = tmp_path / "merge.vcf"
    header = "\t".join([COLUMNS, *["S1", "S2"][:columns]])
    path.write_text("\n".join([*META, PS_LINE, PQ_LINE, header, *("chr" + record for record in records)]) + "\n")
    loaded = load(path)
    ids = dict(loaded.facets.select("caller", "facet_id").collect().iter_rows())
    got = {caller: qualities(loaded.calls.filter(pl.col("facet_id") == facet_id)) for caller, facet_id in ids.items()}
    want = {"freeBayes": {110: 10, 130: None, 140: 40, 180: None}, "VarScan2": {120: None, 150: None, 160: 60}}
    if columns == 2:
        want = {caller: {pos: pos - 100 for pos in rows} for caller, rows in want.items()}
    assert got == want
    said = sorted(w.split(":")[0] for w in loaded.warnings if rule.LOST in w)
    assert said == ([] if columns == 2 else ["VarScan2 facet", "freeBayes facet"])


# --- writing ------------------------------------------------------------------------------------

ROUND = [snv(110, "0|1:110:30"), snv(120, "1|1:110:."), snv(130, "1|0:110:0"), snv(140, "0|1:.:44"), snv(150, "0/1:.:."), snv(160, "1|0:.:45")]


def test_pq_round_trips_through_vcf_and_vcf_zarr(tmp_path: Path) -> None:
    loaded = load(vcf(tmp_path, ROUND))
    want = {110: 30, 120: None, 130: 0, 140: 44, 150: None, 160: 45}
    assert qualities(loaded.calls) == want
    plain = write_vcf(loaded, tmp_path / "out.vcf", compress=False)
    assert plain.warnings == ()
    text = plain.path.read_text().splitlines()
    assert [line for line in text if line.startswith("##FORMAT=<ID=PQ")] == [PQ_LINE]
    assert [line.split("\t")[8:] for line in text if not line.startswith("#")][2] == ["GT:PS:PQ", "1|0:110:0"]
    assert qualities(load(plain.path).calls) == want
    store = write_vcf_zarr(loaded, tmp_path / "out.vcz")
    assert store.warnings == () and "call_PQ" in store.arrays
    assert qualities(load(store.path).calls) == want


def test_a_facet_with_no_quality_writes_no_pq(tmp_path: Path) -> None:
    loaded = load(vcf(tmp_path, [snv(110, "0|1:110:.")]))
    assert "ID=PQ" not in write_vcf(loaded, tmp_path / "out.vcf", compress=False).path.read_text()
    assert "call_PQ" not in write_vcf_zarr(loaded, tmp_path / "out.vcz").arrays


@pytest.mark.parametrize("writer", [write_vcf, write_vcf_zarr])
def test_a_quality_after_a_row_left_out_is_left_out_too(tmp_path: Path, writer) -> None:
    """120 cannot be written (its ALT is the empty allele), so 130 would read back as measured against 110. The
    homozygous 125 between them is no place, so it does not stand in for 120; 140's place before it is written."""
    dash = f"1\t120\t.\t{base(120)}\t-\t50\tPASS\t.\tGT:PS:PQ\t0|1:110:31"
    records = [snv(110, "0|1:110:30"), dash, snv(125, "1|1:110:."), snv(130, "0|1:110:32"), snv(140, "0|1:110:33")]
    loaded = load(vcf(tmp_path, records))
    written = writer(loaded, tmp_path / "out", resolved_only=True, **({"compress": False} if writer is write_vcf else {}))
    target = written.path
    if writer is write_vcf:
        target = written.path.rename(tmp_path / "back.vcf")
    assert qualities(load(target).calls) == {110: 30, 125: None, 130: None, 140: 33}
    assert sum(w.startswith("1 row(s) with a phase quality whose place before them") for w in written.warnings) == 1
    assert qualities(loaded.calls)[130] == 32, "the facet is as it was"


def test_a_quality_on_a_phase_the_file_cannot_state_is_left_out(tmp_path: Path) -> None:
    loaded = load(vcf(tmp_path, [snv(110, "0|1:110:30"), snv(120, "0|1:110:31"), snv(130, "0|1:110:32")]))
    unstated = pl.col("pos") == 120
    kinds = pl.lit(["cgi_haplink", "cgi_haplink"]).cast(CALLS["phase_set_kinds"])
    calls = loaded.calls.with_columns(pl.when(unstated).then(kinds).otherwise(pl.col("phase_set_kinds")).alias("phase_set_kinds"))
    written = write_vcf(loaded.model_copy(update={"calls": calls}), tmp_path / "out.vcf", compress=False)
    assert qualities(load(written.path).calls) == {110: 30, 120: None, 130: 32}, "120 is in no PS set, so 110 is before 130"
    assert any(w.startswith("1 row(s) with a phase quality whose phase is not written") for w in written.warnings)


# --- the steps that change which place is before which ------------------------------------------


def chain(tmp_path: Path) -> Path:
    plus, turned = KEPT[1] - KEPT[0], TURNED[1] - TURNED[0]
    start = len(TARGET) - (10 + plus + 7 + turned)
    path = tmp_path / "to.chain"
    path.write_text(
        f"chain 900 1 {len(SOURCE)} + {KEPT[0]} {KEPT[1]} 1 {len(TARGET)} + 10 {10 + plus} 1\n{plus}\n\n"
        f"chain 800 1 {len(SOURCE)} + {TURNED[0]} {TURNED[1]} 1 {len(TARGET)} - {start} {start + turned} 2\n{turned}\n\n"
    )
    return path


LIFTED = [
    snv(90, "0|1:1:10"),  # in no chain block
    snv(110, "0|1:1:20"),  # its place before it stays behind
    snv(120, "1|1:1:."),
    snv(130, "0|1:1:30"),
    snv(140, "0|1:2:60"),  # another set, its first place there and here
    snv(150, "1|0:2:61"),
    snv(280, "1|0:1:35"),
    snv(350, "1|1:1:."),  # homozygous, in no chain block: no place, so 410 loses nothing by it
    snv(410, "0|1:1:40"),
    snv(420, "0|1:1:50"),
]


def test_a_lift_keeps_a_quality_only_beside_the_same_place(tmp_path: Path) -> None:
    parent, store = resolved(tmp_path, LIFTED)
    lifted = liftover(parent, chain(tmp_path), store)
    landed = {pos: at for pos, at in lifted.report.select("pos", "lift_pos").collect().iter_rows() if at is not None}
    assert set(landed) == {110, 120, 130, 140, 150, 280, 410, 420}
    assert landed[420] < landed[410], "the inversion turns the last two round"
    # 420 now follows 280 and 410 follows 420: neither join was measured.
    want = {110: None, 120: None, 130: 30, 140: 60, 150: 61, 280: 35, 410: None, 420: None}
    assert qualities(lifted.loaded.calls) == {landed[pos]: value for pos, value in want.items()}
    assert any(w.startswith("3 row(s) had their phase_quality set to null") for w in lifted.loaded.warnings)
    assert qualities(parent.calls) == qualities(load(vcf(tmp_path, LIFTED, "again.vcf")).calls)
    assert lifted.report.select("phase_quality").collect().to_series().null_count() == 2, "the report holds the parent's"


def test_the_rule_is_what_nulls_them(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The control: a lift that only carries the column keeps the three wrong values the test above misses."""
    monkeypatch.setattr(rule, "settled", lambda rows: (rows.drop(rule.marks_in(rows.columns)), 0))
    parent, store = resolved(tmp_path, LIFTED)
    carried = qualities(liftover(parent, chain(tmp_path), store).loaded.calls)
    assert sorted(v for v in carried.values() if v is not None) == [20, 30, 35, 40, 50, 60, 61]


def test_normalize_keeps_a_quality_only_beside_the_same_place(tmp_path: Path) -> None:
    deletion = f"1\t{RUN + 6}\t.\tTT\tT\t50\tPASS\t.\tGT:PS:PQ\t1|0:1:33"
    records = [
        snv(110, "0|1:1:10"),
        snv(200, "1|2:1:20", alts=2),  # split into two rows, which are one place
        snv(210, "0|1:1:30"),
        snv(RUN + 3, "0|1:1:31"),  # the deletion passes it on the way to the run's first base
        deletion,
        snv(700, "0|1:1:34"),
        snv(710, "0|1:1:35"),
    ]
    parent, store = resolved(tmp_path, records)
    out = normalize(parent, store)
    calls = out.calls.collect()
    assert calls.schema == CALLS
    got: dict[int, list[int | None]] = {}
    for pos, value in calls.select("pos", "phase_quality").iter_rows():
        got.setdefault(pos, []).append(value)
    assert got == {110: [10], 200: [20, 20], 210: [30], RUN - 1: [None], RUN + 3: [None], 700: [None], 710: [35]}
    assert any(w.startswith("3 row(s) had their phase_quality set to null") for w in out.warnings)


def test_a_rejoined_site_is_one_place_and_one_that_lost_its_phase_is_none(tmp_path: Path) -> None:
    def halves(pos: int, first: str, second: str) -> list[str]:
        g, t = alts_of(pos, 2)
        return [f"1\t{pos}\t.\t{base(pos)}\t{alt}\t50\tPASS\t.\tGT:PS:PQ\t{sample}" for alt, sample in ((g, first), (t, second))]

    records = [
        snv(110, "0|1:1:10"),
        *halves(120, "1|0:1:20", "0|1:1:20"),
        snv(130, "0|1:1:30"),
        *halves(140, "1|0:1:40", "0|1:1:41"),  # the rows disagree on the quality alone
        snv(150, "0|1:1:50"),
        *halves(160, "1|0:1:60", "0|1:2:60"),  # and here on the set, so the site has none
        snv(170, "0|1:1:70"),
        snv(180, "0|1:1:80"),
    ]
    out = rejoin_split(load(vcf(tmp_path, records)))
    assert qualities(out.calls) == {110: 10, 120: 20, 130: 30, 140: None, 150: 50, 160: None, 170: None, 180: 80}
    # 170, whose place before it was the site at 160, which has no phase any more and loses its quality with it.
    assert any(w.startswith("1 row(s) had their phase_quality set to null") for w in out.warnings)
    assert rejoin_split(load(tmp_path / "in.vcf")).warnings == out.warnings, "a spill read again says the same"


def test_a_frame_without_a_quality_is_never_marked(tmp_path: Path) -> None:
    calls = load(vcf(tmp_path, [snv(110, "0|1:110:."), snv(120, "0/1:.:.")])).calls
    assert rule.marked(calls.collect()).columns == CALLS.names() == rule.marked_lazily(calls).collect_schema().names()
