"""Each structural-variant allele's stated length (`calls.svlen`, schema 0.0.25, RM282): read per ALT
from INFO SVLEN as the source stated it, written back by `write_vcf` and `write_vcf_zarr`, sizing a
pair in `concordance` as truvari's `sizesim` does, and carried or withheld by `liftover`.

VCF 4.5 ("INFO keys used for structural variants", data/interim/hts-specs/VCFv4.5.tex): SVLEN is
`Number=A`, defined for `<INS>`, `<DUP>`, `<INV>`, `<DEL>` and `<CNV>` alleles (the inserted,
duplicated, inverted, deleted bases; a CNV's segment), `.` on every other ALT, a breakend included; a
negative SVLEN is read as positive. Synthetic records only; the expected values are the records' own.
"""

import json
import re
from pathlib import Path

import polars as pl
import polars_bio as pb
import pytest

from just_vcf import ReferenceStore, Store, liftover, load, normalize, rejoin_split, resolve_ref, write_vcf
from just_vcf.concordance import concordance
from just_vcf.liftover import SV_LENGTH_TOLERANCE
from just_vcf.loaders.vcf import SVLEN_MAX
from just_vcf.loading import Loaded
from just_vcf.schema import CALLS
from just_vcf.vcf_zarr import write_vcf_zarr
from test_concordance_sv import SEQ, base, facet, store  # noqa: F401  (store is a fixture)
from test_concordance_sv import sv as sv_record
from test_liftover import SV_HEADER, by_case, s1, setup  # noqa: F401  (setup is a fixture)
from test_rejoin import HEADER as REJOIN_HEADER
from test_store import SUBJECT
from test_vcf_zarr import stored_ints, sv_loaded

META = (
    '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of structural variant">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=PSL,Number=P,Type=String,Description="Phase set list">',
)
COLUMNS = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])


def record(pos: int, name: str, alt: str, info: str, gt: str = "0/1", ref: str | None = None) -> str:
    return f"1\t{pos}\t{name}\t{ref or base('1', pos)}\t{alt}\t.\tPASS\t{info}\tGT\t{gt}"


RECORDS = [
    # A Manta deletion: END and a negative SVLEN agreeing.
    record(1000, "del", "<DEL>", "SVTYPE=DEL;END=1300;SVLEN=-300"),
    # SVLEN and END disagreeing: end_pos follows END, svlen keeps the SVLEN.
    record(2000, "disagree", "<DEL>", "SVTYPE=DEL;END=2100;SVLEN=-150"),
    # An insertion's length, which END cannot say, and a subtype's.
    record(3000, "ins", "<INS>", "SVTYPE=INS;SVLEN=250"),
    record(4000, "ins_me", "<INS:ME:ALU>", "SVTYPE=INS;SVLEN=300"),
    # Each ALT its own length; a `.` beside a stated one.
    record(5000, "delins", "<DEL>,<INS>", "END=5100;SVLEN=-100,40", gt="1/2"),
    record(6000, "dot", "<DEL>,<DUP>", "END=6200;SVLEN=.,200", gt="1/2"),
    # Not one per ALT: matched to no allele, counted.
    record(7000, "unfit", "<DEL>,<DUP>", "END=7200;SVLEN=200", gt="1/2"),
    # END alone states no length: svlen is not filled from it.
    record(8000, "end_only", "<DEL>", "SVTYPE=DEL;END=8050"),
    # Two length-type ALTs without SVLEN: their own lengths are known nowhere.
    record(8500, "nolen", "<DEL>,<DUP>", "END=8700", gt="1/2"),
    # SVLEN on a sequence allele (Manta's sequence-written indels) and on a breakend: VCF 4.5 gives
    # them none, so neither is kept.
    record(9000, "seq", base("1", 9000), "SVTYPE=DEL;SVLEN=-3", ref="".join(base("1", p) for p in range(9000, 9004))),
    record(10000, "bnd", f"{base('1', 10000)}]1:20000]", "SVTYPE=BND;SVLEN=5"),
]

STATED = {
    "del": [300], "disagree": [150], "ins": [250], "ins_me": [300], "delins": [100, 40], "dot": [None, 200],
    "unfit": None, "end_only": None, "nolen": None, "seq": None, "bnd": None,
}  # fmt: skip
"""Each record's `svlen`, read off its own INFO above."""


def v45_text(records: list[str], extra: tuple[str, ...] = ()) -> str:
    meta = ["##fileformat=VCFv4.5", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items()), *META, *extra]
    return "\n".join([*meta, COLUMNS, *records]) + "\n"


def v45(tmp_path: Path, name: str, records: list[str]) -> Path:
    path = tmp_path / f"{name}.vcf"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(v45_text(records))
    return path


def by_id(loaded: Loaded) -> dict[str, dict]:
    return {row["ids"][0]: row for row in loaded.calls.collect().iter_rows(named=True)}


def info_of(text: str) -> dict[str, dict[str, str]]:
    out = {}
    for line in text.splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        out[fields[2]] = dict(item.split("=", 1) if "=" in item else (item, "") for item in fields[7].split(";"))
    return out


def test_svlen_is_each_alts_stated_length(tmp_path: Path) -> None:
    loaded = load(v45(tmp_path, "lengths", RECORDS))
    assert loaded.calls.collect_schema()["svlen"] == CALLS["svlen"]
    rows = by_id(loaded)
    assert {key: row["svlen"] for key, row in rows.items()} == STATED
    # Where SVLEN and END disagree, both are kept as stated: END is the extent.
    assert rows["disagree"]["end_pos"] == 2100 and rows["disagree"]["end_pos"] - rows["disagree"]["pos"] != rows["disagree"]["svlen"][0]
    assert any(w.startswith("1 symbolic SV record(s) whose INFO END disagrees") and "svlen keeps the SVLEN as stated" in w for w in loaded.warnings)
    assert "1 INFO SVLEN value(s) not one per ALT set to null (neither svlen nor end_pos reads them)" in loaded.warnings


@pytest.mark.parametrize("number", ["1", "."])
def test_an_older_callers_svlen_declaration_is_read_the_same(tmp_path: Path, number: str) -> None:
    """VCF 4.2 callers declare SVLEN `Number=1` or `Number=.`: one ALT's value is that ALT's length."""
    text = v45_text([RECORDS[0], RECORDS[2]]).replace("##fileformat=VCFv4.5", "##fileformat=VCFv4.2")
    text = text.replace("ID=SVLEN,Number=A", f"ID=SVLEN,Number={number}")
    path = tmp_path / "older.vcf"
    path.write_text(text)
    assert {key: row["svlen"] for key, row in by_id(load(path)).items()} == {"del": [300], "ins": [250]}


def test_a_length_past_a_vcf_integer_is_left_out_and_counted(tmp_path: Path) -> None:
    """VCF's Integer is signed 32-bit, and polars-bio refuses one past 2^31 - 1 (the key is then not
    carried), so `write_vcf` could not write a longer length back readable. A VCF 4.2 header declaring
    SVLEN Float is read as text, every whole number kept (`_whole_numbers`), so a longer one arrives: it
    is left out at load, counted, and every length kept writes and reloads as it was."""
    records = [
        record(1000, "edge", "<INS>", f"SVTYPE=INS;SVLEN={2**31 - 1}"),
        record(1100, "over", "<INS>", f"SVTYPE=INS;SVLEN={2**31}"),
        record(1200, "huge", "<INS>", "SVTYPE=INS;SVLEN=3000000000"),
        # No END: its extent would be POS + |SVLEN|, which neither END nor SVLEN can write back readable.
        record(1300, "bigdel", "<DEL>", "SVTYPE=DEL;SVLEN=-3000000000"),
        RECORDS[2],
    ]
    text = v45_text(records).replace("##fileformat=VCFv4.5", "##fileformat=VCFv4.2").replace("ID=SVLEN,Number=A,Type=Integer", "ID=SVLEN,Number=A,Type=Float")
    path = tmp_path / "huge.vcf"
    path.write_text(text)
    loaded = load(path)
    kept = {"edge": [2**31 - 1], "over": None, "huge": None, "bigdel": None, "ins": [250]}
    rows = by_id(loaded)
    assert {key: row["svlen"] for key, row in rows.items()} == kept
    # Nor does `end_pos` read a length past the cap: with no END the deletion's extent is unknown, its anchor.
    assert rows["bigdel"]["end_pos"] == rows["bigdel"]["pos"]
    assert any(w.startswith(f"3 INFO SVLEN length(s) past {SVLEN_MAX}") and "left out of svlen" in w for w in loaded.warnings), loaded.warnings
    written = write_vcf(loaded, tmp_path / "out.vcf", compress=False)
    back = load(written.path)
    assert not any("SVLEN" in field for field in back.facets.collect().row(0, named=True)["dropped_fields"] or [])
    assert {key: row["svlen"] for key, row in by_id(back).items()} == kept
    assert SVLEN_MAX == 2**31 - 1, "the cap is the largest VCF Integer"


def test_svlen_round_trips_through_the_store(tmp_path: Path) -> None:
    loaded = load(v45(tmp_path, "lengths", RECORDS), subject=SUBJECT)
    Store.open(tmp_path / "store", subject=SUBJECT).add(loaded)
    back = Store.open(tmp_path / "store").loaded().calls.collect()
    assert back.schema["svlen"] == CALLS["svlen"]
    columns = ["pos", "alts", "svlen"]
    assert back.select(columns).sort("pos").equals(loaded.calls.collect().select(columns).sort("pos"))


def test_a_vcf_43_export_writes_the_stated_lengths_signed(tmp_path: Path) -> None:
    """`write_vcf` writes SVLEN from `svlen` where the row holds it, an `<INS>`'s included, negative for
    a deletion under VCF 4.3; END restated only where `svlen` is null; left out, counted, where neither
    can say each ALT's own length."""
    first = load(v45(tmp_path, "in", RECORDS))
    written = write_vcf(first, tmp_path / "out.vcf", compress=False)
    text = written.path.read_text()
    assert "##fileformat=VCFv4.3\n" in text and '##INFO=<ID=SVLEN,Number=.,Type=Integer,' in text
    svlen = {key: info.get("SVLEN") for key, info in info_of(text).items()}
    rows = by_id(first)
    assert svlen == {
        "del": "-300", "disagree": "-150", "ins": "250", "ins_me": "300", "delins": "-100,40", "dot": ".,200",
        # No svlen: END restated where one length-type ALT says it, left out where two do.
        "unfit": None, "end_only": str(-(rows["end_only"]["end_pos"] - rows["end_only"]["pos"])), "nolen": None,
        "seq": None, "bnd": None,
    }  # fmt: skip
    assert any(w.startswith("2 row(s) with SV alleles whose own lengths the frame does not keep apart") for w in written.warnings), written.warnings
    # `dot`'s <DEL> states no length beside its <DUP>'s 200: `.` there, counted, not END restated.
    assert any(w.startswith("1 row(s) whose svlen states no length for one of their deletions") for w in written.warnings), written.warnings

    back = by_id(load(written.path))
    for key, row in rows.items():
        assert back[key]["end_pos"] == row["end_pos"], key
        # A stated length comes back as stated; the END-restated one reads back as a stated length
        # equal to the extent (the export states it), never as one that disagrees with END.
        want = [row["end_pos"] - row["pos"]] if key == "end_only" else row["svlen"]
        assert back[key]["svlen"] == want, key


def test_a_vcf_45_export_writes_them_unsigned(tmp_path: Path) -> None:
    snv = "G" if base("1", 5) != "G" else "C"
    psl = f"1\t5\tphased\t{base('1', 5)}\t{snv}\t.\tPASS\t.\tGT:PSL\t0|1:.,1*5*1"
    first = load(v45(tmp_path, "in", [psl, *RECORDS]))
    written = write_vcf(first, tmp_path / "out.vcf", compress=False)
    text = written.path.read_text()
    assert "##fileformat=VCFv4.5\n" in text and '##INFO=<ID=SVLEN,Number=A,Type=Integer,' in text
    svlen = {key: info.get("SVLEN") for key, info in info_of(text).items()}
    assert {key: svlen[key] for key in ("del", "disagree", "ins", "delins", "dot")} == {
        "del": "300", "disagree": "150", "ins": "250", "delins": "100,40", "dot": ".,200",
    }  # fmt: skip
    back = by_id(load(written.path))
    assert {key: back[key]["svlen"] for key in STATED if STATED[key]} == {key: value for key, value in STATED.items() if value}


def test_write_vcf_zarr_writes_the_stated_lengths(tmp_path: Path) -> None:
    """`variant_SVLEN` on `alt_alleles`, as `variant_CN` is: the source's lengths, never END restated."""
    loaded = sv_loaded(tmp_path)
    calls = loaded.calls.collect()
    assert calls["svlen"].drop_nulls().len() > 0
    written = write_vcf_zarr(loaded, tmp_path / "out.vcz")
    assert "variant_SVLEN" in written.arrays
    width = calls["alts"].list.len().max()
    meta = json.loads((written.path / "variant_SVLEN" / ".zarray").read_text())
    assert meta["shape"] == [calls.height, width] and meta["fill_value"] == -2
    back = pb.scan_vcf_zarr(str(written.path), use_zero_based=False, info_fields=["SVLEN"]).collect()
    assert back["SVLEN"].to_list() == [stored_ints(value, width) for value in calls["svlen"].to_list()]


def test_normalize_splits_svlen_with_its_alt_and_rejoin_joins_it(tmp_path: Path) -> None:
    """Only a frame built or edited elsewhere holds a length on a sequence ALT (the loader keeps none
    there); split and joined, each ALT's length goes with it, and an ALT with none is null."""
    path = tmp_path / "split.vcf"
    path.write_text("\n".join([*REJOIN_HEADER, "1\t100\t.\tA\tG\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T\tGT\t1/0",
                               "1\t100\t.\tA\tT\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T\tGT\t0/1"]) + "\n")  # fmt: skip
    parent = load(path)
    edited = parent.model_copy(
        update={"calls": parent.calls.with_columns(pl.when(pl.col("alts").list.first() == "T").then(pl.lit([7], dtype=CALLS["svlen"])).alias("svlen"))}
    )
    joined = rejoin_split(edited).calls.collect()
    assert joined.select("alts", "svlen").rows() == [(["G", "T"], [None, 7])]
    assert rejoin_split(parent).calls.collect()["svlen"].to_list() == [None]


def test_normalize_keeps_each_split_rows_own_length(tmp_path: Path, store: ReferenceStore) -> None:  # noqa: F811
    r = base("1", 3000)
    g, t = [b for b in "ACGT" if b != r][:2]
    path = v45(tmp_path, "multi", [record(3000, "multi", f"{g},{t}", ".", gt="1/2")])
    loaded = resolve_ref(load(path), store)
    edited = loaded.model_copy(update={"calls": loaded.calls.with_columns(pl.lit([5, None], dtype=CALLS["svlen"]).alias("svlen"))})
    split = normalize(edited, store)
    assert {row["alts"][0]: row["svlen"] for row in split.calls.collect().iter_rows(named=True)} == {g: [5], t: None}


# --- concordance -------------------------------------------------------------------------------


def size_rows(tmp_path: Path, store: ReferenceStore, a: list[str], b: list[str]) -> tuple[pl.DataFrame, tuple[str, ...]]:  # noqa: F811
    result = concordance(facet(tmp_path, "a", a, store), facet(tmp_path, "b", b, store))
    return result.sites.collect().filter(pl.col("variant_class") == "sv"), result.warnings


@pytest.mark.parametrize(("a_len", "b_len"), [(250, 240), (250, 176), (250, 175), (250, 100)])
def test_insertions_are_sized_by_their_stated_lengths(tmp_path: Path, store: ReferenceStore, a_len: int, b_len: int) -> None:  # noqa: F811
    """truvari's `sizesim`, `min / max`, against `pctsize` 0.7: two `<INS>` stating their lengths meet
    only where those are similar enough, and the pair carries the similarity."""
    rows, warnings = size_rows(tmp_path, store, [sv_record(5000, "<INS>", SVLEN=str(a_len))], [sv_record(5000, "<INS>", SVLEN=str(b_len))])
    similarity = min(a_len, b_len) / max(a_len, b_len)
    if similarity >= 0.7:
        assert rows["key"].to_list() == ["extent"]
        assert rows["size_similarity"].to_list() == [pytest.approx(similarity)]
    else:
        assert rows["key"].is_null().all() and sorted(rows["agreement"].to_list()) == ["only_a", "only_b"], rows
    assert not any("without a size" in w for w in warnings), warnings


def test_an_insertion_without_a_stated_length_meets_unsized(tmp_path: Path, store: ReferenceStore) -> None:  # noqa: F811
    """Where either side states no length, the pair meets by type and distance only, counted."""
    rows, warnings = size_rows(tmp_path, store, [sv_record(5000, "<INS>", SVLEN="250")], [sv_record(5000, "<INS>")])
    assert rows["key"].to_list() == ["extent"] and rows["size_similarity"].is_null().all()
    assert any(w.startswith("1 SV pairs met without a size") for w in warnings), warnings


def test_a_stated_length_sizes_a_deletion_before_its_extent(tmp_path: Path, store: ReferenceStore) -> None:  # noqa: F811
    """truvari reads SVLEN first and falls back to the extent: a `<DEL>` whose SVLEN (150) disagrees
    with its END (an extent of 300) is sized 150 against another caller's 300-base extent, too far apart
    for `pctsize` 0.7, where the two extents alone would agree."""
    a = sv_record(1000, "<DEL>", 1300, SVLEN="-150")
    b = sv_record(1000, "<DEL>", 1300)
    rows, _ = size_rows(tmp_path / "stated", store, [a], [b])
    assert 150 / 300 < 0.7 and rows["key"].is_null().all(), rows
    agreeing, _ = size_rows(tmp_path / "agreeing", store, [sv_record(1000, "<DEL>", 1300, SVLEN="-300")], [b])
    assert agreeing["key"].to_list() == ["extent"] and agreeing["size_similarity"].to_list() == [1.0]


def test_the_pick_prefers_the_insertion_nearer_in_size(tmp_path: Path, store: ReferenceStore) -> None:  # noqa: F811
    """truvari's `--pick single` scores a pair by its size similarity: of two `<INS>` equally far from
    a's, the one nearer in size is taken, though the other comes first in row order."""
    a = [sv_record(5000, "<INS>", SVLEN="250")]
    b = [sv_record(4950, "<INS>", SVLEN="180"), sv_record(5050, "<INS>", SVLEN="250")]
    assert 180 / 250 >= 0.7, "both pass the size threshold"
    rows, _ = size_rows(tmp_path, store, a, b)
    met = rows.filter(pl.col("key") == "extent")
    assert met["b_pos"].to_list() == [5050] and met["size_similarity"].to_list() == [1.0]


CN_FORMAT = '##FORMAT=<ID=CN,Number=1,Type=Float,Description="Copy number">'


def v45_facet(tmp_path: Path, name: str, records: list[str], store: ReferenceStore) -> Loaded:  # noqa: F811
    path = tmp_path / f"{name}.vcf"
    path.write_text(v45_text(records, (CN_FORMAT,)))
    return resolve_ref(load(path), store)


def with_cn(line: str, cn: str) -> str:
    """`line` (from `record`) with FORMAT CN beside GT."""
    fields = line.split("\t")
    return "\t".join([*fields[:8], "GT:CN", f"{fields[9]}:{cn}"])


SIBLING_CASES = {
    # `dot`: the <DEL> states no length beside its <DUP>'s 200; END (6200) is the <DUP>'s end, not the <DEL>'s.
    "dot": (record(6000, "a", "<DEL>,<DUP>", "END=6200;SVLEN=.,200", gt="1/2"), "<DEL>", 6200, None),
    # One length-type ALT beside an <INS>: the extent is the <DEL>'s own.
    "one_length_type": (record(5000, "a", "<DEL>,<INS>", "END=5100;SVLEN=.,40", gt="1/2"), "<DEL>", 5100, 1.0),
    # Copy-number alleles alone share the segment (VCF 4.5).
    "copy_number": (record(7000, "a", "<CN0>,<CN3>", "END=7200", gt="1/2"), "<CN0>", 7200, 1.0),
    # <DEL> and <DUP> beside FORMAT CN share it too (VCF 4.5).
    "format_cn": (with_cn(record(8000, "a", "<DEL>,<DUP>", "END=8200", gt="1/2"), "2"), "<DEL>", 8200, 1.0),
}


@pytest.mark.parametrize("case", sorted(SIBLING_CASES))
def test_an_allele_stating_no_length_is_sized_by_the_extent_only_where_it_is_its_own(tmp_path: Path, store: ReferenceStore, case: str) -> None:  # noqa: F811
    """`end_pos` is the record's largest end, so `end_pos - pos` sizes an allele that states no SVLEN
    only where that extent is its own, by `write_vcf`'s rule for writing SVLEN from END (one length-type
    ALT; copy-number alleles alone; `<DEL>`/`<DUP>`/`<CNV>` beside FORMAT CN). `dot`'s `<DEL>` was sized
    200, its `<DUP>`'s length: it now meets unsized, counted, as an `<INS>` without SVLEN does. The rule
    reads the record whole; `normalize` leaves a symbolic multi-ALT record as written, so it reads the
    same after `normalize`."""
    a_record, alt, end, similarity = SIBLING_CASES[case]
    pos = int(a_record.split("\t")[1])
    a = v45_facet(tmp_path, "a", [a_record], store)
    b = v45_facet(tmp_path, "b", [record(pos, "b", alt, f"END={end}")], store)
    for name, side in (("as loaded", a), ("normalized", normalize(a, store))):
        result = concordance(side, b)
        met = result.sites.collect().filter((pl.col("key") == "extent") & (pl.col("alt") == alt))
        assert met["b_alt"].to_list() == [alt], (name, met)
        assert met["size_similarity"].to_list() == [similarity], name
        unsized = any(w.startswith("1 SV pairs met without a size") for w in result.warnings)
        assert unsized is (similarity is None), (name, result.warnings)


# --- liftover ----------------------------------------------------------------------------------


def lifted_lengths(tmp_path: Path, setup) -> tuple[dict, dict, tuple[str, ...]]:  # noqa: F811
    """Symbolic SVs with SVLEN on the construction `test_liftover` draws (block A: source 101..400 at -50;
    401..410 deleted; block B: 411..600 at -60; 701..800 reversed onto target 2)."""
    store, _, _, chain = setup
    header = [*SV_HEADER[:-1], '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">', SV_HEADER[-1]]

    def line(name: str, pos: int, alt: str, info: str) -> str:
        return f"1\t{pos}\t{name}\t{s1(pos)}\t{alt}\t50\tPASS\t{info}\tGT\t0/1"

    lines = [
        line("del_plus", 201, "<DEL>", "END=230;SVLEN=-29"),
        line("disagree_plus", 202, "<DEL>", "END=231;SVLEN=-20"),
        # Across the 10 deleted bases: 190 against 200, inside SV_LENGTH_TOLERANCE, so the length changes.
        line("dup_across_gap", 211, "<DUP:TANDEM>", "END=411;SVLEN=200"),
        line("dupins_across_gap", 212, "<DUP>,<INS>", "END=412;SVLEN=200,33"),
        line("ins_plus", 300, "<INS>", "SVLEN=55"),
        line("del_minus", 720, "<DEL>", "END=760;SVLEN=-40"),
        line("ins_minus", 750, "<INS>", "SVLEN=70"),
    ]
    vcf = tmp_path / "svlen.vcf"
    vcf.write_text("\n".join([*header, *sorted(lines, key=lambda text: int(text.split("\t")[1]))]) + "\n")
    resolved = resolve_ref(load(vcf), store)
    lifted = liftover(resolved, chain, store)
    return by_case(resolved.calls.collect()), by_case(lifted.loaded.calls.collect()), lifted.loaded.warnings


def test_a_lifted_svs_stated_length_carries_where_its_extent_kept_its_length(tmp_path: Path, setup) -> None:  # noqa: F811
    """SCHEMA.md "Lifting symbolic SVs": an `<INS>`'s length (inserted bases) carries on either strand;
    a deletion's or duplication's (reference bases) carries where the lift kept the extent's length and
    is withheld where it changed inside the tolerance, never recomputed from the lifted `end_pos`."""
    source, lifted, warnings = lifted_lengths(tmp_path, setup)
    assert set(lifted) == set(source), "every case lifts"
    strands = {case: row["chrom"] != "1" for case, row in lifted.items()}
    assert strands["del_minus"] and strands["ins_minus"] and not strands["del_plus"], "both strands are exercised"
    withheld = 0
    for case, row in lifted.items():
        parent = source[case]
        kept_length = row["end_pos"] - row["pos"] == parent["end_pos"] - parent["pos"]
        if not kept_length:
            change = abs((row["end_pos"] - row["pos"]) - (parent["end_pos"] - parent["pos"]))
            assert 0 < change <= SV_LENGTH_TOLERANCE * (parent["end_pos"] - parent["pos"]), case
        want = parent["svlen"] if kept_length else [v if re.match(r"^<INS", alt) else None for alt, v in zip(parent["alts"], parent["svlen"], strict=True)]
        want = want if want and any(v is not None for v in want) else None
        withheld += want != parent["svlen"]
        assert row["svlen"] == want, case
    # The cases above are what they claim: each kind of outcome occurs.
    assert lifted["dup_across_gap"]["svlen"] is None and lifted["dupins_across_gap"]["svlen"] == [None, 33]
    assert lifted["disagree_plus"]["svlen"] == [20] and lifted["ins_minus"]["svlen"] == [70] and lifted["del_minus"]["svlen"] == [40]
    assert any(w.startswith(f"{withheld} lifted row(s): svlen withheld") for w in warnings), warnings


# --- opt-in: the PGP-HMS SV uploads ----------------------------------------------------------------


def test_sv_uploads_on_pgp_hms_keep_their_stated_lengths(tmp_path: Path, pgp_participants: Path) -> None:
    """Opt-in, aggregates only: every `.sv.` VCF upload on disk (Manta's GenerateSVCandidates, Veritas;
    hu416394's Manta file sits inside a zip and is not globbed here).
    Each held length is one an allele VCF 4.5 defines SVLEN for; a one-ALT length-type row whose END
    states the same extent holds that length; and a `write_vcf` round trip gives every held length back.
    Skips without the PGP-HMS tree (`JUST_VCF_SAMPLES_DIR`)."""
    files = sorted(pgp_participants.glob("*/upload-*/*.sv.vcf.gz"))
    if not files:
        pytest.skip("no .sv. VCF upload under the PGP-HMS tree")
    held = 0
    for index, path in enumerate(files):
        loaded = load(path)
        calls = loaded.calls.collect()
        lengths = calls.select(pl.col("alts"), pl.col("svlen")).filter(pl.col("svlen").is_not_null()).explode("alts", "svlen")
        assert lengths.filter(pl.col("svlen").is_not_null())["alts"].str.contains(r"^<(DEL|DUP|INV|CNV|CN\d+|INS)(:[^>]*)?>$").all(), path.name
        one_alt = calls.filter((pl.col("alts").list.len() == 1) & pl.col("svlen").is_not_null() & ~pl.col("alts").list.first().str.starts_with("<INS"))
        disagree = one_alt.filter(pl.col("svlen").list.first().cast(pl.Int64) != pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64)).height
        stated = next((int(w.split(" ", 1)[0]) for w in loaded.warnings if "whose INFO END disagrees with POS + |SVLEN|" in w), 0)
        assert disagree <= stated, path.name
        held += calls["svlen"].drop_nulls().len()
        written = write_vcf(loaded, tmp_path / f"{index}.vcf.gz", resolved_only=True)
        back = load(written.path).calls.collect()
        key = ["chrom", "pos", "alts"]
        # Rows VCF cannot hold are left out (`resolved_only`); every written row with a length keeps it.
        joined = calls.filter(pl.col("svlen").is_not_null()).select(*key, "svlen").join(back.select(*key, pl.col("svlen").alias("back")), on=key, how="inner")
        assert joined.filter(pl.col("back") != pl.col("svlen")).height == 0 and joined["back"].null_count() == 0, path.name
        assert joined.height == calls.filter(pl.col("svlen").is_not_null()).height, path.name
    assert held > 0, "at least one upload states SVLEN on a symbolic allele"
