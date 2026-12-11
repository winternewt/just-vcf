"""`calls.extra` (keep_fields, RM310) through the derived steps: a step that keeps rows one to one
passes it as it is; one that splits, joins or swaps alleles withholds its list fields there, counted,
since without the header's declarations a list over the alleles cannot be told from any other list.
The writers leave it out and say so; the store refuses it (tests/test_keep_fields.py)."""

import gzip
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, liftover, load, mint_vrs_ids, normalize, rejoin_split, resolve_ref, write_vcf, write_vcf_zarr
from just_vcf.concordance import concordance
from just_vcf.consensus import consensus
from just_vcf.loading import Loaded
from just_vcf.person import Person
from just_vcf.schema import CALLS, EXTRA
from test_consensus import SEQ as CONSENSUS_SEQ
from test_consensus import TRIANGLE, snv
from test_consensus import write_vcf as consensus_vcf
from test_liftover import HEADER as LIFT_HEADER
from test_liftover import MULTI_ALT_1, MULTI_BASE, MULTI_SWAP_POS, SOURCE, SWAP_BASE, SWAP_POS, TARGET, chain_text, other, s1
from test_liftover import write_fasta as write_lift_fasta
from test_normalize import HEADER as NORMALIZE_HEADER
from test_normalize import at
from test_normalize import write_fasta as write_normalize_fasta

KEPT_META = [
    '##INFO=<ID=XDP,Number=1,Type=Integer,Description="Site depth, kept">',
    '##INFO=<ID=XAF,Number=A,Type=Float,Description="Per-ALT fraction, kept">',
    '##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Joint depth, kept">',
]
KEEP = ["format.JDP", "info.XAF", "info.XDP"]


def with_kept(header: list[str]) -> list[str]:
    return [*header[:-1], *KEPT_META, header[-1]]


def extra_rows(frame: pl.LazyFrame, key: tuple[str, ...] = ("chrom", "pos", "alts")) -> dict[tuple, dict]:
    rows = frame.select(*key, EXTRA).collect()
    return {tuple(tuple(v) if isinstance(v, list) else v for v in (row[k] for k in key)): row[EXTRA] for row in rows.iter_rows(named=True)}


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    s = ReferenceStore.open(tmp_path / "store")
    s.add_fasta(write_normalize_fasta(tmp_path / "ref.fa"))
    return s


def normalize_input(tmp_path: Path) -> Path:
    """A biallelic SNV, a multi-allelic SNV site normalize splits, and a deletion it leaves in place."""
    a, b = at("1", 50), at("1", 120)
    records = [
        f"1\t50\t.\t{a}\t{other(a)}\t50\tPASS\tXDP=14;XAF=0.25\tGT:JDP\t0/1:21",
        f"1\t120\t.\t{b}\t{other(b)},{next(x for x in 'ACGT' if x not in (b, other(b)))}\t50\tPASS\tXDP=30;XAF=0.1,0.2\tGT:JDP\t1/2:40",
        f"2\t30\t.\t{at('2', 30, 3)}\t{at('2', 30)}\t50\tPASS\tXDP=9\tGT\t1/1",
    ]
    path = tmp_path / "kept.vcf"
    path.write_text("\n".join([*with_kept(NORMALIZE_HEADER), *records]) + "\n")
    return path


def test_resolve_ref_and_mint_vrs_ids_pass_extra_row_for_row(tmp_path: Path, store: ReferenceStore) -> None:
    loaded = load(normalize_input(tmp_path), keep_fields=KEEP)
    resolved = resolve_ref(loaded, store)
    minted = mint_vrs_ids(resolved, store)
    source = extra_rows(loaded.calls)
    assert resolved.calls.collect_schema()[EXTRA] == loaded.calls.collect_schema()[EXTRA]
    assert extra_rows(resolved.calls) == source
    assert extra_rows(minted.calls) == source
    assert minted.calls.collect_schema().names() == [*CALLS.names(), EXTRA]


def test_normalize_withholds_lists_on_the_rows_it_splits_and_keeps_the_rest(tmp_path: Path, store: ReferenceStore) -> None:
    loaded = load(normalize_input(tmp_path), keep_fields=KEEP)
    normalized = normalize(resolve_ref(loaded, store), store)
    source = loaded.calls.select("pos", EXTRA).collect()
    by_pos = {row["pos"]: row[EXTRA] for row in source.iter_rows(named=True)}
    rows = normalized.calls.select("pos", "alts", "split_signal", EXTRA).collect()
    split = rows.filter(pl.col("pos") == 120)
    assert split.height == 2 and set(split["split_signal"]) == {"marker"}
    for row in split.iter_rows(named=True):
        # The site's own depth and the sample's joint depth stand on each row; the per-ALT list does not.
        assert row[EXTRA] == {**by_pos[120], "info.XAF": None}
    assert rows.filter(pl.col("pos") == 50)[EXTRA].to_list() == [by_pos[50]]
    # The deletion on contig 2 is its one row there, wherever left-alignment put it: one to one, kept whole.
    assert normalized.calls.filter(pl.col("chrom") == "2").select(EXTRA).collect()[EXTRA].to_list() == [by_pos[30]]
    assert any("2 row(s) had kept list field(s) in extra (keep_fields) withheld: a split row holds one ALT" in w for w in normalized.warnings), normalized.warnings


def test_rejoin_keeps_agreeing_scalars_and_withholds_lists(tmp_path: Path) -> None:
    header = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=249250621>",
        '##INFO=<ID=OLD_MULTIALLELIC,Number=1,Type=String,Description="Original chr:pos:ref:alt encoding">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        *KEPT_META,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    records = [
        "1\t100\t.\tA\tG\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T;XDP=14;XAF=0.3\tGT:JDP\t1/0:20",
        "1\t100\t.\tA\tT\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T;XDP=14;XAF=0.5\tGT:JDP\t0/1:20",
        "1\t200\t.\tC\tG\t50\tPASS\tOLD_MULTIALLELIC=1:200:C/G/T;XDP=8\tGT:JDP\t1/0:5",
        "1\t200\t.\tC\tT\t50\tPASS\tOLD_MULTIALLELIC=1:200:C/G/T;XDP=9\tGT:JDP\t0/1:5",
        "1\t300\t.\tG\tA\t50\tPASS\tXDP=7;XAF=0.9\tGT:JDP\t0/1:3",
    ]
    path = tmp_path / "split.vcf"
    path.write_text("\n".join([*header, *records]) + "\n")
    loaded = load(path, keep_fields=KEEP)
    rejoined = rejoin_split(loaded)
    rows = {row["pos"]: row for row in rejoined.calls.collect().iter_rows(named=True)}
    assert rows[100]["alts"] == ["G", "T"] and rows[100][EXTRA] == {"format.JDP": 20, "info.XAF": None, "info.XDP": 14}
    assert rows[200]["alts"] == ["G", "T"] and rows[200][EXTRA] == {"format.JDP": 5, "info.XAF": None, "info.XDP": None}
    # A row no join touched keeps everything, its list included.
    assert rows[300][EXTRA]["info.XAF"] == pytest.approx([0.9]) and rows[300][EXTRA]["info.XDP"] == 7
    assert any(w.startswith("1 row(s) had kept list field(s) in extra (keep_fields) withheld: a re-joined site") for w in rejoined.warnings), rejoined.warnings
    assert "1 re-joined site(s) had kept value(s) in extra (keep_fields) withheld: its rows disagree on them" in rejoined.warnings


def test_liftover_withholds_lists_on_a_swapped_row_only(tmp_path: Path) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    records = sorted(
        [
            f"1\t201\tplus_snv\t{s1(201)}\t{other(s1(201))}\t50\tPASS\tXDP=11;XAF=0.4\tGT:JDP\t0/1:12",
            f"1\t{SWAP_POS}\tswap\t{s1(SWAP_POS)}\t{SWAP_BASE}\t50\tPASS\tXDP=22;XAF=0.6\tGT:JDP\t0/1:23",
            f"1\t{MULTI_SWAP_POS}\tmulti_swap\t{s1(MULTI_SWAP_POS)}\t{MULTI_ALT_1},{MULTI_BASE}\t50\tPASS\tXDP=33;XAF=0.1,0.2\tGT:JDP\t1/2:34",
        ],
        key=lambda line: int(line.split("\t")[1]),
    )
    path = tmp_path / "source.vcf"
    path.write_text("\n".join([*with_kept(LIFT_HEADER), *records]) + "\n")
    resolved = resolve_ref(load(path, keep_fields=KEEP), store)
    lifted = liftover(resolved, chain, store)
    source = {row["ids"][0]: row[EXTRA] for row in resolved.calls.collect().iter_rows(named=True)}
    calls = {row["ids"][0]: row[EXTRA] for row in lifted.loaded.calls.collect().iter_rows(named=True)}
    report = {row["ids"][0]: row["lift_swapped"] for row in lifted.report.collect().iter_rows(named=True)}
    assert report == {"plus_snv": False, "swap": True, "multi_swap": True}
    assert calls["plus_snv"] == source["plus_snv"]
    for case in ("swap", "multi_swap"):
        assert calls[case] == {**source[case], "info.XAF": None}
    assert any(w.startswith("2 row(s) had kept list field(s) in extra (keep_fields) withheld: a swapped row") for w in lifted.loaded.warnings)


def test_the_writers_leave_extra_out_and_name_its_fields(tmp_path: Path, store: ReferenceStore) -> None:
    loaded = normalize(resolve_ref(load(normalize_input(tmp_path), keep_fields=KEEP), store), store)
    plain = normalize(resolve_ref(load(normalize_input(tmp_path)), store), store)
    written = write_vcf(loaded, tmp_path / "out.vcf.gz")
    expected = "3 kept field(s) in extra (keep_fields) not written: write_vcf has no declarations for them"
    assert any(w.startswith(expected) and w.endswith("format.JDP, info.XAF, info.XDP") for w in written.warnings), written.warnings
    # The file is the one the same rows without extra give.
    write_vcf(plain, tmp_path / "plain.vcf.gz")
    assert gzip.decompress((tmp_path / "out.vcf.gz").read_bytes()) == gzip.decompress((tmp_path / "plain.vcf.gz").read_bytes())
    zarr = write_vcf_zarr(loaded, tmp_path / "out.vcz")
    assert any(w.startswith("3 kept field(s) in extra (keep_fields) not written: write_vcf_zarr") for w in zarr.warnings), zarr.warnings


def test_a_two_facet_comparison_takes_one_side_with_extra_and_one_without(tmp_path: Path, store: ReferenceStore) -> None:
    path = normalize_input(tmp_path)
    kept, plain = resolve_ref(load(path, keep_fields=KEEP), store), resolve_ref(load(path), store)
    one_side = concordance(kept, plain).summary
    both_plain = concordance(resolve_ref(load(path), store), plain).summary
    assert one_side.equals(both_plain)


def test_a_person_reads_facets_of_several_extra_shapes_as_one(tmp_path: Path) -> None:
    """One keep_fields list over files that declare different keys, or a facet loaded without it, gives
    several shapes of extra: a person's calls hold them as one struct, null where a facet has none."""
    first = normalize_input(tmp_path)
    second = tmp_path / "second.vcf"
    second.write_text(first.read_text().replace("XDP=14", "XDP=15"))
    same = Person.of(
        load(first, subject="someone", keep_fields=KEEP), load(second, subject="someone", keep_fields=KEEP), check=None
    )
    assert sorted(same.calls.collect()[EXTRA].struct.field("info.XDP").to_list()) == [9, 9, 14, 15, 30, 30]
    assert not any("shapes of extra" in w for w in same.warnings)
    # The second file does not declare XDP: undeclared, it is text there, so the person's field is text.
    third = tmp_path / "third.vcf"
    third.write_text("\n".join(line for line in second.read_text().splitlines() if "ID=XDP" not in line) + "\n")
    plain = tmp_path / "plain.vcf"
    plain.write_text(first.read_text().replace("XDP=14", "XDP=16"))
    mixed = Person.of(
        load(first, subject="someone", keep_fields=KEEP),
        load(third, subject="someone", keep_fields=KEEP),
        load(plain, subject="someone"),
        check=None,
    )
    calls = mixed.calls.collect()
    assert calls.schema[EXTRA].to_schema()["info.XDP"] == pl.String
    by_facet = {facet: frame[EXTRA].to_list() for (facet,), frame in calls.group_by("facet_id")}
    ids = {name: load(path).facets.collect()["facet_id"].item() for name, path in (("first", first), ("third", third), ("plain", plain))}
    assert sorted(row["info.XDP"] for row in by_facet[ids["first"]]) == ["14", "30", "9"]
    assert [row["info.XDP"] for row in by_facet[ids["third"]]] == [None, None, None]
    assert by_facet[ids["plain"]] == [None, None, None]
    assert any("3 shapes of extra" in w for w in mixed.warnings), mixed.warnings


def test_consensus_takes_parents_with_and_without_extra_and_builds_its_own_rows(tmp_path: Path) -> None:
    """A consensus facet's rows are built from its parents' genotypes; `extra` is not among what it
    reads, so a parent loaded with keep_fields gives the consensus a plain parent gives."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in CONSENSUS_SEQ.items()))
    store = ReferenceStore.open(tmp_path / "cstore")
    store.add_fasta(fasta)

    def parents(keep: bool) -> list[Loaded]:
        out = []
        for name, caller, gt in zip(("x", "y", "z"), ("X", "Y", "Z"), ("0/1", "1/1", "1/1")):
            path = consensus_vcf(tmp_path / f"{name}.vcf", [snv("1", 100, gt)])
            loaded = resolve_ref(load(path, keep_fields=["info.XDP"] if keep and name == "x" else None), store)
            schema = loaded.facets.collect_schema()
            values = {"assembly_label": "GRCh38", "caller": caller, "caller_version": "1"}
            labelled = loaded.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in values.items()])
            out.append(loaded.model_copy(update={"facets": labelled}))
        return out

    with_extra = parents(True)
    assert EXTRA in with_extra[0].calls.collect_schema() and EXTRA not in with_extra[1].calls.collect_schema()
    kept, plain = consensus(with_extra, atlas=TRIANGLE), consensus(parents(False), atlas=TRIANGLE)
    assert kept.calls.collect_schema() == plain.calls.collect_schema()
    assert kept.calls.collect().equals(plain.calls.collect())
