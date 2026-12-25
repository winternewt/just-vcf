"""`calls.extra` (keep_fields, RM310, RM312, RM313) through the derived steps: a step that keeps rows one
to one passes it as it is; one that splits, joins or swaps alleles carries a list its declaration says
runs per ALT (Number A) or per allele (R) value by value, lets a fixed count stand as a scalar does, and
withholds any other list (G, `.`) there, counted, except that `liftover`'s swap reorders a FORMAT G list
by the genotype permutation it implies. Every step passes the declarations on, and the writers write
`extra` back under them; the store refuses it (tests/test_keep_fields.py)."""

import gzip
import json
from pathlib import Path

import polars as pl
import polars_bio as pb
import pytest

from just_vcf import ReferenceStore, liftover, load, mint_vrs_ids, normalize, rejoin_split, resolve_ref, write_vcf, write_vcf_zarr
from just_vcf.concordance import concordance
from just_vcf.consensus import consensus
from just_vcf.loading import Loaded
from just_vcf.person import Person
from just_vcf.schema import CALLS, EXTRA, ExtraDeclaration
from test_consensus import SEQ as CONSENSUS_SEQ
from test_consensus import TRIANGLE, snv
from test_consensus import write_vcf as consensus_vcf
from test_keep_fields import as_stored, dimension_sizes, stored
from test_liftover import HEADER as LIFT_HEADER
from test_liftover import MULTI_ALT_1, MULTI_BASE, MULTI_SWAP_POS, SOURCE, SWAP_BASE, SWAP_POS, TARGET, chain_text, other, s1
from test_liftover import write_fasta as write_lift_fasta
from test_normalize import HEADER as NORMALIZE_HEADER
from test_normalize import at
from test_normalize import write_fasta as write_normalize_fasta

KEPT_META = [
    '##INFO=<ID=XDP,Number=1,Type=Integer,Description="Site depth, kept">',
    '##INFO=<ID=XAF,Number=A,Type=Float,Description="Per-ALT fraction, kept">',
    '##INFO=<ID=XRR,Number=R,Type=Integer,Description="Per-allele count, kept">',
    '##INFO=<ID=XP,Number=2,Type=Integer,Description="A pair, kept">',
    '##INFO=<ID=XU,Number=.,Type=String,Description="Any number of tags, kept">',
    '##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Joint depth, kept">',
    '##FORMAT=<ID=XGL,Number=G,Type=Float,Description="Per-genotype score, kept">',
]
KEEP = ["format.JDP", "format.XGL", "info.XAF", "info.XDP", "info.XP", "info.XRR", "info.XU"]
WITHHELD = {"format.XGL", "info.XU"}
"""The kept lists a step that moves alleles cannot carry: one over the genotypes, one of no fixed length."""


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
        f"1\t50\t.\t{a}\t{other(a)}\t50\tPASS\tXDP=14;XAF=0.25;XRR=3,4;XU=x\tGT:JDP:XGL\t0/1:21:-0.1,-0.2,-0.3",
        f"1\t120\t.\t{b}\t{other(b)},{next(x for x in 'ACGT' if x not in (b, other(b)))}\t50\tPASS\t"
        "XDP=30;XAF=0.1,0.2;XRR=5,6,7;XP=1,2;XU=a,b,c\tGT:JDP:XGL\t1/2:40:-1,-2,-3,-4,-5,-6",
        f"2\t30\t.\t{at('2', 30, 3)}\t{at('2', 30)}\t50\tPASS\tXDP=9;XRR=8,.\tGT\t1/1",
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
    # The declarations describe fields, not a facet: each step passes its parent's on.
    assert [d.name for d in loaded.extra_declarations] == KEEP
    assert resolved.extra_declarations == minted.extra_declarations == loaded.extra_declarations


def parent_values(loaded: Loaded, pos: int) -> tuple[list[str], dict]:
    row = loaded.calls.filter(pl.col("pos") == pos).select("alts", EXTRA).collect().row(0, named=True)
    return row["alts"], row[EXTRA]


def test_normalize_carries_per_allele_lists_with_their_alt_and_withholds_the_rest(tmp_path: Path, store: ReferenceStore) -> None:
    loaded = load(normalize_input(tmp_path), keep_fields=KEEP)
    normalized = normalize(resolve_ref(loaded, store), store)
    assert normalized.extra_declarations == loaded.extra_declarations
    alts, parent = parent_values(loaded, 120)
    rows = normalized.calls.filter(pl.col("pos") == 120).select("alts", "split_signal", EXTRA).collect()
    assert rows.height == len(alts) == 2 and set(rows["split_signal"]) == {"marker"}
    for row in rows.iter_rows(named=True):
        k = alts.index(row["alts"][0]) + 1
        assert row[EXTRA]["info.XAF"] == pytest.approx([parent["info.XAF"][k - 1]])
        assert row[EXTRA]["info.XRR"] == [parent["info.XRR"][0], parent["info.XRR"][k]]
        # A fixed count and the scalars are the site's and the sample's: they stand on each row.
        assert row[EXTRA]["info.XP"] == parent["info.XP"]
        assert {name: row[EXTRA][name] for name in ("format.JDP", "info.XDP")} == {name: parent[name] for name in ("format.JDP", "info.XDP")}
        assert all(row[EXTRA][name] is None for name in WITHHELD)
    # A row no split touched keeps every field, its lists over the genotypes and of any length included.
    assert extra_rows(normalized.calls.filter(pl.col("pos") == 50)) == extra_rows(loaded.calls.filter(pl.col("pos") == 50))
    assert normalized.calls.filter(pl.col("chrom") == "2").select(EXTRA).collect()[EXTRA].to_list() == [
        loaded.calls.filter(pl.col("chrom") == "2").select(EXTRA).collect()[EXTRA][0]
    ]
    held = sum(any(parent[name] is not None for name in WITHHELD) for _ in alts)
    assert any(w.startswith(f"{held} row(s) had kept list field(s) in extra (keep_fields) withheld: a split row holds one ALT") for w in normalized.warnings), normalized.warnings


def test_normalize_drops_duplicates_on_the_schema_s_columns_and_withholds_a_kept_value_they_disagree_on(
    tmp_path: Path, store: ReferenceStore
) -> None:
    """Two records that state the same call are one row whatever `keep_fields` asks for: the derived facet's
    rows do not depend on it. Where the duplicates disagree on a kept value (two site depths, two lists,
    a pair one states and the other does not) it is withheld on the row kept, counted; a value they agree
    on stays."""
    a = at("1", 50)
    records = [
        f"1\t50\t.\t{a}\t{other(a)}\t50\tPASS\tXDP=14;XAF=0.25;XP=1,2;XU=s\tGT:JDP\t0/1:21",
        f"1\t50\t.\t{a}\t{other(a)}\t50\tPASS\tXDP=15;XAF=0.3;XU=s\tGT:JDP\t0/1:21",
        f"1\t120\t.\t{at('1', 120)}\t{other(at('1', 120))}\t50\tPASS\tXDP=30\tGT:JDP\t0/1:9",
    ]
    path = tmp_path / "dup.vcf"
    path.write_text("\n".join([*with_kept(NORMALIZE_HEADER), *records]) + "\n")
    kept, plain = load(path, keep_fields=KEEP), load(path)
    parent = extra_of_rows(kept.calls.filter(pl.col("pos") == 50))
    assert len(parent) == 2 and len({row["info.XDP"] for row in parent}) == 2
    with_keep, without = normalize(resolve_ref(kept, store), store), normalize(resolve_ref(plain, store), store)
    assert with_keep.facets.collect()["facet_id"].item() == without.facets.collect()["facet_id"].item()
    assert with_keep.calls.drop(EXTRA).collect().equals(without.calls.collect())
    (row,) = extra_of_rows(with_keep.calls.filter(pl.col("pos") == 50))
    agreed = {name for name in KEEP if len({repr(r[name]) for r in parent}) == 1}
    assert set(KEEP) - agreed == {"info.XDP", "info.XAF", "info.XP"} and "info.XU" in agreed
    assert all(row[name] is None for name in set(KEEP) - agreed)
    assert {name: row[name] for name in agreed} == {name: parent[0][name] for name in agreed}
    assert "1 row(s) kept of duplicates that disagree on kept value(s) in extra (keep_fields): those values withheld" in with_keep.warnings, with_keep.warnings
    assert extra_of_rows(with_keep.calls.filter(pl.col("pos") == 120)) == extra_of_rows(kept.calls.filter(pl.col("pos") == 120))


def extra_of_rows(frame: pl.LazyFrame) -> list[dict]:
    return frame.select(EXTRA).collect()[EXTRA].to_list()


def test_normalize_withholds_a_per_allele_list_that_does_not_hold_its_count(tmp_path: Path, store: ReferenceStore) -> None:
    b = at("1", 120)
    alts = [other(b), next(x for x in "ACGT" if x not in (b, other(b)))]
    record = f"1\t120\t.\t{b}\t{','.join(alts)}\t50\tPASS\tXDP=30;XAF=0.1;XRR=5,6,7\tGT:JDP\t1/2:40"
    path = tmp_path / "short.vcf"
    path.write_text("\n".join([*with_kept(NORMALIZE_HEADER), record]) + "\n")
    loaded = load(path, keep_fields=KEEP)
    _, parent = parent_values(loaded, 120)
    assert len(parent["info.XAF"]) != len(alts)
    normalized = normalize(resolve_ref(loaded, store), store)
    rows = normalized.calls.select("alts", EXTRA).collect()
    assert rows.height == 2
    assert [row[EXTRA]["info.XAF"] for row in rows.iter_rows(named=True)] == [None, None]
    assert sorted(row[EXTRA]["info.XRR"][1] for row in rows.iter_rows(named=True)) == parent["info.XRR"][1:]
    assert any(w.startswith("2 row(s) had kept per-allele list field(s) in extra (keep_fields) withheld: a split row") for w in normalized.warnings)


def test_without_declarations_every_list_is_withheld_and_the_cache_keeps_the_two_apart(tmp_path: Path, store: ReferenceStore) -> None:
    """A frame whose fields have no declaration (built by hand, or one that lost them) has lists nothing
    can tell the shape of: withheld on a split row, as before RM312. The same input with and without the
    declarations gives each its own result, never the other's spill."""
    resolved = resolve_ref(load(normalize_input(tmp_path), keep_fields=KEEP), store)
    bare = resolved.model_copy(update={"extra_declarations": ()})
    without, with_them = normalize(bare, store), normalize(resolved, store)
    split = without.calls.filter(pl.col("pos") == 120).select(EXTRA).collect()[EXTRA].to_list()
    lists = [name for name, dtype in resolved.calls.collect_schema()[EXTRA].to_schema().items() if isinstance(dtype, pl.List)]
    assert all(row[name] is None for row in split for name in lists)
    assert all(row["info.XAF"] is not None for row in with_them.calls.filter(pl.col("pos") == 120).select(EXTRA).collect()[EXTRA].to_list())
    # And once more without: the spill the run with declarations wrote is not this one's.
    assert normalize(bare, store).calls.collect().equals(without.calls.collect())


def test_rejoin_joins_per_allele_lists_keeps_agreeing_values_and_withholds_the_rest(tmp_path: Path) -> None:
    header = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=249250621>",
        '##INFO=<ID=OLD_MULTIALLELIC,Number=1,Type=String,Description="Original chr:pos:ref:alt encoding">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        *KEPT_META,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    records = [
        "1\t100\t.\tA\tT\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T;XDP=14;XAF=0.5;XRR=10,4;XP=1,2;XU=t\tGT:JDP\t0/1:20",
        "1\t100\t.\tA\tG\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T;XDP=14;XAF=0.3;XRR=10,3;XP=1,2;XU=g\tGT:JDP\t1/0:20",
        "1\t200\t.\tC\tG\t50\tPASS\tOLD_MULTIALLELIC=1:200:C/G/T;XDP=8;XRR=8,1\tGT:JDP\t1/0:5",
        "1\t200\t.\tC\tT\t50\tPASS\tOLD_MULTIALLELIC=1:200:C/G/T;XDP=9;XRR=9,2\tGT:JDP\t0/1:5",
        "1\t300\t.\tG\tA\t50\tPASS\tXDP=7;XAF=0.9\tGT:JDP\t0/1:3",
    ]
    path = tmp_path / "split.vcf"
    path.write_text("\n".join([*header, *records]) + "\n")
    loaded = load(path, keep_fields=KEEP)
    rejoined = rejoin_split(loaded)
    assert rejoined.extra_declarations == loaded.extra_declarations
    source: dict[int, dict[str, dict]] = {}
    for row in loaded.calls.collect().iter_rows(named=True):
        source.setdefault(row["pos"], {})[row["alts"][0]] = row[EXTRA]
    rows = {row["pos"]: row for row in rejoined.calls.collect().iter_rows(named=True)}
    joined = rows[100]
    assert joined["alts"] == sorted(source[100])
    by_alt = source[100]
    assert joined[EXTRA]["info.XAF"] == pytest.approx([by_alt[alt]["info.XAF"][0] for alt in joined["alts"]])
    assert joined[EXTRA]["info.XRR"] == [by_alt["G"]["info.XRR"][0], *[by_alt[alt]["info.XRR"][1] for alt in joined["alts"]]]
    assert joined[EXTRA]["info.XP"] == by_alt["G"]["info.XP"] and joined[EXTRA]["info.XDP"] == 14 and joined[EXTRA]["format.JDP"] == 20
    assert joined[EXTRA]["info.XU"] is None
    # Site 200: the rows state two REF values for XRR and two site depths: both withheld, counted.
    assert rows[200]["alts"] == ["G", "T"] and rows[200][EXTRA]["info.XRR"] is None and rows[200][EXTRA]["info.XDP"] is None
    assert rows[200][EXTRA]["format.JDP"] == 5
    # A row no join touched keeps everything, its lists included.
    assert rows[300][EXTRA]["info.XAF"] == pytest.approx([0.9]) and rows[300][EXTRA]["info.XDP"] == 7
    assert any(w.startswith("1 row(s) had kept list field(s) in extra (keep_fields) withheld: a re-joined site") for w in rejoined.warnings), rejoined.warnings
    assert any(w.startswith("1 re-joined site(s) had kept per-allele list(s) in extra (keep_fields) withheld") for w in rejoined.warnings)
    assert "1 re-joined site(s) had kept value(s) in extra (keep_fields) withheld: its rows disagree on them" in rejoined.warnings


def test_normalize_then_rejoin_gives_back_a_per_allele_list_with_a_missing_value(tmp_path: Path, store: ReferenceStore) -> None:
    """`normalize` nulls a split row's per-allele list where its values are all missing (`AF=0.5,.` gives
    the second ALT's row none); `rejoin_split` reads that row as missing for its ALT, never as a reason
    to lose the other ALT's value."""
    b = at("1", 120)
    alts = [other(b), next(x for x in "ACGT" if x not in (b, other(b)))]
    record = f"1\t120\t.\t{b}\t{','.join(alts)}\t50\tPASS\tXAF=0.5,.;XRR=.,6,.\tGT\t1/2"
    path = tmp_path / "missing.vcf"
    path.write_text("\n".join([*with_kept(NORMALIZE_HEADER), record]) + "\n")
    loaded = load(path, keep_fields=KEEP)
    _, parent = parent_values(loaded, 120)
    assert parent["info.XAF"][1] is None and parent["info.XRR"][0] is None
    normalized = normalize(resolve_ref(loaded, store), store)
    assert normalized.calls.select(pl.len()).collect().item() == 2
    rejoined = rejoin_split(normalized)
    row = rejoined.calls.select("alts", EXTRA).collect().row(0, named=True)
    assert sorted(row["alts"]) == sorted(alts)
    assert row[EXTRA]["info.XAF"] == pytest.approx([parent["info.XAF"][alts.index(alt)] for alt in row["alts"]], nan_ok=True)
    assert row[EXTRA]["info.XRR"] == [parent["info.XRR"][0], *[parent["info.XRR"][alts.index(alt) + 1] for alt in row["alts"]]]
    assert not any("per-allele list(s) in extra (keep_fields) withheld" in w for w in rejoined.warnings), rejoined.warnings


def lift_input(tmp_path: Path) -> tuple[Loaded, Path, ReferenceStore]:
    """A plain SNV, a swapped SNV and a swapped multi-allelic site, resolved, with the chain and the store."""
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    records = sorted(
        [
            f"1\t201\tplus_snv\t{s1(201)}\t{other(s1(201))}\t50\tPASS\tXDP=11;XAF=0.4;XRR=1,2;XP=3,4;XU=u\tGT:JDP\t0/1:12",
            f"1\t{SWAP_POS}\tswap\t{s1(SWAP_POS)}\t{SWAP_BASE}\t50\tPASS\tXDP=22;XAF=0.6;XRR=5,6;XP=7,8;XU=v\tGT:JDP\t0/1:23",
            f"1\t{MULTI_SWAP_POS}\tmulti_swap\t{s1(MULTI_SWAP_POS)}\t{MULTI_ALT_1},{MULTI_BASE}\t50\tPASS\t"
            "XDP=33;XAF=0.1,0.2;XRR=9,10,11;XU=w\tGT:JDP\t1/2:34",
        ],
        key=lambda line: int(line.split("\t")[1]),
    )
    path = tmp_path / "source.vcf"
    path.write_text("\n".join([*with_kept(LIFT_HEADER), *records]) + "\n")
    resolved = resolve_ref(load(path, keep_fields=KEEP), store)
    return resolved, chain, store


def test_liftover_reorders_per_allele_lists_on_a_swapped_row(tmp_path: Path) -> None:
    resolved, chain, store = lift_input(tmp_path)
    lifted = liftover(resolved, chain, store)
    assert lifted.loaded.extra_declarations == resolved.extra_declarations
    source = {row["ids"][0]: row for row in resolved.calls.collect().iter_rows(named=True)}
    calls = {row["ids"][0]: row for row in lifted.loaded.calls.collect().iter_rows(named=True)}
    report = {row["ids"][0]: row["lift_swapped"] for row in lifted.report.collect().iter_rows(named=True)}
    assert report == {"plus_snv": False, "swap": True, "multi_swap": True}
    assert calls["plus_snv"][EXTRA] == source["plus_snv"][EXTRA]
    dropped = 0
    for case in ("swap", "multi_swap"):
        before, after = source[case][EXTRA], calls[case][EXTRA]
        # The ALT the target reads as REF: its index among the source's ALTs (a plus-strand block).
        k = source[case]["alts"].index(calls[case]["ref"]) + 1
        xrr = list(before["info.XRR"])
        xrr[0], xrr[k] = xrr[k], xrr[0]
        assert after["info.XRR"] == xrr
        xaf = list(before["info.XAF"])
        dropped += xaf[k - 1] is not None
        xaf[k - 1] = None
        assert after["info.XAF"] == (pytest.approx(xaf) if any(v is not None for v in xaf) else None)
        assert after["info.XU"] is None and after["info.XP"] == before["info.XP"] and after["info.XDP"] == before["info.XDP"]
    assert any(w.startswith("2 row(s) had kept list field(s) in extra (keep_fields) withheld: a swapped row") for w in lifted.loaded.warnings)
    assert any(w.startswith(f"{dropped} swapped row(s) had a kept per-ALT list in extra") for w in lifted.loaded.warnings), lifted.loaded.warnings


def test_liftover_without_declarations_withholds_every_list_and_the_cache_keeps_the_two_apart(tmp_path: Path) -> None:
    resolved, chain, store = lift_input(tmp_path)
    bare = resolved.model_copy(update={"extra_declarations": ()})
    without = liftover(bare, chain, store)
    with_them = liftover(resolved, chain, store)

    def swapped(lifted) -> list[dict]:
        return lifted.loaded.calls.filter(pl.col("ids").list.first().is_in(["swap", "multi_swap"])).select(EXTRA).collect()[EXTRA].to_list()

    assert all(row["info.XRR"] is None and row["info.XP"] is None for row in swapped(without))
    assert all(row["info.XRR"] is not None for row in swapped(with_them))
    assert liftover(bare, chain, store).loaded.calls.collect().equals(without.loaded.calls.collect())


GENOTYPE_META = [
    '##FORMAT=<ID=XGI,Number=G,Type=Integer,Description="Per-genotype count, kept">',
    '##INFO=<ID=XIG,Number=G,Type=Integer,Description="Per-genotype site value, kept">',
]
GENOTYPE_KEEP = ["format.XGI", "info.XIG"]
THIRD = next(b for b in "ACGT" if b not in (s1(MULTI_SWAP_POS), MULTI_ALT_1, MULTI_BASE))


def genotypes(alleles: int, ploidy: int) -> list[tuple[int, ...]]:
    """VCF's genotype order for a Number=G list, written out as the spec gives it (VCF 4.3 §1.6.2): haploid
    `a`; diploid `j/k` for k, then j <= k; triploid by the spec's nested loops, a3, then a2 <= a3, then
    a1 <= a2."""
    if ploidy == 1:
        return [(a,) for a in range(alleles)]
    if ploidy == 2:
        return [(j, k) for k in range(alleles) for j in range(k + 1)]
    assert ploidy == 3
    return [(a1, a2, a3) for a3 in range(alleles) for a2 in range(a3 + 1) for a1 in range(a2 + 1)]


def vcf_genotype_index(genotype: tuple[int, ...], alleles: int) -> int:
    """A genotype's index in a Number=G list: haploid `a` at `a`, diploid `j/k` (j <= k) at
    `k(k+1)/2 + j` (the spec's closed form), and any other ploidy at its place in `genotypes`."""
    if len(genotype) == 1:
        return genotype[0]
    if len(genotype) == 2:
        j, k = sorted(genotype)
        return k * (k + 1) // 2 + j
    return genotypes(alleles, len(genotype)).index(tuple(sorted(genotype)))


def lift_genotype_lists(tmp_path: Path, alts: list[str], pos: int, gt: str, values: list[int]):
    """One swapped call carrying `values` in a FORMAT and an INFO Number=G list, beside a plain SNV no
    swap touches, loaded, resolved and lifted."""
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    listed = ",".join(str(v) for v in values)
    records = [
        f"1\t201\tplain\t{s1(201)}\t{other(s1(201))}\t50\tPASS\tXIG=7,8,9\tGT:XGI\t0/1:4,5,6",
        f"1\t{pos}\tswapped\t{s1(pos)}\t{','.join(alts)}\t50\tPASS\tXIG={listed}\tGT:XGI\t{gt}:{listed}",
    ]
    path = tmp_path / "genotype_lists.vcf"
    path.write_text("\n".join([*LIFT_HEADER[:-1], *GENOTYPE_META, LIFT_HEADER[-1], *records]) + "\n")
    resolved = resolve_ref(load(path, keep_fields=GENOTYPE_KEEP), store)
    lifted = liftover(resolved, chain, store)
    source = {row["ids"][0]: row for row in resolved.calls.collect().iter_rows(named=True)}
    calls = {row["ids"][0]: row for row in lifted.loaded.calls.collect().iter_rows(named=True)}
    return source, calls, lifted.loaded.warnings


@pytest.mark.parametrize(
    ("alts", "pos", "gt"),
    [
        ([SWAP_BASE], SWAP_POS, "0/1"),
        ([SWAP_BASE], SWAP_POS, "1"),
        ([MULTI_ALT_1, MULTI_BASE], MULTI_SWAP_POS, "1/2"),
        ([MULTI_BASE, MULTI_ALT_1], MULTI_SWAP_POS, "0/2"),
        ([MULTI_ALT_1, MULTI_BASE, THIRD], MULTI_SWAP_POS, "2/3"),
        ([MULTI_ALT_1, MULTI_BASE, THIRD], MULTI_SWAP_POS, "./."),
        ([MULTI_ALT_1, MULTI_BASE], MULTI_SWAP_POS, "1"),
        ([MULTI_BASE, MULTI_ALT_1, THIRD], MULTI_SWAP_POS, "3"),
        ([MULTI_ALT_1, MULTI_BASE], MULTI_SWAP_POS, "0/1/2"),
    ],
    ids=[
        "biallelic-diploid", "biallelic-haploid", "two-alts-second", "two-alts-first", "three-alts", "three-alts-no-call",
        "two-alts-haploid", "three-alts-haploid", "two-alts-triploid",
    ],
)
def test_liftover_reorders_a_format_genotype_list_by_the_swaps_genotype_permutation(tmp_path: Path, alts: list[str], pos: int, gt: str) -> None:
    """RM313: a FORMAT Number=G list on a swapped call follows its genotypes. REF and ALT `k` change
    places, so genotype `g` becomes the genotype its alleles name with 0 and `k` exchanged, at the
    ploidy the call's GT shows; the expected order is built here from the spec's closed forms and loops."""
    ploidy = len(gt.split("/"))
    count = len(genotypes(len(alts) + 1, ploidy))
    values = [10 * (i + 1) for i in range(count)]
    source, calls, warnings = lift_genotype_lists(tmp_path, alts, pos, gt, values)
    before, after = source["swapped"], calls["swapped"]
    k = before["alts"].index(after["ref"]) + 1
    assert before[EXTRA]["format.XGI"] == values
    expected = [None] * count
    for genotype in genotypes(len(alts) + 1, ploidy):
        renamed = tuple(k if a == 0 else 0 if a == k else a for a in genotype)
        expected[vcf_genotype_index(renamed, len(alts) + 1)] = values[vcf_genotype_index(genotype, len(alts) + 1)]
    assert after[EXTRA]["format.XGI"] == expected
    # The called genotype keeps its value: the old index of the old GT holds what the new index of the new GT holds.
    if all(g is not None for g in before["gt"]):
        n = len(alts) + 1
        assert after[EXTRA]["format.XGI"][vcf_genotype_index(tuple(after["gt"]), n)] == values[vcf_genotype_index(tuple(before["gt"]), n)]
    # An INFO list over the genotypes is the site's, and no one call's GT tells its ploidy: withheld.
    assert after[EXTRA]["info.XIG"] is None
    assert any(w.startswith("1 row(s) had kept list field(s) in extra (keep_fields) withheld: a swapped row") for w in warnings), warnings
    # A row no swap touched keeps both lists as written.
    assert calls["plain"][EXTRA] == source["plain"][EXTRA]
    assert not any("per-allele list field(s) in extra (keep_fields) withheld" in w for w in warnings)


@pytest.mark.parametrize(
    ("gt", "count", "reason"),
    [
        ("0/1", 2, "1 row(s) had kept per-allele list field(s) in extra (keep_fields) withheld: a swapped row"),
        ("1", 3, "1 row(s) had kept per-allele list field(s) in extra (keep_fields) withheld: a swapped row"),
        (".", 2, "1 swapped or added row(s) had a kept per-genotype list in extra (keep_fields, FORMAT Number=G) withheld"),
    ],
    ids=["diploid-holding-haploid-count", "haploid-holding-diploid-count", "no-ploidy"],
)
def test_liftover_withholds_a_genotype_list_it_cannot_place(tmp_path: Path, gt: str, count: int, reason: str) -> None:
    """A G list whose length is not the genotype count at the call's ploidy, or on a call whose GT shows
    no ploidy (`.` reads as no genotype), is withheld on the swapped row, counted by its reason."""
    values = [10 * (i + 1) for i in range(count)]
    source, calls, warnings = lift_genotype_lists(tmp_path, [SWAP_BASE], SWAP_POS, gt, values)
    assert source["swapped"][EXTRA]["format.XGI"] == values
    assert calls["swapped"][EXTRA]["format.XGI"] is None
    assert any(w.startswith(reason) for w in warnings), warnings
    assert calls["plain"][EXTRA] == source["plain"][EXTRA]


def lift_store(tmp_path: Path) -> tuple[ReferenceStore, Path]:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    return store, chain


MINUS_POS = 751
"""A source position on contig 1 that the chain lifts onto a minus-strand block of target contig 2."""


def test_a_normalized_vcf_row_lifts_as_the_same_row_written_plainly(tmp_path: Path) -> None:
    """Audit 20: `normalize` clears `source_ref` on every row it moves, and `liftover` read a row with no
    `source_ref` as an array row, deriving its ALTs again from the genotype: a no-call lost its ALT, a
    hom-ref call on a minus strand lost its ALT, and a swapped row's kept lists stayed on the wrong
    alleles, unwarned. A VCF facet's rows are never array rows: a trimmed row lifts exactly as the
    trimmed record written plainly does."""
    store, chain = lift_store(tmp_path)
    cases = {
        # id: (pos, ALT base, GT, kept values)
        "swap_het": (SWAP_POS, SWAP_BASE, "0/1", "XRR=5,6;XAF=0.5;XU=a", "-1,-2,-3"),
        "swap_no_call": (MULTI_SWAP_POS, MULTI_BASE, "./.", "XRR=1,2;XAF=0.25", "-4,-5,-6"),
        "minus_hom_ref": (MINUS_POS, other(s1(MINUS_POS)), "0/0", "XRR=3,4;XAF=0.75", "-7,-8,-9"),
    }

    def written(name: str, trimmed: bool) -> Path:
        rows = []
        for case, (pos, alt, gt, info, xgl) in sorted(cases.items(), key=lambda item: item[1][0]):
            ref, alt = (s1(pos, 2), alt + s1(pos + 1)) if trimmed else (s1(pos), alt)
            rows.append(f"1\t{pos}\t{case}\t{ref}\t{alt}\t50\tPASS\t{info}\tGT:XGL\t{gt}:{xgl}")
        path = tmp_path / name
        path.write_text("\n".join([*with_kept(LIFT_HEADER), *rows]) + "\n")
        return path

    normalized = normalize(resolve_ref(load(written("padded.vcf", True), keep_fields=KEEP), store), store)
    assert normalized.calls.filter(pl.col("source_ref").is_not_null()).collect().height == 0
    plain = resolve_ref(load(written("plain.vcf", False), keep_fields=KEEP), store)
    columns = ["chrom", "pos", "ref", "alts", "gt", "gt_alleles", EXTRA]
    got = by_id(liftover(normalized, chain, store).loaded.calls.select("ids", *columns).collect())
    want = by_id(liftover(plain, chain, store).loaded.calls.select("ids", *columns).collect())
    assert set(got) == set(want) == set(cases)
    assert got == want
    # And the construction holds: the two swaps swapped, the minus row did not, every ALT kept.
    assert got["swap_het"][EXTRA]["info.XRR"] == [6, 5] and got["swap_no_call"]["alts"] == [s1(MULTI_SWAP_POS)]
    assert got["minus_hom_ref"]["alts"] and got["minus_hom_ref"]["gt"] == [0, 0]


def by_id(frame: pl.DataFrame) -> dict[str, dict]:
    return {row["ids"][0]: {k: v for k, v in row.items() if k != "ids"} for row in frame.iter_rows(named=True)}


def test_an_array_rows_kept_lists_are_withheld_where_its_alts_are_derived_again(tmp_path: Path) -> None:
    """An array row's ALTs are derived again from its genotype on a swap or a minus strand (`resolve_ref`'s
    rule), sorted, so no declaration maps a list onto them: every kept list is withheld there, counted,
    and a scalar and a fixed count (`Number=2`) stand. No load gives an array facet `extra` (keep_fields reads VCFs only), so the field
    is put on a resolved 23andMe-style facet by hand."""
    store, chain = lift_store(tmp_path)
    path = tmp_path / "genome.txt"
    genotypes_by_pos = {201: s1(201) + other(s1(201)), SWAP_POS: s1(SWAP_POS) + SWAP_BASE, MINUS_POS: s1(MINUS_POS) + other(s1(MINUS_POS))}
    path.write_text(
        "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018\n"
        "# We are using reference human assembly build 37 (also known as Annotation Release 104).\n"
        "# rsid\tchromosome\tposition\tgenotype\n" + "".join(f"rs{p}\t1\t{p}\t{gt}\n" for p, gt in sorted(genotypes_by_pos.items()))
    )
    resolved = resolve_ref(load(path), store)
    declarations = (
        ExtraDeclaration(name="format.XGI", number="G", type="Integer", description="Per-genotype count"),
        ExtraDeclaration(name="info.XDP", number="1", type="Integer", description="Site depth"),
        ExtraDeclaration(name="info.XP", number="2", type="Integer", description="A pair"),
        ExtraDeclaration(name="info.XRR", number="R", type="Integer", description="Per-allele count"),
    )
    extra = pl.struct(
        pl.lit([1, 2, 3], dtype=pl.List(pl.Int32)).alias("format.XGI"),
        pl.col("pos").cast(pl.Int32).alias("info.XDP"),
        pl.lit([6, 7], dtype=pl.List(pl.Int32)).alias("info.XP"),
        pl.lit([4, 5], dtype=pl.List(pl.Int32)).alias("info.XRR"),
    ).alias(EXTRA)
    kept = resolved.model_copy(update={"calls": resolved.calls.with_columns(extra), "extra_declarations": declarations})
    lifted = liftover(kept, chain, store)
    rows = {row["ids"][0]: row for row in lifted.loaded.calls.collect().iter_rows(named=True)}
    report = {row["ids"][0]: row for row in lifted.report.collect().iter_rows(named=True)}
    moved = {rsid for rsid, row in report.items() if row["lift_swapped"] or row["lift_strand"] == "-"}
    assert moved == {f"rs{SWAP_POS}", f"rs{MINUS_POS}"}
    for rsid, row in rows.items():
        values = row[EXTRA]
        # A scalar and a fixed count are the site's, not an allele's: they stand on every row.
        assert (values["info.XDP"], values["info.XP"]) == (int(rsid[2:]), [6, 7])
        assert (values["format.XGI"], values["info.XRR"]) == ((None, None) if rsid in moved else ([1, 2, 3], [4, 5]))
    assert any(w.startswith("2 row(s) had kept list field(s) in extra (keep_fields) withheld: an array row's ALTs") for w in lifted.loaded.warnings), lifted.loaded.warnings


def written_back(loaded: Loaded, path: Path) -> Loaded:
    """`loaded` written as a VCF and loaded again with the same kept keys."""
    write_vcf(loaded, path, compress=False)
    return load(path, keep_fields=[d.name for d in loaded.extra_declarations])


def test_the_writers_write_extra_back_under_its_declarations_through_every_step(tmp_path: Path, store: ReferenceStore) -> None:
    """load → resolve_ref → mint_vrs_ids → normalize → write_vcf → load: every kept field reads back as
    the derived facet holds it, split rows included, under the source's own declaration lines."""
    loaded = load(normalize_input(tmp_path), keep_fields=KEEP)
    normalized = normalize(mint_vrs_ids(resolve_ref(loaded, store), store), store)
    assert normalized.extra_declarations == loaded.extra_declarations
    again = written_back(normalized, tmp_path / "out.vcf")
    assert again.extra_declarations == normalized.extra_declarations
    assert again.calls.collect_schema()[EXTRA] == normalized.calls.collect_schema()[EXTRA]
    assert extra_rows(again.calls) == extra_rows(normalized.calls)
    text = (tmp_path / "out.vcf").read_text()
    assert all(line in text.splitlines() for line in KEPT_META)
    assert not any("not written" in w for w in write_vcf(normalized, tmp_path / "again.vcf").warnings)

    zarr = write_vcf_zarr(normalized, tmp_path / "out.vcz")
    calls = normalized.calls.collect()
    held = {name for name in KEEP if calls[EXTRA].struct.field(name).is_not_null().any()}
    named = {name: f"{'call' if name.startswith('format.') else 'variant'}_{name.split('.', 1)[1]}" for name in held}
    assert set(named.values()) <= set(zarr.arrays) and any(name.startswith("format.") for name in held)
    sizes = dimension_sizes(zarr.path)
    assert sizes["alleles"] == calls["alts"].list.len().max() + 1
    declared = {d.name: d for d in normalized.extra_declarations}
    # Element by element from the bytes, INFO and FORMAT alike: a value in another place, or padding where
    # a value is missing, fails here (a reader dropping the sentinels first would see neither).
    for name in sorted(held):
        attrs = json.loads((zarr.path / named[name] / ".zattrs").read_text())
        assert attrs["description"] == declared[name].description
        dtype = json.loads((zarr.path / named[name] / ".zarray").read_text())["dtype"]
        width = sizes[attrs["_ARRAY_DIMENSIONS"][-1]] if isinstance(declared[name].dtype, pl.List) else None
        want = [as_stored(value, dtype, width) for value in calls[EXTRA].struct.field(name).to_list()]
        assert stored(zarr.path, named[name]) == want, name
    # polars-bio, an independent reader, reads the store.
    back = pb.scan_vcf_zarr(str(zarr.path), use_zero_based=False, info_fields=[n.split(".", 1)[1] for n in held if n.startswith("info.")]).collect()
    assert back.height == calls.height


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
