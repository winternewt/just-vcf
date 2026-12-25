"""RM270 D: `rejoin_split` puts a pre-split VCF's rows back into one site each."""

import random
from pathlib import Path

import polars as pl

from just_vcf import cis_phased_blocks, load, rejoin_split
from just_vcf.rejoin import RELATION
from just_vcf.schema import CALLS

HEADER = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=249250621>",
    "##contig=<ID=2,length=243199373>",
    '##INFO=<ID=OLD_MULTIALLELIC,Number=1,Type=String,Description="Original chr:pos:ref:alt encoding">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

# One person's multi-allelic sites, as a caller writes them, and as `bcftools norm -m-` splits them:
# one row per ALT, GT slots kept, the other ALT written as 0.
UNSPLIT = [
    "1\t100\trs1\tA\tG,T\t50\tPASS\t.\tGT\t1/2",
    "1\t200\t.\tC\tG,T\t50\tPASS\t.\tGT\t1/1",
    "1\t300\t.\tA\tG,C,T\t50\tPASS\t.\tGT\t0/2",
    "1\t400\t.\tAT\tA,GT\t50\tPASS\t.\tGT\t1/2",
    "1\t500\t.\tA\tG,T\t50\tPASS\t.\tGT\t0|1",
    "2\t600\t.\tG\tA\t50\tPASS\t.\tGT\t0/1",
]
SPLIT = [
    "1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t1/0",
    "1\t100\trs1\tA\tT\t50\tPASS\t.\tGT\t0/1",
    "1\t200\t.\tC\tG\t50\tPASS\t.\tGT\t1/1",
    "1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t0/0",
    "1\t300\t.\tA\tG\t50\tPASS\t.\tGT\t0/0",
    "1\t300\t.\tA\tC\t50\tPASS\t.\tGT\t0/1",
    "1\t300\t.\tA\tT\t50\tPASS\t.\tGT\t0/0",
    "1\t400\t.\tAT\tA\t50\tPASS\t.\tGT\t1/0",
    "1\t400\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",  # trimmed: AT>GT written as A>G
    "1\t500\t.\tA\tG\t50\tPASS\t.\tGT\t0|1",
    "1\t500\t.\tA\tT\t50\tPASS\t.\tGT\t0|0",
    "2\t600\t.\tG\tA\t50\tPASS\t.\tGT\t0/1",
]


def write(tmp_path: Path, records: list[str], name: str) -> Path:
    path = tmp_path / name
    path.write_text("\n".join([*HEADER, *records]) + "\n")
    return path


def site_view(calls: pl.DataFrame) -> list[tuple]:
    return [
        (row["chrom"], row["pos"], row["source_ref"], frozenset(row["alts"]), tuple(row["gt_alleles"]))
        for row in calls.iter_rows(named=True)
    ]


def test_rejoined_split_file_reads_as_the_unsplit_one(tmp_path: Path) -> None:
    unsplit = load(write(tmp_path, UNSPLIT, "unsplit.vcf")).calls.collect()
    split = load(write(tmp_path, SPLIT, "split.vcf"))
    rejoined = rejoin_split(split)
    calls = rejoined.calls.collect()
    assert calls.schema == CALLS
    # ALT order is not recoverable from split rows, so alts compare as sets; gt_alleles exactly.
    assert site_view(calls) == site_view(unsplit)
    assert calls.filter(pl.col("pos") == 100)["ids"].to_list() == [["rs1"]]
    # The joined ALTs are sorted by allele, whatever order the rows came in (here the A>G row sorts first).
    assert calls.filter(pl.col("pos") == 400)["alts"].to_list() == [["A", "GT"]]
    assert calls["split_signal"].null_count() == calls.height
    joined = calls.filter(pl.col("pos").is_in([100, 200, 300, 400, 500]))
    assert joined["gl"].null_count() == joined["ad"].null_count() == joined["source_gt"].null_count() == joined.height
    assert calls.filter(pl.col("pos") == 500)["phased"].to_list() == [[True, True]]
    assert any(w.startswith("5 split site(s) re-joined from 11 row(s)") for w in rejoined.warnings)


def test_the_parent_is_untouched_and_the_facet_is_derived(tmp_path: Path) -> None:
    split = load(write(tmp_path, SPLIT, "split.vcf"))
    before = split.calls.collect()
    rejoined = rejoin_split(split)
    parent, derived = split.facets.collect().row(0, named=True), rejoined.facets.collect().row(0, named=True)
    assert derived["derived_from"] == parent["facet_id"] and derived["relation"] == RELATION
    assert derived["facet_id"] != parent["facet_id"]
    assert set(rejoined.calls.collect()["facet_id"]) == {derived["facet_id"]}
    assert split.calls.collect().equals(before)
    assert rejoin_split(split).facets.collect().equals(rejoined.facets.collect()), "deterministic id"


def test_a_file_with_nothing_flagged_passes_through(tmp_path: Path) -> None:
    loaded = load(write(tmp_path, UNSPLIT, "unsplit.vcf"))
    rejoined = rejoin_split(loaded)
    assert rejoined.calls.collect().drop("facet_id").equals(loaded.calls.collect().drop("facet_id"))
    assert rejoined.warnings == loaded.warnings


def test_row_order_does_not_change_the_result(tmp_path: Path) -> None:
    expected = rejoin_split(load(write(tmp_path, SPLIT, "split.vcf"))).calls.collect().drop("facet_id")
    for seed in range(5):
        shuffled = SPLIT[:]
        random.Random(seed).shuffle(shuffled)
        got = rejoin_split(load(write(tmp_path, shuffled, f"shuffled{seed}.vcf"))).calls.collect().drop("facet_id")
        assert got.equals(expected), seed


def test_groups_that_cannot_be_read_as_one_site_stay_as_written(tmp_path: Path) -> None:
    tag = "OLD_MULTIALLELIC=1:{}:A/G/T"
    records = [
        f"1\t100\t.\tA\tG\t50\tPASS\t{tag.format(100)}\tGT\t0/1",  # two ALTs claim slot 1
        f"1\t100\t.\tA\tT\t50\tPASS\t{tag.format(100)}\tGT\t0/1",
        f"1\t200\t.\tA\tG\t50\tPASS\t{tag.format(200)}\tGT\t1",  # haploid beside diploid
        f"1\t200\t.\tA\tT\t50\tPASS\t{tag.format(200)}\tGT\t0/1",
        f"1\t300\t.\tA\tG\t50\tPASS\t{tag.format(300)}\tGT\t1/.",  # vt writes the other ALT as .
        f"1\t300\t.\tA\tT\t50\tPASS\t{tag.format(300)}\tGT\t./1",
        f"1\t400\t.\tA\tG\t50\tPASS\t{tag.format(400)}\tGT\t0/1",  # one allele reached from two rows
        f"1\t400\t.\tAT\tGT\t50\tPASS\t{tag.format(400)}\tGT\t0/1",
        f"1\t500\t.\tA\tG\t40\tq10\t{tag.format(500)}\tGT\t1/0",  # filters disagree: union; QUAL: null
        f"1\t500\t.\tA\tT\t50\tPASS\t{tag.format(500)}\tGT\t0/1",
        f"1\t600\t.\tA\tG\t50\tPASS\t{tag.format(600)}\tGT\t1/.",  # a slot no row called stays null
        f"1\t600\t.\tA\tT\t50\tPASS\t{tag.format(600)}\tGT\t./.",
        f"1\t700\t.\tA\tG\t50\tPASS\t{tag.format(700)}\tGT\t0/2",  # an index past the row's one ALT
        f"1\t700\t.\tA\tT\t50\tPASS\t{tag.format(700)}\tGT\t0/0",
        f"1\t800\t.\tAT\tA\t50\tPASS\t{tag.format(800)}\tGT\t1/0",  # REFs that are not prefixes
        f"1\t800\t.\tAG\tA\t50\tPASS\t{tag.format(800)}\tGT\t0/1",
        f"1\t900\t.\tA\t<DEL>\t50\tPASS\t{tag.format(900)}\tGT\t1/0",  # symbolic
        f"1\t900\t.\tA\tT\t50\tPASS\t{tag.format(900)}\tGT\t0/1",
    ]
    rejoined = rejoin_split(load(write(tmp_path, records, "edge.vcf")))
    calls = rejoined.calls.collect()
    by_pos = {pos: group for (pos,), group in calls.group_by(["pos"])}
    assert by_pos[100].height == 2 and set(by_pos[100]["split_signal"]) == {"marker"}
    assert by_pos[200].height == 2 and set(by_pos[200]["split_signal"]) == {"marker"}
    assert by_pos[300]["gt_alleles"].to_list() == [["G", "T"]]
    assert by_pos[400]["alts"].to_list() == [["GT"]] and by_pos[400]["gt_alleles"].to_list() == [["AT", "GT"]]
    assert by_pos[500]["filters"].to_list() == [["q10"]] and by_pos[500]["qual"].to_list() == [None]
    assert by_pos[600]["gt_alleles"].to_list() == [["G", None]]
    for pos in (100, 200, 700, 800, 900):
        assert by_pos[pos].height == 2 and set(by_pos[pos]["split_signal"]) == {"marker"}, pos
    assert set(rejoined.warnings) >= {
        "1 split site(s) left as written: two ALTs in one genotype slot",
        "1 split site(s) left as written: rows of different ploidy",
        "1 split site(s) left as written: a genotype index past the row's ALTs",
        "1 split site(s) left as written: REFs that are not prefixes of one another",
        "1 split site(s) left as written: a symbolic allele",
    }


def test_a_row_without_a_genotype_stays_as_written(tmp_path: Path) -> None:
    header = HEADER[:-1] + ['##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">', HEADER[-1]]
    records = [
        "1\t100\t.\tA\tG\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T\tGT\t1/0",
        "1\t100\t.\tA\tT\t50\tPASS\tOLD_MULTIALLELIC=1:100:A/G/T\tDP\t7",
    ]
    path = tmp_path / "nogt.vcf"
    path.write_text("\n".join([*header, *records]) + "\n")
    rejoined = rejoin_split(load(path))
    assert rejoined.calls.collect().height == 2
    assert "1 split site(s) left as written: a row has no genotype" in rejoined.warnings


SV_HEADER = HEADER[:-1] + [
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS">',
    '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END">',
    '##INFO=<ID=CN,Number=A,Type=Integer,Description="Copy number per ALT">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    HEADER[-1],
]


def test_the_sv_columns_survive_the_join(tmp_path: Path) -> None:
    """Equal `sv_type` and `copy_number` are kept; per-ALT intervals and copy numbers follow `alts`."""
    records = [
        # Written T before G: the joined alts sort G first, and the per-ALT values move with them.
        "1\t100\t.\tA\tT\t50\tPASS\tSVTYPE=DUP;CIPOS=-5,5;CIEND=-6,6;CN=4\tGT:CN\t0/1:3",
        "1\t100\t.\tA\tG\t50\tPASS\tSVTYPE=DUP;CIPOS=-1,1;CIEND=-2,2;CN=2\tGT:CN\t1/0:3",
        # Disagreeing sv_type and copy_number, and one row without intervals.
        "1\t200\t.\tC\tG\t50\tPASS\tSVTYPE=DUP;CIPOS=-1,1;CN=2\tGT:CN\t1/0:3",
        "1\t200\t.\tC\tT\t50\tPASS\tSVTYPE=DEL;CN=1\tGT:CN\t0/1:2",
    ]
    path = tmp_path / "sv_split.vcf"
    path.write_text("\n".join([*SV_HEADER, *records]) + "\n")
    parent = load(path)
    written = {(r["pos"], r["alts"][0]): r for r in parent.calls.collect().iter_rows(named=True)}
    assert written[(100, "T")]["cipos"] == [-5, 5] and written[(100, "G")]["alt_copy_numbers"] == [2.0]
    calls = {r["pos"]: r for r in rejoin_split(parent).calls.collect().iter_rows(named=True)}
    first = calls[100]
    assert first["alts"] == ["G", "T"]
    assert first["sv_type"] == "DUP" and first["copy_number"] == 3.0
    for name in ("cipos", "ciend", "alt_copy_numbers"):
        assert first[name] == [*written[(100, "G")][name], *written[(100, "T")][name]], name
    second = calls[200]
    assert second["alts"] == ["G", "T"]
    assert second["sv_type"] is None and second["copy_number"] is None
    assert second["cipos"] is None and second["ciend"] is None
    assert second["alt_copy_numbers"] == [2.0, 1.0]


def test_haplotype_qualities_join_per_slot(tmp_path: Path) -> None:
    """HQ joins slot by slot, as GT does: a value copied to every row (bcftools) and a value kept on a
    row's own slot only (vt's `.`, `normalize`) read alike; two values for one slot leave that slot
    unknown; a slot the joined GT leaves uncalled has none."""
    header = HEADER[:-1] + ['##FORMAT=<ID=HQ,Number=2,Type=Integer,Description="Haplotype qualities">', HEADER[-1]]
    pairs = {
        100: ("1/0:51,40", "0/1:51,40"),  # bcftools: HQ copied whole
        200: ("1/.:51,.", "./1:.,40"),  # vt: each row scores its own slot
        300: ("1/0:51,40", "0/1:52,40"),  # the rows disagree on the first slot
        400: ("1/.:51,.", "./.:.,."),  # the second slot is called by no row
    }
    records = [
        f"1\t{pos}\t.\tA\t{alt}\t50\tPASS\tOLD_MULTIALLELIC=1:{pos}:A/G/T\tGT:HQ\t{call}"
        for pos, calls in pairs.items()
        for alt, call in zip("GT", calls)
    ]
    path = tmp_path / "hq_split.vcf"
    path.write_text("\n".join([*header, *records]) + "\n")
    parent = {(row["pos"], row["alts"][0]): row["hq"] for row in load(path).calls.collect().iter_rows(named=True)}
    # What the loader read per row, which the join starts from.
    assert parent[(200, "G")] == [51, None] and parent[(200, "T")] == [None, 40] and parent[(400, "T")] is None
    joined = {row["pos"]: row for row in rejoin_split(load(path)).calls.collect().iter_rows(named=True)}
    assert set(joined) == set(pairs) and all(row["split_signal"] is None for row in joined.values())
    assert joined[100]["hq"] == joined[200]["hq"] == [51, 40]
    assert joined[300]["hq"] == [None, 40]
    assert joined[400]["gt"] == [1, None] and joined[400]["hq"] == [51, None]


def test_rows_that_name_different_phase_sets_leave_the_joined_phase_withheld(tmp_path: Path) -> None:
    """A null `phase_sets` beside `phased` true and kind `ps` is the chromosome's implicit set, which neither row named:
    the joined row went into it, beside the calls that really are there. Unknown is `phased` null and no set."""
    header = [*HEADER[:-1], '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">', HEADER[-1]]
    records = {
        100: ("0|1:.", None),  # a call in the implicit set
        200: ("1|0:7", "0|1:7"),
        300: ("1|0:7", "0|1:8"),
        400: ("1|0:7", "0|1:."),
        500: ("1|0:7", "0/1:7"),  # the rows disagree on being phased at all
        600: ("1/0:.", "0/1:."),
    }
    lines = [
        f"1\t{pos}\t.\tA\t{alt}\t50\tPASS\t.\tGT:PS\t{sample}"
        for pos, samples in records.items() for alt, sample in zip("GT", samples) if sample is not None
    ]
    path = tmp_path / "sets.vcf"
    path.write_text("\n".join([*header, *lines]) + "\n")
    joined = rejoin_split(load(path))
    rows = {row["pos"]: (row["phased"], row["phase_sets"], row["phase_set_kinds"]) for row in joined.calls.collect().iter_rows(named=True)}
    assert joined.calls.collect().height == len(records), "every pair is joined"
    implicit = ([True, True], [None, None], ["ps", "ps"])
    withheld = ([None, None], None, None)
    assert rows == {
        100: implicit, 200: ([True, True], ["7", "7"], ["ps", "ps"]), 300: withheld, 400: withheld, 500: withheld, 600: ([False, False], None, None),
    }
    blocks = cis_phased_blocks(joined).collect()
    in_implicit = blocks.filter(pl.col("phase_set").is_null())["sites"].to_list()
    assert set(in_implicit) == {1}, "only the call that is in the implicit set is counted there"
