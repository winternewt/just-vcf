"""The method-error atlas (RM279): synthetic VCF pairs on a small refget store, synthetic region sets.

Every expected count comes from the fixture's own case list, which states what each site is; rates
are checked against textbook Wilson intervals and against `concordance(..., region=)` run per class.
"""

import gzip
import hashlib
import importlib
import json
import random
from pathlib import Path

import polars as pl
import pytest
from typer.testing import CliRunner

from just_vcf import ReferenceStore, genotype_evidence, load, mint_vrs_ids, resolve_ref
import just_vcf.atlas as atlas_module
from just_vcf.atlas import (
    ALL,
    ALL_BANDS,
    ATLAS,
    CONTIG_GROUPS,
    COUNTING_RULES,
    COUNTS,
    GIAB_V36_FILES,
    RegionSet,
    confidence_band,
    contig_group,
    giab_stratifications,
    method_atlas,
    pair_counts,
    pool_counts,
    read_bed,
    wilson_bounds,
    wilson_interval,
)
from just_vcf.concordance import concordance
from just_vcf.loading import Loaded

RNG = random.Random(279)
SEQ = {"1": "".join(RNG.choice("ACGT") for _ in range(2000)), "2": "".join(RNG.choice("ACGT") for _ in range(1000))}


def base(chrom: str, pos: int, length: int = 1) -> str:
    return SEQ[chrom][pos - 1 : pos - 1 + length]


def other(b: str) -> str:
    return next(x for x in "ACGT" if x != b)


def write_vcf(path: Path, source: str, records: list[tuple]) -> Path:
    """`records` are `(chrom, pos, ref, alt, gt, filter, extra FORMAT fields)`."""
    keys = sorted({key for *_, extra in records for key in extra if key != "END"})
    meta = ["##fileformat=VCFv4.3", f"##source={source}", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items())]
    meta += [
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posteriors">',
    ]
    body = []
    for chrom, pos, ref, alt, gt, filt, extra in records:
        info = f"END={extra['END']}" if "END" in extra else "."
        fields = ["GT", *keys]
        values = [gt, *(extra.get(key, ".") for key in keys)]
        body.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\t{':'.join(fields)}\t{':'.join(values)}")
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in SEQ.items()))
    s = ReferenceStore.open(tmp_path / "store")
    s.add_fasta(fasta)
    return s


def facet(tmp_path: Path, name: str, source: str, records: list[tuple], store: ReferenceStore) -> Loaded:
    """A facet labelled GRCh38, the assembly the synthetic regions say they are on."""
    loaded = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", source, records)), store)
    label = pl.lit("GRCh38").cast(loaded.facets.collect_schema()["assembly_label"]).alias("assembly_label")
    return Loaded(facets=loaded.facets.with_columns(label), calls=loaded.calls, blocks=loaded.blocks)


# One site per case: (a's genotype or None for no row, b's, a's FILTER, what the site is).
# What it is: an Agreement value, or "not_carried" for a site neither genotype holds the allele in.
CASES = [
    ("0/1", "0/1", "PASS", "match"),
    ("1/1", "1/1", "PASS", "match"),
    ("0/1", "1/1", "PASS", "mismatch"),
    ("0/0", "0/1", "PASS", "mismatch"),  # carried by b only, both called
    ("1", "1/1", "PASS", "match"),  # haploid against the same homozygote: a match, its ploidy apart
    ("1/.", "1/1", "PASS", "uncalled"),
    ("0/1", None, "PASS", "only_a"),
    (None, "0/1", "PASS", "only_b"),
    ("0/1", "0/1", "LowQual", "match"),  # left out of carried_pass
    ("0/0", None, "PASS", "not_carried"),  # a stated allele no genotype holds: not a method's error
    ("./.", "./.", "PASS", "not_carried"),
    ("0/1", "1/1", "LowQual", "mismatch"),
    ("1", "0/1", "PASS", "mismatch"),  # haploid against a het: a disagreement, its ploidy apart too
]
POSITIONS = [40 + 60 * i for i in range(len(CASES))]
REGIONS = {
    "early": pl.DataFrame({"chrom": ["chr1"], "pos": [1], "end_pos": [POSITIONS[5]]}),
    "late": pl.DataFrame({"chrom": ["1", "1"], "pos": [POSITIONS[4], POSITIONS[8] + 1], "end_pos": [POSITIONS[7], 2000]}),
    "empty": pl.DataFrame({"chrom": ["2"], "pos": [1], "end_pos": [100]}),
}


def records(side: int) -> list[tuple]:
    rows = []
    for pos, case in zip(POSITIONS, CASES):
        gt = case[side]
        if gt is None:
            continue
        ref = base("1", pos)
        rows.append(("1", pos, ref, other(ref), gt, case[2] if side == 0 else "PASS", {}))
    return rows


@pytest.fixture
def pair(tmp_path: Path, store: ReferenceStore) -> tuple[Loaded, Loaded]:
    a = facet(tmp_path, "a", "freeBayes v1.3.6", records(0), store)
    b = facet(tmp_path, "b", "HaplotypeCaller", records(1), store)
    return a, b


def expected(label: str, scope: str) -> dict[str, int]:
    """Counts of each kind of site in region class `label`, read off `CASES`."""
    inside = []
    for pos, case in zip(POSITIONS, CASES):
        frame = REGIONS.get(label)
        held = label == ALL or any(c in ("1", "chr1") and s <= pos <= e for c, s, e in frame.iter_rows())
        if held and case[3] != "not_carried" and (scope == "carried" or case[2] == "PASS"):
            inside.append(case[3])
            if case[3] in ("match", "mismatch") and len(case[0].split("/")) != len(case[1].split("/")):
                inside.append("ploidy_differs")
    counted = [kind for kind in inside if kind != "ploidy_differs"]
    kinds = {kind: inside.count(kind) for kind in ("match", "mismatch", "ploidy_differs", "uncalled", "only_a", "only_b")}
    return kinds | {"alleles": len(counted)}


def test_counts_follow_the_cases_per_region_and_scope(pair: tuple[Loaded, Loaded]) -> None:
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    atlas = method_atlas([pair], regions)
    assert atlas.schema == ATLAS
    assert not {"chrom", "pos", "ref", "alt", "vrs_allele_id"} & set(atlas.columns)  # never a per-site row
    snv = atlas.filter(pl.col("variant_class") == "snv")
    assert set(snv["region_class"].to_list()) == {ALL, "early", "late", "empty"}
    for row in snv.iter_rows(named=True):
        want = expected(row["region_class"], row["scope"])
        assert {kind: row[kind] for kind in want} == want, (row["region_class"], row["scope"])
        assert row["discordant"] == want["mismatch"]
        assert row["called_both"] == want["match"] + want["mismatch"]
    # The other classes have no allele: their rates are unknown, never zero.
    others = atlas.filter(pl.col("variant_class") != "snv")
    assert others["alleles"].sum() == 0
    assert others["discordance_rate"].null_count() == others.height == others["one_sided_ci_high"].null_count()
    empty = snv.filter(pl.col("region_class") == "empty")
    assert empty["alleles"].to_list() == [0, 0] and empty["discordance_rate"].null_count() == 2


def test_the_methods_are_put_in_order_whichever_facet_comes_first(pair: tuple[Loaded, Loaded]) -> None:
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    a, b = pair
    forward = pair_counts(a, b, regions)
    backward = pair_counts(b, a, regions)
    assert forward.schema == COUNTS
    assert forward.equals(backward)
    # "GATK HaplotypeCaller" sorts before "freeBayes": a is GATK, so a freeBayes-only allele is only_b.
    row = forward.filter((pl.col("region_class") == ALL) & (pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    assert (row["a_caller"], row["b_caller"], row["b_caller_version"]) == ("GATK HaplotypeCaller", "freeBayes", "1.3.6")
    assert (row["only_a"], row["only_b"]) == (1, 1)
    cases_only_in_freebayes = sum(1 for case in CASES if case[1] is None and case[3] != "not_carried")
    assert row["only_b"] == cases_only_in_freebayes


def test_one_comparison_labelled_per_class_equals_concordance_cut_per_class(pair: tuple[Loaded, Loaded]) -> None:
    """Without an indel spelled at two positions, placing each allele of one comparison in its classes
    gives the counts `concordance(..., region=)` gives class by class."""
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    a, b = pair
    counts = pair_counts(a, b, regions).filter((pl.col("scope") == "carried") & (pl.col("variant_class") == "snv"))
    for label, frame in REGIONS.items():
        sites = concordance(a, b, region=frame).sites.collect()
        carried = sites.filter(pl.col("a_gt_alleles").list.contains(pl.col("alt")).fill_null(False) | pl.col("b_gt_alleles").list.contains(pl.col("alt")).fill_null(False))
        by_agreement = dict(carried.group_by(pl.col("agreement").cast(pl.String)).len().iter_rows())
        row = counts.filter(pl.col("region_class") == label).row(0, named=True)
        assert {kind: row[kind] for kind in by_agreement} == by_agreement
        assert row["alleles"] == carried.height


def test_counting_contig_by_contig_gives_the_same_counts(tmp_path: Path, store: ReferenceStore) -> None:
    def snv(chrom: str, pos: int, gt: str) -> tuple:
        ref = base(chrom, pos)
        return (chrom, pos, ref, other(ref), gt, "PASS", {})

    a = facet(tmp_path, "a", "freeBayes v1.3.6", [snv("1", 100, "0/1"), snv("1", 200, "1/1"), snv("2", 50, "0/1"), snv("2", 70, "0/1")], store)
    b = facet(tmp_path, "b", "HaplotypeCaller", [snv("1", 100, "0/1"), snv("1", 300, "0/1"), snv("2", 50, "1/1")], store)
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    whole = pair_counts(a, b, regions)
    chunked = pair_counts(a, b, regions, by_contig=True)
    assert chunked.equals(whole)
    rows = whole.filter((pl.col("region_class") == ALL) & (pl.col("variant_class") == "snv") & (pl.col("scope") == "carried"))
    # One row per contig: on 1 a match and two one-sided, on 2 a mismatch and one one-sided.
    per_chrom = {r["chrom"]: (r["alleles"], r["match"], r["mismatch"], r["only_a"] + r["only_b"]) for r in rows.iter_rows(named=True)}
    assert per_chrom == {"1": (3, 1, 0, 2), "2": (2, 0, 1, 1)}
    row = pool_counts([whole]).filter((pl.col("region_class") == ALL) & (pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    assert (row["alleles"], row["match"], row["mismatch"], row["only_a"] + row["only_b"], row["pairs"]) == (5, 1, 1, 3, 1)


def test_wilson_intervals_are_the_textbook_ones() -> None:
    # Newcombe (1998), Statistics in Medicine 17:857, table I, method 3 (the score interval without
    # continuity correction), to the four decimals printed there.
    table = {(81, 263): (0.2553, 0.3662), (15, 148): (0.0624, 0.1605), (0, 20): (0.0, 0.1611), (1, 29): (0.0061, 0.1718)}
    for (k, n), interval in table.items():
        assert wilson_interval(k, n) == pytest.approx(interval, abs=5e-5)
    # The interval is symmetric: k of n failures mirror k of n successes.
    low, high = wilson_interval(0, 20)
    assert wilson_interval(20, 20) == pytest.approx((1 - high, 1 - low))
    assert wilson_interval(0, 0) is None


def test_pooling_sums_counts_and_takes_rates_from_the_sums(pair: tuple[Loaded, Loaded]) -> None:
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    one = pair_counts(*pair, regions)
    pooled = pool_counts([one, one])
    single = pool_counts([one])
    assert pooled["pairs"].unique().to_list() == [2]
    assert pooled["alleles"].to_list() == [2 * n for n in single["alleles"].to_list()]
    row = pooled.filter((pl.col("region_class") == ALL) & (pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    assert row["discordance_rate"] == pytest.approx(row["discordant"] / row["called_both"])
    low, high = wilson_interval(row["discordant"], row["called_both"])
    assert (row["discordance_ci_low"], row["discordance_ci_high"]) == pytest.approx((low, high))
    low, high = wilson_interval(row["only_a"] + row["only_b"], row["alleles"])
    assert (row["one_sided_ci_low"], row["one_sided_ci_high"]) == pytest.approx((low, high))
    # Another method pair pools into its own rows.
    renamed = one.with_columns(pl.lit("DeepVariant").alias("b_caller"))
    assert pool_counts([one, renamed]).height == 2 * single.height
    assert pool_counts([]).schema == ATLAS


def test_p_same_is_pooled_per_basis(tmp_path: Path, store: ReferenceStore) -> None:
    def snv(pos: int, gt: str, **extra: str) -> tuple:
        ref = base("1", pos)
        return ("1", pos, ref, other(ref), gt, "PASS", extra)

    a = facet(tmp_path, "a", "freeBayes v1.3.6", [snv(100, "0/1", PL="20,0,200"), snv(200, "0/1", PL="0,10,90"), snv(300, "0/1", GP="0.1,0.8,0.1"), snv(400, "0/1", PL="5,0,50")], store)
    b = facet(tmp_path, "b", "HaplotypeCaller", [snv(100, "0/1", PL="30,0,50"), snv(200, "1/1", PL="90,10,0"), snv(300, "0/1", GP="0.2,0.6,0.2"), snv(400, "0/1", GP="0.1,0.8,0.1")], store)
    sites = concordance(a, b).sites.collect()
    atlas = method_atlas([(a, b)], RegionSet.from_frames("test set", "GRCh38", {}))
    row = atlas.filter((pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    gl = sites.filter(pl.col("basis") == "gl_flat_prior")["p_same"]
    gp = sites.filter(pl.col("basis") == "gp")["p_same"]
    assert (row["graded_gl"], row["graded_gp"]) == (gl.len(), gp.len()) == (2, 1)
    assert row["p_same_gl_mean"] == pytest.approx(gl.mean())
    assert row["p_same_gp_mean"] == pytest.approx(gp.mean())
    assert row["alleles"] == 4  # the likelihood-against-posterior site counts, ungraded


def test_a_one_sided_allele_the_silent_facet_reads_as_reference_is_counted(tmp_path: Path, store: ReferenceStore) -> None:
    ref = base("1", 100)
    a = facet(tmp_path, "a", "freeBayes v1.3.6", [("1", 100, ref, other(ref), "0/1", "PASS", {}), ("1", 500, base("1", 500), other(base("1", 500)), "0/1", "PASS", {})], store)
    blocks = [("1", 90, base("1", 90), "<*>", "0/0", "PASS", {"END": "150"}), ("1", 800, base("1", 800), other(base("1", 800)), "0/1", "PASS", {})]
    b = facet(tmp_path, "b", "HaplotypeCaller", blocks, store)
    atlas = method_atlas([(a, b)], RegionSet.from_frames("test set", "GRCh38", {}))
    row = atlas.filter((pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    # 100 lies in b's ref block; 500 lies in nothing b wrote, and b's absence says nothing.
    assert (row["one_sided_reference"], row["only_a"] + row["only_b"]) == (1, 3)


def test_a_complex_row_s_sibling_carries_the_allele_and_an_unreadable_one_is_counted_apart(tmp_path: Path, store: ReferenceStore) -> None:
    # `b` writes five-base haplotype rows whose second ALT trims to `a`'s SNV (F21). At 100 `a` holds no
    # copy and b's sibling holds two: carried, a mismatch, though b's genotype never spells `a`'s ALT.
    # At 300 b's sibling is of another length over the SNV's span: unreadable, not called both.
    def five(pos: int) -> str:
        return base("1", pos, 5)

    x = {p: other(five(p)[0]) for p in (100, 300)}
    sibling = {100: x[100] + five(100)[1:4] + other(five(100)[4]), 300: next(c for c in "ACGT" if c not in five(300)[:2]) + five(300)[2:]}
    a_rows = [("1", 100, five(100)[0], x[100], "0/0", "PASS", {}), ("1", 300, five(300)[0], x[300], "1/1", "PASS", {})]
    b_rows = [("1", p, five(p), f"{sibling[p]},{x[p]}{five(p)[1:]}", "1/1", "PASS", {}) for p in (100, 300)]
    a = mint_vrs_ids(facet(tmp_path, "a", "freeBayes v1.3.6", a_rows, store), store)
    b = mint_vrs_ids(facet(tmp_path, "b", "HaplotypeCaller", b_rows, store), store)
    atlas = method_atlas([(a, b)], RegionSet.from_frames("test set", "GRCh38", {}))
    row = atlas.filter((pl.col("variant_class") == "snv") & (pl.col("scope") == "carried")).row(0, named=True)
    assert (row["mismatch"], row["unreadable"], row["called_both"], row["discordant"]) == (1, 1, 1, 1)


def test_regions_on_another_assembly_are_refused(pair: tuple[Loaded, Loaded]) -> None:
    with pytest.raises(ValueError, match="lift one first"):
        method_atlas([pair], RegionSet.from_frames("test set", "GRCh37", REGIONS))
    with pytest.raises(ValueError, match="no region"):
        RegionSet.from_frames("test set", "GRCh38", {ALL: REGIONS["early"]})


def test_giab_stratifications_are_found_by_name_and_read_one_based(tmp_path: Path) -> None:
    nested = tmp_path / "GRCh38@all" / "Union"
    nested.mkdir(parents=True)
    bed = nested / GIAB_V36_FILES["easy"].format(asm="GRCh38")
    with gzip.open(bed, "wt") as out:
        out.write("#chrom\tstart\tend\nchr1\t0\t10\nchr1\t10\t20\nchr2\t99\t100\textra\n")
    read = read_bed(bed).collect()
    assert read.rows() == [("chr1", 1, 10), ("chr1", 11, 20), ("chr2", 100, 100)]
    regions = giab_stratifications(tmp_path, "GRCh38", ["easy"])
    assert regions.classes == (ALL, "easy")
    assert regions.name == "GIAB v3.6 GRCh38"
    # Touching BED intervals are one closed interval.
    assert regions.intervals["easy"].rows() == [("1", 1, 20), ("2", 100, 100)]
    with pytest.raises(FileNotFoundError, match="GRCh38_alldifficultregions"):
        giab_stratifications(tmp_path, "GRCh38", ["easy", "difficult"])
    with pytest.raises(ValueError, match="unknown GIAB region class"):
        giab_stratifications(tmp_path, "GRCh38", ["easy", "hard"])
    with pytest.raises(ValueError, match="GRCh37, GRCh38"):
        giab_stratifications(tmp_path, "T2T-CHM13")


@pytest.mark.parametrize("compress", [False, True])
def test_read_bed_skips_track_browser_and_comment_lines_wherever_they_are(tmp_path: Path, compress: bool) -> None:
    """UCSC `track` and `browser` lines and `#` comments are not intervals (RM292): a BED opening with them,
    or holding one between its rows, reads as the same rows without them. A track line's quoted text with
    spaces is one field of it, never a quote that runs on into the rows. Only the words themselves mark
    such a line: a contig whose name merely starts with them is read."""
    rows = ["chr1\t0\t10\tfirst", "chr1\t10\t20", "chr2\t99\t100\tthird\t0\t+", "track_decoy\t4\t8"]
    lines = [
        'track name="easy regions" description="a b c" visibility=2',
        "browser position chr1:1-100",
        "browser hide all",
        "# a comment",
        rows[0],
        'track name="second"',
        rows[1],
        "#another\tcomment",
        rows[2],
        "browser full altGraph",
        rows[3],
    ]
    text = "".join(f"{line}\n" for line in lines)
    plain = "".join(f"{line}\n" for line in rows)
    marked, bare = tmp_path / "marked.bed", tmp_path / "bare.bed"
    marked.write_bytes(gzip.compress(text.encode()) if compress else text.encode())
    bare.write_text(plain)
    read = read_bed(marked).collect()
    assert read.equals(read_bed(bare).collect())
    assert read.rows() == [(line.split("\t")[0], int(line.split("\t")[1]) + 1, int(line.split("\t")[2])) for line in rows]


@pytest.mark.parametrize("lines", [["# a comment"], ['track name="none"', "browser hide all"], ["#chrom\tstart\tend"]])
def test_read_bed_of_no_interval_reads_empty(tmp_path: Path, lines: list[str]) -> None:
    """A BED of comments, or of track and browser lines, alone has no intervals, on polars 1.x as on 2.x."""
    bed = tmp_path / "none.bed"
    bed.write_text("".join(f"{line}\n" for line in lines))
    read = read_bed(bed).collect()
    assert read.height == 0 and read.schema == pl.Schema({"chrom": pl.String, "pos": pl.Int64, "end_pos": pl.Int64})


def test_each_side_s_confidence_bands_its_own_rows(tmp_path: Path, store: ReferenceStore) -> None:
    # freeBayes's PL puts each het at a stated confidence (the gap to the next genotype, in phred);
    # GATK's rows state none. Each banded row counts the alleles in one band of one side's confidence,
    # the other side pooled.
    def snv(pos: int, gt: str, **extra: str) -> tuple:
        ref = base("1", pos)
        return ("1", pos, ref, other(ref), gt, "PASS", extra)

    gaps = {100: 5, 200: 15, 300: 150, 400: 150, 500: None}
    agree = {100: "match", 200: "mismatch", 300: "match", 400: "mismatch", 500: "match"}
    fb_rows = [snv(pos, "0/1", **({"PL": f"{gap},0,{gap}"} if gap is not None else {})) for pos, gap in gaps.items()]
    gatk_rows = [snv(100, "0/1"), snv(200, "1/1"), snv(300, "0/1"), snv(400, "1/1"), snv(500, "0/1"), snv(600, "0/1")]
    fb = facet(tmp_path, "fb", "freeBayes v1.3.6", fb_rows, store)
    gatk = facet(tmp_path, "gatk", "HaplotypeCaller", gatk_rows, store)
    regions = RegionSet.from_frames("test set", "GRCh38", {})
    counts = pair_counts(fb, gatk, regions)
    snv_rows = counts.filter((pl.col("variant_class") == "snv") & (pl.col("scope") == "carried"))
    pooled = snv_rows.filter((pl.col("a_band") == ALL_BANDS) & (pl.col("b_band") == ALL_BANDS)).row(0, named=True)
    assert (pooled["alleles"], pooled["match"], pooled["mismatch"]) == (6, 3, 2)
    # "GATK HaplotypeCaller" sorts first, so freeBayes, the banded side, is `b`.
    assert (pooled["a_caller"], pooled["b_caller"]) == ("GATK HaplotypeCaller", "freeBayes")
    cells = snv_rows.filter((pl.col("a_band") != ALL_BANDS) & (pl.col("b_band") != ALL_BANDS))
    # Every cell is a band of each side; none mixes a band with `all`.
    assert snv_rows.filter((pl.col("a_band") == ALL_BANDS) != (pl.col("b_band") == ALL_BANDS)).is_empty()
    # GATK states no confidence: its side of every cell is `none`.
    assert set(cells["a_band"].to_list()) == {"none"}
    by_band = {r["b_band"]: r for r in cells.iter_rows(named=True)}
    graded = genotype_evidence(fb).collect().select("pos", confidence_band(pl.col("confidence")).alias("band"))
    want: dict[str, list[int]] = {}
    for pos, band in graded.iter_rows():
        tally = want.setdefault(band, [0, 0, 0])
        tally[0] += 1
        tally[1] += agree[pos] == "match"
        tally[2] += agree[pos] == "mismatch"
    # The allele only GATK wrote is `none` on freeBayes's side: it wrote no row there.
    want.setdefault("none", [0, 0, 0])[0] += 1
    assert set(want) == {"0-10", "10-20", "100+", "none"}
    assert {band: [r["alleles"], r["match"], r["mismatch"]] for band, r in by_band.items()} == want
    # The cells sum to the pooled row.
    for name in ("alleles", "match", "mismatch", "only_a", "only_b"):
        assert cells[name].sum() == pooled[name]
    # The bands follow the method whichever facet comes first.
    assert pair_counts(gatk, fb, regions).equals(counts)


def test_counts_written_before_the_bands_pool_as_the_pooled_rows(pair: tuple[Loaded, Loaded]) -> None:
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    one = pair_counts(*pair, regions)
    pooled_only = (pl.col("a_band") == ALL_BANDS) & (pl.col("b_band") == ALL_BANDS)
    old = pool_counts([one.filter(pooled_only).drop("a_band", "b_band")])
    assert old.schema == ATLAS
    assert old.equals(pool_counts([one]).filter(pooled_only))


# --- RM327: block intervals over the autosomes; RM334: the keys and the filtered 0/0 count ---

AUTOSOME_NAMES = [str(n) for n in range(1, 23)]


def counts_frame(per_chrom: dict[str, tuple[int, int]], *, region_set: str = "test set", digest: str = "d1", one_sided: int = 0) -> pl.DataFrame:
    """A `COUNTS` frame of one pair: per contig, `(called both, mismatches)` of SNVs, region `all`,
    scope `carried`, pooled bands, and `one_sided` alleles only side a carries on each contig."""
    rows = []
    for chrom, (n, x) in per_chrom.items():
        group = "autosomes" if chrom in AUTOSOME_NAMES else chrom if chrom in ("X", "Y", "MT") else "other"
        rows.append({
            "region_set": region_set, "region_set_digest": digest, "assembly_label": "GRCh38", "counting_rules": 1,
            "a_caller": "A", "a_caller_version": "1", "b_caller": "B", "b_caller_version": "1", "region_class": ALL,
            "variant_class": "snv", "scope": "carried", "contigs": group, "a_band": ALL_BANDS, "b_band": ALL_BANDS, "chrom": chrom,
            "pairs": 1, "alleles": n + one_sided, "match": n - x, "mismatch": x, "ploidy_differs": 0, "uncalled": 0, "unreadable": 0,
            "only_a": one_sided, "only_b": 0, "one_sided_reference": 0, "filtered_reference_miss": 0, "derived_left_out": 0, "graded_gl": 0,
            "p_same_gl_sum": 0.0, "graded_gp": 0, "p_same_gp_sum": 0.0,
        })  # fmt: skip
    return pl.DataFrame(rows).select(COUNTS.names()).cast(dict(COUNTS))


def textbook_jackknife_size(x: list[int], n: list[int]) -> float:
    """The ordinary delete-one jackknife on blocks of equal size: variance `(g - 1) / g * sum (r_j - mean)^2`,
    effective size `p (1 - p)` over it. Written from the textbook, not from `weighted_block_jackknife`."""
    g, total_x, total_n = len(n), sum(x), sum(n)
    replicates = [(total_x - xi) / (total_n - ni) for xi, ni in zip(x, n)]
    mean = sum(replicates) / g
    variance = (g - 1) / g * sum((r - mean) ** 2 for r in replicates)
    p = total_x / total_n
    return p * (1 - p) / variance


def test_the_block_interval_is_wilson_at_the_jackknife_s_effective_size() -> None:
    # Equal blocks whose rates differ (chromosome j has 40 + 3 j mismatches in 20,000): overdispersed.
    x = [40 + 3 * j for j in range(22)]
    n = [20_000] * 22
    atlas = pool_counts([counts_frame(dict(zip(AUTOSOME_NAMES, zip(n, x))))])
    row = atlas.row(0, named=True)
    assert atlas.height == 1 and row["contigs"] == "autosomes"
    size = textbook_jackknife_size(x, n)
    assert size < sum(n)  # the blocks spread more than a binomial: fewer effective alleles than alleles
    assert row["discordance_block_n"] == pytest.approx(size, rel=1e-9)
    assert (row["discordance_block_ci_low"], row["discordance_block_ci_high"]) == pytest.approx(wilson_bounds(sum(x) / sum(n) * size, size), rel=1e-9)
    assert row["discordance_block_withheld"] is None
    # The plain interval is unchanged beside it, and narrower.
    assert (row["discordance_ci_low"], row["discordance_ci_high"]) == pytest.approx(wilson_interval(sum(x), sum(n)))
    assert row["discordance_block_ci_low"] < row["discordance_ci_low"] < row["discordance_ci_high"] < row["discordance_block_ci_high"]
    # The one-sided rate has no events here: withheld, its plain interval still given.
    assert row["one_sided_block_withheld"] == "too_few_events" and row["one_sided_block_n"] is None and row["one_sided_ci_high"] is not None


def test_equal_rates_on_every_autosome_leave_the_plain_interval() -> None:
    # No spread at all: the jackknife's error is zero and the effective size is capped at the trials.
    atlas = pool_counts([counts_frame({chrom: (10_000, 50) for chrom in AUTOSOME_NAMES})])
    row = atlas.row(0, named=True)
    assert row["discordance_block_n"] == row["called_both"] == 220_000
    assert (row["discordance_block_ci_low"], row["discordance_block_ci_high"]) == pytest.approx((row["discordance_ci_low"], row["discordance_ci_high"]))


def _coverage(cluster: int, seed: int, reps: int = 300) -> tuple[float, float]:
    """Of `reps` simulated pairs, how often the block interval and the plain interval hold the true rate:
    22 autosomes of 50,000 alleles at 0.1% (1,100 errors expected), errors arriving in clusters of
    `cluster` adjacent alleles."""
    rng = random.Random(seed)
    p, n = 0.001, [50_000] * 22
    block = plain = 0
    for _ in range(reps):
        x = [cluster * rng.binomialvariate(ni // cluster, p) for ni in n]
        _, low, high, withheld = atlas_module._block_interval("autosomes", AUTOSOME_NAMES, x, n)
        assert withheld is None
        block += low <= p <= high
        low, high = wilson_interval(sum(x), sum(n))
        plain += low <= p <= high
    return block / reps, plain / reps


def test_the_block_interval_holds_clustered_errors_where_the_plain_one_fails() -> None:
    block, plain = _coverage(cluster=20, seed=327)
    # The control: the plain interval, which treats alleles as independent, must miss clustered errors.
    assert plain < 0.6
    assert block >= 0.88
    # Without clusters the block interval still holds (capped, it is never narrower than the plain one).
    block, plain = _coverage(cluster=1, seed=328)
    assert block >= 0.9 and plain >= 0.9


def test_a_block_interval_is_withheld_for_its_reasons() -> None:
    spread = {chrom: (20_000, 40 + 3 * j) for j, chrom in enumerate(AUTOSOME_NAMES)}

    def withheld(frame: pl.DataFrame, contigs: str = "autosomes") -> str | None:
        return pool_counts([frame]).filter(pl.col("contigs") == contigs)["discordance_block_withheld"].item()

    # X and Y get rows of their own, never a block interval; the autosomes' row is unchanged by them.
    with_sex = counts_frame(spread | {"X": (9_000, 400), "Y": (500, 40)})
    atlas = pool_counts([with_sex])
    assert atlas["contigs"].to_list() == ["autosomes", "X", "Y"]
    assert atlas.filter(pl.col("contigs") == "X")["discordant"].item() == 400
    assert withheld(with_sex, "X") == withheld(with_sex, "Y") == "not_autosomal"
    assert atlas.filter(pl.col("contigs") == "autosomes").drop(pl.selectors.starts_with("one_sided")).equals(
        pool_counts([counts_frame(spread)]).drop(pl.selectors.starts_with("one_sided"))
    )
    # Thirty events or fewer: none. Thirty-one: given. The same at the other end (thirty non-events).
    few = {chrom: (1_000, 1) for chrom in AUTOSOME_NAMES[:22]}
    few["1"] = (1_000, 9)
    assert sum(x for _, x in few.values()) == 30 and withheld(counts_frame(few)) == "too_few_events"
    few["1"] = (1_000, 10)
    assert withheld(counts_frame(few)) is None
    almost_all = {chrom: (1_000, 1_000 - (2 if chrom == "1" else 1)) for chrom in AUTOSOME_NAMES[:22]}
    assert sum(n - x for n, x in almost_all.values()) == 23 and withheld(counts_frame(almost_all)) == "too_few_events"
    # Fewer than ten autosomes holding trials.
    assert withheld(counts_frame(dict(list(spread.items())[:9]))) == "too_few_blocks"
    assert withheld(counts_frame(dict(list(spread.items())[:10]))) is None
    # Counts written before the contigs: one row, no blocks to take.
    old = counts_frame(spread).group_by([c for c in COUNTS.names() if c not in ("chrom", *COUNTS_SUMMED)]).agg(pl.col(COUNTS_SUMMED).sum())
    old = old.drop("contigs")
    pooled_old = pool_counts([old])
    assert pooled_old.height == 1 and pooled_old["discordance_block_withheld"].item() == "no_contigs" and pooled_old["contigs"].item() is None


COUNTS_SUMMED = [c for c in COUNTS.names() if c not in ("region_set", "region_set_digest", "assembly_label", "counting_rules", "a_caller",
                 "a_caller_version", "b_caller", "b_caller_version", "region_class", "variant_class", "scope", "contigs", "a_band", "b_band", "chrom")]  # fmt: skip


def test_contig_groups() -> None:
    names = ["1", "22", "X", "Y", "MT", "23", "GL000192.1", "hs37d5", "chr1"]
    got = pl.DataFrame({"chrom": names}).select(contig_group(pl.col("chrom")).alias("group"))["group"].to_list()
    assert got == ["autosomes", "autosomes", "X", "Y", "MT", "other", "other", "other", "other"]
    assert set(got) <= CONTIG_GROUPS


def test_a_pair_counts_per_contig_and_its_pool_carries_the_set_s_digest(pair: tuple[Loaded, Loaded]) -> None:
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    counts = pair_counts(*pair, regions)
    assert set(counts["chrom"].to_list()) == {"1"} and set(counts["contigs"].to_list()) == {"autosomes"}
    assert set(counts["region_set_digest"].to_list()) == {regions.digest} and set(counts["counting_rules"].to_list()) == {COUNTING_RULES}
    atlas = pool_counts([counts])
    # One autosome: no block interval, plain ones as before.
    snv = atlas.filter((pl.col("variant_class") == "snv") & (pl.col("called_both") > 30))
    assert snv.is_empty() or set(snv["discordance_block_withheld"].to_list()) == {"too_few_blocks"}
    assert set(atlas.filter(pl.col("variant_class") == "snv")["discordance_block_withheld"].to_list()) == {"too_few_events"}


def test_two_region_sets_of_one_name_never_pool_together(pair: tuple[Loaded, Loaded], caplog: pytest.LogCaptureFixture) -> None:
    same = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    again = RegionSet.from_frames("test set", "GRCh38", {label: frame.clone() for label, frame in REGIONS.items()})
    moved = dict(REGIONS) | {"early": REGIONS["early"].with_columns(pl.col("end_pos") + 1)}
    other_set = RegionSet.from_frames("test set", "GRCh38", moved)
    # The digest is of the content: the same intervals give the same one, a base moved another.
    assert same.digest == again.digest != other_set.digest
    # Pinned: the digest is of bytes `write_csv` makes, and counts made elsewhere (another polars major,
    # just-prs) must pool with ours. Checked on polars 2.1.0 and 1.44.2.
    assert same.digest == "958700ec300a02502c913dfa9e265f6470601c75118f87e931685f9038534dbd"
    # Spelled `chr1` or `1`, the merged intervals are the same, so is the digest.
    respelled = RegionSet.from_frames("test set", "GRCh38", dict(REGIONS) | {"early": REGIONS["early"].with_columns(pl.lit("1").alias("chrom"))})
    assert respelled.digest == same.digest
    together = pool_counts([pair_counts(*pair, same), pair_counts(*pair, again)])
    assert set(together["pairs"].to_list()) == {2}
    apart = pool_counts([pair_counts(*pair, same), pair_counts(*pair, other_set)])
    assert set(apart["pairs"].to_list()) == {1} and apart.height == 2 * together.height
    assert "has 2 different contents" in caplog.text
    # Counts written before the digest and the rules pool as rows of their own, never into today's.
    old = pair_counts(*pair, same).drop("region_set_digest", "counting_rules")
    mixed = pool_counts([pair_counts(*pair, same), old])
    assert mixed.height == 2 * together.height
    assert mixed.filter(pl.col("region_set_digest").is_null())["counting_rules"].null_count() == together.height
    assert mixed.filter(pl.col("region_set_digest").is_null())["filtered_reference_miss"].null_count() == 0
    # Counts made before the miss count was: unknown, never zero, and unknown once pooled with today's.
    older = old.drop("filtered_reference_miss")
    assert pool_counts([older])["filtered_reference_miss"].null_count() == together.height
    assert pool_counts([older.with_columns(pl.lit(same.digest).alias("region_set_digest"), pl.lit(COUNTING_RULES).alias("counting_rules")), pair_counts(*pair, same)])["filtered_reference_miss"].null_count() == together.height


# (a's genotype, a's FILTER, b's genotype, b's FILTER, a filtered 0/0's miss?)
MISS_CASES = [
    ("0/0", "LowQual", "0/1", "PASS", True),  # the caller said absent, on a row that failed: the miss
    ("0/0", "LowQual", "1/1", "PASS", True),
    ("0/0", "PASS", "0/1", "PASS", False),  # a passing 0/0 stays in carried_pass, a mismatch
    ("0/1", "LowQual", "0/1", "PASS", False),  # a filtered row that carries the allele did not miss it
    ("./.", "LowQual", "0/1", "PASS", False),  # no genotype called: not a stated absence
    ("0/0", "LowQual", "0/1", "LowQual", False),  # the carrier failed too: out of carried_pass on its own account
    ("0/0", "LowQual", "0/0", "PASS", False),  # nobody carries it
    (None, "PASS", "0/1", "PASS", False),  # silence, not a row
]


def test_a_filtered_0_0_s_miss_is_counted_beside_carried_pass(tmp_path: Path, store: ReferenceStore) -> None:
    positions = [100 + 50 * i for i in range(len(MISS_CASES))]

    def rows(side: int) -> list[tuple]:
        out = []
        for pos, case in zip(positions, MISS_CASES):
            gt, filt = case[2 * side], case[2 * side + 1]
            if gt is not None:
                ref = base("1", pos)
                out.append(("1", pos, ref, other(ref), gt, filt, {}))
        return out

    # Method order puts GATK first; the count looks both ways, so which side is which does not matter.
    first = facet(tmp_path, "first", "freeBayes v1.3.6", rows(0), store)
    second = facet(tmp_path, "second", "HaplotypeCaller", rows(1), store)
    atlas = method_atlas([(first, second)], RegionSet.from_frames("test set", "GRCh38", {}))
    snv = {r["scope"]: r for r in atlas.filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    want = sum(case[4] for case in MISS_CASES)
    assert want == 2
    assert snv["carried"]["filtered_reference_miss"] == snv["carried_pass"]["filtered_reference_miss"] == want
    # Inside carried's counts (as mismatches), outside carried_pass's: the rule itself is unchanged.
    carried_pass_cases = [c for c in MISS_CASES if c[1] == "PASS" and c[3] == "PASS" and ("1" in (c[0] or "") or "1" in c[2])]
    assert snv["carried_pass"]["alleles"] == len(carried_pass_cases)
    assert snv["carried"]["mismatch"] - snv["carried_pass"]["mismatch"] >= want


def test_the_atlas_script_counts_a_pair_again_when_what_it_was_counted_from_changed() -> None:
    """RM334: saved counts are reused by their place in the plan only where both facets, the region
    set's content, the counting rules, the contigs and minting are all as this run would count them."""
    script = importlib.import_module("method_atlas")
    digests = {"GRCh38": "set-1"}
    made = {"a_facet_id": "fa", "b_facet_id": "fb", "counting_rules": COUNTING_RULES, "contigs": None, "mint": True}
    saved = made | {"assembly_label": "GRCh38", "regions_digest": "set-1", "assembly_check": "content", "pairing": "vrs"}
    assert script.stale_fields(saved, made, digests.__getitem__) == []
    # The control: each change alone is caught, and only it.
    for name, value in (("a_facet_id", "fx"), ("b_facet_id", "fy"), ("counting_rules", COUNTING_RULES + 1), ("contigs", ["22"]), ("mint", False)):
        assert script.stale_fields(saved, made | {name: value}, digests.__getitem__) == [name]
    assert script.stale_fields(saved, made, {"GRCh38": "set-2"}.__getitem__) == ["regions_digest"]
    # A sidecar from before the identity was written (or none at all) is stale in every field.
    assert script.stale_fields({"assembly_check": "content", "pairing": "vrs"}, made, digests.__getitem__) == list(script.IDENTITY)
    assert script.stale_fields({}, made, digests.__getitem__) == list(script.IDENTITY)


def test_the_atlas_script_reuses_counts_only_for_the_pair_they_were_made_from(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM334 end to end: run the script, change the plan's pair at index 0, run again into the same folder.
    The second atlas must be the new pair's, as a fresh folder gives it, not the first pair's counts reused.
    `load` hands the script the synthetic facets, `same_person` passes them and the region set is the
    synthetic one: the reuse, recount and pooling under test are the script's own."""
    script = importlib.import_module("method_atlas")

    def unresolved(name: str, source: str, rows: list[tuple]) -> tuple[str, Loaded]:
        loaded = load(write_vcf(tmp_path / f"{name}.vcf", source, rows))
        label = pl.lit("GRCh38").cast(loaded.facets.collect_schema()["assembly_label"]).alias("assembly_label")
        return str(tmp_path / f"{name}.vcf"), Loaded(facets=loaded.facets.with_columns(label), calls=loaded.calls, blocks=loaded.blocks)

    def snv(pos: int, gt: str) -> tuple:
        ref = base("1", pos)
        return ("1", pos, ref, other(ref), gt, "PASS", {})

    a_path, a = unresolved("a", "freeBayes v1.3.6", [snv(100, "0/1"), snv(200, "0/1"), snv(300, "1/1")])
    b_path, b = unresolved("b", "HaplotypeCaller", [snv(100, "0/1"), snv(200, "0/1"), snv(300, "1/1")])
    c_path, c = unresolved("c", "HaplotypeCaller", [snv(100, "1/1"), snv(200, "1/1"), snv(400, "0/1")])
    facets = {a_path: a, b_path: b, c_path: c}
    monkeypatch.setattr(script, "load", lambda path: facets[str(path)])
    monkeypatch.setattr(script, "same_person", lambda one, two: True)
    monkeypatch.setattr(script, "giab_stratifications", lambda directory, label: RegionSet.from_frames("test set", label, REGIONS))

    def run(pairs: list[tuple[str, str]], out: Path) -> pl.DataFrame:
        plan = tmp_path / f"plan-{out.name}-{len(list(tmp_path.glob('plan-*')))}.json"
        plan.write_text(json.dumps({"reference": str(tmp_path / "store"), "giab": str(tmp_path), "pairs": [{"group": "g", "a": x, "b": y} for x, y in pairs]}))
        result = CliRunner().invoke(script.app, [str(plan), "--out", str(out), "--no-mint"])
        assert result.exit_code == 0, result.output
        atlas = pl.read_parquet(out.with_suffix(".parquet"))
        return atlas.filter((pl.col("region_class") == ALL) & (pl.col("variant_class") == "snv") & (pl.col("scope") == "carried") & (pl.col("a_band") == ALL_BANDS))

    out = tmp_path / "atlas"
    first = run([(a_path, b_path)], out)
    assert (first["match"].sum(), first["mismatch"].sum()) == (3, 0)
    changed = run([(a_path, c_path)], out)
    fresh = run([(a_path, c_path)], tmp_path / "fresh")
    assert changed.drop("pairs").equals(fresh.drop("pairs"))
    assert (changed["match"].sum(), changed["mismatch"].sum()) == (0, 2)  # 100 and 200 disagree; 300 only in a, 400 only in c
    # Unchanged, it is reused: the counts file is not rewritten.
    saved = out.with_name("atlas.pairs") / "000.parquet"
    before = saved.stat().st_mtime_ns
    again = run([(a_path, c_path)], out)
    assert saved.stat().st_mtime_ns == before and again.equals(changed)
    # A plan that shrank pools only its own pairs, never a file a longer plan left.
    run([(a_path, b_path), (a_path, c_path)], out)
    alone = run([(a_path, b_path)], out)
    assert (alone["match"].sum(), alone["mismatch"].sum()) == (3, 0)


def test_an_allele_read_from_a_row_derived_from_a_reference_call_is_left_out_and_counted(pair: tuple[Loaded, Loaded]) -> None:
    """RM355: a lifted facet's row derived from a reference call restates that facet's reference block or `0/0`
    record, not a variant call by its method, so the atlas measures no error of the method there: the allele is
    left out of every count and counted apart (`derived_left_out`), in both scopes and every band. The control
    is the same pair unmarked, which counts it as a match. Marked: a's `1/1` match (case 1) and its `0/1` against
    b's `1/1` mismatch (case 2)."""
    regions = RegionSet.from_frames("test set", "GRCh38", REGIONS)
    a, b = pair
    marked_at = [POSITIONS[1], POSITIONS[2]]
    basis = a.calls.collect_schema()["evidence_basis"]
    derived = pl.when(pl.col("pos").is_in(marked_at)).then(pl.lit("ref_block")).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(basis)
    marked = Loaded(facets=a.facets, calls=a.calls.with_columns(derived.alias("evidence_basis")), blocks=a.blocks)
    plain = method_atlas([pair], regions).filter((pl.col("variant_class") == "snv") & (pl.col("region_class") == ALL) & (pl.col("a_band") == ALL_BANDS))
    left = method_atlas([(marked, b)], regions).filter((pl.col("variant_class") == "snv") & (pl.col("region_class") == ALL) & (pl.col("a_band") == ALL_BANDS))
    for scope in ("carried", "carried_pass"):
        before = plain.filter(pl.col("scope") == scope).row(0, named=True)
        after = left.filter(pl.col("scope") == scope).row(0, named=True)
        assert before["derived_left_out"] == 0
        assert after["derived_left_out"] == 2, scope
        assert (after["alleles"], after["match"], after["mismatch"]) == (before["alleles"] - 2, before["match"] - 1, before["mismatch"] - 1), scope
    assert left["counting_rules"].unique().to_list() == [COUNTING_RULES] and COUNTING_RULES >= 2


# RM347: what `COUNTING_RULES` versions. One pair holds a site for every rule a count follows; its counts, through the
# real `concordance` and `pair_counts`, are digested and pinned per version. A change to what an allele counts as fails
# here until `COUNTING_RULES` is raised and the new version's digest is added beside the old ones. A pin is never edited:
# counts of one version must mean the same thing wherever they were made.
RULE_DIGESTS: dict[int, str] = {
    2: "082497764e1a6a65a91d63ddbec49f3363397c5b74fa90b3e7b10b71277b4451",
}
"""Per `COUNTING_RULES` version, the digest of `rule_corpus_counts`. Append only."""


def _snv(chrom: str, pos: int, gt: str, filt: str = "PASS", **extra: str) -> tuple:
    ref = base(chrom, pos)
    return (chrom, pos, ref, other(ref), gt, filt, extra)


def rule_corpus(tmp_path: Path, store: ReferenceStore) -> tuple[Loaded, Loaded]:
    """A pair of facets, each site one rule: (a's row, b's row) and what the site is."""
    five = {p: base("1", p, 5) for p in (600, 700)}
    x = {p: other(five[p][0]) for p in five}
    sibling = {600: x[600] + five[600][1:4] + other(five[600][4]), 700: next(c for c in "ACGT" if c not in five[700][:2]) + five[700][2:]}
    deletion, insertion, mnv = base("1", 800, 3), base("1", 850), base("1", 900, 2)
    sites: list[tuple[tuple | None, tuple | None]] = [
        (_snv("1", 100, "0/1", PL="40,0,400"), _snv("1", 100, "0/1", PL="30,0,300")),  # match, graded by likelihoods, banded
        (_snv("1", 130, "1/1"), _snv("1", 130, "1/1")),  # match
        (_snv("1", 160, "0/1", PL="5,0,50"), _snv("1", 160, "1/1", PL="200,20,0")),  # mismatch, low band against high
        (_snv("1", 190, "0/0"), _snv("1", 190, "0/1")),  # mismatch: carried by b only, both called
        (_snv("1", 220, "1"), _snv("1", 220, "1/1")),  # haploid against the same homozygote: a match, ploidy apart (F22)
        (_snv("1", 250, "1"), _snv("1", 250, "0/1")),  # haploid against a het: a mismatch, ploidy apart
        (_snv("1", 280, "1/."), _snv("1", 280, "1/1")),  # uncalled
        (_snv("1", 310, "0/1"), None),  # only a; b silent, its absence unknown
        (None, _snv("1", 340, "0/1")),  # only b
        (_snv("1", 370, "0/1", "LowQual"), _snv("1", 370, "0/1")),  # carried, out of carried_pass
        (_snv("1", 400, "0/0", "LowQual"), _snv("1", 400, "0/1")),  # a filtered 0/0's miss
        (_snv("1", 430, "0/0"), None),  # stated, carried by no genotype: not counted
        (_snv("1", 460, "0/1", GP="0.1,0.8,0.1"), _snv("1", 460, "0/1", GP="0.2,0.6,0.2")),  # graded by posteriors
        (_snv("1", 490, "0/1"), ("1", 480, base("1", 480), "<*>", "0/0", "PASS", {"END": "520"})),  # one-sided, b's ref block
        (("1", 600, five[600][0], x[600], "0/0", "PASS", {}), ("1", 600, five[600], f"{sibling[600]},{x[600]}{five[600][1:]}", "1/1", "PASS", {})),  # complex sibling carries (F21)
        (("1", 700, five[700][0], x[700], "1/1", "PASS", {}), ("1", 700, five[700], f"{sibling[700]},{x[700]}{five[700][1:]}", "1/1", "PASS", {})),  # unreadable
        (("1", 800, deletion, deletion[0], "0/1", "PASS", {}), ("1", 800, deletion, deletion[0], "0/1", "PASS", {})),  # indel match
        (("1", 850, insertion, insertion + "GT", "0/1", "PASS", {}), ("1", 850, insertion, insertion + "GT", "1/1", "PASS", {})),  # indel mismatch
        (("1", 900, mnv, other(mnv[0]) + other(mnv[1]), "0/1", "PASS", {}), ("1", 900, mnv, other(mnv[0]) + other(mnv[1]), "0/1", "PASS", {})),  # MNV match
        (_snv("1", 950, "1/1"), _snv("1", 950, "1/1")),  # a's row derived from a reference call: left out (RM355)
        (_snv("2", 50, "0/1"), _snv("2", 50, "0/1")),  # another contig
        (_snv("2", 80, "0/1"), None),
    ]
    a = mint_vrs_ids(facet(tmp_path, "rules-a", "freeBayes v1.3.6", [s[0] for s in sites if s[0] is not None], store), store)
    b = mint_vrs_ids(facet(tmp_path, "rules-b", "HaplotypeCaller", [s[1] for s in sites if s[1] is not None], store), store)
    basis = a.calls.collect_schema()["evidence_basis"]
    derived = pl.when((pl.col("chrom") == "1") & (pl.col("pos") == 950)).then(pl.lit("ref_block")).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(basis)
    return Loaded(facets=a.facets, calls=a.calls.with_columns(derived.alias("evidence_basis")), blocks=a.blocks), b


def rule_corpus_counts(pair: tuple[Loaded, Loaded]) -> tuple[str, pl.DataFrame]:
    """The digest of the pair's counts over one region class: every count column, keyed by region class, variant
    class, scope, contig group, both bands and contig, sorted. The region set's digest, the methods' names and the
    version itself are left out, so only what is counted moves it. Floats are written by this function, so the
    digest is the same on both polars majors."""
    regions = RegionSet.from_frames("rule corpus", "GRCh38", {"early": pl.DataFrame({"chrom": ["1"], "pos": [1], "end_pos": [450]})})
    keys = ["region_class", "variant_class", "scope", "contigs", "a_band", "b_band", "chrom"]
    counted = [name for name in COUNTS.names() if name not in (*keys, "region_set", "region_set_digest", "assembly_label", "counting_rules", "a_caller", "a_caller_version", "b_caller", "b_caller_version")]
    counts = pair_counts(*pair, regions).with_columns(pl.col("variant_class").cast(pl.String)).select(*keys, *counted).sort(keys)
    lines = []
    for row in counts.iter_rows(named=True):
        lines.append("\t".join(f"{row[name]:.9e}" if isinstance(row[name], float) else str(row[name]) for name in (*keys, *counted)))
    return hashlib.sha256(("\t".join((*keys, *counted)) + "\n" + "\n".join(lines) + "\n").encode()).hexdigest(), counts


def test_counting_rules_are_versioned_by_what_they_count(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """Fails on the unfixed code, which had no pin: `COUNTING_RULES` could stay while `concordance` or this module
    changed what an allele counts as. The corpus's counts are pinned per version; a change to them fails until the
    version is raised and its digest added. The control breaks one rule (a filtered 0/0's miss never counted) and
    the digest moves."""
    pair = rule_corpus(tmp_path, store)
    digest, counts = rule_corpus_counts(pair)
    pooled = counts.filter((pl.col("region_class") == ALL) & (pl.col("scope") == "carried") & (pl.col("a_band") == ALL_BANDS))
    # Every rule the corpus is built to hold is reached, so the pin covers it.
    for name in ("match", "mismatch", "ploidy_differs", "uncalled", "unreadable", "only_a", "only_b", "one_sided_reference", "filtered_reference_miss", "derived_left_out", "graded_gl", "graded_gp"):
        assert pooled[name].sum() > 0, name
    assert set(pooled.filter(pl.col("alleles") > 0)["variant_class"].to_list()) == {"snv", "indel", "mnv"}
    assert set(pooled.filter(pl.col("alleles") > 0)["chrom"].to_list()) == {"1", "2"}
    assert max(RULE_DIGESTS) == COUNTING_RULES, "a new COUNTING_RULES needs its digest pinned in RULE_DIGESTS"
    assert digest == RULE_DIGESTS[COUNTING_RULES], (
        f"the counting rules changed what the corpus counts ({digest}): raise COUNTING_RULES and pin the new digest beside the old ones"
    )
    monkeypatch.setattr(atlas_module, "_filtered_reference_miss", lambda: pl.lit(False))
    assert rule_corpus_counts(pair)[0] != digest
