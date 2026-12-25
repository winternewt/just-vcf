"""Concordance between two facets (RM277): synthetic VCF pairs on a small refget store.

Each case writes two one-sample VCFs over the same sequence, reads REF (`resolve_ref`), and compares.
Expected classes come from the fixture's own genotypes; graded values are recomputed here from the
vectors written, by enumerating the genotypes in plain Python, never copied from a run.
"""

import itertools
import math
import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceMismatchError, ReferenceStore, load, mint_vrs_ids, normalize, query, resolve_ref, sniff
from just_vcf.concordance import SITES, SUMMARY, Agreement, concordance, summarize
from just_vcf.loading import Loaded
from just_vcf.query import PresenceBasis
from test_reference import array_text

RNG = random.Random(277)
REPEAT_AT = 501
"""1-based start of a `CACACACACA` run in contig 1, where a deletion can be written at several positions."""


def _contig_one() -> str:
    def rnd(n: int) -> str:
        return "".join(RNG.choice("ACGT") for _ in range(n))

    head = rnd(REPEAT_AT - 1)
    # The base before the repeat and the base after it are not C or A, so the run is exactly ten bases.
    return head[:-1] + "G" + "CACACACACA" + "T" + rnd(1488)


SEQ = {"1": _contig_one(), "2": "".join(RNG.choice("ACGT") for _ in range(1500)), "X": "".join(RNG.choice("ACGT") for _ in range(800))}


def base(chrom: str, pos: int, length: int = 1) -> str:
    return SEQ[chrom][pos - 1 : pos - 1 + length]


def other(b: str, skip: str = "") -> str:
    return next(x for x in "ACGT" if x != b and x not in skip)


def write_fasta(path: Path, seqs: dict[str, str]) -> Path:
    lines = []
    for name, seq in seqs.items():
        lines.append(f">{name}")
        lines += [seq[i : i + 60] for i in range(0, len(seq), 60)]
    path.write_text("\n".join(lines) + "\n")
    return path


Record = tuple[str, int, str, str, str, dict[str, str]]
"""`(chrom, pos, ref, alt, gt, extra FORMAT fields)`; INFO `END` goes in extra as `END`."""


def write_vcf(path: Path, records: list[Record], contigs: dict[str, int] | None = None) -> Path:
    contigs = contigs or {name: len(seq) for name, seq in SEQ.items()}
    keys = sorted({key for *_, extra in records for key in extra if key != "END"})
    meta = ["##fileformat=VCFv4.3", *(f"##contig=<ID={c},length={n}>" for c, n in contigs.items())]
    meta += [
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posteriors">',
    ]
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    body = []
    for chrom, pos, ref, alt, gt, extra in records:
        info = f"END={extra['END']}" if "END" in extra else "."
        fields = ["GT", *keys]
        values = [gt, *(extra.get(key, ".") for key in keys)]
        body.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\t{':'.join(fields)}\t{':'.join(values)}")
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    s = ReferenceStore.open(tmp_path / "store")
    s.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    return s


def facet(tmp_path: Path, name: str, records: list[Record], store: ReferenceStore, mint: bool = False) -> Loaded:
    resolved = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", records)), store)
    return mint_vrs_ids(resolved, store) if mint else resolved


def snv(chrom: str, pos: int, gt: str, alt: str | None = None, **extra: str) -> Record:
    ref = base(chrom, pos)
    return (chrom, pos, ref, alt or other(ref), gt, extra)


def test_genotypes_compare_as_copies_of_the_allele(tmp_path: Path, store: ReferenceStore) -> None:
    # (a's genotype, b's genotype, the agreement the two state), one site each.
    cases = [
        ("0/1", "1/0", Agreement.MATCH),  # unordered: phase and slot order are not compared
        ("0|1", "1|0", Agreement.MATCH),
        ("1/1", "1/1", Agreement.MATCH),
        ("0/0", "0/0", Agreement.MATCH),
        ("0/1", "1/1", Agreement.MISMATCH),
        ("0/0", "0/1", Agreement.MISMATCH),
        ("./.", "0/1", Agreement.UNCALLED),  # the source looked and could not tell
        ("1/.", "1/1", Agreement.UNCALLED),
        ("1/.", "0/0", Agreement.MISMATCH),  # the called haplotype already contradicts
        # A haploid call against the same allele's homozygote: every copy holds it on both (F22).
        ("1", "1/1", Agreement.MATCH),
        ("0", "0/0", Agreement.MATCH),
        ("1", "0/1", Agreement.MISMATCH),  # a haploid call against a het: they disagree
        ("0", "1/1", Agreement.MISMATCH),
        ("1", "1/.", Agreement.UNCALLED),  # 1/1 or 1/0: not decided
        ("1", "0/.", Agreement.MISMATCH),  # neither completion is a homozygote of the allele
    ]
    positions = [20 + 30 * i for i in range(len(cases))]
    a = facet(tmp_path, "a", [snv("1", p, ga) for p, (ga, _, _) in zip(positions, cases)], store)
    b = facet(tmp_path, "b", [snv("1", p, gb) for p, (_, gb, _) in zip(positions, cases)], store)
    result = concordance(a, b)
    sites = result.sites.collect()
    assert sites.schema == SITES
    assert sites["pos"].to_list() == positions
    assert sites["agreement"].to_list() == [want.value for *_, want in cases]
    assert set(sites["key"].to_list()) == {"position"}
    assert set(sites["basis"].to_list()) == {"hard"}
    assert sites["p_same"].null_count() == sites.height
    # Copies are the allele's count in each genotype, null where a haplotype is uncalled.
    expect_a = [None if "." in ga else ga.count("1") for ga, _, _ in cases]
    assert sites["a_copies"].to_list() == expect_a
    # The ploidy is a flag of its own, beside the agreement.
    assert sites["ploidy_differs"].to_list() == [len(ga.split("/")) != len(gb.split("/")) for ga, gb, _ in cases]
    flagged = result.summary.filter(pl.col("ploidy_differs"))
    assert int(flagged["alleles"].sum()) == sum(len(ga.split("/")) != len(gb.split("/")) for ga, gb, _ in cases)


def test_a_haploid_call_is_graded_against_a_diploid_one_by_the_share_of_copies(tmp_path: Path, store: ReferenceStore) -> None:
    # Haploid `k` copies are the same genotype as diploid `2k`: p_same = pa(0) pb(0) + pa(1) pb(2) (F22).
    pl_a, pl_b = [60, 0], [70, 30, 0]
    a = facet(tmp_path, "a", [snv("X", 100, "1", PL=",".join(map(str, pl_a))), snv("X", 200, "0/1")], store)
    b = facet(tmp_path, "b", [snv("X", 100, "1/1", PL=",".join(map(str, pl_b)))], store)
    sites = {row["pos"]: row for row in concordance(a, b).sites.collect().iter_rows(named=True)}
    pa, pb = _flat(pl_a), _flat(pl_b)
    assert (sites[100]["agreement"], sites[100]["ploidy_differs"], sites[100]["basis"]) == ("match", True, "gl_flat_prior")
    assert sites[100]["p_same"] == pytest.approx(pa[0] * pb[0] + pa[1] * pb[2], rel=1e-6)
    # A one-sided allele has no second genotype: whether the ploidies differ is unknown.
    assert (sites[200]["agreement"], sites[200]["ploidy_differs"]) == ("only_a", None)


def test_a_shifted_deletion_meets_its_twin_by_vrs_id(tmp_path: Path, store: ReferenceStore) -> None:
    # One CA unit deleted from the repeat, written left-aligned in `a` and at the repeat's right end in `b`.
    left = REPEAT_AT - 1
    right = REPEAT_AT + 7
    left_ref, right_ref = base("1", left, 3), base("1", right, 3)
    seq = SEQ["1"]
    # Both spellings give the same haplotype: that is what makes them one allele.
    assert seq[: left] + seq[left + 2 :] == seq[: right] + seq[right + 2 :]
    a_rec = [("1", left, left_ref, left_ref[0], "0/1", {})]
    b_rec = [("1", right, right_ref, right_ref[0], "0/1", {})]

    unminted = concordance(facet(tmp_path, "a0", a_rec, store), facet(tmp_path, "b0", b_rec, store)).sites.collect()
    assert unminted["agreement"].to_list() == ["only_a", "only_b"]

    minted = concordance(facet(tmp_path, "a", a_rec, store, mint=True), facet(tmp_path, "b", b_rec, store, mint=True)).sites.collect()
    assert minted.height == 1
    row = minted.row(0, named=True)
    assert (row["key"], row["agreement"], row["a_pos"], row["b_pos"]) == ("vrs", "match", left, right)
    assert row["variant_class"] == "indel"
    assert row["vrs_allele_id"] is not None


def test_an_allele_the_other_facet_does_not_state_is_read_against_its_row_there(tmp_path: Path, store: ReferenceStore) -> None:
    ref = base("1", 300)
    g, t = sorted({other(ref), other(ref, skip=other(ref))})
    mono = base("1", 400)
    a = facet(tmp_path, "a", [("1", 300, ref, f"{g},{t}", "1/2", {}), snv("1", 400, "0/1"), snv("1", 500, "0/1"), snv("1", 600, "0/1")], store)
    b = facet(
        tmp_path,
        "b",
        [("1", 300, ref, g, "0/1", {}), ("1", 400, mono, ".", "0/0", {}), ("1", 500, base("1", 500), f"{other(base('1', 500))}", "./.", {})],
        store,
    )
    sites = concordance(a, b).sites.collect()
    by = {(row["pos"], row["alt"]): row for row in sites.iter_rows(named=True)}
    assert (by[(300, g)]["key"], by[(300, g)]["agreement"]) == ("position", "match")
    # `b` wrote only G at 300: its genotype holds no T, which `a` called once.
    t_row = by[(300, t)]
    assert (t_row["key"], t_row["agreement"], t_row["absence"], t_row["a_copies"], t_row["b_copies"]) == ("site", "mismatch", "other_alleles", 1, 0)
    assert by[(400, other(mono))]["agreement"] == "mismatch" and by[(400, other(mono))]["b_gt_alleles"] == [mono, mono]
    # 500: the same allele, no-called in b. 600: nothing in b at all, and b's absence says nothing.
    assert by[(500, other(base("1", 500)))]["agreement"] == "uncalled"
    lone = by[(600, other(base("1", 600)))]
    assert (lone["agreement"], lone["key"], lone["absence"], lone["basis"]) == ("only_a", None, "unknown", None)


def test_a_row_over_another_span_is_not_read_for_copies(tmp_path: Path, store: ReferenceStore) -> None:
    # `a` calls an SNV at 100; `b` wrote one row there, an MNV over two bases (a haplotype caller's
    # complex allele). Its genotype holds no allele of a one-base span, so it says nothing about the
    # SNV's copies: not a mismatch.
    ref2 = base("1", 100, 2)
    a = facet(tmp_path, "a", [snv("1", 100, "0/1")], store)
    b = facet(tmp_path, "b", [("1", 100, ref2, other(ref2[0]) + other(ref2[1]), "0/1", {})], store)
    rows = {row["alt"]: row for row in concordance(a, b).sites.collect().iter_rows(named=True)}
    lone = rows[other(base("1", 100))]
    assert (lone["agreement"], lone["key"], lone["absence"], lone["b_copies"], lone["b_gt_alleles"]) == ("only_a", None, "other_alleles", None, None)


ANCHOR = 100
"""On contig 2: the base an insertion is anchored on, where the other facet wrote one SNV row."""


def _insertion(pos: int, gt: str) -> Record:
    ref = base("2", pos)
    return ("2", pos, ref, ref + other(base("2", pos + 1)) * 2, gt, {})


def _deletion(pos: int, gt: str) -> Record:
    ref = base("2", pos, 3)
    return ("2", pos, ref, ref[0], gt, {})


def _whole_genome(tmp_path: Path, store: ReferenceStore, at_anchor: Record) -> Loaded:
    """A facet that carries SNVs and indels (both in `variant_classes`), with `at_anchor` at ANCHOR."""
    return facet(tmp_path, "wgs", [at_anchor, snv("2", 300, "0/1"), _deletion(500, "0/1")], store)


def _one_sided_side(sites: pl.DataFrame, alt: str) -> dict:
    return sites.filter((pl.col("pos") == ANCHOR) & (pl.col("alt") == alt)).row(0, named=True)


@pytest.mark.parametrize("wgs_first", [True, False])
def test_an_snv_only_facet_row_says_nothing_of_an_insertion_anchored_on_it(tmp_path: Path, store: ReferenceStore, wgs_first: bool) -> None:
    """RM299. A facet whose rows carry no indel (an array export, a genome cut to its SNVs) wrote an SNV
    row at the base an insertion of the other facet is anchored on. That row says nothing of the
    insertion: the allele stays one-sided (`class_not_carried`), never a mismatch of zero copies. The
    other way round is unchanged: the whole genome carries SNVs, so its insertion row is read for the
    SNV facet's allele. Either facet may be given first."""
    insertion = _insertion(ANCHOR, "0/1")
    wgs = _whole_genome(tmp_path, store, insertion)
    snv_only = facet(tmp_path, "array", [snv("2", ANCHOR, "0/1"), snv("2", 300, "0/1"), snv("2", 700, "1/1")], store)
    assert {entry["variant_class"] for entry in snv_only.facets.collect()["variant_classes"][0]} == {"snv"}
    a, b = (wgs, snv_only) if wgs_first else (snv_only, wgs)
    result = concordance(a, b)
    sites = result.sites.collect()
    wgs_side, silent = ("a", "b") if wgs_first else ("b", "a")
    lone = _one_sided_side(sites, insertion[3])
    assert (lone["variant_class"], lone["key"], lone["agreement"], lone["absence"], lone["basis"]) == (
        "indel", None, f"only_{wgs_side}", "class_not_carried", None,
    )  # fmt: skip
    assert (lone[f"{wgs_side}_copies"], lone[f"{silent}_copies"], lone[f"{silent}_gt_alleles"], lone[f"{silent}_pos"]) == (1, None, None, None)
    assert any("carries no allele of that class" in line and "indel" in line for line in result.warnings)
    # The SNV facet's own allele at the anchor is read against the whole genome's row, as before.
    own = _one_sided_side(sites, other(base("2", ANCHOR)))
    assert (own["key"], own["agreement"], own["absence"], own[f"{wgs_side}_copies"]) == ("site", "mismatch", "other_alleles", 0)
    # No allele of the class the SNV facet lacks is counted as called by both.
    indels = sites.filter(pl.col("variant_class") == "indel")
    assert set(indels["agreement"].to_list()) == {f"only_{wgs_side}"}


def test_an_indel_only_facet_row_says_nothing_of_an_snv_at_its_anchor(tmp_path: Path, store: ReferenceStore) -> None:
    """The mirror: a facet that carries only indels wrote an insertion row at a base where the other
    facet calls an SNV. The SNV stays one-sided; the insertion is read against the SNV facet's row,
    since that facet carries indels."""
    wgs = _whole_genome(tmp_path, store, snv("2", ANCHOR, "0/1"))
    insertion = _insertion(ANCHOR, "0/1")
    indel_only = facet(tmp_path, "indels", [insertion, _deletion(500, "0/1"), _deletion(900, "1/1")], store)
    assert {entry["variant_class"] for entry in indel_only.facets.collect()["variant_classes"][0]} == {"indel"}
    sites = concordance(wgs, indel_only).sites.collect()
    lone = _one_sided_side(sites, other(base("2", ANCHOR)))
    assert (lone["variant_class"], lone["key"], lone["agreement"], lone["absence"], lone["a_copies"], lone["b_copies"]) == (
        "snv", None, "only_a", "class_not_carried", 1, None,
    )  # fmt: skip
    read = _one_sided_side(sites, insertion[3])
    assert (read["key"], read["agreement"], read["absence"], read["a_copies"], read["b_copies"]) == ("site", "mismatch", "other_alleles", 0, 1)


def test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue(tmp_path: Path, store: ReferenceStore) -> None:
    """A genome cut to its SNVs (`.snp.` names the cut; the rows are too few to settle it) keeps an
    indel residue, so `indel` is among its `variant_classes`; the filter alone says its rows speak for
    no indel, as `absence_is_reference` reads its silence (`class_cut_by_filter`)."""
    insertion = _insertion(ANCHOR, "0/1")
    wgs = _whole_genome(tmp_path, store, insertion)
    cut = facet(tmp_path, "cut.snp", [snv("2", ANCHOR, "0/0", alt=other(base("2", ANCHOR))), snv("2", 300, "0/1"), _deletion(900, "0/1")], store)
    row = cut.facets.collect().row(0, named=True)
    assert row["content_filter"] == "snv_only"
    assert {entry["variant_class"] for entry in row["variant_classes"]} == {"snv", "indel"}
    lone = _one_sided_side(concordance(wgs, cut).sites.collect(), insertion[3])
    assert (lone["key"], lone["agreement"], lone["absence"], lone["b_copies"]) == (None, "only_a", "class_not_carried", None)


def test_a_facet_that_carries_the_class_is_read_as_before(tmp_path: Path, store: ReferenceStore) -> None:
    """The control: the other facet carries indels (one elsewhere, no filter), so its SNV row at the
    anchor is read for the insertion: zero copies, a mismatch. And a facet whose classes were not
    counted (null `variant_classes`, a genotype table whose REF was read on no row) keeps that reading:
    not counted is unknown, not a class it lacks, and its rows still say what they say."""
    insertion = _insertion(ANCHOR, "0/1")
    wgs = _whole_genome(tmp_path, store, insertion)
    carries = facet(tmp_path, "carries", [snv("2", ANCHOR, "0/0", alt=other(base("2", ANCHOR))), snv("2", 300, "0/1"), _deletion(900, "0/1")], store)
    read = _one_sided_side(concordance(wgs, carries).sites.collect(), insertion[3])
    assert (read["key"], read["agreement"], read["absence"], read["a_copies"], read["b_copies"]) == ("site", "mismatch", "other_alleles", 1, 0)

    snvs = facet(tmp_path, "uncounted", [snv("2", ANCHOR, "0/0", alt=other(base("2", ANCHOR))), snv("2", 300, "0/1")], store)
    classes = snvs.facets.collect_schema()["variant_classes"]
    uncounted = Loaded(facets=snvs.facets.with_columns(pl.lit(None, dtype=classes).alias("variant_classes")), calls=snvs.calls, blocks=snvs.blocks)
    read = _one_sided_side(concordance(wgs, uncounted).sites.collect(), insertion[3])
    assert (read["key"], read["agreement"], read["absence"], read["b_copies"]) == ("site", "mismatch", "other_alleles", 0)


@pytest.fixture
def grch37(tmp_path: Path) -> ReferenceStore:
    """The same sequence under an asserted GRCh37 label, which an array export's REF is read against."""
    s = ReferenceStore.open(tmp_path / "grch37")
    s.add_fasta(write_fasta(tmp_path / "grch37.fa", SEQ), assembly_label="GRCh37")
    return s


def test_a_genotype_tables_snv_row_says_nothing_of_an_insertion_anchored_on_it(tmp_path: Path, grch37: ReferenceStore) -> None:
    """RM301, RM299's rule reaching a genotype table. A 23andMe-style export has no REF or ALT at load,
    so its classes were not counted and its hom-ref SNV row at the base an insertion is anchored on read
    as zero copies of the insertion. Once `resolve_ref` reads REF its classes are counted (SNVs only),
    and that row says nothing of the insertion (`class_not_carried`), as the same export written as a
    VCF already did."""
    insertion = _insertion(ANCHOR, "0/1")
    wgs = _whole_genome(tmp_path, grch37, insertion)
    rows = [
        ("rs1", "2", ANCHOR, base("2", ANCHOR) * 2),  # hom-ref at the insertion's anchor
        ("rs2", "2", 300, base("2", 300) + other(base("2", 300))),
        ("rs3", "2", 700, other(base("2", 700)) * 2),
    ]
    path = tmp_path / "genome.txt"
    path.write_text(array_text(rows))
    table = resolve_ref(load(path), grch37)
    assert {entry["variant_class"] for entry in table.facets.collect()["variant_classes"][0]} == {"snv"}
    result = concordance(wgs, table)
    lone = _one_sided_side(result.sites.collect(), insertion[3])
    assert (lone["variant_class"], lone["key"], lone["agreement"], lone["absence"], lone["a_copies"], lone["b_copies"]) == (
        "indel", None, "only_a", "class_not_carried", 1, None,
    )  # fmt: skip
    # An array: since RM303 its row is withheld as an SNV probe's, not by the facet's classes.
    assert any("each an array probe of another class" in line and "indel" in line for line in result.warnings)


def test_a_facet_that_wrote_no_variant_allele_has_its_rows_read(tmp_path: Path, grch37: ReferenceStore) -> None:
    """Audit 18. A 23andMe-style table whose every row is hom-ref counts no class once `resolve_ref` reads
    REF (`variant_classes` is `[]`). That says nothing of which classes it carries, so its hom-ref row
    where the whole genome calls a het SNV is read: zero copies, a mismatch, never one-sided."""
    wgs = _whole_genome(tmp_path, grch37, snv("2", ANCHOR, "0/1"))
    rows = [("rs1", "2", ANCHOR, base("2", ANCHOR) * 2), ("rs2", "2", 700, base("2", 700) * 2)]
    path = tmp_path / "genome.txt"
    path.write_text(array_text(rows))
    table = resolve_ref(load(path), grch37)
    assert table.facets.collect()["variant_classes"].to_list() == [[]]
    result = concordance(wgs, table)
    read = _one_sided_side(result.sites.collect(), other(base("2", ANCHOR)))
    assert (read["variant_class"], read["key"], read["agreement"], read["absence"], read["a_copies"], read["b_copies"]) == (
        "snv", "site", "mismatch", "other_alleles", 1, 0,
    )  # fmt: skip
    assert not any("carries no allele of that class" in line for line in result.warnings)


def _complex_row(pos: int, siblings: list[str], gt: str, **extra: str) -> Record:
    """A haplotype caller's multi-allelic row over five bases at `pos`, with `siblings` as its ALTs."""
    return ("1", pos, base("1", pos, 5), ",".join(siblings), gt, extra)


def test_a_vrs_met_allele_is_read_in_terms_of_its_own_change_in_a_complex_row(tmp_path: Path, store: ReferenceStore) -> None:
    # `b` writes a haplotype as one row over r0..r4 (F21). Its ALT `x r1 r2 r3 r4` trims to `r0>x`, so its
    # VRS id is `a`'s SNV and the two meet; the genotype holds the other ALT. At 100 that ALT is
    # `x r1 r2 r3 y`, which holds `r0>x` too; at 300 it is `r0 r1 r2 r3 y`, which holds r0, a true
    # mismatch; at 500 it replaces r0 r1 with one base, another length over the allele's span, which
    # cannot be read; at 700 it deletes r4, away from the span, and holds r0.
    def five(pos: int) -> str:
        return base("1", pos, 5)

    x = {p: other(five(p)[0]) for p in (100, 300, 500, 700)}
    met = {p: x[p] + five(p)[1:] for p in x}
    sibling = {
        100: x[100] + five(100)[1:4] + other(five(100)[4]),
        300: five(300)[:4] + other(five(300)[4]),
        500: other(five(500)[0], skip=five(500)[1]) + five(500)[2:],
        700: five(700)[:4],
    }
    pl_b = [90, 60, 0, 80, 70, 99]  # over REF, sibling, met: the sibling's homozygote (1/1) by far
    gt_b = {100: "1/1", 300: "1/1", 500: "1/1", 700: "1/2"}
    b_rows = [_complex_row(p, [sibling[p], met[p]], gt_b[p], **({"PL": ",".join(map(str, pl_b))} if p in (100, 300) else {})) for p in sorted(x)]
    a_rows = [snv("1", p, "1/1", alt=x[p], PL="99,60,0") for p in (100, 300)] + [snv("1", 500, "1/1", alt=x[500]), snv("1", 700, "0/1", alt=x[700])]
    result = concordance(facet(tmp_path, "a", a_rows, store, mint=True), facet(tmp_path, "b", b_rows, store, mint=True))
    sites = {row["pos"]: row for row in result.sites.collect().iter_rows(named=True) if row["key"] == "vrs"}
    assert set(sites) == set(x)
    assert (sites[100]["agreement"], sites[100]["a_copies"], sites[100]["b_copies"]) == ("match", 2, 2)
    # The graded comparison reads the same: b's likelihood sits on two copies of the change.
    carry = [0, 1, 1]  # copies of `r0>x` that REF, the sibling and the met ALT each hold
    order = sorted(itertools.combinations_with_replacement(range(3), 2), key=lambda jk: (jk[1], jk[0]))
    pb = [sum(w for w, (j, k) in zip(_flat(pl_b), order) if carry[j] + carry[k] == n) for n in range(3)]
    pa = _flat([99, 60, 0])
    assert sites[100]["basis"] == "gl_flat_prior"
    assert sites[100]["p_same"] == pytest.approx(sum(p * q for p, q in zip(pa, pb)), rel=1e-6)
    assert (sites[300]["agreement"], sites[300]["b_copies"]) == ("mismatch", 0)
    assert (sites[500]["agreement"], sites[500]["b_copies"]) == ("unreadable", None)
    assert any("unreadable" in line for line in result.warnings)
    assert (sites[700]["agreement"], sites[700]["b_copies"]) == ("match", 1)


def test_a_multi_allelic_indel_row_reads_its_other_length_as_another_allele(tmp_path: Path, store: ReferenceStore) -> None:
    # At the CA repeat, `b` writes a deletion and an insertion of one unit in one row, GT 1/2. The
    # insertion is another allele of the site, not unreadable: one copy of the deletion, as `a` says.
    anchor = REPEAT_AT - 1
    ref = base("1", anchor, 3)
    a = facet(tmp_path, "a", [("1", anchor, ref, ref[0], "0/1", {})], store, mint=True)
    b = facet(tmp_path, "b", [("1", anchor, ref, f"{ref[0]},{ref}CA", "1/2", {})], store, mint=True)
    sites = concordance(a, b).sites.collect()
    deletion = sites.filter(pl.col("key") == "vrs").row(0, named=True)
    assert (deletion["agreement"], deletion["a_copies"], deletion["b_copies"]) == ("match", 1, 1)


def test_a_silent_facet_says_what_its_absence_means(tmp_path: Path, store: ReferenceStore) -> None:
    a = facet(tmp_path, "a", [snv("1", 100, "0/1"), snv("1", 200, "0/1"), snv("1", 900, "0/1"), snv("2", 50, "0/1")], store)
    gvcf = [
        ("1", 90, base("1", 90), "<*>", "0/0", {"END": "150"}),
        ("1", 190, base("1", 190), "<*>", "./.", {"END": "210"}),
        snv("1", 1200, "0/1"),
    ]
    b_gvcf = facet(tmp_path, "b", gvcf, store)
    by_pos = {row["pos"]: row["absence"] for row in concordance(a, b_gvcf).sites.collect().iter_rows(named=True) if row["agreement"] == "only_a"}
    assert by_pos[100] == "ref_block" and by_pos[200] == "no_call_block"
    assert by_pos[900] == "unknown"  # a gVCF decides per position, and no block covers 900

    # The same silence in a whole-genome callset without blocks reads as reference for a class it called.
    plain = facet(tmp_path, "plain", [snv("1", 1200, "0/1")], store)
    wgs = Loaded(facets=plain.facets.with_columns(pl.lit("weak_reference").cast(plain.facets.collect_schema()["absence_means"]).alias("absence_means")), calls=plain.calls, blocks=plain.blocks)
    read = {row["pos"]: row["absence"] for row in concordance(a, wgs).sites.collect().iter_rows(named=True) if row["agreement"] == "only_a"}
    assert read[100] == read[900] == "reference"
    # Contig 2 is in b's header, so its silence there counts too; a contig it never declared would not.
    assert read[50] == "reference"
    undeclared = facet(tmp_path, "nohead", [snv("1", 1200, "0/1")], store)
    calls_only = Loaded(
        facets=wgs.facets.with_columns(pl.lit(None).cast(wgs.facets.collect_schema()["header_contigs"]).alias("header_contigs")),
        calls=undeclared.calls,
        blocks=undeclared.blocks,
    )
    result = concordance(a, calls_only)
    read = {row["pos"]: row["absence"] for row in result.sites.collect().iter_rows(named=True) if row["agreement"] == "only_a"}
    assert read[50] == "unknown" and read[100] == "reference"
    assert any("neither declared nor called" in line for line in result.warnings)


def test_every_overlapping_block_of_the_other_facet_is_read(tmp_path: Path, store: ReferenceStore) -> None:
    """Blocks that overlap (a lifted gVCF keeps them: two source regions a chain sends to one place):
    a `ref` block 90–300 and a `no_call` block 120–150 inside it. The block over a position was the last
    one starting at or before it, so at 200, past the inner block's end, the outer block was missed and
    the allele read `unknown`. Inside both, the nearest-starting block answers, as `reference_support`."""
    a = facet(tmp_path, "a", [snv("1", 100, "0/1"), snv("1", 130, "0/1"), snv("1", 200, "0/1"), snv("1", 400, "0/1")], store)
    gvcf = [("1", 90, base("1", 90), "<*>", "0/0", {"END": "300"}), ("1", 120, base("1", 120), "<*>", "./.", {"END": "150"}), snv("1", 1200, "0/1")]
    b = facet(tmp_path, "b", gvcf, store)
    by_pos = {row["pos"]: row["absence"] for row in concordance(a, b).sites.collect().iter_rows(named=True) if row["agreement"] == "only_a"}
    assert by_pos == {100: "ref_block", 130: "no_call_block", 200: "ref_block", 400: "unknown"}


def block(start: int, end: int, gt: str = "0/0") -> Record:
    """A gVCF block on contig 1 over `start..end`: `ref` for `0/0`, `no_call` for `./.`."""
    return ("1", start, base("1", start), "<*>", gt, {"END": str(end)})


def span_allele(pos: int, length: int, kind: str) -> Record:
    """A `0/1` allele on contig 1 whose REF is `length` bases at `pos`: a deletion to the first base, an
    MNV changing every base, or an insertion after the one base at `pos`."""
    ref = base("1", pos, length)
    alt = {"deletion": ref[0], "mnv": "".join(other(b) for b in ref), "insertion": ref + other(base("1", pos + 1)) * 2}[kind]
    return ("1", pos, ref, alt, "0/1", {})


def test_a_block_speaks_for_a_deletion_or_an_mnv_only_over_its_whole_ref_span(tmp_path: Path, store: ReferenceStore) -> None:
    """RM329, the pm's case (docs/proposals/PROPOSAL_SURVEY_FINDINGS.md § 1.1). `b`'s `ref` block over the
    first bases of `a`'s deletion said nothing of the bases it deletes after them, yet `b`'s silence read
    `ref_block`, which the atlas counts as a one-sided reference. A no-call or uncovered base anywhere in
    the REF span now withholds it (`no_call_block`, else `unknown`), as `query` already answered; a span
    every base of which a `ref` block covers, one block or several, is still `ref_block`; an insertion's
    span is its anchor base, as before."""
    a_rows = [
        span_allele(100, 5, "deletion"),  # b: ref 100-101, no_call 102-104 (the pm's case)
        span_allele(200, 5, "deletion"),  # b: ref 200-201, nothing over 202-204 (the pm's case)
        span_allele(300, 5, "deletion"),  # b: one ref block over all of it
        span_allele(400, 5, "deletion"),  # b: two ref blocks tiling it, split at 402/403
        span_allele(600, 1, "insertion"),  # b: a ref block ending at the anchor
        span_allele(700, 3, "mnv"),  # b: ref 690-700 and 702-710, nothing over 701
        span_allele(800, 5, "deletion"),  # b: ref 790-803, no_call over the last base only
        snv("1", 1200, "0/1"),
    ]
    b_rows = [
        block(100, 101), block(102, 104, "./."),
        block(200, 201),
        block(290, 310),
        block(390, 402), block(403, 420),
        block(590, 600),
        block(690, 700), block(702, 710),
        block(790, 803), block(804, 804, "./."),
        snv("1", 1200, "0/1"),
    ]  # fmt: skip
    a, b = facet(tmp_path, "a", a_rows, store), facet(tmp_path, "b", b_rows, store)
    result = concordance(a, b)
    by_pos = {row["pos"]: row["absence"] for row in result.sites.collect().iter_rows(named=True) if row["agreement"] == "only_a"}
    assert by_pos == {100: "no_call_block", 200: "unknown", 300: "ref_block", 400: "ref_block", 600: "ref_block", 700: "unknown", 800: "no_call_block"}
    assert any(line.startswith("4 ") and "part of their REF span only" in line for line in result.warnings)
    # `query`, asked of `b` at each allele, already read the whole span: carried unknown at each.
    answers = {pos: query(b).carries(chrom="1", pos=pos, ref=ref, alt=alt)[0] for _, pos, ref, alt, _, _ in a_rows[:-1]}
    assert all(answers[pos].carried is None for pos in by_pos)
    assert {pos: answers[pos].basis for pos in (100, 200, 700, 800)} == {
        100: PresenceBasis.NO_CALL_BLOCK, 200: PresenceBasis.REF_BLOCK, 700: PresenceBasis.REF_BLOCK, 800: PresenceBasis.NO_CALL_BLOCK,
    }  # fmt: skip


def _flat(pl_values: list[int]) -> list[float]:
    weights = [10 ** (-v / 10) for v in pl_values]
    total = sum(weights)
    return [w / total for w in weights]


def _diploid_copies(n: int, allele: int) -> list[int]:
    """Copies of `allele` in each diploid genotype of `n` alleles, in VCF order."""
    order = sorted(itertools.combinations_with_replacement(range(n), 2), key=lambda jk: (jk[1], jk[0]))
    return [(j == allele) + (k == allele) for j, k in order]


def test_graded_comparison_where_both_rows_carry_one_kind_of_vector(tmp_path: Path, store: ReferenceStore) -> None:
    gp_a, gp_b = [0.1, 0.8, 0.1], [0.2, 0.6, 0.2]
    pl_a, pl_b = [20, 0, 200], [0, 10, 90]
    multi_ref = base("1", 700)
    g, t = sorted({other(multi_ref), other(multi_ref, skip=other(multi_ref))})
    pl_multi = [40, 0, 60, 15, 30, 90]  # over REF, G, T
    a = facet(
        tmp_path,
        "a",
        [
            snv("1", 100, "0/1", GP=",".join(map(str, gp_a))),
            snv("1", 200, "0/1", PL=",".join(map(str, pl_a))),
            snv("1", 300, "0/1", PL="20,0,200"),  # likelihoods here, posteriors in b: never compared
            ("1", 700, multi_ref, f"{g},{t}", "0/1", {"PL": ",".join(map(str, pl_multi))}),
        ],
        store,
    )
    b = facet(
        tmp_path,
        "b",
        [
            snv("1", 100, "0/1", GP=",".join(map(str, gp_b))),
            snv("1", 200, "0/1", PL=",".join(map(str, pl_b))),
            snv("1", 300, "0/1", GP="0.1,0.8,0.1"),
            ("1", 700, multi_ref, g, "0/1", {"PL": "30,0,50"}),
        ],
        store,
    )
    sites = {row["pos"]: row for row in concordance(a, b).sites.collect().iter_rows(named=True) if row["alt"] != t}
    assert sites[100]["basis"] == "gp"
    assert sites[100]["p_same"] == pytest.approx(sum(x * y for x, y in zip(gp_a, gp_b)))
    assert sites[200]["basis"] == "gl_flat_prior"
    assert sites[200]["p_same"] == pytest.approx(sum(x * y for x, y in zip(_flat(pl_a), _flat(pl_b))), rel=1e-6)
    assert (sites[300]["basis"], sites[300]["p_same"]) == ("hard", None)
    # The multi-allelic row's likelihoods summed over the genotypes with each number of copies of G.
    copies = _diploid_copies(3, 1)
    pa = [sum(p for p, c in zip(_flat(pl_multi), copies) if c == k) for k in range(3)]
    pb = _flat([30, 0, 50])
    assert sites[700]["basis"] == "gl_flat_prior"
    assert sites[700]["p_same"] == pytest.approx(sum(x * y for x, y in zip(pa, pb)), rel=1e-6)
    assert all(0.0 <= row["p_same"] <= 1.0 for row in sites.values() if row["p_same"] is not None)
    assert math.isclose(sum(pa), 1.0)


def test_summary_counts_every_allele_and_excluded_alleles_are_counted(tmp_path: Path, store: ReferenceStore) -> None:
    a = facet(
        tmp_path,
        "a",
        [
            snv("1", 100, "0/1"),
            snv("1", 200, "1/1"),
            ("1", 300, base("1", 300), "<DEL>", "0/1", {}),
            ("1", 400, base("1", 400), f"{other(base('1', 400))},*", "1/2", {}),
            ("1", 450, base("1", 450, 3), base("1", 450), "0/1", {}),
        ],
        store,
    )
    b = facet(tmp_path, "b", [snv("1", 100, "0/1"), snv("1", 200, "0/1"), ("1", 300, base("1", 300), f"{other(base('1', 300))},<*>", "0/1", {})], store)
    result = concordance(a, b)
    sites = result.sites.collect()
    assert result.summary.schema == SUMMARY
    assert int(result.summary["alleles"].sum()) == sites.height
    assert result.summary.equals(summarize(sites))
    excluded = {(row["facet"], row["reason"]): row["alleles"] for row in result.excluded.iter_rows(named=True)}
    # The `<DEL>` is compared by extent (RM282), so it is no longer left out; b has no SV, so it is `a`'s alone.
    assert excluded == {("a", "spanning_deletion"): 1, ("b", "unspecified"): 1}
    assert sites.filter(pl.col("alt") == "<DEL>").select("agreement", "absence", "sv_kind").rows() == [("only_a", "unknown", "DEL")]
    by_class = result.summary.group_by("variant_class").agg(pl.col("alleles").sum())
    assert dict(by_class.iter_rows()) == dict(sites.group_by("variant_class").len().iter_rows())


def test_region_keeps_alleles_inside_its_closed_intervals(tmp_path: Path, store: ReferenceStore) -> None:
    positions = list(range(50, 1500, 50))
    a = facet(tmp_path, "a", [snv("1", p, "0/1") for p in positions], store)
    b = facet(tmp_path, "b", [snv("1", p, "0/1") for p in positions[::2]], store)
    region = pl.DataFrame({"chrom": ["chr1", "1", "1"], "pos": [100, 140, 1000], "end_pos": [150, 400, 1000]})
    inside = {p for p in positions if 100 <= p <= 400 or p == 1000}
    sites = concordance(a, b, region=region).sites.collect()
    assert set(sites["pos"].to_list()) == inside
    assert set(concordance(a, b).sites.collect()["pos"].to_list()) == set(positions)


def test_the_result_is_deterministic_and_in_canonical_order(tmp_path: Path, store: ReferenceStore) -> None:
    records = [snv(c, p, "0/1") for c in ("X", "2", "1") for p in (700, 30, 300)]
    a = facet(tmp_path, "a", records, store)
    b = facet(tmp_path, "b", records[::-2], store)
    first = concordance(a, b).sites.collect()
    assert first.equals(concordance(a, b).sites.collect())
    keys = list(zip(first["chrom"].to_list(), first["pos"].to_list()))
    rank = {"1": 0, "2": 1, "X": 22}
    assert keys == sorted(keys, key=lambda k: (rank[k[0]], k[1]))


def _masked(seq: str, start: int, length: int) -> str:
    """`seq` with `length` bases from 1-based `start` hard-masked to `N`, as an edition masks a region."""
    return seq[: start - 1] + "N" * length + seq[start - 1 + length :]


EDITIONS = "read both facets' REF against one collection"
LIFT = "lift one onto the other's assembly"

# The second collection, beside SEQ, and the hint its refusal gives. Equal lengths with other bases are
# one assembly's coordinates read from another edition (the analysis set's masks and IUPAC codes written
# as N, RM322); a length that differs is another assembly; no primary contig in both says neither.
SECOND_COLLECTIONS = {
    "masked_at_equal_lengths": (dict(SEQ, **{"1": _masked(SEQ["1"], 600, 300), "X": _masked(SEQ["X"], 1, 50)}), EDITIONS),
    "one_base_at_equal_length": (dict(SEQ, **{"1": SEQ["1"][:99] + other(SEQ["1"][99]) + SEQ["1"][100:]}), EDITIONS),
    "longer": (dict(SEQ, **{"1": SEQ["1"] + "ACGTACGTAC"}), LIFT),
    "one_masked_one_longer": (dict(SEQ, **{"1": _masked(SEQ["1"], 600, 300), "2": SEQ["2"][:-10]}), LIFT),
    "no_primary_contig_in_both": ({"5": "".join(RNG.choice("ACGT") for _ in range(900))}, LIFT),
}


@pytest.mark.parametrize("case", sorted(SECOND_COLLECTIONS))
def test_two_collections_differing_on_a_primary_contig_are_refused_with_the_way_out(tmp_path: Path, store: ReferenceStore, case: str) -> None:
    second, hint = SECOND_COLLECTIONS[case]
    a = facet(tmp_path, "a", [snv("1", 100, "0/1")], store)
    digest_b = store.add_fasta(write_fasta(tmp_path / "second.fa", second))
    # A row the second collection reads: outside every mask, on a contig it holds.
    chrom = "1" if "1" in second else "5"
    ref = second[chrom][199]
    records: list[Record] = [(chrom, 200, ref, other(ref), "0/1", {})]
    b_raw = load(write_vcf(tmp_path / "b.vcf", records, contigs={name: len(seq) for name, seq in second.items()}))
    b = resolve_ref(b_raw, store, collection=digest_b)
    with pytest.raises(ReferenceMismatchError) as refused:
        concordance(a, b, reference=store)
    message = str(refused.value)
    assert hint in message
    if hint == EDITIONS:
        assert "as loaded" in message
    assert ({EDITIONS, LIFT} - {hint}).pop() not in message


def test_the_editions_hint_is_the_way_out(tmp_path: Path, store: ReferenceStore) -> None:
    """The way the hint names works: b as loaded, read against a's collection, is compared. A facet
    already read cannot be read again (`resolve_ref` refuses it), so the hint says "as loaded"."""
    second, _ = SECOND_COLLECTIONS["masked_at_equal_lengths"]
    a = facet(tmp_path, "a", [snv("1", 100, "0/1")], store)
    digest_a = a.facets.collect()["ref_seqcol_digest"][0]
    store.add_fasta(write_fasta(tmp_path / "second.fa", second))
    b_raw = load(write_vcf(tmp_path / "b.vcf", [snv("1", 100, "0/1")]))
    result = concordance(a, resolve_ref(b_raw, store, collection=digest_a), reference=store)
    assert result.sites.collect().select("chrom", "pos", "agreement").rows() == [("1", 100, "match")]


def test_two_collections_sharing_sequences_compare_the_shared_contigs(tmp_path: Path, store: ReferenceStore) -> None:
    a = facet(tmp_path, "a", [snv("1", 100, "0/1"), snv("2", 100, "0/1")], store)
    # UCSC-style names over the same contig 1 and X, contig 2 left out: one sequence, another collection.
    ucsc = {"chr1": SEQ["1"], "chrX": SEQ["X"]}
    digest = store.add_fasta(write_fasta(tmp_path / "ucsc.fa", ucsc))
    b_loaded = load(write_vcf(tmp_path / "b.vcf", [("chr1", 100, base("1", 100), other(base("1", 100)), "0/1", {})], contigs={k: len(v) for k, v in ucsc.items()}))
    b = resolve_ref(b_loaded, store, collection=digest)
    result = concordance(a, b, reference=store)
    sites = result.sites.collect()
    assert sites.select("chrom", "pos", "agreement").rows() == [("1", 100, "match")]
    assert dict(((r["facet"], r["reason"]), r["alleles"]) for r in result.excluded.iter_rows(named=True)) == {("a", "contig_not_shared"): 1}


def test_unread_ref_and_several_facets_are_refused(tmp_path: Path, store: ReferenceStore) -> None:
    raw = load(write_vcf(tmp_path / "a.vcf", [snv("1", 100, "0/1")]))
    read = resolve_ref(raw, store)
    with pytest.raises(ValueError, match="resolve_ref"):
        concordance(raw, read)
    two = Loaded(facets=pl.concat([read.facets, raw.facets]), calls=read.calls, blocks=read.blocks)
    with pytest.raises(ValueError, match="one facet per side"):
        concordance(two, read)


def test_real_upload_against_its_own_normalized_facet(pgp_participants: Path, test_reference_dir: Path) -> None:
    """Opt-in: a PGP-HMS VCF upload, chromosome 22, against `normalize` of itself, both minted. They
    state the same genotypes, so nothing may disagree: no mismatch, no ploidy difference, no allele
    on one side only, and `uncalled` only where the parent row had several ALTs (the split writes `.`
    for the other one) or an uncalled haplotype. Aggregates only."""
    store = ReferenceStore.open(test_reference_dir)
    sizes = sorted(pgp_participants.glob("*/upload-*/*.vcf*"), key=lambda p: p.stat().st_size)
    parent = None
    for path in [p for p in sizes if p.stat().st_size > 5_000_000][:20]:
        if sniff(path).format != "vcf":
            continue
        try:
            parent = resolve_ref(load(path), store)
        except ValueError:  # ReferenceMismatchError included: not an assembly the store holds
            continue
        if parent.calls.filter(pl.col("chrom") == "22").select(pl.len()).collect().item() > 1000:
            break
        parent = None
    if parent is None:
        pytest.skip("no PGP-HMS VCF upload that resolves against the store")
    one = Loaded(facets=parent.facets, calls=parent.calls.filter(pl.col("chrom") == "22"), blocks=parent.blocks.filter(pl.col("chrom") == "22"))
    a = mint_vrs_ids(one, store)
    b = mint_vrs_ids(normalize(one, store), store)
    result = concordance(a, b)
    sites = result.sites.collect()
    counts = dict(sites.group_by("agreement").len().iter_rows())
    assert counts.get("match", 0) > 1000
    assert not {"mismatch", "unreadable", "only_a", "only_b"} & set(counts), counts
    assert not sites["ploidy_differs"].any()
    multi = (
        one.calls.filter((pl.col("alts").list.len() > 1) | pl.col("gt_alleles").list.eval(pl.element().is_null()).list.any().fill_null(True))
        .select("pos")
        .collect()["pos"]
    )
    assert set(sites.filter(pl.col("agreement") == "uncalled")["a_pos"].to_list()) <= set(multi.to_list())
    assert int(result.summary["alleles"].sum()) == sites.height


def _marked_derived(loaded: Loaded, positions: list[tuple[str, int]], value: str = "ref_block") -> Loaded:
    """`loaded` with the rows at `positions` marked as `liftover` marks a row it derived from a reference call (RM355)."""
    hit = pl.any_horizontal([(pl.col("chrom") == c) & (pl.col("pos") == p) for c, p in positions])
    basis = loaded.calls.collect_schema()["evidence_basis"]
    return Loaded(
        facets=loaded.facets,
        calls=loaded.calls.with_columns(pl.when(hit).then(pl.lit(value)).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(basis).alias("evidence_basis")),
        blocks=loaded.blocks,
        links=loaded.links,
    )


@pytest.mark.parametrize("basis", ["ref_block", "inferred_from_silence"])
def test_a_row_derived_from_a_reference_call_is_flagged_where_it_is_read(tmp_path: Path, store: ReferenceStore, basis: str) -> None:
    """RM355: a lifted facet's row derived from a reference call states the source caller's reference call, not a
    variant call. Where it meets the other facet's allele (a match, a mismatch, or the one row read for a one-sided
    allele) the site says which side's row it was, and the warnings count them; the agreement itself is unchanged.
    The facet's own rows are False, and a side with no row there null."""
    at = {"match": 100, "mismatch": 120, "own": 140, "site": 160, "alone": 180}
    a_rows = [snv("1", at["match"], "1/1"), snv("1", at["mismatch"], "1/1"), snv("1", at["own"], "0/1"), snv("1", at["site"], "0/0", alt=None)]
    b_rows = [snv("1", at["match"], "1/1"), snv("1", at["mismatch"], "0/1"), snv("1", at["own"], "0/1"),
              snv("1", at["site"], "0/1", alt=other(base("1", at["site"]), skip=a_rows[3][3])), snv("1", at["alone"], "0/1")]  # fmt: skip
    a = facet(tmp_path, "a", a_rows, store)
    b = facet(tmp_path, "b", b_rows, store)
    plain = concordance(a, b).sites.collect()
    found = concordance(_marked_derived(a, [("1", at["match"]), ("1", at["mismatch"]), ("1", at["site"])], basis), b)
    sites = found.sites.collect()
    assert plain.drop("a_derived", "b_derived").equals(sites.drop("a_derived", "b_derived")), "the agreement does not change"
    assert not plain["a_derived"].fill_null(False).any()
    flags = {(row["pos"], row["alt"]): (row["a_derived"], row["b_derived"]) for row in sites.iter_rows(named=True)}
    for pos in (at["match"], at["mismatch"]):
        assert [v for (p, _), v in flags.items() if p == pos] == [(True, False)], pos
    assert [v for (p, _), v in flags.items() if p == at["own"]] == [(False, False)]
    site = [(row["key"], row["a_derived"]) for row in sites.iter_rows(named=True) if row["pos"] == at["site"]]
    assert ("site", True) in site, "a's one row read for b's allele there is the derived row"
    assert [v for (p, _), v in flags.items() if p == at["alone"]] == [(None, False)]
    assert any("derived from a reference call or inferred from silence" in w and "facet a" in w for w in found.warnings)
