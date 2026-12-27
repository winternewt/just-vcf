"""The consensus posterior (RM280): synthetic VCF facets on a small refget store, atlases built from
stated counts.

Every expected rate comes from the counts the test writes into its atlas, and every expected posterior
from the textbook product `prior · ∏ L_f(k)` worked out here in plain Python with the rule the module
docstring states, `L(k) = (1 - e)·q(k) + e·(1 - q(k))/P`.
"""

import itertools
import math
import random
import struct
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceMismatchError, ReferenceStore, genotype_evidence, link_disagreements, load, normalize, resolve_ref
from just_vcf.atlas import CI_Z, CONFIDENCE_BANDS, NO_CONFIDENCE, RegionSet
from just_vcf.consensus import (
    ALLELE_FREQUENCIES,
    CONSENSUS_SUPPORT,
    FACET_RATES,
    FLAT_PRIOR,
    METHOD_RATES,
    AlleleFrequencyPrior,
    Consensus,
    GpReading,
    RateBasis,
    _calls,
    _posterior,
    _vector_copies,
    consensus,
    method_error_rates,
)
from just_vcf.evidence import BlockGrade
from just_vcf.links import CONSENSUS
from just_vcf.loading import Loaded
from just_vcf.person import Person
from just_vcf.schema import CALLS, FACETS
from just_vcf.store import Store, StoreConflictError, migrate_store
from test_store import SUBJECT
from test_reference import array_text
from test_store_migration import _old_store

RNG = random.Random(280)
SEQ = {"1": "".join(RNG.choice("ACGT") for _ in range(2000)), "2": "".join(RNG.choice("ACGT") for _ in range(1000))}
N = 10_000_000
"""Alleles behind every atlas row here: large enough that the Wilson floor (about 4e-7) is far below
every rate the tests state."""


def base(chrom: str, pos: int) -> str:
    return SEQ[chrom][pos - 1]


def other(b: str, skip: int = 0) -> str:
    return [x for x in "ACGT" if x != b][skip]


def write_vcf(path: Path, records: list[tuple]) -> Path:
    """`records` are `(chrom, pos, ref, alt, gt, filter, extra FORMAT fields)`."""
    keys = sorted({key for *_, extra in records for key in extra if key != "END"})
    # The file's own name in its header, so facets with the same rows are different files (`facet_id`
    # digests the bytes).
    meta = ["##fileformat=VCFv4.3", f"##test_facet={path.stem}", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items())]
    meta += [
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posteriors">',
    ]
    body = []
    for chrom, pos, ref, alt, gt, filt, extra in records:
        info = f"END={extra['END']}" if "END" in extra else "."
        values = [gt, *(extra.get(key, ".") for key in keys)]
        body.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\t{':'.join(['GT', *keys])}\t{':'.join(values)}")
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


def facet(tmp_path: Path, name: str, caller: str | None, version: str | None, records: list[tuple], store: ReferenceStore, **columns: object) -> Loaded:
    """A facet with REF read, labelled GRCh38, its caller and any other `facets` column as given."""
    loaded = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", records)), store)
    schema = loaded.facets.collect_schema()
    values = {"assembly_label": "GRCh38", "caller": caller, "caller_version": version, **columns}
    return Loaded(
        facets=loaded.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in values.items()]),
        calls=loaded.calls,
        blocks=loaded.blocks,
        links=loaded.links,
    )


def snv(chrom: str, pos: int, gt: str, filt: str = "PASS", alt: int = 0, **extra: str) -> tuple:
    return (chrom, pos, base(chrom, pos), other(base(chrom, pos), alt), gt, filt, extra)


def atlas_row(a: tuple[str, str | None], b: tuple[str, str | None], *, d: float, region: str = "all", vc: str = "snv",
              only_a: int = 0, only_b: int = 0, n: int = N, ploidy: int = 0) -> dict:  # fmt: skip
    """An atlas row of scope `carried_pass` whose genotype mismatch is `d` over `n` alleles both called,
    `ploidy` of the matches a haploid call against the same allele's homozygote (counted as a match since
    F22, as `pool_counts` writes it)."""
    assert ploidy <= n - round(d * n)
    return {
        "scope": "carried_pass", "a_caller": a[0], "a_caller_version": a[1], "b_caller": b[0], "b_caller_version": b[1],
        "region_class": region, "variant_class": vc, "match": n - round(d * n), "mismatch": round(d * n),
        "ploidy_differs": ploidy, "called_both": n, "discordant": round(d * n),
        "alleles": n + only_a + only_b, "only_a": only_a, "only_b": only_b,
    }  # fmt: skip


def atlas(*rows: dict) -> pl.DataFrame:
    counts = ("match", "mismatch", "ploidy_differs", "called_both", "discordant", "alleles", "only_a", "only_b")
    return pl.DataFrame(list(rows)).with_columns(pl.col(name).cast(pl.UInt64) for name in counts)


def floor(n: int) -> float:
    return CI_Z * CI_Z / (n + CI_Z * CI_Z)


def every_class(a: tuple, b: tuple, d: float, **kw: object) -> list[dict]:
    return [atlas_row(a, b, d=d, vc=vc, **kw) for vc in ("snv", "mnv", "indel")]


X, Y, Z = ("X", "1"), ("Y", "1"), ("Z", "1")
D_XY, D_XZ, D_YZ = 0.010, 0.030, 0.034
"""Three methods on the same reads: X errs least, Z most. Triangles give e = 0.003, 0.007, 0.027."""
TRIANGLE = atlas(*every_class(X, Y, D_XY), *every_class(X, Z, D_XZ), *every_class(Y, Z, D_YZ))
E = {"X": (D_XY + D_XZ - D_YZ) / 2, "Y": (D_XY + D_YZ - D_XZ) / 2, "Z": (D_XZ + D_YZ - D_XY) / 2}


def posterior(likelihoods: list[list[float]]) -> list[float]:
    """The flat-prior posterior from per-facet likelihood vectors."""
    logs = [sum(math.log(f[k]) for f in likelihoods) for k in range(len(likelihoods[0]))]
    top = max(logs)
    w = [math.exp(v - top) for v in logs]
    return [x / sum(w) for x in w]


def with_prior(prior: list[float], likelihoods: list[list[float]]) -> list[float]:
    """The textbook posterior: `prior(k) · ∏ L_f(k)`, normalized, in plain Python."""
    joint = [prior[k] * math.prod(f[k] for f in likelihoods) for k in range(len(prior))]
    return [x / sum(joint) for x in joint]


def hardy_weinberg(f: float, ploidy: int = 2) -> list[float]:
    """Genotype priors over copies of an ALT of frequency `f`: `(1-f)², 2f(1-f), f²`, or `1-f, f` haploid."""
    return [(1 - f) ** 2, 2 * f * (1 - f), f**2] if ploidy == 2 else [1 - f, f]


def hard(copies: int, e: float, ploidy: int = 2) -> list[float]:
    return [1 - e if k == copies else e / ploidy for k in range(ploidy + 1)]


def tempered(q: list[float], e: float) -> list[float]:
    p = len(q) - 1
    return [(1 - e) * qk + e * (1 - qk) / p for qk in q]


def flat(pl_values: list[int]) -> list[float]:
    w = [10 ** (-v / 10) for v in pl_values]
    return [x / sum(w) for x in w]


def rows_of(result: Consensus) -> list[dict]:
    calls = result.calls.collect()
    support = result.support.collect()
    assert calls.height == support.height
    return [{**c, **{f"s_{k}": v for k, v in s.items()}} for c, s in zip(calls.iter_rows(named=True), support.iter_rows(named=True))]


# --------------------------------------------------------------------------------------------------
# Rates


def test_method_rates_triangulate_three_methods() -> None:
    rates = method_error_rates(TRIANGLE)
    assert rates.schema == METHOD_RATES
    snv_all = rates.filter((pl.col("region_class") == "all") & (pl.col("variant_class") == "snv"))
    got = {r["caller"]: r for r in snv_all.iter_rows(named=True)}
    assert set(got) == {"X", "Y", "Z"}
    for caller, expected in E.items():
        assert got[caller]["genotype_attribution"] == "triangle"
        assert got[caller]["genotype_error"] == pytest.approx(expected, rel=1e-6)
        assert got[caller]["partners"] == 2


def test_method_rates_halve_a_lone_pair_and_floor_a_zero() -> None:
    lone = atlas(atlas_row(X, Y, d=0.02), atlas_row(X, Z, d=0.0, n=1000))
    rates = {r["caller"]: r for r in method_error_rates(lone).iter_rows(named=True)}
    # X has two partners but no triangle (Y and Z were never compared): the mean of its two halves.
    assert rates["X"]["genotype_attribution"] == "half_pair"
    assert rates["X"]["genotype_error"] == pytest.approx((0.01 + floor(1000)) / 2, rel=1e-9)
    assert rates["Y"]["genotype_error"] == pytest.approx(0.01, rel=1e-9)
    # Zero discordance in 1,000 alleles is not a zero rate.
    assert rates["Z"]["genotype_error"] == pytest.approx(floor(1000), rel=1e-9)


def test_silence_rate_is_directional_and_the_lowest_over_partners() -> None:
    # X is silent on 300 of Y's carried alleles and 50 of Z's; Y and Z on 100 of X's.
    rows = atlas(atlas_row(X, Y, d=0.01, only_a=100, only_b=300), atlas_row(X, Z, d=0.01, only_a=100, only_b=50))
    rates = {r["caller"]: r for r in method_error_rates(rows).iter_rows(named=True)}
    assert rates["X"]["silence_error"] == pytest.approx(min(300 / (N + 300), 50 / (N + 50)), rel=1e-9)
    assert rates["Y"]["silence_error"] == pytest.approx(100 / (N + 100), rel=1e-9)


def test_rates_by_caller_pool_versions_and_drop_self_pairs() -> None:
    rows = atlas(atlas_row(("X", "1"), ("Y", "1"), d=0.02), atlas_row(("X", "2"), ("Y", "1"), d=0.04), atlas_row(("X", "1"), ("X", "2"), d=0.5))
    by_caller = {r["caller"]: r for r in method_error_rates(rows, by="caller").iter_rows(named=True)}
    assert set(by_caller) == {"X", "Y"}
    assert by_caller["X"]["caller_version"] is None
    assert by_caller["X"]["genotype_error"] == pytest.approx(0.03 / 2, rel=1e-6)


def test_a_ploidy_difference_is_no_genotype_error() -> None:
    # A male X: half the alleles both called differ only in ploidy, `a` against `a/a`. The atlas counts
    # them as matches (F22), and the genotype rate takes them as agreement: compared over all of them,
    # the pair's discordance halved between the two.
    rows = atlas(atlas_row(X, Y, d=0.01, ploidy=N // 2))
    rates = {r["caller"]: r for r in method_error_rates(rows).iter_rows(named=True)}
    assert rates["X"]["genotype_error"] == pytest.approx(0.005, rel=1e-6)
    assert rates["X"]["compared"] == N


def test_rates_keep_only_the_asked_scope() -> None:
    rows = TRIANGLE.with_columns(pl.lit("carried").alias("scope"))
    assert method_error_rates(rows).is_empty()
    assert not method_error_rates(rows, scope="carried").is_empty()


# --------------------------------------------------------------------------------------------------
# The posterior


def three(tmp_path: Path, store: ReferenceStore, gts: tuple[str, str, str], **extra: dict) -> list[Loaded]:
    return [
        facet(tmp_path, name, caller, "1", [snv("1", 100, gt, **extra.get(name, {}))], store)
        for name, caller, gt in zip(("x", "y", "z"), ("X", "Y", "Z"), gts)
    ]


def test_three_agreeing_facets_multiply(tmp_path: Path, store: ReferenceStore) -> None:
    result = consensus(three(tmp_path, store, ("0/1", "0/1", "0/1")), atlas=TRIANGLE)
    (row,) = rows_of(result)
    expected = posterior([hard(1, E[c]) for c in "XYZ"])
    assert row["gp"] == pytest.approx(expected, rel=1e-5)
    assert row["gt"] == [0, 1] and row["s_copies"] == 1
    assert (row["s_supported"], row["s_contradicted"], row["s_silent"], row["s_facets"]) == (3, 0, 0, 3)
    assert row["s_confidence"] == pytest.approx(-10 * math.log10(1 - expected[1]), rel=1e-9)
    assert row["alts"] == [other(base("1", 100))] and row["ref"] == base("1", 100)


def test_two_against_one_where_the_lone_facet_is_better(tmp_path: Path, store: ReferenceStore) -> None:
    # X (error 0.003) says het; Y (0.007) and Z (0.027) say hom-alt. Two noisier facets still win.
    result = consensus(three(tmp_path, store, ("0/1", "1/1", "1/1")), atlas=TRIANGLE)
    (row,) = rows_of(result)
    expected = posterior([hard(1, E["X"]), hard(2, E["Y"]), hard(2, E["Z"])])
    assert row["gp"] == pytest.approx(expected, rel=1e-5)
    assert row["s_copies"] == max(range(3), key=lambda k: expected[k])
    assert (row["s_supported"], row["s_contradicted"]) == (2, 1)


def test_a_graded_facet_is_tempered_by_its_rate(tmp_path: Path, store: ReferenceStore) -> None:
    # X's likelihoods put 30 phred on het over either homozygote; Y and Z say hom-alt.
    pls = [300, 0, 300]
    result = consensus(three(tmp_path, store, ("0/1", "1/1", "1/1"), x={"PL": ",".join(map(str, pls))}), atlas=TRIANGLE)
    (row,) = rows_of(result)
    expected = posterior([tempered(flat(pls), E["X"]), hard(2, E["Y"]), hard(2, E["Z"])])
    assert row["gp"] == pytest.approx(expected, rel=1e-5)
    # Tempered, X can say no more than its rate allows, and the two others carry the site. Untempered,
    # its likelihoods alone would overrule them both.
    untempered = posterior([flat(pls), hard(2, E["Y"]), hard(2, E["Z"])])
    assert row["s_copies"] == 2 == max(range(3), key=lambda k: expected[k])
    assert max(range(3), key=lambda k: untempered[k]) == 1


def test_disagreement_is_kept_in_the_parents(tmp_path: Path, store: ReferenceStore) -> None:
    parents = three(tmp_path, store, ("0/1", "1/1", "1/1"))
    before = [p.calls.collect() for p in parents]
    result = consensus(parents, atlas=TRIANGLE)
    assert [p.calls.collect().equals(b) for p, b in zip(parents, before)] == [True, True, True]
    assert result.facets.collect()["relation"].to_list() == [CONSENSUS]
    assert result.facets.collect()["derived_from"].to_list() == [None]


def test_a_failed_filter_is_silent_unless_asked(tmp_path: Path, store: ReferenceStore) -> None:
    parents = [
        facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store),
        facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1", filt="LowQual")], store),
    ]
    (row,) = rows_of(consensus(parents, atlas=TRIANGLE))
    assert (row["s_supported"], row["s_silent"]) == (1, 1)
    assert row["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5)
    carried = TRIANGLE.with_columns(pl.lit("carried").alias("scope"))
    (row,) = rows_of(consensus(parents, atlas=carried, pass_only=False))
    assert row["s_silent"] == 0
    assert row["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(2, E["Y"])]), rel=1e-5)
    # A scope given is the scope used, whatever pass_only says.
    stated = consensus(parents, atlas=carried, scope="carried")
    assert set(stated.rates["rate_basis"].cast(pl.String).to_list()) == {RateBasis.METHOD.value}


def test_silence_reads_as_reference_only_where_absence_says_so(tmp_path: Path, store: ReferenceStore) -> None:
    silence = atlas(*every_class(X, Y, 0.01, only_a=2000, only_b=4000), *every_class(X, Z, 0.01), *every_class(Y, Z, 0.01))
    rates = {r["caller"]: r for r in method_error_rates(silence).filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1"), snv("1", 300, "0/1")], store)
    wgs = {"absence_means": "weak_reference", "variant_classes": [{"variant_class": "snv", "alleles": 2}]}
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 300, "0/1"), snv("1", 500, "0/1")], store, **wgs)
    (first, *_rest) = rows_of(consensus([x, y], atlas=silence))
    assert first["pos"] == 100
    assert (first["s_supported"], first["s_contradicted"], first["s_silent"]) == (1, 1, 0)
    expected = posterior([hard(1, rates["X"]["genotype_error"]), hard(0, rates["Y"]["silence_error"])])
    assert first["gp"] == pytest.approx(expected, rel=1e-5)
    # A content filter holds the silence back: the position is then silent on Y's side.
    cut = facet(tmp_path, "y2", "Y", "1", [snv("1", 300, "0/1"), snv("1", 500, "0/1")], store, **wgs, content_filter="snv_only")
    (first, *_rest) = rows_of(consensus([x, cut], atlas=silence))
    assert (first["s_supported"], first["s_silent"]) == (1, 1)
    # An array-like facet whose absence is unknown says nothing.
    unknown = facet(tmp_path, "y3", "Y", "1", [snv("1", 300, "0/1")], store)
    (first, *_rest) = rows_of(consensus([x, unknown], atlas=silence))
    assert first["s_silent"] == 1


def test_a_reference_block_speaks_with_its_likelihoods(tmp_path: Path, store: ReferenceStore) -> None:
    pls = [0, 30, 300]
    block = ("1", 90, base("1", 90), "<*>", "0/0", ".", {"END": "120", "PL": ",".join(map(str, pls))})
    plain = ("1", 150, base("1", 150), "<*>", "0/0", ".", {"END": "160"})
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1"), snv("1", 155, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [block, plain], store)
    rows = rows_of(consensus([x, y], atlas=TRIANGLE))
    rates = {r["caller"]: r for r in method_error_rates(TRIANGLE).filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    at = {row["pos"]: row for row in rows}
    graded = posterior([hard(1, rates["X"]["genotype_error"]), tempered(flat(pls), rates["Y"]["silence_error"])])
    assert at[100]["gp"] == pytest.approx(graded, rel=1e-5)
    asserted = posterior([hard(1, rates["X"]["genotype_error"]), hard(0, rates["Y"]["silence_error"])])
    assert at[155]["gp"] == pytest.approx(asserted, rel=1e-5)


def test_every_overlapping_block_is_read(tmp_path: Path, store: ReferenceStore) -> None:
    """Blocks that overlap (a lifted gVCF keeps them): a `ref` block 90–300 with likelihoods and a
    `no_call` block 120–150 inside it. The block over a position was the last one starting at or before
    it, so at 200, past the inner block's end, the outer block was missed and Y read as silent. Inside
    both, the nearest-starting block answers, as `reference_support`: Y called nothing there."""
    pls = [0, 30, 300]
    outer = ("1", 90, base("1", 90), "<*>", "0/0", ".", {"END": "300", "PL": ",".join(map(str, pls))})
    inner = ("1", 120, base("1", 120), "<*>", "./.", ".", {"END": "150"})
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1"), snv("1", 130, "0/1"), snv("1", 200, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [outer, inner], store)
    at = {row["pos"]: row for row in rows_of(consensus([x, y], atlas=TRIANGLE))}
    rates = {r["caller"]: r for r in method_error_rates(TRIANGLE).filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    graded = posterior([hard(1, rates["X"]["genotype_error"]), tempered(flat(pls), rates["Y"]["silence_error"])])
    for pos in (100, 200):
        assert (at[pos]["s_supported"], at[pos]["s_contradicted"], at[pos]["s_silent"]) == (1, 1, 0), pos
        assert at[pos]["gp"] == pytest.approx(graded, rel=1e-5), pos
    assert at[130]["s_silent"] == 1, "the no-call block inside answers: Y called nothing there"


def test_each_block_rule_is_how_a_reference_block_speaks(tmp_path: Path, store: ReferenceStore) -> None:
    """Desk #94 in the consensus: X states a het inside each of Y's reference blocks; Y's block speaks by
    the rule asked, and a block lacking what the rule reads speaks as zero copies, unquantified."""
    blocks = {90: (20, [0, 45, 300]), 140: (60, [0, 30, 300]), 240: (33, None), 340: (None, [0, 20, 200])}
    records = []
    for start, (gq, pls) in blocks.items():
        extra = {"END": str(start + 20)} | ({"GQ": str(gq)} if gq is not None else {}) | ({"PL": ",".join(map(str, pls))} if pls else {})
        records.append(("1", start, base("1", start), "<*>", "0/0", ".", extra))
    x = facet(tmp_path, "x", "X", "1", [snv("1", start + 10, "0/1") for start in blocks], store)
    y = facet(tmp_path, "y", "Y", "1", records, store)
    rates = {r["caller"]: r for r in method_error_rates(TRIANGLE).filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    e_x, s_y = rates["X"]["genotype_error"], rates["Y"]["silence_error"]

    def by_gq(gq: int) -> list[float]:
        error = 10 ** (-gq / 10)
        return [1 - error, error / 2, error / 2]

    def phred_ref(pls: list[int]) -> float:
        return -10 * math.log10(1 - flat(pls)[0])

    def speaks(rule: BlockGrade, gq: int | None, pls: list[int] | None) -> list[float]:
        if rule is BlockGrade.LIKELIHOODS:
            q = flat(pls) if pls else None
        elif rule is BlockGrade.GQ:
            q = by_gq(gq) if gq is not None else None
        else:
            q = None if gq is None or pls is None else (by_gq(gq) if gq < phred_ref(pls) else flat(pls))
        return tempered(q, s_y) if q is not None else hard(0, s_y)

    ids = {}
    for rule in BlockGrade:
        result = consensus([x, y], atlas=TRIANGLE, block_grade=rule)
        ids[rule] = result.facets.collect()["facet_id"].item()
        at = {row["pos"]: row for row in rows_of(result)}
        for start, (gq, pls) in blocks.items():
            expected = posterior([hard(1, e_x), speaks(rule, gq, pls)])
            assert at[start + 10]["gp"] == pytest.approx(expected, rel=1e-5), (rule, start)
            assert at[start + 10]["s_silent"] == 0
    # The rules differ where they should: GQ 20 under the PL's 45 phred, GQ 60 over its 30.
    assert speaks(BlockGrade.LOWER_OF_GQ_AND_LIKELIHOODS, 20, [0, 45, 300]) == speaks(BlockGrade.GQ, 20, [0, 45, 300])
    assert speaks(BlockGrade.LOWER_OF_GQ_AND_LIKELIHOODS, 60, [0, 30, 300]) == speaks(BlockGrade.LIKELIHOODS, 60, [0, 30, 300])
    # A rule asked by name is that rule; the default's id is the one a consensus had before the option.
    assert len(set(ids.values())) == 3
    assert consensus([x, y], atlas=TRIANGLE).facets.collect()["facet_id"].item() == ids[BlockGrade.LIKELIHOODS]


def test_gq_on_reference_reaches_the_consensus(tmp_path: Path, store: ReferenceStore) -> None:
    """Desk #95's option, end to end: Y writes hom-ref with a GQ and no likelihoods where X states a het.
    By default Y says zero copies, asserted; asked, its GQ grades that call."""
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/0", GQ="25")], store)
    (plain,) = rows_of(consensus([x, y], atlas=TRIANGLE))
    assert plain["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(0, E["Y"])]), rel=1e-5)
    (asked,) = rows_of(consensus([x, y], atlas=TRIANGLE, gq_on_reference=True))
    error = 10 ** (-25 / 10)
    assert asked["gp"] == pytest.approx(posterior([hard(1, E["X"]), tempered([1 - error, error / 2, error / 2], E["Y"])]), rel=1e-5)
    assert plain["gp"] != pytest.approx(asked["gp"], rel=1e-5)


def test_a_site_row_without_the_allele_reads_as_zero_copies(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1", alt=1)], store)
    rows = rows_of(consensus([x, y], atlas=TRIANGLE))
    assert len(rows) == 2  # two ALTs, one row each
    for row in rows:
        assert (row["s_supported"], row["s_contradicted"]) == (1, 1)


def test_an_unmeasured_method_gets_the_worst_measured_rate_and_is_counted(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    w = facet(tmp_path, "w", "W", "9", [snv("1", 100, "0/1")], store)
    result = consensus([x, w], atlas=TRIANGLE)
    (row,) = rows_of(result)
    assert row["s_defaulted"] == 1
    worst = max(E.values())
    assert row["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(1, worst)]), rel=1e-5)
    basis = result.rates.filter(pl.col("caller") == "W")["rate_basis"].unique().to_list()
    assert basis == [RateBasis.DEFAULT.value]
    assert result.rates.schema == FACET_RATES
    stated = consensus([x, w], atlas=TRIANGLE, default_rate=0.2)
    (row,) = rows_of(stated)
    assert row["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(1, 0.2)]), rel=1e-5)
    with pytest.raises(ValueError, match="default_rate"):
        consensus([x, w], atlas=None)


def test_another_version_falls_back_to_the_caller(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "7", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store)
    result = consensus([x, y], atlas=TRIANGLE)
    assert set(result.rates.filter(pl.col("caller") == "X")["rate_basis"].to_list()) == {RateBasis.CALLER.value}


def test_regions_weight_a_facet_by_its_worst_class_there(tmp_path: Path, store: ReferenceStore) -> None:
    hard_rows = [atlas_row(a, b, d=d * 10, region="difficult", vc=vc) for a, b, d in ((X, Y, D_XY), (X, Z, D_XZ), (Y, Z, D_YZ)) for vc in ("snv", "mnv", "indel")]
    easy_rows = [atlas_row(a, b, d=d / 10, region="easy", vc=vc) for a, b, d in ((X, Y, D_XY), (X, Z, D_XZ), (Y, Z, D_YZ)) for vc in ("snv", "mnv", "indel")]
    table = pl.concat([TRIANGLE, atlas(*hard_rows, *easy_rows)])
    regions = RegionSet.from_frames("test", "GRCh38", {
        "difficult": pl.DataFrame({"chrom": ["1"], "pos": [50], "end_pos": [150]}),
        "easy": pl.DataFrame({"chrom": ["1", "1"], "pos": [1, 151], "end_pos": [120, 2000]}),
    })  # fmt: skip
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1"), snv("1", 300, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1"), snv("1", 300, "1/1")], store)
    at = {row["pos"]: row for row in rows_of(consensus([x, y], atlas=table, regions=regions))}
    # 100 is in both classes: the difficult rate (the higher) weighs it. 300 is easy only.
    assert at[100]["gp"] == pytest.approx(posterior([hard(1, E["X"] * 10), hard(2, E["Y"] * 10)]), rel=1e-4)
    assert at[300]["gp"] == pytest.approx(posterior([hard(1, E["X"] / 10), hard(2, E["Y"] / 10)]), rel=1e-4)


def test_a_posterior_is_read_as_its_call_unless_asked(tmp_path: Path, store: ReferenceStore) -> None:
    gp = [0.05, 0.9, 0.05]
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1", GP=",".join(map(str, gp)))], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1")], store)
    (row,) = rows_of(consensus([x, y], atlas=TRIANGLE))
    assert row["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(2, E["Y"])]), rel=1e-5)
    assert row["s_gp_as_likelihood"] == 0
    (row,) = rows_of(consensus([x, y], atlas=TRIANGLE, gp_as=GpReading.LIKELIHOOD))
    assert row["gp"] == pytest.approx(posterior([tempered(gp, E["X"]), hard(2, E["Y"])]), rel=1e-5)
    assert row["s_gp_as_likelihood"] == 1


def frequencies(*rows: tuple[str, int, str, str, float]) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=["chrom", "pos", "ref", "alt", "alt_frequency"], orient="row")


def test_an_allele_frequency_prior_is_hardy_weinberg_where_the_table_holds_the_allele(tmp_path: Path, store: ReferenceStore) -> None:
    """Desk #96: the posterior under a caller's frequency table is `HWE(f) · ∏ L`, a multi-allelic
    position takes each ALT's own frequency, and an allele the table does not hold keeps the flat prior."""
    a0, a1 = other(base("1", 300)), other(base("1", 300), 1)
    multi_x = ("1", 300, base("1", 300), f"{a0},{a1}", "1/2", "PASS", {})
    multi_y = ("1", 300, base("1", 300), a0, "1/1", "PASS", {})
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "1/1"), multi_x, snv("1", 500, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1"), multi_y, snv("1", 500, "0/1")], store)
    f100, f_a0, f_a1 = 0.1, 0.02, 0.6
    # Lower case and a `chr` contig: the table is normalized as the frames are.
    table = frequencies(
        ("chr1", 100, base("1", 100).lower(), other(base("1", 100)).lower(), f100),
        ("1", 300, base("1", 300), a0, f_a0),
        ("1", 300, base("1", 300), a1, f_a1),
        ("1", 900, "A", "C", 0.5),
    )
    prior = AlleleFrequencyPrior(name="test catalogue r1", assembly_label="GRCh38", frequencies=table)
    assert prior.frequencies.schema == ALLELE_FREQUENCIES and prior.frequencies["chrom"].to_list() == ["1"] * 4
    result = consensus([x, y], atlas=TRIANGLE, prior=prior)
    assert result.support.collect().schema == CONSENSUS_SUPPORT
    at = {(row["pos"], row["s_alt"]): row for row in rows_of(result)}
    expected = with_prior(hardy_weinberg(f100), [hard(2, E["X"]), hard(1, E["Y"])])
    row = at[(100, other(base("1", 100)))]
    assert row["gp"] == pytest.approx(expected, rel=1e-5)
    assert row["s_confidence"] == pytest.approx(-10 * math.log10(1 - max(expected)), rel=1e-6)
    assert row["s_copies"] == max(range(3), key=lambda k: expected[k]) and row["s_prior"] == "test catalogue r1"
    # The same evidence under the flat prior says hom-alt (X errs less than Y); a rarer allele's prior
    # makes het the likelier.
    assert max(range(3), key=lambda k: posterior([hard(2, E["X"]), hard(1, E["Y"])])[k]) == 2 != row["s_copies"]
    assert at[(300, a0)]["gp"] == pytest.approx(with_prior(hardy_weinberg(f_a0), [hard(1, E["X"]), hard(2, E["Y"])]), rel=1e-5)
    assert at[(300, a1)]["gp"] == pytest.approx(with_prior(hardy_weinberg(f_a1), [hard(1, E["X"]), hard(0, E["Y"])]), rel=1e-5)
    uncovered = at[(500, other(base("1", 500)))]
    assert uncovered["s_prior"] == "flat"
    flat_result = {(r["pos"], r["s_alt"]): r for r in rows_of(consensus([x, y], atlas=TRIANGLE))}
    assert uncovered["gp"] == flat_result[(500, other(base("1", 500)))]["gp"]
    assert {r["s_prior"] for r in flat_result.values()} == {"flat"}
    assert any("3 of 4 allele(s) found in its table" in line for line in result.warnings)


def test_a_haploid_allele_takes_the_two_genotype_prior(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("2", 40, "1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("2", 40, "0")], store)
    table = frequencies(("2", 40, base("2", 40), other(base("2", 40)), 0.3))
    (row,) = rows_of(consensus([x, y], atlas=TRIANGLE, prior=AlleleFrequencyPrior(name="t", assembly_label="GRCh38", frequencies=table)))
    assert row["s_ploidy"] == 1
    assert row["gp"] == pytest.approx(with_prior(hardy_weinberg(0.3, 1), [hard(1, E["X"], 1), hard(0, E["Y"], 1)]), rel=1e-5)


def test_a_frequency_of_zero_rules_the_alt_out_without_nan(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "1/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1")], store)
    table = frequencies(("1", 100, base("1", 100), other(base("1", 100)), 0.0))
    (row,) = rows_of(consensus([x, y], atlas=TRIANGLE, prior=AlleleFrequencyPrior(name="t", assembly_label="GRCh38", frequencies=table)))
    assert row["gp"] == [1.0, 0.0, 0.0] and row["s_copies"] == 0
    assert row["s_confidence"] == math.inf and (row["s_supported"], row["s_contradicted"]) == (0, 2)


def test_the_prior_is_in_the_facet_and_named_where_it_reaches(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1", GP="0.05,0.9,0.05")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store)
    table = frequencies(("1", 100, base("1", 100), other(base("1", 100)), 0.25))
    prior = AlleleFrequencyPrior(name="t", assembly_label="GRCh38", frequencies=table)
    flat_facet = consensus([x, y], atlas=TRIANGLE).facets.collect()
    assert consensus([x, y], atlas=TRIANGLE, prior="flat").facets.collect().equals(flat_facet)
    priored = consensus([x, y], atlas=TRIANGLE, prior=prior).facets.collect()
    assert priored["facet_id"].item() != flat_facet["facet_id"].item()
    inputs = priored["derivation_inputs"].item().to_list()
    assert [i["role"] for i in inputs] == ["error_rates", "prior"]
    assert inputs[1] == {"role": "prior", "name": "t", "sha256": prior.sha256}
    other_table = AlleleFrequencyPrior(name="t", assembly_label="GRCh38", frequencies=table.with_columns(pl.lit(0.26).alias("alt_frequency")))
    assert consensus([x, y], atlas=TRIANGLE, prior=other_table).facets.collect()["facet_id"].item() != priored["facet_id"].item()
    assert flat_facet["derivation_inputs"].item().len() == 1
    warned = consensus([x, y], atlas=TRIANGLE, prior=prior, gp_as=GpReading.LIKELIHOOD)
    assert any("counts more than once" in line for line in warned.warnings)
    nowhere = AlleleFrequencyPrior(name="t", assembly_label="GRCh38", frequencies=frequencies(("1", 700, "A", "C", 0.1)))
    assert any("0 of 1 allele(s)" in line and "none matched" in line for line in consensus([x, y], atlas=TRIANGLE, prior=nowhere).warnings)


def test_an_allele_frequency_table_is_validated_and_refused_not_patched(tmp_path: Path, store: ReferenceStore) -> None:
    good = frequencies(("1", 100, "A", "C", 0.1))

    def make(frame: pl.DataFrame = good, name: str = "t", label: str = "GRCh38") -> AlleleFrequencyPrior:
        return AlleleFrequencyPrior(name=name, assembly_label=label, frequencies=frame)

    for value in (1.5, -0.1, float("nan")):
        with pytest.raises(ValueError, match="outside"):
            make(good.with_columns(pl.lit(value).alias("alt_frequency")))
    with pytest.raises(ValueError, match="another row"):
        make(frequencies(("1", 100, "A", "C", 0.1), ("chr1", 100, "a", "c", 0.2)))
    with pytest.raises(ValueError, match="lacks"):
        make(good.drop("alt_frequency"))
    with pytest.raises(ValueError, match="null"):
        make(frequencies(("1", 100, "A", None, 0.1)))
    with pytest.raises(ValueError, match="1-based"):
        make(frequencies(("1", 0, "A", "C", 0.1)))
    with pytest.raises(ValueError, match="names the default"):
        make(name="flat")
    with pytest.raises(ValueError, match="needs a name"):
        make(name=" ")
    assert make().frequencies.height == 1 and make(frequencies(("1", 100, "A", "C", 0), ("1", 100, "A", "G", 1))).frequencies.height == 2
    # Contigs typed as integers (as some catalogues write them) are names, read as the frames read them.
    assert make(good.with_columns(pl.lit(1).alias("chrom"))).frequencies.equals(make().frequencies)
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store)
    with pytest.raises(ValueError, match="the prior 't' is on GRCh37"):
        consensus([x, y], atlas=TRIANGLE, prior=make(label="GRCh37"))
    with pytest.raises(ValueError, match="prior is 'flat'"):
        consensus([x, y], atlas=TRIANGLE, prior="hardy_weinberg")


def cell(a: tuple, b: tuple, a_band: str, b_band: str, *, d: float, n: int = N) -> dict:
    """An atlas row of one cell of the two sides' confidence bands."""
    return atlas_row(a, b, d=d, n=n) | {"a_band": a_band, "b_band": b_band}


TRUE_X = {"100+": 0.001, "10-20": 0.08}
TRUE_Y = {"100+": 0.001, "40-60": 0.012}
"""Each method's error in each band of its own confidence; both at 0.1% where most confident, so the
even split in that cell is the truth."""
D_POOLED = 0.046


def banded_atlas(a: tuple = X, b: tuple = Y) -> pl.DataFrame:
    """X against Y: every cell of their bands, the disagreement the sum of the two bands' rates, and a
    600-allele cell where X is at 60 to 100 (0.4%), too few for a rate of its own."""
    true = {X: TRUE_X | {"60-100": 0.004}, Y: TRUE_Y}
    cells = [(i, j, true[X][i] + true[Y][j], N) for i in TRUE_X for j in TRUE_Y] + [("60-100", "100+", 0.005, 600)]
    rows = [cell(X, Y, i, j, d=d, n=n) if a == X else cell(Y, X, j, i, d=d, n=n) for i, j, d, n in cells]
    return atlas(*every_class(a, b, D_POOLED), *rows)


BANDED = banded_atlas()


def test_method_rates_by_band_are_the_additive_fit_of_the_cells() -> None:
    rates = method_error_rates(BANDED)
    assert rates.schema == METHOD_RATES
    snv_all = rates.filter((pl.col("region_class") == "all") & (pl.col("variant_class") == "snv"))
    got = {(r["caller"], r["confidence_band"]): r for r in snv_all.iter_rows(named=True)}
    # X's 60-100 band holds 600 alleles, under MIN_BAND_ALLELES: no rate of its own.
    assert set(got) == {("X", "all"), ("Y", "all"), *(("X", band) for band in TRUE_X), *(("Y", band) for band in TRUE_Y)}
    for caller, true in (("X", TRUE_X), ("Y", TRUE_Y)):
        for band, rate in true.items():
            assert got[(caller, band)]["genotype_error"] == pytest.approx(rate, rel=1e-6), (caller, band)
            assert got[(caller, band)]["genotype_attribution"] == "band"
            assert got[(caller, band)]["silence_error"] == got[(caller, "all")]["silence_error"]
    # The averages are the pooled rule's, as an atlas without the cells gives them.
    assert got[("X", "all")]["genotype_error"] == pytest.approx(D_POOLED / 2, rel=1e-6)
    plain = method_error_rates(atlas(*every_class(X, Y, D_POOLED)))
    assert plain.drop("confidence_band").equals(rates.filter(pl.col("confidence_band") == "all").drop("confidence_band"))
    # The same cells with the sides the other way round give the same rates.
    order = ["caller", "region_class", "variant_class", "confidence_band"]
    flipped = method_error_rates(banded_atlas(Y, X)).sort(order)
    assert flipped.drop("genotype_error").equals(rates.sort(order).drop("genotype_error"))
    assert flipped["genotype_error"].to_list() == pytest.approx(rates.sort(order)["genotype_error"].to_list(), rel=1e-9)


def test_no_band_rates_where_a_side_cannot_tell_its_rows_apart() -> None:
    # Y states no confidence on any row: X's bands could be read off, but nothing tells where the
    # pair's disagreement is Y's, so neither side is banded.
    flat_y = atlas(*every_class(X, Y, D_POOLED), *[cell(X, Y, i, "none", d=rate + 0.01) for i, rate in TRUE_X.items()])
    assert set(method_error_rates(flat_y)["confidence_band"].to_list()) == {"all"}


def test_a_row_in_a_measured_band_speaks_with_that_band_s_rate(tmp_path: Path, store: ReferenceStore) -> None:
    # X's hets: one at about 150 phred (band 100+, measured), one at 15 (band 10-20, measured), one at
    # 35 (band 30-40, not measured: X's average). Y says hom-alt at all three with no confidence (band
    # `none`, not measured: Y's average).
    pls = {100: [150, 0, 150], 200: [15, 0, 15], 300: [35, 0, 35]}
    x = facet(tmp_path, "x", "X", "1", [snv("1", pos, "0/1", PL=",".join(map(str, v))) for pos, v in pls.items()], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", pos, "1/1") for pos in pls], store)
    result = consensus([x, y], atlas=BANDED)
    at = {row["pos"]: row for row in rows_of(result)}
    average = D_POOLED / 2

    def measured(q: list[float], e_b: float) -> list[float]:
        top = max(range(len(q)), key=lambda k: (q[k], -k))
        shaped = tempered(q, e_b)
        rest = sum(v for k, v in enumerate(shaped) if k != top)
        return [1 - e_b if k == top else e_b * shaped[k] / rest for k in range(len(q))]

    assert at[100]["gp"] == pytest.approx(posterior([measured(flat(pls[100]), TRUE_X["100+"]), hard(2, average)]), rel=1e-5)
    assert at[200]["gp"] == pytest.approx(posterior([measured(flat(pls[200]), TRUE_X["10-20"]), hard(2, average)]), rel=1e-5)
    assert at[300]["gp"] == pytest.approx(posterior([tempered(flat(pls[300]), average), hard(2, average)]), rel=1e-5)
    assert [at[p]["s_banded"] for p in (100, 200, 300)] == [1, 1, 0]
    # The confident row outweighs Y's average; the unconfident one does not.
    assert (at[100]["s_copies"], at[200]["s_copies"]) == (1, 2)
    bands = result.rates.filter((pl.col("caller") == "X") & (pl.col("variant_class") == "snv") & (pl.col("region_class") == "all"))
    assert set(bands["confidence_band"].to_list()) == {"all", *TRUE_X}
    assert set(bands.filter(pl.col("confidence_band") != "all")["rate_basis"].cast(pl.String).to_list()) == {RateBasis.METHOD.value}


def test_bands_borrowed_from_another_version_are_warned(tmp_path: Path, store: ReferenceStore) -> None:
    # X at version 7 has no atlas row of its own: it takes X's rates pooled over versions, bands
    # included, which were measured on another facet's confidence scale; the consensus says so.
    rows = [snv("1", 100, "0/1", PL="150,0,150")]
    other = facet(tmp_path, "x7", "X", "7", rows, store)
    own = facet(tmp_path, "x1", "X", "1", rows, store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1")], store)
    borrowed = consensus([other, y], atlas=BANDED)
    bands = borrowed.rates.filter((pl.col("caller") == "X") & (pl.col("confidence_band") != "all"))
    assert set(bands["rate_basis"].cast(pl.String).to_list()) == {RateBasis.CALLER.value}
    other_id = other.facets.collect()["facet_id"].item()
    lines = [line for line in borrowed.warnings if "other versions" in line]
    assert len(lines) == 1 and other_id in lines[0]
    assert not [line for line in consensus([own, y], atlas=BANDED).warnings if "other versions" in line]


def test_an_atlas_with_region_rows_and_no_regions_is_warned(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store)
    assert not any("region class" in line for line in consensus([x, y], atlas=TRIANGLE).warnings)
    easy = atlas(*[atlas_row(a, b, d=d / 10, region="easy", vc=vc) for a, b, d in ((X, Y, D_XY), (X, Z, D_XZ), (Y, Z, D_YZ)) for vc in ("snv", "mnv", "indel")])
    result = consensus([x, y], atlas=pl.concat([TRIANGLE, easy]))
    assert any("1 region class(es) but no regions were given" in line for line in result.warnings)


# --------------------------------------------------------------------------------------------------
# The facet


def test_the_consensus_is_a_facet_linked_to_every_parent(tmp_path: Path, store: ReferenceStore) -> None:
    parents = three(tmp_path, store, ("0/1", "1/1", "1/1"))
    result = consensus(parents, atlas=TRIANGLE)
    assert isinstance(result, Loaded)
    facets = result.facets.collect()
    assert facets.schema == FACETS and result.calls.collect().schema == CALLS
    assert result.support.collect().schema == CONSENSUS_SUPPORT
    links = result.links.collect()
    ids = {p.facets.collect()["facet_id"].item() for p in parents}
    mine = links.filter(pl.col("to_facet_id") == facets["facet_id"].item())
    assert set(mine["from_facet_id"].to_list()) == ids and set(mine["relation"].to_list()) == {CONSENSUS}
    assert link_disagreements(facets, links) == []
    graded = genotype_evidence(result).collect()
    assert graded["grade_basis"].cast(pl.String).unique().to_list() == ["gp"]
    assert facets["ref_seqcol_digest"].item() == parents[0].facets.collect()["ref_seqcol_digest"].item()


def test_the_consensus_is_deterministic_and_order_free(tmp_path: Path, store: ReferenceStore) -> None:
    parents = [
        facet(tmp_path, n, c, "1", [snv("1", 100, g1), snv("1", 300, g2), snv("2", 40, g1)], store)
        for n, c, g1, g2 in (("x", "X", "0/1", "1/1"), ("y", "Y", "1/1", "0/1"), ("z", "Z", "0/1", "0/1"))
    ]
    one = consensus(parents, atlas=TRIANGLE)
    two = consensus(parents, atlas=TRIANGLE)
    flipped = consensus(list(reversed(parents)), atlas=TRIANGLE)
    for other_result in (two, flipped):
        assert one.facets.collect().equals(other_result.facets.collect())
        assert one.calls.collect().equals(other_result.calls.collect())
        assert one.support.collect().equals(other_result.support.collect())
        assert one.links.collect().equals(other_result.links.collect())
    assert one.calls.collect()["chrom"].to_list() == ["1", "1", "2"]


def test_a_person_is_taken_as_its_facets(tmp_path: Path, store: ReferenceStore) -> None:
    parents = [
        facet(tmp_path, n, c, "1", [snv("1", 100, g)], store, subject="p")
        for n, c, g in (("x", "X", "0/1"), ("y", "Y", "0/1"))
    ]
    person = Person.of(*parents, check=None)
    from_person = consensus(person, atlas=TRIANGLE)
    assert from_person.calls.collect().equals(consensus(parents, atlas=TRIANGLE).calls.collect())
    assert from_person.facets.collect()["subject"].item() == "p"


def test_a_consensus_is_no_evidence_its_parents_are_one_person(tmp_path: Path, store: ReferenceStore) -> None:
    # Computed from its parents, a consensus agrees with them by construction: checked beside them it
    # would vouch for the very pairing it assumed. Two of them must not collapse into one source either.
    parents = [
        facet(tmp_path, n, c, "1", [snv("1", 100, g)], store, subject="p")
        for n, c, g in (("x", "X", "0/1"), ("y", "Y", "0/1"))
    ]
    first = consensus(parents, atlas=TRIANGLE)
    second = consensus(parents, atlas=TRIANGLE, default_rate=0.2, pass_only=False)
    checked: list[frozenset[str]] = []

    def check(a: Loaded, b: Loaded) -> bool:
        checked.append(frozenset(one.facets.collect()["facet_id"].item() for one in (a, b)))
        return True

    person = Person.of(*parents, first, second, check=check)
    ids = {one.facets.collect()["facet_id"].item() for one in parents}
    assert checked == [frozenset(ids)]
    assert person.facets.collect().height == 4
    assert person.checks.height == 1


def test_refusals(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store)
    with pytest.raises(ValueError, match="two facets or more"):
        consensus([x], atlas=TRIANGLE)
    with pytest.raises(ValueError, match="more than once"):
        consensus([x, x], atlas=TRIANGLE)
    child = normalize(x, store)
    with pytest.raises(ValueError, match="was made from"):
        consensus([x, child, y], atlas=TRIANGLE)
    elsewhere = facet(tmp_path, "w", "Y", "1", [snv("1", 100, "0/1")], store, ref_seqcol_digest="another", assembly_label="GRCh37")
    with pytest.raises(ReferenceMismatchError):
        consensus([x, elsewhere], atlas=TRIANGLE)
    unread = facet(tmp_path, "u", "Y", "1", [snv("1", 100, "0/1")], store, ref_seqcol_digest=None, assembly_label="GRCh37")
    with pytest.raises(ReferenceMismatchError):
        consensus([x, unread], atlas=TRIANGLE)
    first = consensus([x, y], atlas=TRIANGLE)
    with pytest.raises(ValueError, match="consensus facets"):
        consensus([first, x], atlas=TRIANGLE)
    regions = RegionSet.from_frames("t", "GRCh37", {"easy": pl.DataFrame({"chrom": ["1"], "pos": [1], "end_pos": [10]})})
    with pytest.raises(ValueError, match="regions are on"):
        consensus([x, y], atlas=TRIANGLE, regions=regions)


def test_a_store_tells_consensus_facets_over_parents_in_other_ref_states_apart(tmp_path: Path, store: ReferenceStore) -> None:
    """A consensus's `facet_id` digests its parents' ids, its options and its rates, and `resolve_ref`
    keeps a parent's id, so a consensus over the same parents with REF read by other `RESOLVE_VERSION`s
    keeps its id too (pinned here). Its `resolve_version` is null wherever the parents differ, so two
    such builds both carried null and the store reported the second `present`, keeping the first's
    rows. The consensus now records its parents' REF states (`resolve_inputs`), and the store refuses
    the other build; the same build again is still a no-op."""
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store, subject=SUBJECT)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store, subject=SUBJECT)

    def read_by(loaded: Loaded, version: int) -> Loaded:
        return loaded.model_copy(update={"facets": loaded.facets.with_columns(pl.lit(version, dtype=pl.UInt32).alias("resolve_version"))})

    current = x.facets.collect()["resolve_version"].item()
    one = consensus([x, read_by(y, current - 1)], atlas=TRIANGLE)
    two = consensus([x, read_by(y, current - 2)], atlas=TRIANGLE)
    first, second = one.facets.collect(), two.facets.collect()
    assert first["facet_id"].item() == second["facet_id"].item(), "the consensus id does not see its parents' REF states"
    assert first["resolve_version"].to_list() == second["resolve_version"].to_list() == [None]
    held = Store.open(tmp_path / "people", subject=SUBJECT)
    assert held.add(one).added == (first["facet_id"].item(),)
    with pytest.raises(StoreConflictError, match=first["facet_id"].item()):
        held.add(two)
    assert held.add(consensus([x, read_by(y, current - 1)], atlas=TRIANGLE)).present == (first["facet_id"].item(),)
    assert first["resolve_inputs"].item() is not None and first["resolve_inputs"].item() != second["resolve_inputs"].item()


def test_a_consensus_stored_before_0021_has_its_parents_states_named_unknown(tmp_path: Path, store: ReferenceStore) -> None:
    """A 0.0.20 store recorded no parents' REF states on a consensus: the step to 0.0.21 fills
    `resolve_inputs` null there and names it, and the same consensus built today is another state."""
    parents = [facet(tmp_path, n, c, "1", [snv("1", 100, "0/1")], store, subject=SUBJECT) for n, c in (("x", "X"), ("y", "Y"))]
    built = consensus(parents, atlas=TRIANGLE)
    root = tmp_path / "people"
    _old_store(root, "0.0.20", [built])
    facet_id = built.facets.collect()["facet_id"].item()
    report = migrate_store(root)
    assert [(entry.version, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [("0.0.21", ("resolve_inputs",), (facet_id,))]
    with pytest.raises(StoreConflictError, match="no resolve_inputs recorded"):
        Store.open(root).add(built)


def test_label_only_assembly_is_warned(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store, ref_seqcol_digest=None)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/1")], store, ref_seqcol_digest=None)
    result = consensus([x, y], atlas=TRIANGLE)
    assert any("not checked by content" in line for line in result.warnings)
    assert result.facets.collect()["ref_seqcol_digest"].item() is None


def test_a_row_over_another_span_says_nothing_about_this_allele(tmp_path: Path, store: ReferenceStore) -> None:
    # A haplotype caller's complex allele over two bases holds no allele of the one-base span.
    ref2 = SEQ["1"][99:101]
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [("1", 100, ref2, other(ref2[0]) + other(ref2[1]), "0/1", "PASS", {})], store)
    result = consensus([x, y], atlas=TRIANGLE)
    rows = rows_of(result)
    assert len(rows) == 2
    assert [(r["s_supported"], r["s_silent"]) for r in rows] == [(1, 1), (1, 1)]
    assert any("other_span 1" in line for line in result.warnings)


ANCHOR = 1000
"""On contig 1: the base an insertion is anchored on, where another facet wrote one SNV row."""


def insertion(pos: int, gt: str) -> tuple:
    ref = base("1", pos)
    return ("1", pos, ref, ref + other(base("1", pos + 1)) * 2, gt, "PASS", {})


def deletion(pos: int, gt: str) -> tuple:
    ref = SEQ["1"][pos - 1 : pos + 2]
    return ("1", pos, ref, ref[0], gt, "PASS", {})


def classes_of(loaded: Loaded) -> set[str]:
    return {entry["variant_class"] for entry in loaded.facets.collect()["variant_classes"][0]}


def at_anchor(result: Consensus, alt: str) -> dict:
    (row,) = [row for row in rows_of(result) if row["pos"] == ANCHOR and row["alts"] == [alt]]
    return row


def silent_reasons(result: Consensus, loaded: Loaded) -> str:
    (line,) = [line for line in result.warnings if line.startswith(f"facet {loaded.facets.collect()['facet_id'][0]} silent on")]
    return line


@pytest.mark.parametrize("wgs_first", [True, False])
def test_an_snv_only_facet_row_says_nothing_of_an_insertion_anchored_on_it(tmp_path: Path, store: ReferenceStore, wgs_first: bool) -> None:
    """RM300, RM299's rule in the consensus. A facet whose rows carry no indel (an array export, a
    genome cut to its SNVs) wrote an SNV row at the base another facet's insertion is anchored on. That
    row says nothing of the insertion: the facet is silent there (`class_not_carried`), never a vote of
    zero copies against the caller that saw it. The other way round is unchanged: the whole genome
    carries SNVs, so its insertion row is read for the SNV facet's allele."""
    ins = insertion(ANCHOR, "0/1")
    wgs = facet(tmp_path, "x", "X", "1", [ins, snv("1", 1300, "0/1"), deletion(1500, "0/1")], store)
    array = facet(tmp_path, "y", "Y", "1", [snv("1", ANCHOR, "0/1"), snv("1", 1300, "0/1"), snv("1", 1700, "1/1")], store)
    assert (classes_of(wgs), classes_of(array)) == ({"snv", "indel"}, {"snv"})
    result = consensus([wgs, array] if wgs_first else [array, wgs], atlas=TRIANGLE)
    lone = at_anchor(result, ins[3])
    assert (lone["s_variant_class"], lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == ("indel", 1, 0, 1)
    assert lone["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5)
    assert lone["s_copies"] == 1
    assert "class_not_carried 1" in silent_reasons(result, array)
    # The array's own SNV at the anchor is read against the whole genome's insertion row, as before.
    own = at_anchor(result, other(base("1", ANCHOR)))
    assert (own["s_supported"], own["s_contradicted"], own["s_silent"]) == (1, 1, 0)
    assert own["gp"] == pytest.approx(posterior([hard(1, E["Y"]), hard(0, E["X"])]), rel=1e-5)


def test_an_indel_only_facet_row_says_nothing_of_an_snv_at_its_anchor(tmp_path: Path, store: ReferenceStore) -> None:
    """The mirror: a facet that carries only indels wrote an insertion row at a base where the other
    facet calls an SNV. It is silent on the SNV; the insertion is read against the SNV facet's row,
    since that facet carries indels."""
    ins = insertion(ANCHOR, "0/1")
    wgs = facet(tmp_path, "x", "X", "1", [snv("1", ANCHOR, "0/1"), insertion(1300, "0/1"), snv("1", 1500, "0/1")], store)
    indels = facet(tmp_path, "y", "Y", "1", [ins, deletion(1700, "0/1"), insertion(1900, "1/1")], store)
    assert (classes_of(wgs), classes_of(indels)) == ({"snv", "indel"}, {"indel"})
    result = consensus([wgs, indels], atlas=TRIANGLE)
    lone = at_anchor(result, other(base("1", ANCHOR)))
    assert (lone["s_variant_class"], lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == ("snv", 1, 0, 1)
    assert lone["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5)
    assert "class_not_carried 1" in silent_reasons(result, indels)
    read = at_anchor(result, ins[3])
    assert (read["s_supported"], read["s_contradicted"], read["s_silent"]) == (1, 1, 0)
    assert read["gp"] == pytest.approx(posterior([hard(1, E["Y"]), hard(0, E["X"])]), rel=1e-5)


def test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue(tmp_path: Path, store: ReferenceStore) -> None:
    """A genome cut to its SNVs keeps an indel residue, so `indel` is among its `variant_classes`; its
    `content_filter` alone says its rows speak for no indel (`class_cut_by_filter`)."""
    ins = insertion(ANCHOR, "0/1")
    wgs = facet(tmp_path, "x", "X", "1", [ins, snv("1", 1300, "0/1"), deletion(1500, "0/1")], store)
    cut = facet(tmp_path, "y", "Y", "1", [snv("1", ANCHOR, "0/1"), snv("1", 1300, "0/1"), deletion(1700, "0/1")], store, content_filter="snv_only")
    assert classes_of(cut) == {"snv", "indel"}
    result = consensus([wgs, cut], atlas=TRIANGLE)
    lone = at_anchor(result, ins[3])
    assert (lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == (1, 0, 1)
    assert "class_not_carried 1" in silent_reasons(result, cut)


def test_a_facet_that_carries_the_class_is_read_as_before(tmp_path: Path, store: ReferenceStore) -> None:
    """The control: the other facet carries indels (one elsewhere, no filter), so its SNV row at the
    anchor is read for the insertion: zero copies, a vote against. And a facet whose classes were not
    counted (null `variant_classes`) keeps that reading: not counted is unknown, not a class it lacks."""
    ins = insertion(ANCHOR, "0/1")
    wgs = facet(tmp_path, "x", "X", "1", [ins, snv("1", 1300, "0/1"), deletion(1500, "0/1")], store)
    carries = facet(tmp_path, "y", "Y", "1", [snv("1", ANCHOR, "0/1"), snv("1", 1300, "0/1"), deletion(1700, "0/1")], store)
    uncounted = facet(tmp_path, "z", "Y", "1", [snv("1", ANCHOR, "0/1"), snv("1", 1300, "0/1")], store, variant_classes=None)
    assert uncounted.facets.collect()["variant_classes"][0] is None
    for other_facet in (carries, uncounted):
        result = consensus([wgs, other_facet], atlas=TRIANGLE)
        read = at_anchor(result, ins[3])
        assert (read["s_supported"], read["s_contradicted"], read["s_silent"]) == (1, 1, 0)
        assert read["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(0, E["Y"])]), rel=1e-5)
        assert not any("class_not_carried" in line for line in result.warnings)


def test_a_genotype_tables_snv_row_says_nothing_of_an_insertion_anchored_on_it(tmp_path: Path) -> None:
    """RM301, RM300's rule reaching a genotype table. A 23andMe-style export has no REF or ALT at load,
    so its classes were not counted and its hom-ref SNV row at an insertion's anchor voted zero copies
    of the insertion. Once `resolve_ref` reads REF its classes are counted (SNVs only), and the table is
    silent on the insertion (`class_not_carried`)."""
    fasta = tmp_path / "grch37.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in SEQ.items()))
    grch37 = ReferenceStore.open(tmp_path / "grch37")
    grch37.add_fasta(fasta, assembly_label="GRCh37")
    ins = insertion(ANCHOR, "0/1")
    wgs = facet(tmp_path, "x", "X", "1", [ins, snv("1", 1300, "0/1"), deletion(1500, "0/1")], grch37)
    rows = [("rs1", "1", ANCHOR, base("1", ANCHOR) * 2), ("rs2", "1", 1300, base("1", 1300) + other(base("1", 1300))), ("rs3", "1", 1700, other(base("1", 1700)) * 2)]
    path = tmp_path / "genome.txt"
    path.write_text(array_text(rows))
    resolved = resolve_ref(load(path), grch37)
    schema = resolved.facets.collect_schema()
    labelled = {"assembly_label": "GRCh38", "caller": "Y", "caller_version": "1"}
    table = Loaded(
        facets=resolved.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in labelled.items()]),
        calls=resolved.calls,
        blocks=resolved.blocks,
        links=resolved.links,
    )
    assert classes_of(table) == {"snv"}
    result = consensus([wgs, table], atlas=TRIANGLE)
    lone = at_anchor(result, ins[3])
    assert (lone["s_variant_class"], lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == ("indel", 1, 0, 1)
    assert lone["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5)
    assert "class_not_carried 1" in silent_reasons(result, table)


def test_a_facet_that_wrote_no_variant_allele_has_its_rows_read(tmp_path: Path) -> None:
    """Audit 18. A 23andMe-style table whose every row is hom-ref counts no class once `resolve_ref` reads
    REF (`variant_classes` is `[]`). That says nothing of which classes it carries, so its hom-ref row
    where the whole genome calls a het SNV votes zero copies against it, never silent."""
    fasta = tmp_path / "grch37.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in SEQ.items()))
    grch37 = ReferenceStore.open(tmp_path / "grch37")
    grch37.add_fasta(fasta, assembly_label="GRCh37")
    wgs = facet(tmp_path, "x", "X", "1", [snv("1", ANCHOR, "0/1"), snv("1", 1300, "0/1"), deletion(1500, "0/1")], grch37)
    path = tmp_path / "genome.txt"
    path.write_text(array_text([("rs1", "1", ANCHOR, base("1", ANCHOR) * 2), ("rs2", "1", 1700, base("1", 1700) * 2)]))
    resolved = resolve_ref(load(path), grch37)
    schema = resolved.facets.collect_schema()
    labelled = {"assembly_label": "GRCh38", "caller": "Y", "caller_version": "1"}
    table = Loaded(
        facets=resolved.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in labelled.items()]),
        calls=resolved.calls,
        blocks=resolved.blocks,
        links=resolved.links,
    )
    assert classes_of(table) == set()
    result = consensus([wgs, table], atlas=TRIANGLE)
    read = at_anchor(result, other(base("1", ANCHOR)))
    assert (read["s_variant_class"], read["s_supported"], read["s_contradicted"], read["s_silent"]) == ("snv", 1, 1, 0)
    assert read["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(0, E["Y"])]), rel=1e-5)
    assert not any("class_not_carried" in line for line in result.warnings)


def test_a_vector_becomes_copies_of_the_allele_haploid_and_multiallelic() -> None:
    # Diploid over [R, A, B]: genotypes 0/0, 0/1, 1/1, 0/2, 1/2, 2/2 hold 0, 0, 0, 1, 1, 2 copies of B.
    diploid = [0.05, 0.10, 0.15, 0.20, 0.25, 0.25]
    frame = pl.DataFrame(
        {
            "_site": [0, 1, 2, 3],
            "genotype_alleles": [["C", "A", "G"], ["C", "G"], ["C", "G"], ["C", "G", "G"]],
            "alt": ["G", "G", "G", "G"],
            "genotype_probabilities": [diploid, [0.2, 0.8], [0.1, 0.2, 0.3, 0.4], [0.2, 0.3, 0.5]],
        },
        schema_overrides={"_site": pl.UInt32},
    )
    got = {row["_site"]: row for row in _vector_copies(frame).iter_rows(named=True)}
    assert (got[0]["_ploidy"], got[0]["_q0"], got[0]["_q1"], got[0]["_q2"]) == (2, pytest.approx(0.30), pytest.approx(0.45), pytest.approx(0.25))
    assert (got[1]["_ploidy"], got[1]["_q0"], got[1]["_q1"], got[1]["_q2"]) == (1, pytest.approx(0.2), pytest.approx(0.8), None)
    # A length that fits neither ploidy, and an allele listed twice, give nothing.
    assert set(got) == {0, 1}


FRAME_CUTS = (1, 50, 400, 5000)
"""Slice sizes the copies test reads a frame in: one site, and sizes where polars' group_by sums took other orders."""


def vectors(rng: random.Random, n: int) -> list[list[float]]:
    """`n` genotype vectors, diploid over two alleles (3 entries) and over three (6), normalized, spanning magnitudes."""
    out = []
    for _ in range(n):
        raw = [rng.random() * 10 ** -rng.randint(0, 6) for _ in range(rng.choice((3, 3, 6)))]
        out.append([value / sum(raw) for value in raw])
    return out


ONE_ROW_SITES = 200
"""Sites read one at a time (each a call of its own, so only the first few)."""


def sliced(read, frame: pl.DataFrame, size: int) -> pl.DataFrame:
    """`read` over `frame` in slices of `size` rows, the first `ONE_ROW_SITES` alone at a size of 1."""
    end = ONE_ROW_SITES if size == 1 else frame.height
    return pl.concat([read(frame.slice(k, size)) for k in range(0, end, size)])


@pytest.mark.parametrize("dtype", [pl.Float32, pl.Float64])
def test_a_vectors_copies_do_not_depend_on_the_frame_it_is_read_in(dtype: pl.DataType) -> None:
    """RM386: `consensus` reads a contig in windows, so a vector's copies must be the same read alone as among
    thousands. A total joined beside each copy from a frame of one site is broadcast, and polars divides by it as a
    product with its reciprocal, a last bit off the division a longer frame makes; `_vector_copies` divides on each
    site's own row. The control: the entries divided by a total joined beside each of them, as before RM386, read one
    site at a time, differ."""
    vs = vectors(random.Random(386), 12_000)
    n = len(vs)
    alleles = [["G", "T"] if len(v) == 3 else ["G", "T", "C"] for v in vs]
    frame = pl.DataFrame(
        {"_site": range(n), "genotype_alleles": alleles, "alt": ["T"] * n, "genotype_probabilities": vs},
        schema={"_site": pl.UInt32, "genotype_alleles": pl.List(pl.String), "alt": pl.String, "genotype_probabilities": pl.List(dtype)},
    )
    whole = _vector_copies(frame).sort("_site")
    assert whole.height == n
    for size in FRAME_CUTS:
        part = sliced(_vector_copies, frame, size).sort("_site")
        assert part.equals(whole.head(part.height)), size

    def joined_division(f: pl.DataFrame) -> pl.DataFrame:
        entries = f.select("_site", pl.col("genotype_probabilities").alias("_v")).with_columns(pl.int_ranges(pl.col("_v").list.len()).alias("_g"))
        total = f.select("_site", pl.col("genotype_probabilities").list.sum().alias("_t"))
        return entries.explode(["_v", "_g"], empty_as_null=False).join(total, on="_site").select("_site", "_g", (pl.col("_v") / pl.col("_t")).alias("_q"))

    reference = joined_division(frame).sort("_site", "_g")
    alone = sliced(joined_division, frame, 1).sort("_site", "_g")
    assert not alone.equals(reference.head(alone.height))


@pytest.mark.parametrize("dtype", [pl.Float32, pl.Float64])
def test_a_vectors_copies_do_not_depend_on_the_order_of_the_frame(dtype: pl.DataType) -> None:
    """RM387: a window holds other rows in another order than the whole contig, and a thread count cuts a frame
    otherwise, so a vector's copies are the correctly rounded sums of its own entries, never a `group_by` sum, which adds
    a site's entries in the frame's order. The same frame read shuffled and in slices of the shuffle is equal to the
    bit. The control: the copies by `group_by` sums, as before RM387, read shuffled, differ."""
    vs = vectors(random.Random(387), 12_000)
    n = len(vs)
    frame = pl.DataFrame(
        {"_site": range(n), "genotype_alleles": [["G", "T"] if len(v) == 3 else ["G", "C", "T"] for v in vs], "alt": ["T"] * n, "genotype_probabilities": vs},
        schema={"_site": pl.UInt32, "genotype_alleles": pl.List(pl.String), "alt": pl.String, "genotype_probabilities": pl.List(dtype)},
    )
    shuffled = frame.sample(fraction=1.0, shuffle=True, seed=387)
    whole = _vector_copies(frame).sort("_site")
    assert _vector_copies(shuffled).sort("_site").equals(whole)
    for size in FRAME_CUTS[1:]:
        assert sliced(_vector_copies, shuffled, size).sort("_site").equals(whole), size

    def group_sums(f: pl.DataFrame) -> pl.DataFrame:
        # Each vector's total, its entries exploded and summed per site by `group_by`, as `_vector_copies` took it.
        long = f.select("_site", pl.col("genotype_probabilities").alias("_v")).explode("_v", empty_as_null=False)
        return long.group_by("_site").agg(pl.col("_v").sum()).sort("_site")

    assert not group_sums(frame).equals(group_sums(shuffled))


def stated_readings(rows: list[dict]) -> pl.DataFrame:
    """`_posterior`'s input from `rows` of `_site`, `_facet`, `_q` (a distribution over copies, three entries, the third 0
    for a haploid row), `_ge` and optionally `_ploidy` (2 where absent): each a stated reading of no confidence band, a
    default rate."""
    frame = pl.DataFrame(rows)
    ploidy = pl.col("_ploidy").cast(pl.Int8) if "_ploidy" in frame.columns else pl.lit(2, dtype=pl.Int8)
    return frame.select(
        pl.col("_site").cast(pl.UInt32), pl.lit("stated").alias("_reading"), ploidy.alias("_ploidy"), pl.lit(None, dtype=pl.Int8).alias("_hard"),
        *[pl.col("_q").list.get(k).alias(f"_q{k}") for k in range(3)], pl.lit(False).alias("_gp_lik"), pl.lit(NO_CONFIDENCE).alias("_band"),
        pl.lit(None, dtype=pl.Float64).alias("_spread"), "_facet", "_ge", pl.lit(0.2).alias("_se"), pl.lit(True).alias("_defaulted"),
        *[pl.lit(None, dtype=pl.Float64).alias(f"_ge_{band}") for band in CONFIDENCE_BANDS],
    )  # fmt: skip


def test_a_posterior_does_not_depend_on_the_order_of_its_readings() -> None:
    """RM387: an allele's log posterior is the correctly rounded sum of its readings' terms, so the readings in any
    order, and any window's share of them, give the same sums to the bit. The control: the readings summed by
    `group_by`, as before RM387, in another order, differ."""
    rng = random.Random(3870)
    sites, facets = 4_000, 7
    rows = []
    for site in range(sites):
        for f in range(facets):
            raw = [rng.random() * 10 ** -rng.randint(0, 5) for _ in range(3)]
            rows.append({"_site": site, "_facet": f"f{f}", "_q": [value / sum(raw) for value in raw], "_ge": rng.choice((0.003, 0.007, 0.027, 0.05))})
    readings = stated_readings(rows)
    shuffled = readings.sample(fraction=1.0, shuffle=True, seed=387)
    whole, _ = _posterior(readings, None, FLAT_PRIOR)
    again, _ = _posterior(shuffled, None, FLAT_PRIOR)
    assert again.sort("_site").equals(whole.sort("_site"))
    half = pl.col("_site") < sites // 2
    parts = pl.concat([_posterior(shuffled.filter(keep), None, FLAT_PRIOR)[0] for keep in (half, ~half)])
    assert parts.sort("_site").equals(whole.sort("_site"))
    q, e = [pl.col(f"_q{k}") for k in range(3)], pl.col("_ge")

    def group_sums(f: pl.DataFrame) -> pl.DataFrame:
        logs = [((1 - e) * q[k] + e * (1 - q[k]) / 2.0).log().alias(f"_l{k}") for k in range(3)]
        return f.with_columns(logs).group_by("_site").agg(pl.col("_l0", "_l1", "_l2").sum()).sort("_site")

    assert not group_sums(readings).equals(group_sums(shuffled))


UNLIKE_TIE = 5e-18
"""A graded reading's share on one copy (`q = [1 - d, d, 0]`) small enough that, beside a reading of none and two of
one at one rate, the terms of none and of one differ but add to the same correctly rounded sum. Modelled on RM387's
chr22 case: a graded reference block whose term for one copy was one unit in the last place above a hard call's,
beside an absence and two stated rows of one copy."""

UNLIKE_LEAN = 1e-17
"""The same share large enough that the exact sums differ by more than half a unit in the last place, yet too small for
the Float32 posterior `gp` writes to show: the written entries tie, and the call is none (RM388)."""

UNLIKE_SHOWN = 1e-8
"""The same share large enough that `gp` writes the lean: one copy wins."""


@pytest.mark.parametrize(("share", "sums_tie", "copies"), [(UNLIKE_TIE, True, 0), (UNLIKE_LEAN, False, 0), (UNLIKE_SHOWN, False, 1)])
def test_a_tie_of_unlike_terms_is_decided_by_their_exact_sum(share: float, sums_tie: bool, copies: int) -> None:
    """RM387: where the terms of two numbers of copies differ yet add to the same correctly rounded sum, the posterior
    ties and the call is the fewer copies, in every order of the readings; where their exact sums differ, the log
    posteriors differ in every order, and the larger wins where `gp` can write the difference (RM388: a lean below
    Float32's resolution is a tie as written, and goes to the fewer copies). Added in a set order, the same readings
    tie or not by the order. The control: in-order sums over the arrangements disagree in the tie case, and adding the
    readings in ascending order (RM387's first build) called one copy at 16 such chr22 alleles."""
    e = 0.01
    qs = [[1 - share, share, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    terms = [[math.log((1 - e) * q[k] + e * (1 - q[k]) / 2) for k in range(3)] for q in qs]
    exact = [math.fsum(t[k] for t in terms) for k in range(2)]
    assert (exact[0] == exact[1]) == sums_tie
    arrangements = list(itertools.permutations(range(len(qs))))
    if sums_tie:
        in_order = set()
        for order in arrangements:
            s0 = s1 = 0.0
            for i in order:
                s0, s1 = s0 + terms[i][0], s1 + terms[i][1]
            in_order.add((s0 > s1) - (s0 < s1))
        assert len(in_order) > 1, "adding in a set order ties in every arrangement, so nothing is tested"
    rows = [{"_site": site, "_facet": f"f{i}", "_q": qs[i], "_ge": e} for site, order in enumerate(arrangements) for i in order]
    sums, votes = _posterior(stated_readings(rows), None, FLAT_PRIOR)
    assert set(sums["_copies"].to_list()) == {copies}
    assert sums.select(pl.col("_s0") == pl.col("_s1")).to_series().all() == sums_tie
    assert not sums.select(pl.col("_s0") == pl.col("_s1")).to_series().any() or sums_tie
    # The graded reading says none (its own top), so it supports a call of none and contradicts one of one.
    assert votes.filter(pl.col("_facet") == "f0")["_vote"].unique().to_list() == ["supported" if copies == 0 else "contradicted"]


TIE_RATE = 0.05
"""Every facet's rate in the tie cases (`default_rate`, no atlas): a rate at which adding each case's likelihoods in
some order of the facets breaks its tie in the last bit (checked in the test)."""

TIE_CASES = {
    "three ways": (("0/0", "0/1", "1/1"), 0),
    "none against two": (("0/0", "0/0", "1/1", "1/1"), 0),
    "none against one": (("0/0", "0/0", "0/1", "0/1"), 0),
    "one against two": (("0/1", "0/1", "1/1", "1/1"), 1),
    "haploid": (("0", "0", "1", "1"), 0),
}
"""Facets' genotypes at one allele whose posterior ties exactly between the copies they split over, and the copies the
consensus calls: the fewest."""


def copies_of(gt: str) -> int:
    """Copies of the ALT a VCF genotype of `0` and `1` holds."""
    return sum(int(a) for a in gt.split("/"))


def in_facet_order(gts: tuple[str, ...], e: float) -> list[float]:
    """The log posterior's entries of facets saying `gts`, each likelihood added in the facets' order, as a `group_by`
    sum added them before RM387."""
    ploidy = 1 if len(gts[0]) == 1 else 2
    sums = [0.0] * (ploidy + 1)
    for c in map(copies_of, gts):
        for k in range(ploidy + 1):
            q = 1.0 if k == c else 0.0
            sums[k] += math.log((1 - e) * q + e * (1 - q) / ploidy)
    return sums


@pytest.mark.parametrize("case", sorted(TIE_CASES))
def test_an_exact_tie_calls_the_fewest_copies_however_the_facets_are_ordered(tmp_path: Path, store: ReferenceStore, case: str) -> None:
    """RM387: where readings put the same likelihoods on two numbers of copies, the posterior ties exactly, and the
    consensus calls the fewer copies (docs/SCHEMA.md, "A consensus posterior"). Facets are read in `facet_id` order, so
    each arrangement of the genotypes over the facets adds the likelihoods in another order; every arrangement gives
    the same call and the same `confidence`, to the bit. Each case is one where adding in the facets' order breaks the
    tie in some arrangement, so the rule is not met by luck."""
    gts, fewest = TIE_CASES[case]
    arrangements = sorted(set(itertools.permutations(gts)))
    ties = {tuple(k for k, s in enumerate(sums) if s == max(sums)) for sums in (in_facet_order(order, TIE_RATE) for order in arrangements)}
    assert len(ties) > 1, f"{case}: adding in the facets' order keeps the tie in every arrangement, so nothing is tested"
    names = [f"t{i}" for i in range(len(gts))]
    made = {(name, gt): facet(tmp_path, f"{name}_{gt.replace('/', '')}", "T", "1", [snv("1", 100, gt)], store) for name in names for gt in set(gts)}
    seen = set()
    for order in arrangements:
        (row,) = rows_of(consensus([made[(name, gt)] for name, gt in zip(names, order)], atlas=None, default_rate=TIE_RATE))
        assert row["gp"][fewest] == pytest.approx(row["gp"][max(map(copies_of, gts))], rel=1e-6), "the posterior ties"
        seen.add((row["s_copies"], tuple(row["gt"]), row["s_confidence"], row["s_supported"], row["s_contradicted"]))
    (only,) = seen
    gt = (fewest,) if case == "haploid" else (int(fewest == 2), int(fewest > 0))
    agree = sum(copies_of(g) == fewest for g in gts)
    assert only[:2] == (fewest, gt)
    assert only[3:] == (agree, len(gts) - agree)


def test_a_facet_whose_own_distribution_ties_says_the_fewest_copies(tmp_path: Path, store: ReferenceStore) -> None:
    """RM387: a facet's likelihoods that tie between two numbers of copies at their top say the fewer (a PL of `0,0,300`
    says none against one), so beside a facet saying none it supports the call. The control: the same facet beside one
    saying one copy, whose call (one copy, by the other facet's lower rate) it then contradicts."""
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1", PL="0,0,300")], store)
    none = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "0/0")], store)
    one = facet(tmp_path, "y1", "Y", "1", [snv("1", 100, "0/1")], store)
    (row,) = rows_of(consensus([x, none], atlas=TRIANGLE))
    assert (row["s_copies"], row["s_supported"], row["s_contradicted"]) == (0, 2, 0)
    (row,) = rows_of(consensus([x, one], atlas=TRIANGLE))
    assert (row["s_copies"], row["s_supported"], row["s_contradicted"]) == (1, 1, 1)


NEAR_TIE_GAPS = (0.0, *(m * 10.0**-x for x in range(17, 4, -1) for m in (1, 2, 3, 5, 7)))
"""How far a graded reading leans between copies in the near-tie cases: from nothing, through gaps the Float64 posterior
carries but Float32 cannot write (about 3e-8 near a probability of a half), to gaps `gp` shows."""


def near_tie_readings() -> pl.DataFrame:
    """Alleles whose posterior ties or nearly ties at its top, as `_posterior`'s input, each a site of stated readings at
    one rate: hard readings that cancel between the copies they split over, and a graded one leaning by each of
    `NEAR_TIE_GAPS` (toward more copies, and toward fewer); RM387's unlike-terms cases; and its tie cases, the facets'
    genotypes as point masses at `TIE_RATE`."""
    point = {0: [1.0, 0.0, 0.0], 1: [0.0, 1.0, 0.0], 2: [0.0, 0.0, 1.0]}
    cases: list[tuple[int, list[list[float]], float]] = []
    for d in NEAR_TIE_GAPS:
        third = 1.0 / 3.0
        cases += [
            (2, [point[0], point[1], [0.5 - d, 0.5 + d, 0.0]], 0.01),
            (2, [point[0], point[1], [0.5 + d, 0.5 - d, 0.0]], 0.01),
            (2, [point[1], point[2], [0.0, 0.5 - d, 0.5 + d]], 0.01),
            (2, [point[0], point[1], point[2], [third - d, third, third + d]], 0.01),
            (2, [point[0], point[1], point[2], [third, third - d, third + d]], 0.01),
            (1, [point[0], point[1], [0.5 - d, 0.5 + d, 0.0]], 0.01),
        ]
    for share in (UNLIKE_TIE, UNLIKE_LEAN, UNLIKE_SHOWN):
        cases.append((2, [[1 - share, share, 0.0], point[0], point[1], point[1]], 0.01))
    for gts, _ in TIE_CASES.values():
        cases.append((1 if len(gts[0]) == 1 else 2, [point[copies_of(gt)] for gt in gts], TIE_RATE))
    rows = [
        {"_site": site, "_facet": f"f{i}", "_q": q, "_ge": e, "_ploidy": ploidy}
        for site, (ploidy, qs, e) in enumerate(cases)
        for i, q in enumerate(qs)
    ]
    return stated_readings(rows)


def written_calls(sums: pl.DataFrame) -> pl.DataFrame:
    """`_calls` over `_posterior`'s sums, as `consensus` hands them on: the rows `gt` and `gp` are written to."""
    done = sums.with_columns(
        pl.lit("1").alias("chrom"), (pl.col("_site").cast(pl.Int64) + 1).alias("pos"), pl.lit("G").alias("_ref_key"),
        pl.lit("T").alias("alt"), pl.lit(True).alias("_read"),
    )  # fmt: skip
    return _calls(done, "f")


def first_top(columns: list[pl.Expr]) -> pl.Expr:
    """The copies at the top of three entries, the fewest on a tie, the third read only on a diploid row."""
    third = pl.when(pl.col("_P") == 2).then(columns[2]).otherwise(float("-inf"))
    return pl.when(columns[0] >= pl.max_horizontal(columns[1], third)).then(0).when(columns[1] >= third).then(1).otherwise(2).cast(pl.Int8)


def test_the_call_is_the_top_of_gp_as_written() -> None:
    """RM388: `gt` is `gp`'s own top, the fewest copies on a tie, as `genotype_evidence` reads it (`list.arg_max`, the
    first on a tie), and so is the support's `copies`, at every allele: exact ties, leans `gp` cannot write in Float32,
    leans it can, diploid, haploid and three ways. Where the written top is one entry the call is the Float64 log
    posterior's top, as before. The control: the Float64 posterior's top, the call until `CONSENSUS_VERSION` 16,
    disagrees with `gp`'s top at some of these alleles, each a lean toward more copies that rounds to a tie."""
    sums, votes = _posterior(near_tie_readings(), None, FLAT_PRIOR)
    calls = written_calls(sums)
    assert calls.height == sums.height
    gp_top = calls["gp"].list.arg_max().cast(pl.Int8)
    gt_copies = calls["gt"].list.sum().cast(pl.Int8)
    assert gp_top.equals(gt_copies, check_names=False)
    assert gp_top.equals(sums["_copies"], check_names=False)
    # Every reading that says the call supports it: the votes read the same copies.
    said = votes.join(sums.select("_site", "_copies"), on="_site").filter(pl.col("_vote") != "silent")
    assert said.height
    s = [pl.col(f"_s{k}") for k in range(3)]
    written = calls.select(pl.col("gp").list.get(k, null_on_oob=True).alias(f"_g{k}") for k in range(3))
    frame = pl.concat([sums.select("_site", "_P", "_copies", *s), written], how="horizontal").with_columns(
        first_top(s).alias("_float64_top"),
        ((pl.col("_g0") == pl.col("_g1")).cast(pl.Int8) + (pl.col("_g1") == pl.col("_g2")).cast(pl.Int8) + (pl.col("_g0") == pl.col("_g2")).cast(pl.Int8)).alias("_eq"),
    )
    top_value = pl.max_horizontal("_g0", "_g1", pl.when(pl.col("_P") == 2).then(pl.col("_g2")))
    ties = pl.sum_horizontal(*[(pl.col(f"_g{k}") == top_value) & ((pl.lit(k) < 2) | (pl.col("_P") == 2)) for k in range(3)]) > 1
    one_top = frame.filter(~ties)
    assert one_top.height and (one_top["_copies"] == one_top["_float64_top"]).all()
    moved = frame.filter(pl.col("_copies") != pl.col("_float64_top"))
    assert moved.height, "the Float64 top agrees with gp's top everywhere, so nothing is tested"
    assert moved.filter(ties).height == moved.height
    assert (moved["_copies"] < moved["_float64_top"]).all()
    # The sweep crosses Float32's resolution: in the lean toward one copy, small gaps call none and large gaps one.
    lean_one = frame.filter(pl.col("_site") % 6 == 0)
    assert set(lean_one["_copies"].to_list()) == {0, 1}


def test_a_consensus_writes_its_call_as_gps_top(tmp_path: Path, store: ReferenceStore) -> None:
    """RM388, through `consensus`: a facet's posterior read as a likelihood (`gp_as = likelihood`), its two first entries
    a few Float32 steps apart, beside facets saying none and one copy that cancel, gives alleles whose posterior leans
    to one copy by less than `gp` can write, and by more. At every allele `gt`, the support's `copies` and `gp`'s top
    (the first on a tie) are one. The case is met: at some allele the facet leans to one copy and the written
    posterior ties, so the call is none; before `CONSENSUS_VERSION` 16 it was one, `gp`'s top none."""
    a = struct.unpack("f", struct.pack("f", 1e-4))[0]

    def step(x: float, n: int) -> float:
        return struct.unpack("f", struct.pack("I", struct.unpack("I", struct.pack("f", x))[0] + n))[0]

    leans = [0, 1, 2, 4, 8, 16, 64, 256, 1024, 4096, 16384]
    positions = [100 + 10 * i for i in range(len(leans))]
    gps = {pos: [a, step(a, n), 1.0 - a - step(a, n)] for pos, n in zip(positions, leans)}
    z = facet(tmp_path, "z", "Z", "1", [snv("1", pos, "0/1", GP=",".join(repr(v) for v in gp)) for pos, gp in gps.items()], store)
    none = facet(tmp_path, "x", "X", "1", [snv("1", pos, "0/0") for pos in positions], store)
    one = facet(tmp_path, "y", "Y", "1", [snv("1", pos, "0/1") for pos in positions], store)
    rows = rows_of(consensus([none, one, z], atlas=None, default_rate=0.01, gp_as=GpReading.LIKELIHOOD))
    assert sorted(row["pos"] for row in rows) == positions
    for row in rows:
        top = max(range(len(row["gp"])), key=lambda k: (row["gp"][k], -k))
        assert sum(row["gt"]) == row["s_copies"] == top, row["pos"]
    leaning = {row["pos"]: row for row in rows if gps[row["pos"]][1] > gps[row["pos"]][0]}
    tied = [row for row in leaning.values() if row["gp"][0] == row["gp"][1]]
    assert tied and all(row["s_copies"] == 0 for row in tied), "no lean rounds to a tie, so nothing is tested"
    assert any(row["s_copies"] == 1 for row in leaning.values()), "no lean shows in gp, so the sweep does not cross it"


def ref_block(start: int, end: int, gt: str = "0/0") -> tuple:
    """A gVCF block on contig 1 over `start..end`: `ref` for `0/0`, `no_call` for `./.`."""
    return ("1", start, base("1", start), "<*>", gt, ".", {"END": str(end)})


def span_allele(pos: int, length: int, kind: str) -> tuple:
    """A `0/1` allele on contig 1 whose REF is `length` bases at `pos`: a deletion to the first base, an
    MNV changing every base, or an insertion after the one base at `pos`."""
    ref = SEQ["1"][pos - 1 : pos - 1 + length]
    alt = {"deletion": ref[0], "mnv": "".join(other(b) for b in ref), "insertion": ref + other(base("1", pos + 1)) * 2}[kind]
    return ("1", pos, ref, alt, "0/1", "PASS", {})


def test_a_block_speaks_for_a_deletion_or_an_mnv_only_over_its_whole_ref_span(tmp_path: Path, store: ReferenceStore) -> None:
    """RM329, the pm's case (docs/proposals/PROPOSAL_SURVEY_FINDINGS.md § 1.1). Y's `ref` block over the
    first bases of X's deletion said nothing of the bases it deletes after them, yet Y was read as a vote
    of zero copies. A no-call or uncovered base anywhere in the REF span now leaves Y silent; a span
    every base of which a `ref` block covers, one block or several, still votes; an insertion's span is
    its anchor base, as before."""
    x_rows = [
        span_allele(100, 5, "deletion"),  # Y: ref 100-101, no_call 102-104 (the pm's case)
        span_allele(200, 5, "deletion"),  # Y: ref 200-201, nothing over 202-204 (the pm's case)
        span_allele(300, 5, "deletion"),  # Y: one ref block over all of it
        span_allele(400, 5, "deletion"),  # Y: two ref blocks tiling it, split at 402/403
        span_allele(600, 1, "insertion"),  # Y: a ref block ending at the anchor
        span_allele(700, 3, "mnv"),  # Y: ref 690-700 and 702-710, nothing over 701
        span_allele(800, 5, "deletion"),  # Y: ref 790-803, no_call over the last base only
        snv("1", 1500, "0/1"),
    ]
    y_rows = [
        ref_block(100, 101), ref_block(102, 104, "./."),
        ref_block(200, 201),
        ref_block(290, 310),
        ref_block(390, 402), ref_block(403, 420),
        ref_block(590, 600),
        ref_block(690, 700), ref_block(702, 710),
        ref_block(790, 803), ref_block(804, 804, "./."),
        snv("1", 1500, "0/1"),
    ]  # fmt: skip
    x = facet(tmp_path, "x", "X", "1", x_rows, store)
    y = facet(tmp_path, "y", "Y", "1", y_rows, store)
    result = consensus([x, y], atlas=TRIANGLE)
    votes = {row["pos"]: (row["s_supported"], row["s_contradicted"], row["s_silent"]) for row in rows_of(result)}
    withheld, read = (100, 200, 700, 800), (300, 400, 600)
    assert {pos: votes[pos] for pos in withheld} == dict.fromkeys(withheld, (1, 0, 1))
    assert {pos: votes[pos] for pos in read} == dict.fromkeys(read, (1, 1, 0))
    # Silent by what the span holds: a no-call block over a base of it, else a base nothing covers.
    reasons = silent_reasons(result, y)
    assert "no_call_block 2" in reasons and "unknown 2" in reasons
    assert any(line.startswith(f"facet {y.facets.collect()['facet_id'][0]}: 4 ") and "part of their REF span only" in line for line in result.warnings)


def test_the_weakest_block_over_a_ref_span_grades_it(tmp_path: Path, store: ReferenceStore) -> None:
    """RM339. Several `ref` blocks tile a deletion's REF span (a gVCF cuts its blocks where the GQ band
    changes); every base reads `ref`, so Y votes zero copies (RM329), and the vote is graded by the block
    over the span that states the least confidence in hom-ref, under each block rule, where it was graded
    by the block over the first base alone. A span whose bases one block covers, or whose first block is
    the weakest, grades as before. A tiling block lacking what the rule reads withholds the number: zero
    copies, unquantified, as a lone block lacking it does."""
    strong, weak, no_gq, no_pl = (60, [0, 60, 600]), (10, [0, 10, 100]), (None, [0, 30, 300]), (30, None)
    # X's deletion of 5 bases at `pos`; Y's blocks over it, as (start, end, (gq, pls)).
    cases = {
        100: [(90, 101, strong), (102, 120, weak)],  # strong over the first base, weak over the rest
        200: [(190, 202, weak), (203, 220, strong)],  # the weak block first: as before
        300: [(290, 320, strong)],  # one block over all of it: as before
        400: [(390, 401, strong), (402, 402, weak), (403, 420, strong)],  # weak over one inner base
        500: [(490, 501, strong), (502, 520, no_gq)],  # a tiling block without GQ
        600: [(590, 601, strong), (602, 620, no_pl)],  # a tiling block without likelihoods
    }
    records, x_rows = [], []
    for pos, spans in cases.items():
        x_rows.append(span_allele(pos, 5, "deletion"))
        for start, end, (gq, pls) in spans:
            extra = {"END": str(end)} | ({"GQ": str(gq)} if gq is not None else {}) | ({"PL": ",".join(map(str, pls))} if pls else {})
            records.append(("1", start, base("1", start), "<*>", "0/0", ".", extra))
    x = facet(tmp_path, "x", "X", "1", x_rows, store)
    y = facet(tmp_path, "y", "Y", "1", records, store)
    rates = {r["caller"]: r for r in method_error_rates(TRIANGLE).filter(pl.col("variant_class") == "indel").iter_rows(named=True)}
    e_x, s_y = rates["X"]["genotype_error"], rates["Y"]["silence_error"]

    def by_gq(gq: int) -> list[float]:
        error = 10 ** (-gq / 10)
        return [1 - error, error / 2, error / 2]

    def phred_ref(pls: list[int]) -> float:
        return -10 * math.log10(1 - flat(pls)[0])

    def phred(rule: BlockGrade, gq: int | None, pls: list[int] | None) -> float | None:
        """The hom-ref phred `rule` grades a block by; None where the block lacks what it reads."""
        if rule is BlockGrade.LIKELIHOODS:
            return phred_ref(pls) if pls else None
        if rule is BlockGrade.GQ:
            return gq
        return None if gq is None or pls is None else min(gq, phred_ref(pls))

    def speaks(rule: BlockGrade, gq: int | None, pls: list[int] | None) -> list[float]:
        if phred(rule, gq, pls) is None:
            return hard(0, s_y)
        if rule is BlockGrade.LIKELIHOODS or (rule is BlockGrade.LOWER_OF_GQ_AND_LIKELIHOODS and gq >= phred_ref(pls)):
            return tempered(flat(pls), s_y)
        return tempered(by_gq(gq), s_y)

    def weakest(rule: BlockGrade, spans: list) -> tuple:
        graded = [grade for *_, grade in spans]
        withheld = [grade for grade in graded if phred(rule, *grade) is None]
        return withheld[0] if withheld else min(graded, key=lambda grade: phred(rule, *grade))

    for rule in BlockGrade:
        at = {row["pos"]: row for row in rows_of(consensus([x, y], atlas=TRIANGLE, block_grade=rule))}
        for pos, spans in cases.items():
            assert (at[pos]["s_supported"], at[pos]["s_contradicted"], at[pos]["s_silent"]) == (1, 1, 0), (rule, pos)
            expected = posterior([hard(1, e_x), speaks(rule, *weakest(rule, spans))])
            assert at[pos]["gp"] == pytest.approx(expected, rel=1e-5), (rule, pos)
        # The control: graded by the first base's block, 100 and 400 would read the strong block.
        first = posterior([hard(1, e_x), speaks(rule, *strong)])
        assert at[100]["gp"] != pytest.approx(first, rel=1e-3) and at[400]["gp"] != pytest.approx(first, rel=1e-3), rule


@pytest.mark.parametrize("basis", ["ref_block", "inferred_from_silence"])
def test_a_row_derived_from_a_reference_call_speaks_as_the_block_it_came_from(tmp_path: Path, store: ReferenceStore, basis: str) -> None:
    """RM355: a lifted facet's row derived from a reference call (`evidence_basis = ref_block` on a `calls` row) is
    the source caller's reference block, re-spelled against the target: hom-ALT here, never a variant call. It
    speaks with its method's silence error, as the block it came from would, never its genotype error or a
    confidence band, and the support row counts it in `derived`. The facet's own variant call speaks as before."""
    x = facet(tmp_path, "x", "X", "1", [snv("1", 100, "0/1"), snv("1", 120, "1/1")], store)
    y = facet(tmp_path, "y", "Y", "1", [snv("1", 100, "1/1"), snv("1", 120, "1/1")], store)
    # A row inferred from the facet's silence (RM367) restates that silence: the silence error too, never a witness.
    dtype = y.calls.collect_schema()["evidence_basis"]
    derived = pl.when(pl.col("pos") == 100).then(pl.lit(basis)).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(dtype)
    y = Loaded(facets=y.facets, calls=y.calls.with_columns(derived.alias("evidence_basis")), blocks=y.blocks, links=y.links)
    at = {row["pos"]: row for row in rows_of(consensus([x, y], atlas=TRIANGLE))}
    rates = {r["caller"]: r for r in method_error_rates(TRIANGLE).filter(pl.col("variant_class") == "snv").iter_rows(named=True)}
    assert rates["Y"]["silence_error"] != rates["Y"]["genotype_error"], "the test tells the two rates apart"
    expected = posterior([hard(1, rates["X"]["genotype_error"]), hard(2, rates["Y"]["silence_error"])])
    assert at[100]["gp"] == pytest.approx(expected, rel=1e-5)
    assert (at[100]["s_facets"], at[100]["s_derived"]) == (2, 1)
    own = posterior([hard(2, rates["X"]["genotype_error"]), hard(2, rates["Y"]["genotype_error"])])
    assert at[120]["gp"] == pytest.approx(own, rel=1e-5) and at[120]["s_derived"] == 0
