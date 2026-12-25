"""RM367 (D13): a variant `liftover` infers from a whole-genome VCF's silence, off by default.

Where a plain whole-genome VCF writes nothing at a base the target writes otherwise, its silence (weak reference,
`absence_support`) says the person has the source's base there: a variant on the target. Off, the lift counts
such bases (`Lifted.silence`) and warns once; with `from_silence=True` it writes each, REF the target's base, ALT
the source's, homozygous at the ploidy of the calls either side, `evidence_basis = inferred_from_silence`, no
`gq` or `dp`. Anything whose silence does not read as reference is refused, and `force` does not open it.

A tiny synthetic pair of assemblies, the target the source with a few bases changed, and a one-block chain on
either strand. Every expected row is read off the two sequences and the calls here, never off the code's strings.
The facet is marked a whole genome by hand: a few rows never meet the loader's whole-genome floor
(tests/test_liftover_silence_hg002.py lifts a file the loader itself calls one).
"""

import gzip
import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import (
    DERIVED_EVIDENCE,
    AbsenceReason,
    Loaded,
    ReferenceStore,
    SilenceNotReferenceError,
    consensus,
    genotype_evidence,
    liftover,
    load,
    resolve_ref,
    write_vcf,
)
from just_vcf.schema import BLOCKS, FACETS

rng = random.Random(367)
N = 400


def random_bases(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


def comp(base: str) -> str:
    return base.translate(str.maketrans("ACGT", "TGCA"))


SOURCE = random_bases(N)
CALLS = {"d1": (50, 2), "d2": (100, 2), "h1": (300, 1), "h2": (350, 1)}
"""0-based source positions of the SNV calls, with their ploidy: two diploid, then two haploid."""
DELETION = (140, 21)
"""A deletion's 0-based first base and REF length: it covers 140 to 160."""
MASKED = (240, 260)
"""A no-call block's 0-based first and last base, as a masked span loads in a plain VCF."""
DIFFER = {
    "head": 20,
    "between_diploid": 70,
    "between_diploid_too": 80,
    "under_deletion": 150,
    "ploidies_disagree": 200,
    "under_block": 250,
    "between_haploid": 320,
    "tail": 380,
    "called": 100,
}
"""0-based source positions whose base the target writes otherwise, by what covers them."""
TARGET_PLUS = "".join(rng.choice([b for b in "ACGT" if b != base]) if i in DIFFER.values() else base for i, base in enumerate(SOURCE))

WRITTEN = {"head": 2, "between_diploid": 2, "between_diploid_too": 2, "between_haploid": 1, "tail": 1}
"""The silent bases a row is inferred at, with its ploidy: the calls either side (one at a contig's end)."""

HEADER = [
    "##fileformat=VCFv4.2",
    f"##contig=<ID=1,length={N}>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]


def other(base: str) -> str:
    return "A" if base != "A" else "C"


def records() -> list[str]:
    rows = []
    for name, (i, ploidy) in CALLS.items():
        rows.append((i, f"1\t{i + 1}\t{name}\t{SOURCE[i]}\t{other(SOURCE[i])}\t50\tPASS\t.\tGT:GQ:DP\t{'0/1' if ploidy == 2 else '1'}:40:20"))
    start, length = DELETION
    rows.append((start, f"1\t{start + 1}\tdel\t{SOURCE[start : start + length]}\t{SOURCE[start]}\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20"))
    return [line for _, line in sorted(rows)]


def _fasta(path: Path, seq: str) -> Path:
    path.write_text(f">1\n{seq}\n")
    return path


def whole_genome(loaded: Loaded, **stated: object) -> Loaded:
    """`loaded` with its facet stating a whole genome without blocks (and anything in `stated`)."""
    values = {"callset_type": "wgs", "absence_means": "weak_reference", **stated}
    facets = loaded.facets.with_columns(pl.lit(value, dtype=FACETS[name]).alias(name) for name, value in values.items())
    return loaded.model_copy(update={"facets": facets})


def masked(loaded: Loaded) -> Loaded:
    """`loaded` with one no-call block, as the loader writes a masked span into a plain VCF that stays weak reference."""
    facet_id = loaded.facets.collect()["facet_id"].item()
    block = pl.DataFrame(
        {"facet_id": [facet_id], "chrom": ["1"], "pos": [MASKED[0] + 1], "end_pos": [MASKED[1] + 1], "kind": ["no_call"], "gq": [None], "dp_min": [None], "gl": [None], "ploidy": [None]}
    ).cast(dict(BLOCKS))
    return loaded.model_copy(update={"blocks": block.lazy()})


def setup(tmp_path: Path, minus: bool) -> tuple[ReferenceStore, Loaded, Path, str]:
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(_fasta(tmp_path / "s.fa", SOURCE), assembly_label="GRCh37")
    target = store.add_fasta(_fasta(tmp_path / "t.fa", revcomp(TARGET_PLUS) if minus else TARGET_PLUS), assembly_label="GRCh38")
    chain = tmp_path / "one.chain"
    chain.write_text(f"chain 100 1 {N} + 0 {N} 1 {N} {'-' if minus else '+'} 0 {N} 1\n{N}\n\n")
    vcf = tmp_path / "plain.vcf"
    vcf.write_text("\n".join([*HEADER, *records()]) + "\n")
    loaded = masked(whole_genome(resolve_ref(load(vcf), store, collection=source)))
    return store, loaded, chain, target


def expected(i: int, minus: bool) -> tuple[int, str, str]:
    """The inferred row at 0-based source `i`: 1-based target position, REF the target's base, ALT the source's,
    both on the target's forward strand."""
    if minus:
        return N - i, comp(TARGET_PLUS[i]), comp(SOURCE[i])
    return i + 1, TARGET_PLUS[i], SOURCE[i]


def inferred(lifted) -> dict[int, dict]:
    calls = lifted.loaded.calls.filter(pl.col("evidence_basis") == "inferred_from_silence").collect()
    return {row["pos"]: row for row in calls.iter_rows(named=True)}


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_off_by_default_the_silent_bases_are_counted_and_passed_over(tmp_path: Path, minus: bool) -> None:
    store, loaded, chain, target = setup(tmp_path, minus)
    lifted = liftover(loaded, chain, store, target=target)
    assert inferred(lifted) == {}
    assert set(lifted.loaded.calls.collect()["evidence_basis"].to_list()) == {"assay"}
    silence = lifted.silence
    assert silence is not None
    assert (silence.reason, silence.recovered, silence.sites, silence.no_ploidy) == (AbsenceReason.WHOLE_GENOME_SILENCE, False, len(WRITTEN), 1)
    lines = [w for w in lifted.loaded.warnings if "silence" in w]
    assert len(lines) == 1 and lines[0].startswith(f"{len(WRITTEN)} base(s)") and "passed over" in lines[0]


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_asked_for_each_silent_base_the_target_writes_otherwise_becomes_an_inferred_variant(tmp_path: Path, minus: bool) -> None:
    store, loaded, chain, target = setup(tmp_path, minus)
    lifted = liftover(loaded, chain, store, target=target, from_silence=True)
    rows = inferred(lifted)
    assert set(rows) == {expected(DIFFER[case], minus)[0] for case in WRITTEN}
    for case, ploidy in WRITTEN.items():
        pos, ref, alt = expected(DIFFER[case], minus)
        row = rows[pos]
        assert (row["ref"], row["alts"], row["gt"], row["gt_alleles"], row["end_pos"]) == (ref, [alt], [1] * ploidy, [alt] * ploidy, pos), case
        assert (row["gq"], row["dp"], row["filters"], row["gl"], row["source_ref_read"]) == (None, None, None, None, True), case
    # The called base lifts as the caller's own row; a covered or masked base, and one between a diploid and a
    # haploid call, give nothing. Every other base, where the assemblies agree, gives nothing either (the control).
    called = {row["pos"]: row for row in lifted.loaded.calls.filter(pl.col("evidence_basis") == "assay").collect().iter_rows(named=True)}
    assert expected(DIFFER["called"], minus)[0] in called
    for case in ("under_deletion", "under_block", "ploidies_disagree"):
        assert expected(DIFFER[case], minus)[0] not in rows, case
    assert (lifted.silence.recovered, lifted.silence.sites, lifted.silence.no_ploidy) == (True, len(WRITTEN), 1)
    assert any(w.startswith(f"{len(WRITTEN)} row(s) inferred from the facet's silence") for w in lifted.loaded.warnings)
    assert any(w.startswith("1 silent base(s)") and "two ploidies" in w for w in lifted.loaded.warnings)
    # Two facets: asking changes what the lift emits, so it names another derived facet.
    plain = liftover(loaded, chain, store, target=target)
    assert plain.loaded.facets.collect()["facet_id"].item() != lifted.loaded.facets.collect()["facet_id"].item()


def test_a_contig_with_no_call_gets_nothing(tmp_path: Path) -> None:
    """Silence on a contig the facet never wrote a call on says no ploidy and no presence: nothing is inferred
    there, and nothing is counted. The facet's one contig loses its calls here, keeping its block."""
    store, loaded, chain, target = setup(tmp_path, False)
    empty = loaded.model_copy(update={"calls": loaded.calls.filter(pl.lit(False))})
    lifted = liftover(empty, chain, store, target=target, from_silence=True)
    assert inferred(lifted) == {}
    assert (lifted.silence.sites, lifted.silence.no_ploidy) == (0, 0)


REFUSED = [
    ({"callset_type": "array", "absence_means": "unknown"}, AbsenceReason.ARRAY),
    ({"callset_type": "wes", "absence_means": "unknown"}, AbsenceReason.TARGETED),
    ({"callset_type": "panel", "absence_means": "unknown"}, AbsenceReason.TARGETED),
    ({"callset_type": "imputed", "absence_means": "unknown"}, AbsenceReason.IMPUTED),
    ({"callset_type": None, "absence_means": "unknown"}, AbsenceReason.CALLSET_TYPE_UNKNOWN),
    ({"absence_means": "blocks"}, AbsenceReason.OUTSIDE_BLOCKS),
    ({"content_filter": "snv_only"}, AbsenceReason.CONTENT_FILTER_HELD),
    ({"content_filter": "indel_only"}, AbsenceReason.CLASS_CUT_BY_FILTER),
]


@pytest.mark.parametrize(("stated", "reason"), REFUSED, ids=[reason.value + "-" + "-".join(str(v) for v in stated.values()) for stated, reason in REFUSED])
def test_silence_that_does_not_read_as_reference_is_refused_with_its_reason(tmp_path: Path, stated: dict, reason: AbsenceReason) -> None:
    """An array, an exome, a panel, imputed content, unknown silence, a gVCF's blocks and a filtered file are refused
    when asked, with `absence_support`'s reason; never forced (a file cut to SNVs stays held). Off, the lift goes on,
    counts nothing and says why."""
    store, loaded, chain, target = setup(tmp_path, False)
    facet = whole_genome(loaded, **stated)
    with pytest.raises(SilenceNotReferenceError, match=reason.value) as refused:
        liftover(facet, chain, store, target=target, from_silence=True)
    assert refused.value.reason is reason
    lifted = liftover(facet, chain, store, target=target)
    assert (lifted.silence.reason, lifted.silence.recovered, lifted.silence.sites, lifted.silence.no_ploidy) == (reason, False, None, None)
    assert not [w for w in lifted.loaded.warnings if "silence" in w]


def test_a_producer_that_omits_its_reference_calls_is_read_too(tmp_path: Path) -> None:
    """`absence_means = reference` (CGI's VCF): its silence is a reference call, read as such."""
    store, loaded, chain, target = setup(tmp_path, False)
    lifted = liftover(whole_genome(loaded, absence_means="reference"), chain, store, target=target, from_silence=True)
    assert lifted.silence.reason is AbsenceReason.OMITTED_CALLED_REFERENCE
    assert set(inferred(lifted)) == {expected(DIFFER[case], False)[0] for case in WRITTEN}


def test_the_mark_survives_a_write_and_a_reload(tmp_path: Path) -> None:
    store, loaded, chain, target = setup(tmp_path, False)
    lifted = liftover(loaded, chain, store, target=target, from_silence=True)
    # The lifted whole genome keeps a no-call block, which a VCF without blocks leaves out (RM382).
    written = write_vcf(lifted.loaded, tmp_path / "lifted.vcf.gz", drop_no_calls=True)
    text = gzip.decompress(written.path.read_bytes()).decode()
    assert "JUST_VCF_EVIDENCE=inferred_from_silence" in text and "inferred_from_silence" in text.split("#CHROM")[0]
    back = load(written.path).calls.collect()
    marked = back.filter(pl.col("evidence_basis") == "inferred_from_silence")
    assert sorted(marked["pos"].to_list()) == sorted(expected(DIFFER[case], False)[0] for case in WRITTEN)
    assert set(back.filter(pl.col("evidence_basis") != "inferred_from_silence")["evidence_basis"].to_list()) == {"assay"}
    assert "inferred_from_silence" in DERIVED_EVIDENCE


def test_an_inferred_row_is_graded_below_a_block(tmp_path: Path) -> None:
    """Graded by where it came from: asserted from silence, no vector, no number, whatever it carries. A caller's
    unquantified call is `gt_only` and a bare block `block`; an inferred row is neither."""
    store, loaded, chain, target = setup(tmp_path, False)
    lifted = liftover(loaded, chain, store, target=target, from_silence=True)
    graded = genotype_evidence(lifted.loaded).collect()
    rows = graded.filter(pl.col("evidence_basis") == "inferred_from_silence")
    assert rows.height == len(WRITTEN)
    assert set(rows["grade_basis"].to_list()) == {"inferred_from_silence"}
    assert set(rows["confidence_kind"].to_list()) == {"asserted"}
    assert rows["confidence"].is_null().all() and rows["genotype_probabilities"].is_null().all()
    # The genotype it names over [REF, ALT]: every haplotype the ALT, VCF's last genotype at its ploidy (1/1 is
    # index 2, a haploid 1 index 1).
    ploidy = {expected(DIFFER[case], False)[0]: k for case, k in WRITTEN.items()}
    assert {row["pos"]: (row["genotype_alleles"], row["genotype_index"]) for row in rows.iter_rows(named=True)} == {
        pos: ([TARGET_PLUS[pos - 1], SOURCE[pos - 1]], k) for pos, k in ploidy.items()
    }
    # The control: with a GQ written on the same rows, they still grade as inferred, never `gq`.
    with_gq = lifted.loaded.model_copy(update={"calls": lifted.loaded.calls.with_columns(pl.lit(60, dtype=pl.UInt16).alias("gq"))})
    again = genotype_evidence(with_gq).collect().filter(pl.col("evidence_basis") == "inferred_from_silence")
    assert set(again["grade_basis"].to_list()) == {"inferred_from_silence"}
    assert set(graded.filter(pl.col("evidence_basis") == "assay")["grade_basis"].to_list()) == {"gq"}



def test_consensus_refuses_an_inferred_facet_beside_its_parent(tmp_path: Path) -> None:
    """The inferred rows restate the parent's silence: never a second witness beside it. A lifted facet and its
    parent share a lineage, which consensus refuses before it reads a row (tests/test_consensus.py shows an inferred
    row read with its method's silence error, as a row derived from a reference call)."""
    store, loaded, chain, target = setup(tmp_path, False)
    lifted = liftover(loaded, chain, store, target=target, from_silence=True)
    with pytest.raises(ValueError, match="was made from facet"):
        consensus([loaded, lifted.loaded], atlas=None, default_rate=0.01)


def test_a_target_base_two_source_regions_reach_is_refused(tmp_path: Path) -> None:
    """Two source regions the chain sends to one target place (a stretch the source holds twice, the target once):
    silence in one says nothing of the person's base there, since the other region may hold it otherwise. Each such
    base is refused and counted (`two_images`), never written, on or off; a base only one region reaches is written.
    The source is 300 bases, the target 200: one chain sends source 0-199 to target 0-199, another source 200-299 to
    target 100-199 again. Calls at 10 and 290 give every stretch a ploidy of two."""
    n, size = 300, 200
    local = random.Random(3672)
    source = "".join(local.choice("ACGT") for _ in range(n))
    changed = {40, 60, 120, 150}
    target = "".join(local.choice([b for b in "ACGT" if b != base]) if i in changed else base for i, base in enumerate(source[:size]))
    store = ReferenceStore.open(tmp_path / "store")
    s_digest = store.add_fasta(_fasta(tmp_path / "s.fa", source), assembly_label="GRCh37")
    t_digest = store.add_fasta(_fasta(tmp_path / "t.fa", target), assembly_label="GRCh38")
    chain = tmp_path / "two.chain"
    chain.write_text(f"chain 100 1 {n} + 0 200 1 {size} + 0 200 1\n200\n\nchain 50 1 {n} + 200 300 1 {size} + 100 200 2\n100\n\n")
    called = {10, 290}
    rows = [f"1\t{i + 1}\tc{i}\t{source[i]}\t{other(source[i])}\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20" for i in sorted(called)]
    vcf = tmp_path / "plain.vcf"
    vcf.write_text("\n".join([HEADER[0], f"##contig=<ID=1,length={n}>", *HEADER[2:], *rows]) + "\n")
    loaded = whole_genome(resolve_ref(load(vcf), store, collection=s_digest))
    # Read off the sequences: a silent source base whose target base differs, by how many source bases reach it.
    once = {s + 1 for s in range(0, 100) if source[s] != target[s] and s not in called}
    twice = [s for s in range(100, 200) if source[s] != target[s]] + [s for s in range(200, 300) if source[s] != target[s - 100] and s not in called]
    assert once == {41, 61} and len(twice) > 2, "the layout has both kinds"
    for asked in (False, True):
        lifted = liftover(loaded, chain, store, target=t_digest, from_silence=asked)
        assert (lifted.silence.sites, lifted.silence.two_images) == (len(once), len(twice)), asked
        assert set(inferred(lifted)) == (once if asked else set()), asked
    assert any("another source base to the same target base" in w for w in lifted.loaded.warnings)
