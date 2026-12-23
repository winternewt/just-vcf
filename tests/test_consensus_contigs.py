"""A consensus over facets read against two collections compares them contig by contig, as concordance
does (RM330): synthetic VCF facets on a small refget store holding two collections.

The store is the default one (`ReferenceStore.open()`, under the test's own cache dir), so `consensus`
finds it without being told, as a caller's would; one case passes it as `reference=` too. Which contigs
share one sequence, and so how many are read, is worked out here from the two collections written.
"""

import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceMismatchError, ReferenceStore, load, resolve_ref
from just_vcf.concordance import concordance
from just_vcf.consensus import consensus
from just_vcf.loading import Loaded

RNG = random.Random(330)


def _random(n: int) -> str:
    return "".join(RNG.choice("ACGT") for _ in range(n))


SEQ = {"1": _random(2000), "2": _random(1000), "MT": _random(600)}
"""The first collection: two primary contigs and MT, which is not primary."""

PRIMARY_POS = 100
MT_POS = 50
CHANGED = 300
"""A 1-based position away from every row, where a second collection's contig differs by one base."""


def _changed(seq: str, at: int) -> str:
    return seq[: at - 1] + next(x for x in "ACGT" if x != seq[at - 1]) + seq[at:]


def _masked(seq: str, start: int, length: int) -> str:
    return seq[: start - 1] + "N" * length + seq[start - 1 + length :]


SECOND = {
    # Every primary contig the same sequence, MT another: one assembly, MT left out.
    "mt_differs": dict(SEQ, MT=_changed(SEQ["MT"], CHANGED)),
    # Contig 1 longer: another assembly.
    "primary_longer": dict(SEQ, **{"1": SEQ["1"] + "ACGTACGTAC"}),
    # Contig 1 masked at equal length: another edition of one assembly (RM326).
    "primary_masked": dict(SEQ, **{"1": _masked(SEQ["1"], CHANGED, 200)}),
}


def write_fasta(path: Path, seqs: dict[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in seqs.items()))
    return path


def write_vcf(path: Path, seqs: dict[str, str], rows: list[tuple[str, int, str]]) -> Path:
    """`rows` are `(chrom, pos, gt)`, each an SNV off the base `seqs` holds there."""
    meta = ["##fileformat=VCFv4.3", f"##test_facet={path.stem}", *(f"##contig=<ID={c},length={len(s)}>" for c, s in seqs.items())]
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    body = []
    for chrom, pos, gt in rows:
        ref = seqs[chrom][pos - 1]
        alt = next(x for x in "ACGT" if x != ref)
        body.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}")
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


ROWS = [("1", PRIMARY_POS, "0/1"), ("MT", MT_POS, "1")]


def facet(tmp_path: Path, name: str, seqs: dict[str, str], store: ReferenceStore, collection: str) -> Loaded:
    """A facet over `ROWS`, its REF read against `collection`, labelled GRCh38 with a caller of its own."""
    loaded = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", seqs, ROWS)), store, collection=collection)
    schema = loaded.facets.collect_schema()
    values = {"assembly_label": "GRCh38", "caller": name, "caller_version": "1"}
    return Loaded(
        facets=loaded.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in values.items()]),
        calls=loaded.calls,
        blocks=loaded.blocks,
        links=loaded.links,
    )


def _facet_id(one: Loaded) -> str:
    return one.facets.collect()["facet_id"].item()


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    """The default store, holding SEQ."""
    s = ReferenceStore.open()
    s.add_fasta(write_fasta(tmp_path / "first.fa", SEQ))
    return s


def _pair(tmp_path: Path, store: ReferenceStore, case: str) -> tuple[Loaded, Loaded]:
    first = store.collections()[0]
    second = store.add_fasta(write_fasta(tmp_path / f"{case}.fa", SECOND[case]))
    a = facet(tmp_path, "a", SEQ, store, first)
    b = facet(tmp_path, "b", SECOND[case], store, second)
    return tuple(sorted((a, b), key=_facet_id))  # type: ignore[return-value]


@pytest.mark.parametrize("passed", [False, True], ids=["default_store", "reference_given"])
def test_collections_equal_on_every_primary_contig_read_the_shared_contigs(tmp_path: Path, store: ReferenceStore, passed: bool) -> None:
    a, b = _pair(tmp_path, store, "mt_differs")
    kwargs = {"reference": store} if passed else {}
    result = consensus([a, b], atlas=None, default_rate=0.01, **kwargs)
    shared = sorted(chrom for chrom in SEQ if SEQ[chrom] == SECOND["mt_differs"][chrom])
    left_out = sorted(set(SEQ) - set(shared))
    assert left_out == ["MT"]
    support = result.support.collect()
    assert support.select("chrom", "pos").rows() == [("1", PRIMARY_POS)]
    assert set(result.calls.collect()["chrom"].to_list()) == {"1"}
    da, db = (one.facets.collect()["ref_seqcol_digest"].item() for one in (a, b))
    assert f"collections {da} and {db} differ; {len(shared)} contigs share one sequence and are compared, the rest are not" in result.warnings
    assert f"{len(left_out)} contig(s) carrying calls not read, their sequence not shared by every collection: {', '.join(left_out)}" in result.warnings
    # Concordance on the same pair reads the same contigs and says so in the same words.
    pair = concordance(a, b, reference=store)
    assert set(pair.sites.collect()["chrom"].to_list()) == {"1"}
    assert [line for line in pair.warnings if line.startswith("collections ")] == [line for line in result.warnings if line.startswith("collections ")]
    # The consensus facet names no one collection: its parents' differ.
    assert result.facets.collect()["ref_seqcol_digest"].item() is None


@pytest.mark.parametrize(("case", "hint"), [("primary_longer", "lift one onto the other's assembly first"), ("primary_masked", "read both facets' REF against one collection")])
def test_a_primary_contig_that_differs_is_refused_as_concordance_refuses_it(tmp_path: Path, store: ReferenceStore, case: str, hint: str) -> None:
    a, b = _pair(tmp_path, store, case)
    with pytest.raises(ReferenceMismatchError) as by_concordance:
        concordance(a, b, reference=store)
    with pytest.raises(ReferenceMismatchError) as by_consensus:
        consensus([a, b], atlas=None, default_rate=0.01)
    assert str(by_consensus.value) == str(by_concordance.value)
    assert hint in str(by_consensus.value)
    assert "primary contig(s) 1 differ in sequence" in str(by_consensus.value)


def test_three_facets_on_two_collections_and_one_unread_read_the_shared_contigs(tmp_path: Path, store: ReferenceStore) -> None:
    """Where one facet's REF was not read, the label stands for it and the facets read are compared contig by contig."""
    a, b = _pair(tmp_path, store, "mt_differs")
    unread = load(write_vcf(tmp_path / "c.vcf", SEQ, ROWS))
    schema = unread.facets.collect_schema()
    c = Loaded(
        facets=unread.facets.with_columns(pl.lit("GRCh38", dtype=schema["assembly_label"]).alias("assembly_label"), pl.lit("c", dtype=schema["caller"]).alias("caller")),
        calls=unread.calls,
        blocks=unread.blocks,
        links=unread.links,
    )
    result = consensus([a, b, c], atlas=None, default_rate=0.01)
    assert result.support.collect().select("chrom", "pos").rows() == [("1", PRIMARY_POS)]
    assert "assembly not checked by content: REF not read on every facet, all labelled GRCh38" in result.warnings
    assert any(line.startswith("collections ") and "2 contigs share one sequence" in line for line in result.warnings)


def test_one_collection_reads_every_contig(tmp_path: Path, store: ReferenceStore) -> None:
    """The control: facets on one collection are read on every contig, with no line about collections."""
    first = store.collections()[0]
    a = facet(tmp_path, "a", SEQ, store, first)
    b = facet(tmp_path, "b", SEQ, store, first)
    result = consensus([a, b], atlas=None, default_rate=0.01)
    assert result.support.collect().select("chrom", "pos").rows() == [("1", PRIMARY_POS), ("MT", MT_POS)]
    assert not any(line.startswith("collections ") or "contig(s) carrying calls not read" in line for line in result.warnings)
    assert result.facets.collect()["ref_seqcol_digest"].item() == first
