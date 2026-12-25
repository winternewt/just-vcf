"""An array's row speaks only for its own probe's class (RM303, RM304): concordance, consensus, panel
reads and `query`.

A whole-genome caller's rows are gated by the classes the whole facet carries (`callset.class_gate`,
RM299 to RM302). An array is a set of probes, each for its own allele, so an array facet's row is read
only for alleles of the row's own class (`callset.row_class_expr`). The arrays here are AncestryDNA
exports whose `I`/`D` rows `resolve_ref` reads against `test_probes`' synthetic manifest: `rs100` probes
a deletion at 501, `rs200` an insertion at 1001, both on contig 1 of `test_reference.SEQ`. Every
expected allele is spelled from that contig here; the whole-genome facets are VCFs over the same
sequence, written to spell each indel as the probe's row spells it.
"""

import re
import sys
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, liftover, load, normalize, resolve_ref
from just_vcf.callset import row_class_expr
from just_vcf.concordance import concordance
from just_vcf.consensus import consensus
from just_vcf.imputation.markers import fit_markers
from just_vcf.liftover import INDEL_CODES, KEEPS_INDEL_CODES_SINCE, LIFT_VERSION
from just_vcf.loading import Loaded
from just_vcf.schema import EvidenceBasis
from just_vcf.query import PresenceBasis, query
from just_vcf.site_genotypes import facet_of, panel_sites, read_site_genotypes
from test_consensus import E, TRIANGLE, hard, posterior, rows_of
from test_imputation_markers import sites as panel_table
from test_probes import CONTIG, INSERTED, as_chip, coded_export, export, grch37_store, manifests, reverse_complement  # noqa: F401 (fixtures)
from test_reference import SEQ

DELETION_AT, INSERTION_AT = 501, 1001
"""Where the manifest's two indel probes are spelled (their `MapInfo`, the exports' positions)."""
DELETION_REF, DELETION_ALT = CONTIG[500:504], CONTIG[503]
"""The deletion probe's site as `place_indel` spells it at 501: the deleted bases and the base after."""
INSERTION_REF, INSERTION_ALT = CONTIG[1000], INSERTED + CONTIG[1000]
"""The insertion probe's site at 1001: the base after the gap, with the inserted bases before it."""
ANCHOR = 1300
"""An SNV probe's position, where the whole genome calls an insertion anchored on the probe's base."""


def other(b: str) -> str:
    return next(x for x in "ACGT" if x != b)


def snv_gt(pos: int, copies: int) -> str:
    """An export's two letters at `pos` holding `copies` of `other(REF)`."""
    ref = CONTIG[pos - 1]
    return ref * (2 - copies) + other(ref) * copies


def chip(tmp_path: Path, store: ReferenceStore, rows: list[tuple[str, str, int, str]], name: str = "chip") -> Loaded:
    """An AncestryDNA export (an array, `callset_type = array`) with REF read and its codes resolved."""
    directory = tmp_path / name
    directory.mkdir()
    resolved = resolve_ref(load(coded_export(directory, rows)), store)
    assert resolved.facets.collect()["callset_type"][0] == "array"
    assert resolved.calls.collect()["ref"].null_count() == 0, "every row read"
    return resolved


def write_vcf(path: Path, records: list[tuple[int, str, str, str]]) -> Path:
    """A one-sample VCF on contig 1 of `SEQ`: `(pos, ref, alt, gt)` records, every contig declared."""
    meta = ["##fileformat=VCFv4.3", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items())]
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    body = [f"1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}" for pos, ref, alt, gt in sorted(records)]
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


def genome(tmp_path: Path, store: ReferenceStore, name: str, records: list[tuple[int, str, str, str]]) -> Loaded:
    """A VCF facet whose callset type is not an array (too few rows to name one: null), REF read."""
    resolved = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", records)), store)
    assert resolved.facets.collect()["callset_type"][0] is None
    return resolved


def snv(pos: int, gt: str) -> tuple[int, str, str, str]:
    ref = CONTIG[pos - 1]
    return (pos, ref, other(ref), gt)


def insertion_at_anchor(gt: str) -> tuple[int, str, str, str]:
    ref = CONTIG[ANCHOR - 1]
    return (ANCHOR, ref, ref + other(CONTIG[ANCHOR]) * 2, gt)


def classes_of(loaded: Loaded) -> set[str]:
    return {entry["variant_class"] for entry in loaded.facets.collect()["variant_classes"][0]}


def one(sites: pl.DataFrame, pos: int, alt: str) -> dict:
    (row,) = sites.filter((pl.col("pos") == pos) & (pl.col("alt") == alt)).iter_rows(named=True)
    return row


def labelled(loaded: Loaded, caller: str) -> Loaded:
    """The facet with its caller named, as the consensus reads a facet's method from the atlas."""
    schema = loaded.facets.collect_schema()
    values = {"caller": caller, "caller_version": "1"}
    return Loaded(
        facets=loaded.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in values.items()]),
        calls=loaded.calls,
        blocks=loaded.blocks,
        links=loaded.links,
    )


def at(result, pos: int, alt: str) -> dict:
    (row,) = [row for row in rows_of(result) if row["pos"] == pos and row["alts"] == [alt]]
    return row


def silent_reasons(result, loaded: Loaded) -> str:
    facet_id = loaded.facets.collect()["facet_id"][0]
    (line,) = [line for line in result.warnings if line.startswith(f"facet {facet_id} silent on")]
    return line


# --- 1. an array facet's row: concordance ----------------------------------------------------------


def test_a_chips_snv_row_says_nothing_of_an_insertion_though_the_chip_carries_an_indel(
    tmp_path: Path, grch37_store: ReferenceStore, manifests: Path
) -> None:
    """A chip with one resolved non-REF indel counts `indel` among its classes, so the facet-level gate
    read its hom-ref SNV probe row at the insertion's anchor as zero copies of the insertion. The row is
    an SNV probe and says nothing of an insertion: the allele stays one-sided (`class_not_carried`)."""
    array = chip(tmp_path, grch37_store, [("rs100", "1", DELETION_AT, "DI"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 0)), ("rs2", "1", 1700, snv_gt(1700, 1))])
    assert classes_of(array) == {"snv", "indel"}
    ins = insertion_at_anchor("0/1")
    wgs = genome(tmp_path, grch37_store, "wgs", [ins, snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")])
    result = concordance(wgs, array)
    lone = one(result.sites.collect(), ANCHOR, ins[2])
    assert (lone["variant_class"], lone["key"], lone["agreement"], lone["absence"], lone["a_copies"], lone["b_copies"]) == (
        "indel", None, "only_a", "class_not_carried", 1, None,
    )  # fmt: skip
    assert any("indel alleles of facet a" in line and "class_not_carried" in line for line in result.warnings), result.warnings


def test_a_chips_indel_probe_row_is_read_for_its_indel_and_not_for_an_snv(tmp_path: Path, grch37_store: ReferenceStore, manifests: Path) -> None:
    """A chip whose `I`/`D` rows are all hom-ref counts no indel, so the facet-level gate withheld its
    deletion probe row from the deletion it probes. The probe looked and saw none: zero copies, a
    mismatch against the genome's het call (key `site`). Its hom-ref insertion probe row has a one-base
    REF and no ALT, an SNV row's shape, but `source_gt` keeps its codes: it is an indel probe, and says
    nothing of an SNV at that base."""
    array = chip(
        tmp_path, grch37_store,
        [("rs100", "1", DELETION_AT, "II"), ("rs200", "1", INSERTION_AT, "DD"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 1))],
    )  # fmt: skip
    assert classes_of(array) == {"snv"}
    calls = {row["pos"]: row for row in array.calls.collect().iter_rows(named=True)}
    assert (calls[DELETION_AT]["ref"], calls[DELETION_AT]["alts"]) == (DELETION_REF, [])
    assert (calls[INSERTION_AT]["ref"], calls[INSERTION_AT]["alts"], calls[INSERTION_AT]["source_gt"]) == (INSERTION_REF, [], "DD")
    snv_there = snv(INSERTION_AT, "0/1")
    wgs = genome(tmp_path, grch37_store, "wgs", [(DELETION_AT, DELETION_REF, DELETION_ALT, "0/1"), snv_there, snv(ANCHOR, "0/1"), insertion_at_anchor("0/1")])
    sites = concordance(wgs, array).sites.collect()
    read = one(sites, DELETION_AT, DELETION_ALT)
    assert (read["key"], read["agreement"], read["absence"], read["a_copies"], read["b_copies"]) == ("site", "mismatch", "other_alleles", 1, 0)
    lone = one(sites, INSERTION_AT, snv_there[2])
    assert (lone["variant_class"], lone["key"], lone["agreement"], lone["absence"], lone["b_copies"]) == ("snv", None, "only_a", "class_not_carried", None)


def test_a_genomes_rows_keep_the_facet_level_gate(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The control: the same rows written by a facet that is not an array (a VCF of unknown callset
    type) are read as before. It carries an indel, so its hom-ref SNV row at the insertion's anchor is
    read for the insertion (zero copies, a mismatch); one carrying no indel has it withheld."""
    ins = insertion_at_anchor("0/1")
    wgs = genome(tmp_path, grch37_store, "wgs", [ins, snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")])
    carries = genome(tmp_path, grch37_store, "carries", [snv(ANCHOR, "0/0"), snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")])
    read = one(concordance(wgs, carries).sites.collect(), ANCHOR, ins[2])
    assert (read["key"], read["agreement"], read["absence"], read["a_copies"], read["b_copies"]) == ("site", "mismatch", "other_alleles", 1, 0)
    lacks = genome(tmp_path, grch37_store, "lacks", [snv(ANCHOR, "0/0"), snv(1700, "0/1")])
    lone = one(concordance(wgs, lacks).sites.collect(), ANCHOR, ins[2])
    assert (lone["key"], lone["agreement"], lone["absence"]) == (None, "only_a", "class_not_carried")


# --- 1. an array facet's row: consensus ------------------------------------------------------------


def test_the_consensus_reads_a_chips_row_only_for_its_own_class(tmp_path: Path, grch37_store: ReferenceStore, manifests: Path) -> None:
    """RM303 in the consensus. A chip with a resolved het deletion carries `indel`; its hom-ref SNV probe
    row at the insertion's anchor is silent on the insertion (`class_not_carried`), never a vote of zero
    copies. Its hom-ref deletion probe row of another chip, which counts no indel, votes zero copies of
    the deletion it probes."""
    ins = insertion_at_anchor("0/1")
    wgs = labelled(genome(tmp_path, grch37_store, "wgs", [ins, snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")]), "X")
    with_indel = labelled(chip(tmp_path, grch37_store, [("rs100", "1", DELETION_AT, "DI"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 0)), ("rs2", "1", 1700, snv_gt(1700, 1))]), "Y")
    assert classes_of(with_indel) == {"snv", "indel"}
    result = consensus([wgs, with_indel], atlas=TRIANGLE)
    lone = at(result, ANCHOR, ins[2])
    assert (lone["s_variant_class"], lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == ("indel", 1, 0, 1)
    assert lone["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5)
    assert "class_not_carried 1" in silent_reasons(result, with_indel)

    hom_ref = labelled(chip(tmp_path, grch37_store, [("rs100", "1", DELETION_AT, "II"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 1))], name="hom_ref"), "Y")
    assert classes_of(hom_ref) == {"snv"}
    result = consensus([wgs, hom_ref], atlas=TRIANGLE)
    read = at(result, DELETION_AT, DELETION_ALT)
    assert (read["s_supported"], read["s_contradicted"], read["s_silent"]) == (1, 1, 0)
    assert read["gp"] == pytest.approx(posterior([hard(1, E["X"]), hard(0, E["Y"])]), rel=1e-5)


def test_the_consensus_keeps_the_facet_level_gate_for_a_genome(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The control: a facet that is not an array and carries an indel votes zero copies of the insertion
    from its hom-ref SNV row at the anchor, as before."""
    ins = insertion_at_anchor("0/1")
    wgs = labelled(genome(tmp_path, grch37_store, "wgs", [ins, snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")]), "X")
    carries = labelled(genome(tmp_path, grch37_store, "carries", [snv(ANCHOR, "0/0"), snv(1700, "0/1"), (DELETION_AT, DELETION_REF, DELETION_ALT, "0/1")]), "Y")
    read = at(consensus([wgs, carries], atlas=TRIANGLE), ANCHOR, ins[2])
    assert (read["s_supported"], read["s_contradicted"], read["s_silent"]) == (1, 1, 0)


# --- 1. an array facet's row: a panel's sites ------------------------------------------------------


def _panel(*positions: int) -> pl.DataFrame:
    return panel_sites(
        pl.DataFrame(
            {
                "chrom": ["1"] * len(positions),
                "pos": list(positions),
                "ref_allele": [CONTIG[p - 1] for p in positions],
                "effect_allele": [other(CONTIG[p - 1]) for p in positions],
            }
        )
    )


def test_a_chips_insertion_probe_row_is_not_read_at_a_panel_snv(tmp_path: Path, grch37_store: ReferenceStore, manifests: Path) -> None:
    """A hom-ref insertion probe row (`DD`) at a panel SNV's position holds REF twice, both panel alleles,
    and was read as zero copies of the panel's ALT. It probes an insertion: `class_not_carried`. The
    chip's SNV probe row at another panel site is read as before."""
    array = chip(tmp_path, grch37_store, [("rs200", "1", INSERTION_AT, "DD"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 1))])
    read = read_site_genotypes(array, facet_of(array), _panel(INSERTION_AT, ANCHOR))
    assert read.select("count", "basis").rows() == [(None, "class_not_carried"), (1, "observed")]


def test_a_genomes_hom_ref_insertion_row_is_read_at_a_panel_snv_as_before(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The control: a facet that is not an array and carries SNVs has its hom-ref insertion row at a
    panel SNV read as zero copies, as before (the facet-level gate)."""
    wgs = genome(tmp_path, grch37_store, "wgs", [(INSERTION_AT, INSERTION_REF, INSERTION_ALT, "0/0"), snv(ANCHOR, "0/1")])
    read = read_site_genotypes(wgs, facet_of(wgs), _panel(INSERTION_AT, ANCHOR))
    assert read.select("count", "basis").rows() == [(0, "observed"), (1, "observed")]


# --- 1. an array facet's row: `query` (RM304) -------------------------------------------------------


def _carries(loaded: Loaded, pos: int, ref: str, alt: str) -> tuple[bool | None, PresenceBasis, int]:
    (answer,) = query(loaded).carries(chrom="1", pos=pos, ref=ref, alt=alt)
    return answer.carried, answer.basis, answer.rows


def test_query_reads_a_chips_insertion_probe_row_for_no_snv(tmp_path: Path, grch37_store: ReferenceStore, manifests: Path) -> None:
    """A hom-ref insertion probe row (`DD`, a one-base REF and no ALT) at a base answered an SNV there
    `site_genotyped`, `carried=False`: the chip never probed an SNV at that base. It is unknown,
    `class_not_carried`, still a row there so no block or absence rule reads the position; so is the
    deletion probe's row (`II`) for an SNV at its first base. An SNV probe's row says nothing of an
    insertion anchored on its base either."""
    array = chip(
        tmp_path, grch37_store,
        [("rs100", "1", DELETION_AT, "II"), ("rs200", "1", INSERTION_AT, "DD"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 1)), ("rs2", "1", 1700, snv_gt(1700, 0))],
    )  # fmt: skip
    assert _carries(array, INSERTION_AT, INSERTION_REF, other(INSERTION_REF)) == (None, PresenceBasis.CLASS_NOT_CARRIED, 1)
    assert _carries(array, DELETION_AT, DELETION_REF[0], other(DELETION_REF[0])) == (None, PresenceBasis.CLASS_NOT_CARRIED, 1)
    ins = insertion_at_anchor("0/1")
    assert _carries(array, ANCHOR, ins[1], ins[2]) == (None, PresenceBasis.CLASS_NOT_CARRIED, 1)


def test_query_reads_a_chips_snv_probe_row_and_an_unread_row_as_before(tmp_path: Path, grch37_store: ReferenceStore, manifests: Path) -> None:
    """The control: the chip's hom-ref SNV probe row answers `site_genotyped`, `carried=False`, its het
    one `stated`, as before, though the chip carries an indel. Before `resolve_ref` an SNV probe row's
    class cannot be told (no REF, no code): it is read as before, `alleles_unresolved`."""
    rows = [("rs100", "1", DELETION_AT, "DI"), ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 1)), ("rs2", "1", 1700, snv_gt(1700, 0))]
    array = chip(tmp_path, grch37_store, rows)
    assert classes_of(array) == {"snv", "indel"}
    assert _carries(array, 1700, CONTIG[1699], other(CONTIG[1699])) == (False, PresenceBasis.SITE_GENOTYPED, 1)
    assert _carries(array, ANCHOR, CONTIG[ANCHOR - 1], other(CONTIG[ANCHOR - 1])) == (True, PresenceBasis.STATED, 1)
    directory = tmp_path / "unread"
    directory.mkdir()
    unread = load(coded_export(directory, rows))
    assert unread.facets.collect()["callset_type"][0] == "array"
    assert _carries(unread, 1700, CONTIG[1699], other(CONTIG[1699])) == (None, PresenceBasis.ALLELES_UNRESOLVED, 1)


def test_query_reads_a_genomes_hom_ref_insertion_row_for_an_snv_as_before(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The control: a facet that is not an array and carries SNVs answers an SNV at its hom-ref insertion
    row's base from the row, `site_genotyped`, `carried=False` (the facet-level gate)."""
    wgs = genome(tmp_path, grch37_store, "wgs", [(INSERTION_AT, INSERTION_REF, INSERTION_ALT, "0/0"), snv(ANCHOR, "0/1")])
    assert _carries(wgs, INSERTION_AT, INSERTION_REF, other(INSERTION_REF)) == (False, PresenceBasis.SITE_GENOTYPED, 1)


# --- 3. GET-Evidence GFF blocks: one-base `ref` blocks read per probe --------------------------------


BLOCK_AT = 2000
"""A base the GFF lists as `REF` (a one-base `ref` block), where the genome calls an insertion anchored on
it, a deletion starting at it, or an SNV at it."""


def gff(tmp_path: Path, store: ReferenceStore, blocks: list[int | tuple[int, int]], snvs: list[tuple[int, int]]) -> Loaded:
    """A GET-Evidence genome GFF on GRCh37: a `REF` row (a one-base `ref` block) at each of `blocks`, or
    over each `(start, end)` given, an `SNP` row stating REF at each `(pos, copies)` of `snvs`. Its
    callset type is not an array (null: the format declares no read evidence)."""
    spans = [block if isinstance(block, tuple) else (block, block) for block in blocks]
    rows = [f"chr1\tCGI\tREF\t{start}\t{end}\t.\t+\t.\t." for start, end in spans]
    for pos, copies in snvs:
        ref = CONTIG[pos - 1]
        alleles = "/".join([ref] * (2 - copies) + [other(ref)] * copies) if copies < 2 else other(ref)
        rows.append(f"chr1\tCGI\tSNP\t{pos}\t{pos}\t.\t+\t.\talleles {alleles};ref_allele {ref}")
    rows.sort(key=lambda line: int(line.split("\t")[3]))
    path = tmp_path / "genome.gff"
    path.write_text("##genome-build b37\n" + "\n".join(rows) + "\n")
    resolved = resolve_ref(load(path), store)
    facet = resolved.facets.collect().row(0, named=True)
    assert (facet["format_id"], facet["callset_type"], facet["absence_means"]) == ("get_evidence_gff", None, "blocks")
    assert resolved.blocks.collect().select("pos", "end_pos", "kind").rows() == [(start, end, "ref") for start, end in spans]
    return resolved


def gvcf(tmp_path: Path, store: ReferenceStore, blocks: list[int], snvs: list[tuple[int, int]]) -> Loaded:
    """A caller's gVCF over the same sites: a one-base `<*>` reference block at each of `blocks`."""
    meta = ["##fileformat=VCFv4.3", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items())]
    meta += ['##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##ALT=<ID=*,Description="Any other allele">']
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    body = [(pos, f"1\t{pos}\t.\t{CONTIG[pos - 1]}\t<*>\t.\tPASS\tEND={pos}\tGT\t0/0") for pos in blocks]
    gts = {0: "0/0", 1: "0/1", 2: "1/1"}
    body += [(pos, f"1\t{pos}\t.\t{CONTIG[pos - 1]}\t{other(CONTIG[pos - 1])}\t.\tPASS\t.\tGT\t{gts[copies]}") for pos, copies in snvs]
    path = tmp_path / "caller.g.vcf"
    path.write_text("\n".join([*meta, header, *(line for _, line in sorted(body))]) + "\n")
    resolved = resolve_ref(load(path), store)
    assert resolved.facets.collect()["absence_means"][0] == "blocks"
    return resolved


def block_genome(tmp_path: Path, store: ReferenceStore) -> tuple[Loaded, dict[str, tuple[int, str, str, str]]]:
    """A whole genome with an insertion anchored at BLOCK_AT, a deletion starting at BLOCK_AT + 10 and an
    SNV at BLOCK_AT + 20, each het, the bases they start at listed by the GFF as `REF`."""
    ins_ref, del_ref = CONTIG[BLOCK_AT - 1], CONTIG[BLOCK_AT + 9 : BLOCK_AT + 12]
    alleles = {
        "insertion": (BLOCK_AT, ins_ref, ins_ref + other(CONTIG[BLOCK_AT]) * 2, "0/1"),
        "deletion": (BLOCK_AT + 10, del_ref, del_ref[0], "0/1"),
        "snv": snv(BLOCK_AT + 20, "0/1"),
    }
    return genome(tmp_path, store, "wgs", [*alleles.values(), snv(1700, "0/1")]), alleles


def test_a_gff_one_base_ref_block_says_nothing_of_an_indel(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """RM303, the blocks. A GET-Evidence GFF lists hom-ref sites one base each (`REF` rows, one-base `ref`
    blocks): probe-shaped, each speaking for an SNV at its base. Its block at an insertion's anchor, or at
    a deletion's first base, read `ref_block`, zero copies; it says nothing of either (`class_not_carried`).
    Its block at an SNV is read as before."""
    wgs, alleles = block_genome(tmp_path, grch37_store)
    listed = gff(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 10, BLOCK_AT + 20], [(1700, 1)])
    result = concordance(wgs, listed)
    sites = result.sites.collect()
    for kind in ("insertion", "deletion"):
        pos, _, alt, _ = alleles[kind]
        lone = one(sites, pos, alt)
        assert (lone["key"], lone["agreement"], lone["absence"], lone["b_copies"]) == (None, "only_a", "class_not_carried", None), kind
    pos, _, alt, _ = alleles["snv"]
    read = one(sites, pos, alt)
    assert (read["agreement"], read["absence"]) == ("only_a", "ref_block")
    assert any("indel alleles of facet a lie in a one-base ref block of facet b" in line for line in result.warnings), result.warnings


def test_a_callers_one_base_ref_block_is_read_for_an_insertion_as_before(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The control: a caller's gVCF block over the same bases is the caller's reference call, which
    speaks for an insertion anchored there too: `ref_block`, as before, even one base long. A deletion
    replaces the bases after its first, which the one-base block does not cover: `unknown` since RM329,
    as any caller's block over part of a deletion's REF span reads."""
    wgs, alleles = block_genome(tmp_path, grch37_store)
    caller = gvcf(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 10, BLOCK_AT + 20], [(1700, 1)])
    sites = concordance(wgs, caller).sites.collect()
    expected = {"insertion": "ref_block", "deletion": "unknown", "snv": "ref_block"}
    assert {kind: one(sites, alleles[kind][0], alleles[kind][2])["absence"] for kind in expected} == expected


def test_the_consensus_reads_a_gff_one_base_block_only_for_an_snv(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """RM303 in the consensus: the GFF's one-base block at an insertion's anchor is silent on it
    (`class_not_carried`), never a vote of zero copies; at an SNV it still votes. A caller's gVCF block
    there votes zero copies of the insertion, as before, and not of the deletion, whose later bases it
    does not cover (RM329)."""
    wgs, alleles = block_genome(tmp_path, grch37_store)
    wgs = labelled(wgs, "X")
    listed = labelled(gff(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 10, BLOCK_AT + 20], [(1700, 1)]), "Y")
    result = consensus([wgs, listed], atlas=TRIANGLE)
    for kind in ("insertion", "deletion"):
        pos, _, alt, _ = alleles[kind]
        lone = at(result, pos, alt)
        assert (lone["s_supported"], lone["s_contradicted"], lone["s_silent"]) == (1, 0, 1), kind
        assert lone["gp"] == pytest.approx(posterior([hard(1, E["X"])]), rel=1e-5), kind
    assert "class_not_carried 2" in silent_reasons(result, listed)
    pos, _, alt, _ = alleles["snv"]
    assert at(result, pos, alt)["s_contradicted"] == 1

    caller = labelled(gvcf(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 10, BLOCK_AT + 20], [(1700, 1)]), "Y")
    result = consensus([wgs, caller], atlas=TRIANGLE)
    expected = {"insertion": (1, 0), "deletion": (0, 1), "snv": (1, 0)}
    votes = {kind: at(result, alleles[kind][0], alleles[kind][2]) for kind in expected}
    assert {kind: (row["s_contradicted"], row["s_silent"]) for kind, row in votes.items()} == expected


def test_a_gff_one_base_block_at_a_panel_snv_is_read_as_before(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """A panel's sites are SNVs, which a GFF's one-base block speaks for: the panel read is unchanged,
    homozygous reference inside the block, unknown outside every block."""
    listed = gff(tmp_path, grch37_store, [BLOCK_AT], [(1700, 1)])
    read = read_site_genotypes(listed, facet_of(listed), _panel(1700, BLOCK_AT, BLOCK_AT + 5))
    assert read.select("count", "basis").rows() == [(1, "observed"), (0, "absent_as_reference"), (None, "absent")]


def _asked_at_block() -> dict[str, tuple[str, str]]:
    """An allele of each class starting at BLOCK_AT, as `query` asks it: `(ref, alt)`."""
    one, two = CONTIG[BLOCK_AT - 1], CONTIG[BLOCK_AT - 1 : BLOCK_AT + 1]
    return {
        "insertion": (one, one + other(CONTIG[BLOCK_AT]) * 2),
        "deletion": (two, two[0]),
        "mnv": (two, other(two[0]) + other(two[1])),
        "snv": (one, other(one)),
    }


def _presence_at(loaded: Loaded, ref: str, alt: str) -> tuple[bool | None, PresenceBasis, EvidenceBasis | None]:
    (answer,) = query(loaded).carries(chrom="1", pos=BLOCK_AT, ref=ref, alt=alt)
    return answer.carried, answer.basis, answer.evidence_basis


def test_query_reads_a_gff_one_base_block_only_for_an_snv(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """RM303 in `query` (audit 19): the GFF lists BLOCK_AT and the base after it as `REF`, one base each.
    Each block speaks for an SNV at its base: the SNV reads `ref_block`, zero copies. An insertion
    anchored there, a deletion or an MNV starting there read `ref_block` though no block looked at them;
    each is `class_not_carried`, carried unknown, no evidence basis."""
    listed = gff(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 1], [(1700, 1)])
    asked = _asked_at_block()
    for kind in ("insertion", "deletion", "mnv"):
        assert _presence_at(listed, *asked[kind]) == (None, PresenceBasis.CLASS_NOT_CARRIED, None), kind
    assert _presence_at(listed, *asked["snv"]) == (False, PresenceBasis.REF_BLOCK, EvidenceBasis.REF_BLOCK)


def test_query_reads_a_callers_or_a_longer_block_for_every_class_as_before(tmp_path: Path, grch37_store: ReferenceStore) -> None:
    """The controls: a caller's one-base gVCF blocks over the same bases, and a GFF `REF` row longer
    than a base, are read for every class as before, `ref_block` (zero copies for the SNV only)."""
    asked = _asked_at_block()
    caller = gvcf(tmp_path, grch37_store, [BLOCK_AT, BLOCK_AT + 1], [(1700, 1)])
    longer = gff(tmp_path, grch37_store, [(BLOCK_AT - 5, BLOCK_AT + 5)], [(1700, 1)])
    for loaded in (caller, longer):
        for kind in ("insertion", "deletion", "mnv"):
            assert _presence_at(loaded, *asked[kind]) == (None, PresenceBasis.REF_BLOCK, EvidenceBasis.REF_BLOCK), kind
        assert _presence_at(loaded, *asked["snv"]) == (False, PresenceBasis.REF_BLOCK, EvidenceBasis.REF_BLOCK)


# --- 5. a lifted array keeps what kind of probe each row is -------------------------------------------


def lifted_chip(tmp_path: Path, store: ReferenceStore, minus: bool) -> tuple[Loaded, Loaded]:
    """A 23andMe export on GRCh37 (its chip set to one whose codes are resolved), resolved, and lifted to a GRCh38 that
    holds the same contig 100 bases further on, or reverse-complemented."""
    rows = [
        ("rs100", "1", DELETION_AT, "II"), ("rs100", "1", DELETION_AT, "DI"), ("rs200", "1", INSERTION_AT, "DD"), ("rs200", "1", INSERTION_AT, "II"),
        ("rs1", "1", ANCHOR, snv_gt(ANCHOR, 0)), ("rs2", "1", 1700, snv_gt(1700, 1)),
    ]  # fmt: skip
    parent = resolve_ref(as_chip(load(export(tmp_path, rows)), "23andme_v5"), store)
    fasta = tmp_path / "grch38.fa"
    sequence = reverse_complement(CONTIG) if minus else CONTIG
    fasta.write_text(f">1\n{'ACGTT' * 20}{sequence}\n")
    store.add_fasta(fasta, assembly_label="GRCh38")
    n = len(CONTIG)
    chain = tmp_path / "37to38.chain"
    chain.write_text(f"chain 900 1 {n} + 0 {n} 1 {n + 100} {'- 0 ' + str(n) if minus else '+ 100 ' + str(n + 100)} 1\n{n}\n\n")
    return parent, liftover(parent, chain, store).loaded


@pytest.mark.parametrize("minus", [False, True])
def test_a_lifted_chip_s_rows_are_still_told_apart_by_what_they_probe(
    tmp_path: Path, grch37_store: ReferenceStore, manifests: Path, minus: bool
) -> None:
    """Audit B (A1 to A3, C3): a homozygous insertion probe (`DD`) is one REF base and no ALT, a base probe's shape,
    and only the code in `source_gt` says which it is. The lift cleared it, so the row answered for a base change."""
    parent, lifted = lifted_chip(tmp_path, grch37_store, minus)
    kind = row_class_expr(pl.coalesce("ref", "source_ref"), pl.col("alts"), pl.col("source_gt")).alias("kind")

    def kinds(loaded: Loaded) -> list[tuple]:
        return sorted(loaded.calls.select(pl.col("ids").list.first(), "source_gt", kind).collect().iter_rows(), key=str)

    before = kinds(parent)
    assert [(rsid, code) for rsid, code, _ in before if rsid == "rs200"] == [("rs200", "DD"), ("rs200", "II")]
    assert {found for rsid, _, found in before if rsid == "rs200"} == {"indel"}
    # A base row's text names letters of the source's strand, so it is cleared as it was.
    assert kinds(lifted) == sorted([(rsid, code if rsid in ("rs100", "rs200") else None, found) for rsid, code, found in before], key=str)
    aligned = normalize(lifted, grch37_store).calls.filter(pl.col("alts").list.len() == 0).collect()
    assert {row["ids"][0]: row["source_gt"] for row in aligned.iter_rows(named=True)} == {"rs100": "II", "rs200": "DD", "rs1": None}


def fitted(lifted: Loaded) -> tuple[dict, int]:
    """The homozygous insertion probe's marker against a panel holding a base change where it stands, and how many
    markers had an unknown kind."""
    probe = pl.col("ids").list.contains("rs200") & (pl.col("alts").list.len() == 0)
    stands = lifted.calls.filter(probe).collect().row(0, named=True)
    fit = fit_markers(lifted, panel_table((stands["pos"], stands["ref"], other(stands["ref"]), 10, "1")))
    frame = lifted.calls.select(probe.alias("probe")).collect().with_row_index("source_row")
    row = fit.report.join(fit.places.select("source_row", "kind"), on="source_row").join(frame, on="source_row").filter("probe").row(0, named=True)
    return row, fit.counts["kind_unknown"].sum()


@pytest.mark.parametrize("minus", [False, True])
def test_the_markers_trust_a_lift_s_codes_exactly_where_this_lift_keeps_them(
    tmp_path: Path, grch37_store: ReferenceStore, manifests: Path, minus: bool
) -> None:
    """The real `liftover` into the real `fit_markers`: `KEEPS_INDEL_CODES_SINCE` is the one number the two share. A
    lift that stopped keeping the codes, or a number above this lift's version, fails here."""
    _, lifted = lifted_chip(tmp_path, grch37_store, minus)
    (version,) = lifted.links.select(pl.col("provenance").struct.field("step_version")).collect().to_series()
    assert int(version) == LIFT_VERSION >= KEEPS_INDEL_CODES_SINCE
    row, unknown = fitted(lifted)
    assert (row["kind"], row["sent"], unknown) == ("indel", False, 0)

    # The control: the same chip as a lift before that version left it, its texts cleared, is not trusted.
    provenance = pl.col("provenance").struct.with_fields(pl.lit(str(KEEPS_INDEL_CODES_SINCE - 1)).alias("step_version"))
    cleared = lifted.calls.with_columns(pl.lit(None, dtype=pl.String).alias("source_gt"))
    row, unknown = fitted(lifted.model_copy(update={"calls": cleared, "links": lifted.links.with_columns(provenance)}))
    assert not row["sent"] and row["kind"] is None and unknown > 0
    # And why the number matters: cleared texts under a version that promises them would be read as a base probe.
    row, unknown = fitted(lifted.model_copy(update={"calls": cleared}))
    assert (row["kind"], unknown) == ("snv", 0)


def test_the_version_that_keeps_the_codes_is_the_one_whose_entry_says_so() -> None:
    """Two branches can take one `LIFT_VERSION`: when this rule's entry in its history is renumbered, so is the constant."""
    source = " ".join(Path(sys.modules["just_vcf.liftover"].__file__).read_text().split())
    assert re.findall(r"(\d+): an array row's insertion/deletion code kept", source) == [str(KEEPS_INDEL_CODES_SINCE)]


def test_a_code_kept_through_a_lift_names_no_base() -> None:
    """The letters alone, however an export joins them; a code beside a base letter names a base of the source's strand."""
    kept = ["II", "DD", "DI", "ID", "I", "D0", "D/D", "I|D", "I D", "-I"]
    cleared = ["AG", "DG", "IA", "--", "00", "", "INS", "DEL"]
    frame = pl.DataFrame({"text": kept + cleared})
    assert frame.filter(pl.col("text").str.contains(INDEL_CODES))["text"].to_list() == kept
