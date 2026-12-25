"""`calls.source_ref_read` (schema 0.0.27, RM314): whether the loader read a REF from the source for a row.

`normalize` and `liftover` clear `source_ref` on every row they move, so a null `source_ref` no longer
tells an array row (alleles derived from the genotype against the REF the reference holds) from a row
whose REF and ALTs the source stated. `liftover` read it so and re-derived a stated row's ALTs from its
genotype on a swap: a Color "Homozygous" row trimmed by `normalize` lost its ALT. The marker is set by
every loader (tests/test_load_seams.py reads it on every format's example), carried by every step, and
read by the routing. Where it is null (a store migrated from before 0.0.27 could not tell) the rule
before it is read, counted in the warnings.
"""

import gzip
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, consensus, liftover, load, normalize, rejoin_split, resolve_ref
from just_vcf.loading import Loaded
from just_vcf.reference import ReferenceMismatchError
from just_vcf.schema import CALLS, SOURCE_REF_READ
from just_vcf.store import Store, migrate_store
from test_consensus import SEQ as CONSENSUS_SEQ
from test_consensus import TRIANGLE, snv
from test_consensus import write_vcf as consensus_vcf
from test_load_cgi import LOCI as CGI_EXAMPLE_LOCI
from test_load_cgi import Locus, Seg, var_text
from test_load_cgi import write as write_cgi
from test_load_site_tables import COLOR_HEAD_NEW
from test_store import SUBJECT, _resolved_cgi
from test_store_migration import _old_store, _read_back
from test_liftover import MULTI_BASE, MULTI_SWAP_POS, SOURCE, SWAP_BASE, SWAP_POS, TARGET, chain_text, s1
from test_liftover import gap_lifted, lifted_from_cases, sv_lifted
from test_liftover import write_fasta as write_lift_fasta
from test_liftover_bnd import SOURCE as BND_SOURCE
from test_liftover_bnd import TARGET as BND_TARGET
from test_liftover_bnd import chain_text as bnd_chain_text
from test_liftover_bnd import lift_cases as lift_bnd_cases

UNKNOWN_WARNING = "swapped or minus-strand row(s) had source_ref_read unknown"


def lift_store(tmp_path: Path) -> tuple[ReferenceStore, Path]:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    return store, chain


def color_file(path: Path, rows: list[tuple[int, str, str, str]]) -> Path:
    """A Color variant set of `(pos, Ref, Alt, Zygosity)` rows on contig 1, stating GRCh37."""
    lines = [f"K1,1,{pos},{ref},{alt},G,SNV,c.1,p.1,ENST1,,{zygosity},,Benign,,T,GRCh37,2025-06-23\r\n" for pos, ref, alt, zygosity in rows]
    path.write_text(COLOR_HEAD_NEW + "".join(lines))
    return path


def cgi_file(tmp_path: Path, name: str, reference: str, seq: str) -> Path:
    """A CGI `var` file stating build 37 whose one called locus, at `SWAP_POS` on chr1, is `reference` →
    `seq` on both haplotypes, the rest of contig 1 reference."""
    begin, end = SWAP_POS - 1, SWAP_POS - 1 + len(reference)
    var_type = "snp" if len(reference) == 1 else "sub"
    loci = [
        Locus("chr1", 0, begin, uniform="ref"),
        Locus("chr1", begin, end, haps=((Seg(begin, end, var_type, reference, seq),), (Seg(begin, end, var_type, reference, seq),))),
        Locus("chr1", end, len(SOURCE["1"]), uniform="ref"),
    ]
    return write_cgi(tmp_path, var_text(loci), name)


LIFTED = ["chrom", "pos", "ref", "alts", "gt", "gt_alleles"]


def lifted_rows(loaded: Loaded, chain: Path, store: ReferenceStore) -> tuple[list[tuple], tuple[str, ...]]:
    lifted = liftover(loaded, chain, store).loaded
    return lifted.calls.select(LIFTED).collect().rows(), lifted.warnings


@pytest.mark.parametrize("zygosity", ["Homozygous", "Heterozygous"])
def test_a_normalized_color_row_lifts_as_the_same_row_written_plainly(tmp_path: Path, zygosity: str) -> None:
    """RM314's case: a Color row whose REF and ALT share a trailing base, trimmed by `normalize` (which
    clears `source_ref`), then lifted where the target's base is the ALT. It lifts as the trimmed row
    written plainly does: swapped, every ALT kept. Read as an array row, a Homozygous call's ALTs were
    derived again from its genotype against the new REF, which is that ALT, and the row came out with none."""
    store, chain = lift_store(tmp_path)
    tail = s1(SWAP_POS + 1)
    padded = color_file(tmp_path / "padded.csv", [(SWAP_POS, s1(SWAP_POS) + tail, SWAP_BASE + tail, zygosity)])
    plain = color_file(tmp_path / "plain.csv", [(SWAP_POS, s1(SWAP_POS), SWAP_BASE, zygosity)])
    normalized = normalize(resolve_ref(load(padded), store), store)
    trimmed = normalized.calls.collect()
    assert trimmed.select("pos", "ref", "alts", "source_ref", SOURCE_REF_READ).rows() == [(SWAP_POS, s1(SWAP_POS), [SWAP_BASE], None, True)], (
        "trimmed, source_ref cleared, the marker carried"
    )
    got, warnings = lifted_rows(normalized, chain, store)
    want, _ = lifted_rows(resolve_ref(load(plain), store), chain, store)
    assert got == want
    # The construction holds: the target's base is the ALT, so REF and ALT changed places.
    assert got[0][LIFTED.index("ref")] == SWAP_BASE and got[0][LIFTED.index("alts")] == [s1(SWAP_POS)]
    assert not any(UNKNOWN_WARNING in w for w in warnings)


def test_a_normalized_cgi_row_lifts_as_the_same_row_written_plainly(tmp_path: Path) -> None:
    """The same for CGI's native `var`: a homozygous `sub` locus trimmed to an SNV by `normalize`, then
    lifted at a swap, keeps its ALT, as the SNV locus written plainly does."""
    store, chain = lift_store(tmp_path)
    tail = s1(SWAP_POS + 1)
    padded = cgi_file(tmp_path, "var-padded.tsv.bz2", s1(SWAP_POS) + tail, SWAP_BASE + tail)
    plain = cgi_file(tmp_path, "var-plain.tsv.bz2", s1(SWAP_POS), SWAP_BASE)
    normalized = normalize(resolve_ref(load(padded), store), store)
    moved = normalized.calls.filter(pl.col("pos") == SWAP_POS).collect()
    assert moved.select("ref", "alts", "source_ref", SOURCE_REF_READ).rows() == [(s1(SWAP_POS), [SWAP_BASE], None, True)]
    got, _ = lifted_rows(normalized, chain, store)
    want, _ = lifted_rows(resolve_ref(load(plain), store), chain, store)
    assert got == want
    swapped = next(row for row in got if row[LIFTED.index("ref")] == SWAP_BASE)
    assert swapped[LIFTED.index("alts")] == [s1(SWAP_POS)] and swapped[LIFTED.index("gt")] == [0, 0]


def nirvana_file(path: Path, ref: str, alt: str, genotype: str) -> Path:
    """An Illumina Annotation Engine JSON stating GRCh37, one position at `SWAP_POS` on chr1."""
    position = (
        f'{{"chromosome":"chr1","refAllele":"{ref}","position":{SWAP_POS},"quality":40.0,"filters":["PASS"],"altAlleles":["{alt}"],'
        f'"samples":[{{"totalDepth":30,"genotypeQuality":40,"genotype":"{genotype}"}}]}}'
    )
    path.write_text(
        '{"header":{"annotator":"Illumina Annotation Engine 1.5.1.0","creationTime":"2016-12-02 12:36:47","genomeAssembly":"GRCh37",'
        f'"schemaVersion":4,"dataVersion":"84.22.36","samples":["S1"]}},"positions":[\n{position}\n]}}\n'
    )
    return path


def test_a_normalized_nirvana_row_lifts_as_the_same_row_written_plainly(tmp_path: Path) -> None:
    """Nirvana's JSON states each position's REF as a VCF does, its genotype kept as text only (no `gt`
    to index): a homozygous row trimmed by `normalize` and lifted at a swap keeps its ALT, as the row
    written plainly does. The key=value table, the other non-VCF loader of VCF-shaped rows, states no
    build, so `resolve_ref` refuses it without one and it gets no case here; its marker at load is in
    tests/test_load_seams.py."""
    store, chain = lift_store(tmp_path)
    tail = s1(SWAP_POS + 1)
    padded = nirvana_file(tmp_path / "padded.json", s1(SWAP_POS) + tail, SWAP_BASE + tail, "1/1")
    plain = nirvana_file(tmp_path / "plain.json", s1(SWAP_POS), SWAP_BASE, "1/1")
    normalized = normalize(resolve_ref(load(padded), store), store)
    assert normalized.calls.select("ref", "alts", "source_ref", SOURCE_REF_READ).collect().rows() == [(s1(SWAP_POS), [SWAP_BASE], None, True)]
    got, _ = lifted_rows(normalized, chain, store)
    want, _ = lifted_rows(resolve_ref(load(plain), store), chain, store)
    assert got == want
    assert got[0][LIFTED.index("ref")] == SWAP_BASE and got[0][LIFTED.index("alts")] == [s1(SWAP_POS)]


def test_one_site_table_holds_both_kinds_and_each_row_lifts_by_its_own(tmp_path: Path) -> None:
    """Per row, not per facet: a GET-Evidence GFF row that states `ref_allele` is a stated row, and one
    that does not (the build-36 layout) is an array row, in one facet. At a swap the stated
    homozygous row keeps its ALT (the old REF); the array row's ALTs are derived again from its genotype
    against the new REF, which its genotype names alone, so it has none, as `resolve_ref` would read it."""
    store, chain = lift_store(tmp_path)
    path = tmp_path / "genome.gff"
    path.write_text(
        "##genome-build b37\n"
        f"chr1\tCGI\tSNP\t{SWAP_POS}\t{SWAP_POS}\t.\t+\t.\talleles {SWAP_BASE}/{SWAP_BASE};ref_allele {s1(SWAP_POS)}\n"
        f"chr1\tCGI\tSNP\t{MULTI_SWAP_POS}\t{MULTI_SWAP_POS}\t.\t+\t.\talleles {MULTI_BASE}/{MULTI_BASE}\n"
    )
    loaded = load(path)
    assert loaded.calls.select("pos", SOURCE_REF_READ).collect().rows() == [(SWAP_POS, True), (MULTI_SWAP_POS, False)]
    lifted = {row[LIFTED.index("gt_alleles")][0]: row for row in lifted_rows(resolve_ref(loaded, store), chain, store)[0]}
    stated, array = lifted[SWAP_BASE], lifted[MULTI_BASE]
    assert (stated[LIFTED.index("ref")], stated[LIFTED.index("alts")], stated[LIFTED.index("gt")]) == (SWAP_BASE, [s1(SWAP_POS)], [0, 0])
    assert (array[LIFTED.index("ref")], array[LIFTED.index("alts")], array[LIFTED.index("gt")]) == (MULTI_BASE, [], [0, 0])


def test_an_unknown_marker_is_routed_by_the_rule_before_it_and_counted(tmp_path: Path) -> None:
    """A row whose marker is null (what a store migrated from before 0.0.27 keeps where it cannot tell)
    is routed as liftover did before the marker, and counted: a facet the VCF loader read has no array
    rows, any other row with no `source_ref` is one."""
    store, chain = lift_store(tmp_path)
    tail = s1(SWAP_POS + 1)
    normalized = normalize(resolve_ref(load(color_file(tmp_path / "padded.csv", [(SWAP_POS, s1(SWAP_POS) + tail, SWAP_BASE + tail, "Homozygous")])), store), store)
    unknown = normalized.model_copy(update={"calls": normalized.calls.with_columns(pl.lit(None, dtype=pl.Boolean).alias(SOURCE_REF_READ))})
    got, warnings = lifted_rows(unknown, chain, store)
    assert [row[LIFTED.index("alts")] for row in got] == [[]], "the rule before the marker: an array row"
    assert any(w.startswith(f"1 {UNKNOWN_WARNING}") for w in warnings), warnings

    vcf = tmp_path / "padded.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={name},length={len(seq)}>\n" for name, seq in SOURCE.items())
        + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        + f"1\t{SWAP_POS}\t.\t{s1(SWAP_POS) + tail}\t{SWAP_BASE + tail}\t50\tPASS\t.\tGT\t1/1\n"
    )
    normalized_vcf = normalize(resolve_ref(load(vcf), store), store)
    unknown_vcf = normalized_vcf.model_copy(update={"calls": normalized_vcf.calls.with_columns(pl.lit(None, dtype=pl.Boolean).alias(SOURCE_REF_READ))})
    got_vcf, warnings_vcf = lifted_rows(unknown_vcf, chain, store)
    assert [row[LIFTED.index("alts")] for row in got_vcf] == [[s1(SWAP_POS)]], "a facet the VCF loader read: stated"
    assert any(w.startswith(f"1 {UNKNOWN_WARNING}") for w in warnings_vcf), warnings_vcf
    assert got_vcf == lifted_rows(normalized_vcf, chain, store)[0], "with the marker, the same row"


def test_every_step_carries_the_marker(tmp_path: Path) -> None:
    """No step leaves the marker null on a row it writes: `resolve_ref`, `normalize`, `liftover`,
    `rejoin_split` (a joined row is the source's), and `consensus`, which states its rows' alleles itself."""
    store, chain = lift_store(tmp_path)
    array = tmp_path / "genome.txt"
    array.write_text(
        "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018\n"
        "# We are using reference human assembly build 37 (also known as Annotation Release 104).\n"
        f"# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t{SWAP_POS}\t{s1(SWAP_POS)}{SWAP_BASE}\nrs2\t1\t{MULTI_SWAP_POS}\t{MULTI_BASE}{MULTI_BASE}\n"
    )
    tail = s1(SWAP_POS + 1)
    color = color_file(tmp_path / "padded.csv", [(SWAP_POS, s1(SWAP_POS) + tail, SWAP_BASE + tail, "Homozygous")])
    for path, marker in ((array, False), (color, True)):
        resolved = resolve_ref(load(path), store)
        normalized = normalize(resolved, store)
        lifted = liftover(normalized, chain, store).loaded
        for step, loaded in (("resolve_ref", resolved), ("normalize", normalized), ("liftover", lifted)):
            values = loaded.calls.select(SOURCE_REF_READ).collect().to_series().to_list()
            assert values and set(values) == {marker}, (path.name, step, values)

    split = tmp_path / "split.vcf"
    split.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        "1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/0\n1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"
    )
    rejoined = rejoin_split(load(split)).calls.collect()
    assert rejoined["alts"].to_list() == [["G", "T"]] and rejoined[SOURCE_REF_READ].to_list() == [True]

    fasta = tmp_path / "consensus.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in CONSENSUS_SEQ.items()))
    consensus_store = ReferenceStore.open(tmp_path / "cstore")
    consensus_store.add_fasta(fasta)
    parents = []
    for name, caller, gt in zip(("x", "y", "z"), ("X", "Y", "Z"), ("0/1", "1/1", "1/1")):
        loaded = resolve_ref(load(consensus_vcf(tmp_path / f"{name}.vcf", [snv("1", 100, gt)])), consensus_store)
        schema = loaded.facets.collect_schema()
        values = {"assembly_label": "GRCh38", "caller": caller, "caller_version": "1"}
        parents.append(loaded.model_copy(update={"facets": loaded.facets.with_columns(*[pl.lit(v, dtype=schema[k]).alias(k) for k, v in values.items()])}))
    built = consensus(parents, atlas=TRIANGLE).calls.select(SOURCE_REF_READ).collect().to_series().to_list()
    assert built and set(built) == {True}


def test_a_vcf_with_no_meta_lines_is_refused_for_stating_no_assembly_not_for_its_rows(tmp_path: Path) -> None:
    """RM314: a `#CHROM` line with no meta lines (`vcf_no_meta`) states no VCF version, which
    `resolve_ref` read as "not a VCF" and sent the facet into build inference from its rows. Inference
    scores only rows whose REF the source did not state, so it scored none and refused the facet for its
    rows ("0 SNV row(s) could be scored"). A facet whose every row states its REF is not inferred from:
    it is refused for stating neither contig lengths nor an assembly, which is the reason."""
    store, _ = lift_store(tmp_path)
    path = tmp_path / "bare.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(f"1\t{pos}\t.\t{s1(pos)}\t{SWAP_BASE if pos == SWAP_POS else MULTI_BASE}\t50\tPASS\t.\tGT\t0/1\n" for pos in (SWAP_POS, MULTI_SWAP_POS))
    )
    loaded = load(path)
    assert loaded.facets.collect().row(0, named=True)["format_id"] == "vcf_no_meta"
    with pytest.raises(ReferenceMismatchError, match="states neither contig lengths nor an assembly, so no reference can be shown") as refused:
        resolve_ref(loaded, store)
    assert "could be scored" not in str(refused.value)


def test_the_cgi_example_marks_its_insertion_point_stated(tmp_path: Path) -> None:
    """CGI's empty REF of an insertion point is a REF the source stated (the row's alleles are the
    file's), not an array row's missing one."""
    calls = load(write_cgi(tmp_path, var_text(CGI_EXAMPLE_LOCI), "var-GS000000001-ASM.tsv.bz2")).calls.collect()
    points = calls.filter(pl.col("source_ref") == "")
    assert points.height and points[SOURCE_REF_READ].to_list() == [True] * points.height


def test_derived_facets_migrated_to_0027_keep_the_marker_where_their_rows_prove_it(tmp_path: Path) -> None:
    """RM314: the step to 0.0.27 fills `source_ref_read` from what each stored row proves, reading its
    facet. A normalized VCF facet: True on every row, the moved one too (the VCF loader reads REF on
    every record). A lifted array facet: False (a genotype table states no REF). A normalized Color facet
    (a format that states REF on some rows and not on others): True where `source_ref` is held, null on
    the row `normalize` moved, and the facet named. The expected values are the ones the steps give
    today, which keep the marker through the move; the migration reaches them only where it can tell."""
    store, chain = lift_store(tmp_path)
    tail = s1(SWAP_POS + 1)
    color = color_file(
        tmp_path / "color.csv",
        [(SWAP_POS, s1(SWAP_POS) + tail, SWAP_BASE + tail, "Homozygous"), (MULTI_SWAP_POS, s1(MULTI_SWAP_POS), MULTI_BASE, "Heterozygous")],
    )
    vcf = tmp_path / "padded.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={name},length={len(seq)}>\n" for name, seq in SOURCE.items())
        + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        + f"1\t{SWAP_POS}\t.\t{s1(SWAP_POS) + tail}\t{SWAP_BASE + tail}\t50\tPASS\t.\tGT\t1/1\n"
        + f"1\t{MULTI_SWAP_POS}\t.\t{s1(MULTI_SWAP_POS)}\t{MULTI_BASE}\t50\tPASS\t.\tGT\t0/1\n"
    )
    array = tmp_path / "genome.txt"
    array.write_text(
        "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018\n"
        "# We are using reference human assembly build 37 (also known as Annotation Release 104).\n"
        f"# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t{SWAP_POS}\t{s1(SWAP_POS)}{SWAP_BASE}\n"
    )
    normalized_color = normalize(resolve_ref(load(color, subject=SUBJECT), store), store)
    normalized_vcf = normalize(resolve_ref(load(vcf, subject=SUBJECT), store), store)
    lifted_array = liftover(resolve_ref(load(array, subject=SUBJECT), store), chain, store).loaded
    today = {
        loaded.facets.collect()["facet_id"].item(): loaded.calls.select("pos", "source_ref", "source_ref_read").collect()
        for loaded in (normalized_color, normalized_vcf, lifted_array)
    }
    color_id = normalized_color.facets.collect()["facet_id"].item()
    assert today[color_id]["source_ref"].null_count() == 1 and today[color_id]["source_ref_read"].to_list() == [True, True]
    root = tmp_path / "facets"
    _old_store(root, "0.0.26", [normalized_color, normalized_vcf, lifted_array])

    report = migrate_store(root)
    assert [step.to_version for step in report.steps] == ["0.0.27", "0.0.28", "0.0.29", "0.0.30"]
    assert [(entry.version, entry.frame, entry.columns, entry.facet_ids) for entry in report.filled_unknown] == [
        ("0.0.27", "calls", ("source_ref_read",), (color_id,))
    ]
    got = _read_back(Store.open(root))["calls"]
    assert got.schema["source_ref_read"] == CALLS["source_ref_read"]
    for facet_id, rows in today.items():
        migrated = got.filter(pl.col("facet_id") == facet_id).select("pos", "source_ref", "source_ref_read")
        assert migrated.select("pos", "source_ref").equals(rows.select("pos", "source_ref"))
        # Where the migration gives a value it is today's; it is null only on the moved Color row.
        proven = migrated.filter(pl.col("source_ref_read").is_not_null())
        assert proven.join(rows, on=["pos"], how="inner").filter(pl.col("source_ref_read") != pl.col("source_ref_read_right")).height == 0
        unknown = migrated.filter(pl.col("source_ref_read").is_null())
        assert unknown["pos"].to_list() == ([SWAP_POS] if facet_id == color_id else []), facet_id


def test_a_vcf_of_reference_blocks_alone_is_not_inferred_from_its_rows(tmp_path: Path) -> None:
    """A VCF holds no array row whether or not it has `calls` rows: one of reference blocks alone, with
    no contig lengths and no build, reads REF as it did before RM314 (no row to check, nothing refused),
    where a test of its rows alone would find none stating REF and send it into inference, which refuses
    a facet with no rows to score."""
    fasta = write_lift_fasta(tmp_path / "source.fa", SOURCE)
    path = tmp_path / "blocks.g.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        f"1\t100\t.\t{s1(100)}\t<NON_REF>\t.\t.\tEND=200\tGT\t0/0\n"
    )
    loaded = load(path)
    assert loaded.calls.collect().height == 0 and loaded.blocks.collect().height == 1
    store = ReferenceStore.open(tmp_path / "store")
    resolved = resolve_ref(loaded, store, collection=store.add_fasta(fasta))
    assert resolved.facets.collect()["ref_seqcol_digest"].item() is not None


def test_every_row_path_of_the_steps_carries_the_marker(tmp_path: Path) -> None:
    """The marker is never null on a row a step writes, on every path a row can take: `liftover`'s swaps,
    multi-allelic swaps, minus-strand rows re-anchored, rows lifted across a gap of one chain, symbolic
    SVs and breakends; `normalize`'s split of a multi-allelic site and its anchoring of CGI's insertion
    points; `rejoin_split`'s groups it joins and the ones it leaves as written. A null there would pass
    every schema test and take the fallback unseen."""
    store, chain = lift_store(tmp_path)

    def marked(name: str, loaded: Loaded) -> None:
        values = loaded.calls.select(SOURCE_REF_READ).collect().to_series()
        assert values.len() and values.null_count() == 0 and values.all(), (name, values.value_counts())

    for name in ("cases", "gap", "sv", "cgi"):
        (tmp_path / name).mkdir()
    resolved, lifted = lifted_from_cases(tmp_path / "cases", store, chain)
    gap_resolved, gap = gap_lifted(tmp_path / "gap", store, chain)
    sv_resolved, sv = sv_lifted(tmp_path / "sv", store, chain)
    for name, loaded in (("cases", resolved), ("gap", gap_resolved), ("sv", sv_resolved)):
        marked(f"{name} resolved", loaded)
        marked(f"{name} normalized", normalize(loaded, store))
    for name, result in (("cases", lifted), ("gap", gap), ("sv", sv)):
        marked(f"{name} lifted", result.loaded)
        marked(f"{name} lifted and normalized", normalize(result.loaded, store))
    reasons = {row["lift_reason"] for row in lifted.report.collect().iter_rows(named=True)}
    assert None in reasons, "rows were lifted"

    bnd_store = ReferenceStore.open(tmp_path / "bnd_store")
    bnd_source = bnd_store.add_fasta(write_lift_fasta(tmp_path / "bnd_source.fa", BND_SOURCE), assembly_label="GRCh37")
    bnd_store.add_fasta(write_lift_fasta(tmp_path / "bnd_target.fa", BND_TARGET), assembly_label="GRCh38")
    forward = tmp_path / "forward.chain"
    forward.write_text(bnd_chain_text())
    bnd_resolved, bnd = lift_bnd_cases(tmp_path, bnd_store, bnd_source, forward)
    marked("breakends lifted", bnd.loaded)

    split = tmp_path / "split.vcf"
    split.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        "1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/0\n1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"
        "1\t200\t.\tC\t<DEL>\t50\tPASS\t.\tGT\t1/0\n1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n"
    )
    rejoined = rejoin_split(load(split))
    assert rejoined.calls.select(pl.len()).collect().item() == 3, "one group joined, one left as written"
    marked("rejoined", rejoined)

    _, cgi_resolved, cgi_store = _resolved_cgi(tmp_path / "cgi")
    anchored = cgi_resolved.calls.filter(pl.col("source_ref") == "").select(pl.len()).collect().item()
    assert anchored, "the CGI facet has insertion points"
    marked("cgi resolved", cgi_resolved)
    marked("cgi normalized", normalize(cgi_resolved, cgi_store))
