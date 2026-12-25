"""RM332: a facet called on a hard-masked GRCh38 edition reads its masked spans as no-call.

NCBI's GRCh38 analysis sets replace the chrY PARs and duplicate centromeric arrays on chromosomes 5,
14, 19, 21 and 22 with `N`; a caller run on one saw no base there. The facets are small VCFs written
here and loaded for real; a whole-genome silence is set on the facet row where a small file cannot earn
it (as `tests/test_reference_support.py` does), and one genome-shaped file earns it at load. Expected
spans come from the facts the module does not compute: GRCh38's PAR coordinates and contig lengths
(`assembly.ASSEMBLY_LENGTHS`), and NCBI's own `hm:` tags.
"""

import hashlib
from importlib import resources
from pathlib import Path

import polars as pl
import pytest

from just_vcf import (
    FACETS,
    Loaded,
    ReferenceStore,
    VcfWritten,
    concordance,
    consensus,
    load,
    query,
    reference_support,
    resolve_ref,
    write_vcf,
    write_vcf_zarr,
)
from just_vcf import masked as masked_module
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.callset import MIN_WGS_SITES
from just_vcf.masked import DEFLINES_FILE, MASKS_FILE, masked_contigs, names_masked_edition, names_masked_further, rows_inside
from just_vcf.relatedness import packaged_panel
from just_vcf.schema import BLOCKS, conform
from just_vcf.site_genotypes import SiteBasis, facet_of, panel_sites, read_site_genotypes
from just_vcf.source import detect_source
from test_consensus import TRIANGLE, rows_of

GRCH38 = {chrom: next(iter(lengths)) for chrom, lengths in ASSEMBLY_LENGTHS["GRCh38"].items()}
GRCH37 = {chrom: next(iter(lengths)) for chrom, lengths in ASSEMBLY_LENGTHS["GRCh37"].items()}
Y_PARS = ((10_001, 2_781_479), (56_887_903, 57_217_415))
"""GRCh38's chrY pseudo-autosomal regions, 1-based: the two spans every analysis set masks on Y."""

NO_ALT = "human_GRCh38_no_alt_analysis_set.fasta"
"""The name GIAB's HG002 benchmark writes on its `##contig` lines (RM331)."""
CHR5_MASK = (47_309_185, 49_591_369)
"""chr5's one masked span, as NCBI's definition line states it (`hm:47309185-49591369`)."""
CHR21_INSIDE = 11_000_000
"""A chr21 position inside the acrocentric arrays the sets mask (10.86 to 12.92 Mb, NCBI's list)."""
CHR_Y_M5 = "ce3e31103314a704255f3cd90369ecce"
"""NCBI's `M5:` for the analysis sets' chrY, from the no-alt set's FASTA definition line."""
CHR_Y_UNMASKED_M5 = "b2b7e6369564d89059e763cd6e736837"
"""The md5 of UCSC hg38's chrY, unmasked: computed 2026-12-24 from UCSC's `hg38.2bit` (chrY holds no IUPAC
code a 2bit would turn into `N`: the same computation on UCSC's `hg38.analysisSet.2bit` gives NCBI's `M5:`)."""
CONTIGS = ("1", "5", "14", "19", "21", "22", "X", "Y")
COLUMNS = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
ROWS = [
    "chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
    f"chr5\t{CHR5_MASK[0] - 1000}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
    f"chr21\t{CHR21_INSIDE}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
]
"""One row outside the masks, one beside chr5's, one inside chr21's (a row the caller did write there)."""


def _header(reference: str | None = None, *, assembly: str | None = None, lengths: dict[str, int] = GRCH38, md5s: dict[str, str] | None = None) -> list[str]:
    contigs = []
    for chrom in CONTIGS:
        extra = (f",md5={md5s[chrom]}" if md5s and chrom in md5s else "") + (f",assembly={assembly}" if assembly else "")
        contigs.append(f"##contig=<ID=chr{chrom},length={lengths[chrom]}{extra}>")
    return [
        "##fileformat=VCFv4.2",
        *([f"##reference={reference}"] if reference else []),
        *contigs,
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ]


def _load(path: Path, header: list[str], rows: list[str] = ROWS) -> Loaded:
    path.write_text("\n".join([*header, COLUMNS, *rows]) + "\n")
    return load(path)


def _genome(loaded: Loaded) -> Loaded:
    """The facet with a whole genome's silence (`weak_reference`) for SNVs, which a three-row file cannot earn."""
    values = {"callset_type": "wgs", "absence_means": "weak_reference", "variant_classes": [{"variant_class": "snv", "alleles": 3}]}
    facets = loaded.facets.with_columns(*[pl.lit(value).cast(FACETS[name]).alias(name) for name, value in values.items()])
    return Loaded(facets=facets, calls=loaded.calls, blocks=loaded.blocks)


def _support(loaded: Loaded, positions: list[tuple[str, int]]) -> dict[tuple[str, int], tuple[str, str]]:
    sites = pl.DataFrame({"chrom": [c for c, _ in positions], "pos": [p for _, p in positions]})
    answer = reference_support(loaded, sites, variant_class="snv").collect()
    return {(row["chrom"], row["pos"]): (row["support"], row["reason"]) for row in answer.iter_rows(named=True)}


def _spans(loaded: Loaded) -> dict[str, list[tuple[int, int]]]:
    blocks = loaded.blocks.filter(pl.col("kind") == "no_call").collect()
    found: dict[str, list[tuple[int, int]]] = {}
    for row in blocks.iter_rows(named=True):
        found.setdefault(row["chrom"], []).append((row["pos"], row["end_pos"]))
    return found


INSIDE = [("5", CHR5_MASK[0]), ("5", CHR5_MASK[1]), ("Y", Y_PARS[0][0] + 5), ("Y", Y_PARS[1][1])]
OUTSIDE = [("5", CHR5_MASK[0] - 1), ("5", CHR5_MASK[1] + 1), ("1", 2000), ("Y", Y_PARS[0][1] + 1)]


def test_the_packaged_masks_are_ncbis() -> None:
    """The two packaged files are the bytes docs/PROVENANCE.md records, and they agree with each other and
    with what is known apart from them: the chrY PARs, GRCh38's lengths, and chr5's own `hm:` tag."""
    provenance = (Path(__file__).parents[1] / "docs" / "PROVENANCE.md").read_text()
    for name in (MASKS_FILE, DEFLINES_FILE):
        digest = hashlib.sha256(resources.files("just_vcf").joinpath(name).read_bytes()).hexdigest()
        assert digest in provenance, f"{name}'s sha256 is recorded"
    table = masked_contigs()
    assert set(table) == {"5", "14", "19", "21", "22", "Y"}
    assert table["Y"].spans == Y_PARS
    assert table["5"].spans == (CHR5_MASK,)
    assert table["Y"].md5 == CHR_Y_M5
    for chrom, contig in table.items():
        assert contig.length == GRCH38[chrom], "coordinates preserved: GRCh38's own lengths"
        assert all(1 <= start <= end <= contig.length for start, end in contig.spans)
        assert all(a[1] < b[0] for a, b in zip(contig.spans, contig.spans[1:])), "in order and apart"


@pytest.mark.parametrize(
    "name",
    [
        NO_ALT,
        "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz",
        "GCA_000001405.15_GRCh38_full_plus_hs38d1_analysis_set.fna",
        "GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta",
        "hg38.analysisSet.fa.gz",
        "GRCh38_full_analysis_set_plus_decoy_hla.fa",
        "hs38DH.fa",
        "hs38.fa",
        "Homo_sapiens_assembly38.fasta",
        "Homo_sapiens_assembly38_masked.fasta",
    ],
)
def test_the_masked_editions_are_named_by_the_sets_they_were_built_from(name: str) -> None:
    assert names_masked_edition(name) is True


@pytest.mark.parametrize(
    "name",
    ["GRCh38/hs38DH", "GRCh38/Homo_sapiens_assembly38", f"hg38/{NO_ALT.removesuffix('.fasta')}", "hs38/GRCh38"],
)
def test_names_joined_by_a_slash_state_a_masked_edition_where_one_of_them_does(name: str) -> None:
    """RM340 keeps names joined by `/` whole (`source._joined_names`); each is read as a name of its own,
    and one masked edition among them says the mask (`hg38` beside it says nothing either way)."""
    assert names_masked_edition(name) is True
    assert names_masked_edition(detect_source([f"##reference={name}"]).reference) is True


@pytest.mark.parametrize(
    "name",
    [
        None, "<file>", "hg38.fa", "Homo_sapiens.GRCh38.dna.primary_assembly.fa", "chm13v2.0_maskedY_rCRS.fa.gz", "hs37d5.fa", "GRCh38.fa",
        # Names RM340 keeps whole (`source._joined_names`): neither states the analysis sets.
        "GRCh38/hg38", "GRCh37/Mito:rCRS",
        # GIAB's other masked GRCh38 and DRAGEN's own hg38: nothing fetched says they are built from the sets (RM343).
        "GRCh38_masked_v2_decoy_gene.fasta.gz", "hg38-alt_masked.cnv.graph.hla.rna-8-1667497097-2",
    ],
)
def test_a_name_that_does_not_state_a_masked_edition_is_not_one(name: str | None) -> None:
    """Ensembl's file names carry no release (100 to 109 masked chrY's PARs, 110 on did not), UCSC's hg38
    is unmasked, T2T's analysis set is another assembly: none of them says the GRCh38 mask."""
    assert names_masked_edition(name) is False


@pytest.mark.parametrize(
    "style",
    ["reference", "assembly", "caller"],
)
def test_a_named_masked_edition_reads_its_masked_spans_as_no_call(tmp_path: Path, style: str) -> None:
    """The edition named by `##reference=`, by every `##contig`'s `assembly=` (GIAB's way, RM331), or by
    the caller's command line: its masked spans are no-call blocks, and a whole-genome silence reads as
    reference outside them only. The row the caller wrote inside chr21's mask stands, and is counted."""
    header = _header(NO_ALT if style == "reference" else None, assembly=NO_ALT if style == "assembly" else None)
    if style == "caller":
        header.insert(1, f'##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --reference /refs/{NO_ALT} --output out.vcf",Version="4.2.0.0">')
    loaded = _load(tmp_path / "masked.vcf", header)
    assert loaded.facets.collect()["reference"][0] == NO_ALT
    table = masked_contigs()
    assert _spans(loaded) == {chrom: list(contig.spans) for chrom, contig in table.items()}
    assert loaded.facets.collect()["absence_means"][0] != "blocks", "the spans add no blocks of the caller's own"
    bases = sum(end - start + 1 for contig in table.values() for start, end in contig.spans)
    spans = sum(len(contig.spans) for contig in table.values())
    [warning] = [w for w in loaded.warnings if "hard-masked span" in w]
    assert f"{spans} hard-masked span(s)" in warning and f"({bases:,} bases)" in warning
    assert "1 call row(s) reach into them and stand" in warning, "the chr21 row inside the mask"
    answer = _support(_genome(loaded), [*INSIDE, *OUTSIDE, ("21", CHR21_INSIDE), ("21", CHR21_INSIDE + 1)])
    for site in INSIDE:
        assert answer[site] == ("block", "no_call_block"), site
    for site in OUTSIDE:
        assert answer[site] == ("absence", "whole_genome_silence"), site
    assert answer[("21", CHR21_INSIDE)] == ("call", "call_at_position"), "the caller's row wins over the mask"
    assert answer[("21", CHR21_INSIDE + 1)] == ("block", "no_call_block")
    q = query(_genome(loaded))
    (inside,) = q.carries(chrom="5", pos=CHR5_MASK[0] + 10, ref="A", alt="G")
    (outside,) = q.carries(chrom="5", pos=CHR5_MASK[1] + 10, ref="A", alt="G")
    assert (inside.basis.value, inside.carried) == ("no_call_block", None), "query: unknown inside the mask"
    assert (outside.basis.value, outside.carried) == ("absence", False), "query: the silence beside it is reference"


def test_an_unmasked_edition_reads_its_silence_as_reference_everywhere(tmp_path: Path) -> None:
    """The control: UCSC's hg38, the same coordinates unmasked. Nothing is added; the silence inside the
    analysis sets' masks reads as reference, as before."""
    loaded = _load(tmp_path / "plain.vcf", _header("hg38.fa"))
    assert loaded.blocks.collect().height == 0
    assert not [w for w in loaded.warnings if "masked" in w]
    answer = _support(_genome(loaded), [*INSIDE, *OUTSIDE])
    assert set(answer.values()) == {("absence", "whole_genome_silence")}


def test_an_unknown_reference_changes_nothing(tmp_path: Path) -> None:
    """No `##reference`, no `assembly=`, no caller line, no md5: which edition is not known, so nothing is
    assumed, and the facet reads as any whole genome does."""
    loaded = _load(tmp_path / "unknown.vcf", _header())
    assert loaded.facets.collect()["reference"][0] is None
    assert loaded.blocks.collect().height == 0
    assert not [w for w in loaded.warnings if "masked" in w]
    assert set(_support(_genome(loaded), INSIDE).values()) == {("absence", "whole_genome_silence")}


def test_a_contig_md5_states_the_mask_without_a_name(tmp_path: Path) -> None:
    """A `##contig` md5 equal to the masked chrY's is the sequence's identity: chrY's spans are masked
    though no name is stated; chr5, stating no md5, is not."""
    loaded = _load(tmp_path / "md5.vcf", _header(md5s={"Y": CHR_Y_M5}))
    assert _spans(loaded) == {"Y": list(Y_PARS)}
    [warning] = [w for w in loaded.warnings if "hard-masked span" in w]
    assert "2 hard-masked span(s)" in warning and "on Y " in warning
    answer = _support(_genome(loaded), INSIDE)
    assert answer[("Y", Y_PARS[0][0] + 5)] == ("block", "no_call_block")
    assert answer[("5", CHR5_MASK[0])] == ("absence", "whole_genome_silence")


def test_a_stated_md5_or_length_that_contradicts_the_mask_unmasks_that_contig(tmp_path: Path) -> None:
    """The name says the analysis set, but chrY's md5 is the unmasked chrY's (UCSC hg38) and chr5 states
    GRCh37's length: those two contigs are left as they are, with a warning; the rest are masked."""
    lengths = {**GRCH38, "5": GRCH37["5"]}
    loaded = _load(tmp_path / "contradicted.vcf", _header(NO_ALT, lengths=lengths, md5s={"Y": CHR_Y_UNMASKED_M5}), rows=ROWS[:1])
    assert set(_spans(loaded)) == {"14", "19", "21", "22"}
    assert [w for w in loaded.warnings if "##contig line of 5 states another length" in w]
    assert [w for w in loaded.warnings if "##contig line of Y states another md5" in w]


def test_a_disputed_or_other_assembly_reference_is_not_masked(tmp_path: Path) -> None:
    """`##reference` names the analysis set and the caller another file: which one the rows are against
    is open. A header whose contigs are GRCh37's: the mask's coordinates are not this assembly's, whether
    the name also states GRCh38 (each masked contig's length contradicts it) or not (the label does)."""
    disputed = _header(NO_ALT)
    disputed.insert(2, '##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --reference hg38.fa --output out.vcf",Version="4.2.0.0">')
    loaded = _load(tmp_path / "disputed.vcf", disputed)
    assert loaded.blocks.collect().height == 0
    assert [w for w in loaded.warnings if "name different references: its masked spans are not applied" in w]
    stated = _load(tmp_path / "stated.vcf", _header(NO_ALT, lengths=GRCH37), rows=ROWS[:1])
    assert stated.facets.collect()["assembly_label"][0] == "GRCh38", "the name's GRCh38 is a stated label"
    assert stated.blocks.collect().height == 0
    assert [w for w in stated.warnings if "##contig line of 5, 14, 19, 21, 22, Y states another length" in w]
    grch37 = _load(tmp_path / "grch37.vcf", _header("Homo_sapiens_assembly38.fasta", lengths=GRCH37), rows=ROWS[:1])
    assert grch37.facets.collect()["assembly_label"][0] == "GRCh37", "inferred from the lengths: the name states no build hint"
    assert grch37.blocks.collect().height == 0
    assert [w for w in grch37.warnings if "the facet's assembly is GRCh37: its masked spans are not applied" in w]


def test_a_lifted_file_is_not_masked(tmp_path: Path) -> None:
    """A liftover moved the rows from another reference: the caller never saw the target's `N`."""
    header = _header(NO_ALT)
    header.insert(2, "##liftOverProgram=<CrossMap,version=0.6.3>")
    loaded = _load(tmp_path / "lifted.vcf", header, rows=ROWS[:1])
    assert loaded.blocks.collect().height == 0
    assert [w for w in loaded.warnings if "records a liftover" in w]


def test_a_gvcf_on_a_masked_edition_keeps_its_own_blocks(tmp_path: Path) -> None:
    """A gVCF's silence outside its blocks is unknown already: no spans are added to its blocks."""
    rows = ["chr1\t1000\t.\tA\t<NON_REF>\t.\tPASS\tEND=1100\tGT\t0/0", "chr1\t1200\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT\t0/1"]
    header = _header(NO_ALT)
    header.insert(2, '##INFO=<ID=END,Number=1,Type=Integer,Description="End">')
    header.insert(2, '##ALT=<ID=NON_REF,Description="Any other allele">')
    loaded = _load(tmp_path / "masked.g.vcf", header, rows=rows)
    blocks = loaded.blocks.collect()
    assert blocks.select("chrom", "pos", "end_pos", pl.col("kind").cast(pl.String)).rows() == [("1", 1000, 1100, "ref")]
    assert loaded.facets.collect()["absence_means"][0] == "blocks"
    assert _support(loaded, [("5", CHR5_MASK[0])])[("5", CHR5_MASK[0])] == ("none", "outside_blocks")


def test_a_panel_site_inside_the_mask_is_not_read_as_reference(tmp_path: Path) -> None:
    """The panel reads (ancestry, relatedness) take the same blocks: a whole-genome silence at a site inside
    chr5's mask is absent, not hom-ref; beside the mask it is hom-ref as before."""
    loaded = _genome(_load(tmp_path / "masked.vcf", _header(NO_ALT)))
    panel = panel_sites(
        pl.DataFrame({"chrom": ["5", "5"], "pos": [CHR5_MASK[0] + 10, CHR5_MASK[1] + 10], "ref_allele": ["A", "A"], "effect_allele": ["G", "G"]})
    )
    got = read_site_genotypes(loaded, facet_of(loaded), panel)
    assert list(zip(got["count"].to_list(), got["basis"].to_list(), strict=True)) == [
        (None, SiteBasis.ABSENT.value),
        (0, SiteBasis.ABSENT_AS_REFERENCE.value),
    ]


def test_a_whole_genome_called_on_the_analysis_set_reads_unknown_inside_the_mask(tmp_path: Path) -> None:
    """End to end on a genome-shaped file that earns `wgs` at load: no facet column is set by hand."""
    autosomes = [str(n) for n in range(1, 23)]
    # Dense enough for RM4's breadth, within each contig's length, and at least MIN_WGS_SITES in all.
    step, cap = 1800, 52_000
    rows = pl.concat(
        pl.DataFrame({"chrom": f"chr{chrom}", "pos": pl.int_range(0, min(GRCH38[chrom] // step, cap), eager=True) * step + 1})
        for chrom in autosomes
    ).with_row_index()
    assert rows.height >= MIN_WGS_SITES
    lines = [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID=chr{chrom},length={GRCH38[chrom]},assembly={NO_ALT}>" for chrom in [*autosomes, "X", "Y"]],
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        COLUMNS,
    ]
    path = tmp_path / "genome.vcf"
    path.write_text("\n".join(lines) + "\n")
    with path.open("a") as handle:
        rows.select(
            "chrom", "pos", pl.lit(".").alias("id"), pl.lit("A").alias("ref"),
            pl.when(pl.col("index") % 8 == 0).then(pl.lit("AT")).otherwise(pl.lit("G")).alias("alt"), pl.lit("50").alias("qual"),
            pl.lit("PASS").alias("filter"), pl.lit(".").alias("info"), pl.lit("GT:DP").alias("format"), pl.lit("0/1:30").alias("S1"),
        ).write_csv(handle, separator="\t", include_header=False)  # fmt: skip
    loaded = load(path)
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"], facet["reference"]) == ("wgs", "weak_reference", NO_ALT)
    inside_5 = next(p for p in range(CHR5_MASK[0], CHR5_MASK[1]) if (p - 1) % step)
    outside_5 = next(p for p in range(CHR5_MASK[1] + 1, CHR5_MASK[1] + step + 2) if (p - 1) % step)
    called = CHR5_MASK[0] + (step - (CHR5_MASK[0] - 1) % step)
    answer = _support(loaded, [("5", inside_5), ("5", outside_5), ("5", called)])
    assert answer[("5", inside_5)] == ("block", "no_call_block")
    assert answer[("5", outside_5)] == ("absence", "whole_genome_silence")
    assert answer[("5", called)] == ("call", "call_at_position"), "a row the caller wrote inside the mask stands"
    rows_inside = rows.filter(
        pl.any_horizontal(
            [(pl.col("chrom") == f"chr{chrom}") & pl.col("pos").is_between(a, b) for chrom, contig in masked_contigs().items() for a, b in contig.spans]
        )
    ).height
    [warning] = [w for w in loaded.warnings if "hard-masked span" in w]
    assert f"{rows_inside} call row(s) reach into them" in warning


# --------------------------------------------------------------------------------------------------
# RM342: a facet written out keeps its edition, and a load of the file reads the same spans


def _written(loaded: Loaded, path: Path, **options: object) -> tuple[VcfWritten, list[str], Loaded]:
    """`loaded` written as plain text, the meta lines written, and the file loaded again."""
    written = write_vcf(loaded, path, compress=False, **options)
    meta = [line for line in path.read_text().splitlines() if line.startswith("##")]
    return written, meta, load(path)


@pytest.mark.parametrize(("reference", "masked"), [(NO_ALT, True), ("hg38.fa", False)])
def test_a_written_facet_keeps_its_edition_and_a_reload_reads_the_same_spans(tmp_path: Path, reference: str, masked: bool) -> None:
    """`write_vcf` writes the facet's `reference` as `##reference=`; the span blocks are not written as
    records but restated by it, and the reload derives the same blocks, with the facet's own reading of the
    silence elsewhere. The control, UCSC's unmasked hg38, round-trips with no blocks at all."""
    loaded = _load(tmp_path / "masked.vcf", _header(reference))
    table = masked_contigs()
    spans = sum(len(contig.spans) for contig in table.values()) if masked else 0
    written, meta, again = _written(loaded, tmp_path / "out.vcf")
    assert f"##reference={reference}" in meta
    assert (written.blocks_restated, written.blocks_not_written, written.blocks_written) == (spans, 0, 0)
    assert again.facets.collect()["reference"][0] == reference
    assert _spans(again) == _spans(loaded) == ({chrom: list(contig.spans) for chrom, contig in table.items()} if masked else {})
    assert again.facets.collect()["absence_means"][0] == loaded.facets.collect()["absence_means"][0] != "blocks"
    positions = [*INSIDE, *OUTSIDE, ("21", CHR21_INSIDE), ("21", CHR21_INSIDE + 1)]
    before, after = _support(_genome(loaded), positions), _support(_genome(again), positions)
    assert after == before
    inside = ("block", "no_call_block") if masked else ("absence", "whole_genome_silence")
    assert {after[site] for site in INSIDE} == {inside}
    assert {after[site] for site in OUTSIDE} == {("absence", "whole_genome_silence")}


def test_a_facet_without_contig_lines_declares_its_masked_contigs_when_written(tmp_path: Path) -> None:
    """The source declares no contig, so `load` masks all six; the rows stand on 1, 5 and 21 alone. A load
    reads only the declared contigs' spans, so the writer declares the masked ones too (no length: the
    facet stated none), and the reload masks the same six."""
    header = [line for line in _header(NO_ALT) if not line.startswith("##contig")]
    loaded = _load(tmp_path / "bare.vcf", header)
    assert set(_spans(loaded)) == set(masked_contigs())
    written, meta, again = _written(loaded, tmp_path / "out.vcf")
    declared = {line.split("ID=")[1].split(">")[0].split(",")[0] for line in meta if line.startswith("##contig")}
    assert declared == {"1", "5", "14", "19", "21", "22", "Y"}
    assert _spans(again) == _spans(loaded)
    assert written.blocks_restated == sum(len(contig.spans) for contig in masked_contigs().values())


def test_md5_stated_spans_are_restated_by_the_contig_lines(tmp_path: Path) -> None:
    """No name, chrY's md5 alone: the `##contig` line keeps it, and the reload masks Y alone again."""
    loaded = _load(tmp_path / "md5.vcf", _header(md5s={"Y": CHR_Y_M5}))
    written, meta, again = _written(loaded, tmp_path / "out.vcf")
    assert not [line for line in meta if line.startswith("##reference")]
    assert f"##contig=<ID=Y,length={GRCH38['Y']},md5={CHR_Y_M5}>" in meta
    assert _spans(again) == {"Y": list(Y_PARS)}
    assert written.blocks_restated == 2


@pytest.mark.parametrize("why", ["lifted", "disputed"])
def test_a_named_edition_the_load_did_not_mask_is_not_restated(tmp_path: Path, why: str) -> None:
    """The load did not mask (a recorded liftover, or two references named), so the facet reads the spans
    as its silence. The written header holds neither the liftover nor the caller line, so `##reference`
    alone would mask them on reload: it is left out, with a warning, and the reload reads them as before."""
    header = _header(NO_ALT)
    header.insert(2, "##liftOverProgram=<CrossMap,version=0.6.3>" if why == "lifted" else (
        '##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --reference hg38.fa --output out.vcf",Version="4.2.0.0">'
    ))  # fmt: skip
    loaded = _genome(_load(tmp_path / "unmasked.vcf", header))
    assert loaded.blocks.collect().height == 0
    written, meta, again = _written(loaded, tmp_path / "out.vcf")
    assert not [line for line in meta if line.startswith("##reference")]
    assert [w for w in written.warnings if w.startswith("##reference not written")]
    assert again.blocks.collect().height == 0
    assert set(_support(_genome(again), INSIDE).values()) == {("absence", "whole_genome_silence")}


@pytest.mark.parametrize("reference", ["<file>", "GRCh38/hs38DH"])
def test_a_reference_written_as_held_reads_back_the_same(tmp_path: Path, reference: str) -> None:
    """A withheld name (`<file>`) and names joined by `/` are written as the facet holds them and read back
    unchanged; the joined names state the mask, `<file>` does not."""
    loaded = _load(tmp_path / "named.vcf", _header(reference))
    _, meta, again = _written(loaded, tmp_path / "out.vcf")
    assert f"##reference={reference}" in meta
    assert again.facets.collect()["reference"][0] == loaded.facets.collect()["reference"][0] == reference
    assert _spans(again) == _spans(loaded)
    assert bool(_spans(again)) == names_masked_edition(reference)


Y_LENGTH = GRCH38["Y"]
Y_ROWS = (3_000_001, 20_000_001, 56_000_001)
"""chrY positions outside both PARs."""


def _y_base(pos: int) -> str:
    return "ACGT"[(pos - 1) % 4]


@pytest.fixture(scope="module")
def y_store(tmp_path_factory: pytest.TempPathFactory) -> ReferenceStore:
    """A collection of one sequence named chrY at GRCh38's length (ACGT repeated; no other base matters
    here), asserted GRCh38: enough for `resolve_ref` and for a block record's REF base."""
    root = tmp_path_factory.mktemp("y_store")
    sequence = ("ACGT" * (Y_LENGTH // 4 + 1))[:Y_LENGTH]
    fasta = root / "chrY.fa"
    with fasta.open("w") as handle:
        handle.write(">chrY\n")
        for start in range(0, Y_LENGTH, 1_000_000):
            handle.write(sequence[start : start + 1_000_000] + "\n")
    store = ReferenceStore.open(root / "store")
    store.add_fasta(fasta, assembly_label="GRCh38")
    return store


def _y_facet(path: Path, store: ReferenceStore, rows: list[str] | None = None) -> Loaded:
    header = ["##fileformat=VCFv4.2", "##reference=hs38DH.fa", f"##contig=<ID=chrY,length={Y_LENGTH}>"]
    header += ['##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    body = rows if rows is not None else [f"chrY\t{pos}\t.\t{_y_base(pos)}\t{_y_base(pos + 1)}\t50\tPASS\t.\tGT\t1" for pos in Y_ROWS]
    return resolve_ref(_load(path, header, body), store)


def test_blocks_true_restates_the_spans_rather_than_writing_them(tmp_path: Path, y_store: ReferenceStore) -> None:
    """`write_vcf(blocks=True)` on a facet whose only blocks are the spans: written as `./.` records they
    would make the file read as a gVCF (`absence_means = blocks`, every other silence unknown). They are
    restated instead, and the reload reads them, and the silence beside them, as the facet did."""
    loaded = _y_facet(tmp_path / "y.vcf", y_store)
    assert _spans(loaded) == {"Y": list(Y_PARS)}
    written, meta, again = _written(loaded, tmp_path / "out.vcf", blocks=True, reference=y_store)
    assert not [line for line in Path(tmp_path / "out.vcf").read_text().splitlines() if "\t<*>\t" in line]
    assert (written.blocks_restated, written.blocks_written, written.blocks_not_written) == (2, 0, 0)
    assert "##reference=hs38DH.fa" in meta
    assert again.facets.collect()["absence_means"][0] == loaded.facets.collect()["absence_means"][0] != "blocks"
    assert _spans(again) == {"Y": list(Y_PARS)}
    sites = [("Y", Y_PARS[0][0]), ("Y", Y_PARS[1][1]), ("Y", Y_PARS[0][1] + 1), ("Y", Y_PARS[1][0] - 1)]
    assert _support(_genome(again), sites) == _support(_genome(loaded), sites)


def test_blocks_true_beside_blocks_of_the_facets_own_leaves_the_spans_unknown(tmp_path: Path, y_store: ReferenceStore) -> None:
    """A facet with a block of its own beside the spans: the file holds blocks, so a load reads it as a
    gVCF and derives no spans. The span blocks are still not written as records (their REF base would come
    from whichever collection REF was read from); a warning counts them, and the reload reads the spans as
    outside its blocks, unknown, as the facet read them no-call."""
    loaded = _y_facet(tmp_path / "y.vcf", y_store)
    facet_id = loaded.facets.collect()["facet_id"][0]
    own = conform(
        pl.LazyFrame(
            {"facet_id": [facet_id], "chrom": ["Y"], "pos": [4_000_001], "end_pos": [4_000_100], "kind": ["ref"], "gq": [30]},
            schema={"facet_id": pl.String, "chrom": pl.String, "pos": pl.UInt32, "end_pos": pl.UInt32, "kind": BLOCKS["kind"], "gq": pl.UInt16},
        ),
        BLOCKS,
    )
    both = Loaded(facets=loaded.facets, calls=loaded.calls, blocks=pl.concat([loaded.blocks, own]).sort("chrom", "pos"))
    written, _, again = _written(both, tmp_path / "out.vcf", blocks=True, reference=y_store)
    assert (written.blocks_written, written.blocks_restated, written.blocks_not_written) == (1, 0, 2)
    assert [w for w in written.warnings if "no-call block(s) over hard-masked spans not written" in w]
    assert again.facets.collect()["absence_means"][0] == "blocks"
    assert _support(again, [("Y", Y_PARS[0][0] + 5)])[("Y", Y_PARS[0][0] + 5)] == ("none", "outside_blocks")


def test_a_zarr_store_names_the_spans_apart_and_a_reload_derives_them(tmp_path: Path) -> None:
    """RM343 item 7: VCF Zarr has no blocks, and a store that lacks any reads its absence as unknown. The
    spans are not among those it lacks: the store's `reference` restates the edition, its warning names
    them apart, and the reload derives the same blocks with the facet's own absence."""
    loaded = _load(tmp_path / "masked.vcf", _header(NO_ALT))
    spans = sum(len(contig.spans) for contig in masked_contigs().values())
    written = write_vcf_zarr(loaded, tmp_path / "out.zarr")
    assert (written.blocks_restated, written.blocks_not_written) == (spans, 0)
    [named] = [w for w in written.warnings if "over the hard-masked spans" in w]
    assert f"{spans} no-call block(s)" in named
    assert not [w for w in written.warnings if w.startswith(f"{spans} reference/no-call block(s) not written")]
    again = load(written.path)
    assert _spans(again) == _spans(loaded)
    assert again.facets.collect()["absence_means"][0] == loaded.facets.collect()["absence_means"][0]


def test_a_whole_genome_round_trip_on_a_real_grch38_collection(tmp_path: Path, test_reference_dir: Path) -> None:
    """RM342 end to end, opt-in (`JUST_VCF_TEST_REFERENCE_DIR`, a store with a full-length GRCh38): a
    genome-shaped file called on the no-alt analysis set, its REF the store's own bases (synthetic rows
    on real sequence), earns `wgs` at load; REF is read from the store, and the facet is written with and
    without blocks and loaded again. At a start, middle and end of every one of the 49 spans and beside
    each, `reference_support` and `query.carries` answer after as before: no-call inside, the whole
    genome's silence beside."""
    store = ReferenceStore.open(test_reference_dir)
    [digest] = [d for d in store.collections() if store.assembly_label(d) == "GRCh38"] or [None]
    if digest is None:
        pytest.skip("the store holds no GRCh38 collection, or more than one")
    served = {chrom: found[0] for chrom, found in store.contigs_by_chrom(digest).items() if len(found) == 1}
    autosomes = [str(n) for n in range(1, 23)]
    # One row every `step` bases, a fifth more rows than the whole-genome floor before the `N` bases are
    # dropped: 1,800 bases capped at 52,000 rows a contig gave 988,522 rows on real bases, under the floor,
    # and the facet earned no `wgs` (RM370, the first completed run).
    step = sum(GRCH38[chrom] for chrom in autosomes) // (MIN_WGS_SITES * 6 // 5)
    parts = []
    for chrom in autosomes:
        positions = list(range(1, GRCH38[chrom] + 1, step))
        bases = store.fetch(served[chrom], [(p - 1, p) for p in positions])
        parts.append(pl.DataFrame({"chrom": f"chr{chrom}", "pos": positions, "ref": bases}).filter(pl.col("ref").is_in(list("ACGT"))))
    rows = pl.concat(parts).with_row_index()
    assert rows.height >= MIN_WGS_SITES, f"{rows.height} rows on real bases, under the {MIN_WGS_SITES:,} a whole genome needs"
    lines = [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID=chr{chrom},length={GRCH38[chrom]},assembly={NO_ALT}>" for chrom in [*autosomes, "X", "Y"]],
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        COLUMNS,
    ]
    path = tmp_path / "genome.vcf"
    path.write_text("\n".join(lines) + "\n")
    alt = pl.col("ref").replace({"A": "C", "C": "G", "G": "T", "T": "A"})
    with path.open("a") as handle:
        rows.select(
            "chrom", "pos", pl.lit(".").alias("id"), "ref", pl.when(pl.col("index") % 8 == 0).then(pl.col("ref") + "T").otherwise(alt).alias("alt"),
            pl.lit("50").alias("qual"), pl.lit("PASS").alias("filter"), pl.lit(".").alias("info"), pl.lit("GT:DP").alias("format"), pl.lit("0/1:30").alias("S1"),
        ).write_csv(handle, separator="\t", include_header=False)  # fmt: skip
    loaded = resolve_ref(load(path), store, collection=digest)
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"], facet["reference"]) == ("wgs", "weak_reference", NO_ALT)
    called = set(rows.select(pl.col("chrom").str.strip_prefix("chr"), "pos").iter_rows())
    inside, beside = [], []
    for chrom, contig in masked_contigs().items():
        for start, end in contig.spans:
            inside += [(chrom, p) for p in (start, (start + end) // 2, end) if (chrom, p) not in called]
            beside += [(chrom, p) for p in (start - 1, end + 1) if (chrom, p) not in called and not any(a <= p <= b for a, b in contig.spans)]
    on_y = [site for site in beside if site[0] == "Y"]
    beside = [site for site in beside if site[0] != "Y"]  # the facet declares Y but carries no Y row: its silence there is a class not counted
    before = _support(loaded, [*inside, *beside, *on_y])
    assert {before[site] for site in inside} == {("block", "no_call_block")}
    assert {before[site] for site in beside} == {("absence", "whole_genome_silence")}
    probe = [("5", CHR5_MASK[0] + 10), ("5", CHR5_MASK[1] + 10), ("21", CHR21_INSIDE + 1)]
    probe_refs = {(c, p): store.fetch(served[c], [(p - 1, p)])[0] for c, p in probe}

    def presence(facets: Loaded) -> list[tuple[str, bool | None]]:
        q = query(facets)
        answers = []
        for (chrom, pos), ref in probe_refs.items():
            (answer,) = q.carries(chrom=chrom, pos=pos, ref=ref, alt="T" if ref != "T" else "A")
            answers.append((answer.basis.value, answer.carried))
        return answers

    expected = presence(loaded)
    assert expected == [("no_call_block", None), ("absence", False), ("no_call_block", None)]
    for blocks in (False, True):
        out = tmp_path / f"written_{blocks}.vcf.gz"
        written = write_vcf(loaded, out, blocks=blocks, reference=store)
        assert (written.blocks_restated, written.blocks_written, written.blocks_not_written) == (49, 0, 0)
        again = load(out)
        refacet = again.facets.collect().row(0, named=True)
        assert (refacet["callset_type"], refacet["absence_means"], refacet["reference"]) == ("wgs", "weak_reference", NO_ALT)
        assert _spans(again) == _spans(loaded)
        assert _support(again, [*inside, *beside, *on_y]) == before
        assert presence(again) == expected


# --------------------------------------------------------------------------------------------------
# RM343


def test_the_dragen_gatk_masked_edition_and_giabs_masked_sets_are_named(tmp_path: Path) -> None:
    """DRAGEN-GATK's `Homo_sapiens_assembly38_masked` (its dictionary states NCBI's six md5s; it masks
    only alt and HLA contigs further) and GIAB's `maskedGRC` sets (the no-alt set with the GRC's exclusions
    masked too) hold the 49 spans: their names reach `facets.reference` and state them, with a warning that
    what else they mask is not read."""
    for name in (
        "Homo_sapiens_assembly38_masked.fasta",
        "GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz",
        "GCA_000001405.15_GRCh38_no_alt_analysis_set_maskedGRC_exclusions_v2.fasta.gz",
    ):
        assert detect_source([f"##reference=/refs/{name}"]).reference == name
        assert names_masked_edition(name) and names_masked_further(name)
        loaded = _load(tmp_path / "further.vcf", _header(name), rows=ROWS[:1])
        assert set(_spans(loaded)) == set(masked_contigs())
        assert [w for w in loaded.warnings if "masked further than those sets" in w]
    assert not names_masked_further(NO_ALT) and not names_masked_further("hg38.fa")


def test_ensembls_masked_chr_y_is_ncbis_by_md5(tmp_path: Path) -> None:
    """Ensembl's releases 79 to 109 write chrY with its PARs as `N`, and its md5 is NCBI's masked chrY's
    (measured, docs/PROVENANCE.md). Its file name states no release, so only the md5 tells: an Ensembl header
    stating it masks Y; the same name with release 110's unmasked md5 masks nothing."""
    name = "Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    masked_y = _load(tmp_path / "e105.vcf", _header(name, md5s={"Y": CHR_Y_M5}), rows=ROWS[:1])
    assert _spans(masked_y) == {"Y": list(Y_PARS)}
    unmasked_y = _load(tmp_path / "e110.vcf", _header(name, md5s={"Y": CHR_Y_UNMASKED_M5}), rows=ROWS[:1])
    assert _spans(unmasked_y) == {}


def test_no_packaged_relatedness_site_falls_in_a_span() -> None:
    """RM343 item 4: somalier's `--unknown` reads a weak reference's silence as hom-ref and never sees the
    spans; none of the packaged GRCh38 sites falls inside them, so nothing reads wrong today. The control: a
    site put inside chr5's span is counted by the same check."""
    panel = packaged_panel("GRCh38")
    assert panel is not None
    sites = panel.sites.select("chrom", "pos", pl.lit(None, dtype=pl.UInt32).alias("end_pos"))
    assert rows_inside(sites.lazy(), masked_contigs()) == 0
    planted = pl.concat([sites, pl.DataFrame({"chrom": ["5"], "pos": [CHR5_MASK[0] + 1], "end_pos": [None]}, schema=sites.schema)])
    assert rows_inside(planted.lazy(), masked_contigs()) == 1


def test_concordance_reads_a_masked_facets_silence_as_unknown(tmp_path: Path) -> None:
    """RM343 item 6: `a` carries an SNV inside chr5's span; `b`, a whole genome on the analysis set, is
    silent there: its silence is a no-call block. The control, `b` on UCSC's unmasked hg38, reads it as reference."""
    a = _load(tmp_path / "a.vcf", _header("hg38.fa"), rows=[f"chr5\t{CHR5_MASK[0] + 10}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"])
    inside_b = _genome(_load(tmp_path / "b.vcf", _header(NO_ALT), rows=ROWS[:1]))
    plain_b = _genome(_load(tmp_path / "c.vcf", _header("hg38.fa"), rows=ROWS[:1]))
    for b, expected in ((inside_b, "no_call_block"), (plain_b, "reference")):
        sites = concordance(a, b).sites.collect().filter(pl.col("pos") == CHR5_MASK[0] + 10)
        assert sites.select("agreement", "absence").rows() == [("only_a", expected)]


def test_consensus_counts_a_masked_facets_silence_as_silent(tmp_path: Path) -> None:
    """RM343 item 6: the same pair through `consensus`. Inside the mask `y` neither supports nor contradicts
    `x`'s allele; on the unmasked control its silence contradicts it."""
    def facet(name: str, reference: str, rows: list[str], caller: str) -> Loaded:
        loaded = _genome(_load(tmp_path / f"{name}.vcf", _header(reference), rows=rows))
        return Loaded(facets=loaded.facets.with_columns(pl.lit(caller).alias("caller"), pl.lit("1").alias("caller_version")), calls=loaded.calls, blocks=loaded.blocks)

    x = facet("x", "hg38.fa", [f"chr5\t{CHR5_MASK[0] + 10}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"], "X")
    for reference, expected in ((NO_ALT, (1, 0, 1)), ("hg38.fa", (1, 1, 0))):
        y = facet(f"y_{reference}", reference, ROWS[:1], "Y")
        (row,) = [r for r in rows_of(consensus([x, y], atlas=TRIANGLE)) if r["pos"] == CHR5_MASK[0] + 10]
        assert (row["s_supported"], row["s_contradicted"], row["s_silent"]) == expected, reference


def test_the_store_lists_its_masked_sequences_by_md5(tmp_path: Path) -> None:
    """RM343 item 1, the negative: a collection none of whose sequences is a masked chromosome lists none,
    whatever they are named (`chrY`, `chr5`)."""
    store = ReferenceStore.open(tmp_path / "store")
    fasta = tmp_path / "y.fa"
    fasta.write_text(">chrY\n" + "ACGT" * 25 + "\n>chr5\n" + "TTGCA" * 20 + "\n")
    digest = store.add_fasta(fasta, assembly_label="GRCh38")
    assert store.masked_contigs(digest) == {}


def test_the_masked_sequences_hold_n_over_the_spans(test_reference_dir: Path) -> None:
    """RM343 item 1 on a real store (`JUST_VCF_TEST_REFERENCE_DIR`): every sequence `masked_contigs` lists
    is `N` at the start, middle and end of each of its sequence's masked spans, and every other GRCh38 collection's
    sequence of those chromosomes holds a base at the analysis sets' spans. With an unmasked store (Ensembl 110 on) only
    the second half runs; a collection with Ensembl 76 to 78's chrY lists that chrY alone (RM377)."""
    store = ReferenceStore.open(test_reference_dir)
    table = masked_contigs()
    known = masked_module.masked_sequences()
    for digest in store.collections():
        if store.assembly_label(digest) != "GRCh38":
            continue
        listed = store.masked_contigs(digest)
        assert set(listed) in (set(), set(table), {"Y"}), "an analysis-set edition masks all six, Ensembl 76 to 78 chrY alone"
        assert set(listed) != {"Y"} or listed["Y"].md5 not in {contig.md5 for contig in table.values()}
        for chrom, served in store.contigs_by_chrom(digest).items():
            if chrom not in table or len(served) != 1:
                continue
            spans = known[listed[chrom].md5].spans if chrom in listed else table[chrom].spans
            probes = [(p - 1, p) for start, end in spans for p in (start, (start + end) // 2, end)]
            bases = set(store.fetch(served[0], probes))
            assert (bases == {"N"}) is (chrom in listed), (digest, chrom)


# --------------------------------------------------------------------------------------------------
# RM377: Ensembl 76 to 78's chrY, a second masked chrY

ENSEMBL_Y_M5 = "a74384b1e68246922fc0bbf00c932a0a"
"""The md5 of Ensembl releases 76 to 78's chrY (`Homo_sapiens.GRCh38.dna.chromosome.Y.fa.gz`, uppercased with line ends
removed, as samtools computes `M5`), measured 2026-12-25 (RM343, RM370; docs/PROVENANCE.md)."""
Y_CENTROMERE = (10_316_945, 10_544_039)
"""chrY's centromere model in UCSC hg38's `centromeres` table (GJ212193.1), 1-based."""
ENSEMBL_Y_RUNS = 78
ENSEMBL_Y_RUN_BASES = 203_744
"""The runs Ensembl 76 to 78 write `N` inside chrY's centromere model where release 79 on writes sequence, and their
bases, as measured against release 110 (RM370)."""
ENSEMBL_Y_FIRST_RUN = (10_323_075, 10_323_243)
BETWEEN_RUNS = 10_323_300
"""A base between the measurement's first two runs (the second starts at 10,323,415): sequence in releases 76 to 78."""
PAR_BASES = sum(end - start + 1 for start, end in Y_PARS)


def _ensembl_y():
    return masked_module.masked_sequences()[ENSEMBL_Y_M5]


def test_ensembl_76_to_78s_chrY_is_packaged_as_a_second_masked_chrY() -> None:
    """The packaged spans are the bytes docs/PROVENANCE.md records, and agree with what is known apart from them: the
    two PARs whole, GRCh38's chrY length, and 78 runs of 203,744 bases inside chrY's centromere model, the last ending on
    its last base. The analysis sets' table is unchanged: a named edition still masks NCBI's chrY."""
    provenance = (Path(__file__).parents[1] / "docs" / "PROVENANCE.md").read_text()
    digest = hashlib.sha256(resources.files("just_vcf").joinpath(masked_module.ENSEMBL_Y_FILE).read_bytes()).hexdigest()
    assert digest in provenance
    ensembl = _ensembl_y()
    assert (ensembl.chrom, ensembl.length, ensembl.md5) == ("Y", GRCH38["Y"], ENSEMBL_Y_M5)
    assert set(Y_PARS) <= set(ensembl.spans)
    runs = [span for span in ensembl.spans if span not in Y_PARS]
    assert (len(runs), sum(end - start + 1 for start, end in runs)) == (ENSEMBL_Y_RUNS, ENSEMBL_Y_RUN_BASES)
    assert all(Y_CENTROMERE[0] <= start <= end <= Y_CENTROMERE[1] for start, end in runs)
    assert runs[0] == ENSEMBL_Y_FIRST_RUN and runs[-1][1] == Y_CENTROMERE[1]
    assert all(a[1] < b[0] for a, b in zip(ensembl.spans, ensembl.spans[1:])), "in order and apart"
    table = masked_contigs()
    assert table["Y"].md5 == CHR_Y_M5 and table["Y"].spans == Y_PARS
    assert {contig.md5: contig for contig in table.values()}.items() <= masked_module.masked_sequences().items()
    assert set(masked_module.masked_sequences()) == {contig.md5 for contig in table.values()} | {ENSEMBL_Y_M5}


def test_ensembl_76_to_78s_chrY_md5_masks_its_own_spans(tmp_path: Path) -> None:
    """A `##contig` md5 equal to Ensembl 76 to 78's chrY masks that sequence's spans, the centromeric runs with the PARs;
    the bases between two runs, which those releases write as sequence, read as the silence; the warning names Ensembl's
    edition, not the analysis sets'."""
    loaded = _load(tmp_path / "ensembl.vcf", _header(md5s={"Y": ENSEMBL_Y_M5}))
    assert _spans(loaded) == {"Y": list(_ensembl_y().spans)}
    [warning] = [w for w in loaded.warnings if "hard-masked span" in w]
    assert f"{2 + ENSEMBL_Y_RUNS} hard-masked span(s)" in warning and f"({PAR_BASES + ENSEMBL_Y_RUN_BASES:,} bases)" in warning
    assert "Ensembl" in warning and masked_module.EDITION not in warning
    sites = [("Y", ENSEMBL_Y_FIRST_RUN[0]), ("Y", ENSEMBL_Y_FIRST_RUN[1]), ("Y", Y_PARS[0][0] + 5), ("Y", BETWEEN_RUNS), ("5", CHR5_MASK[0])]
    answer = _support(_genome(loaded), sites)
    assert [answer[site] for site in sites] == [("block", "no_call_block")] * 3 + [("absence", "whole_genome_silence")] * 2


def test_a_named_analysis_set_beside_ensembl_s_chrY_md5_masks_the_sequence_the_md5_names(tmp_path: Path) -> None:
    """The name says the analysis set, chrY's md5 says Ensembl 76 to 78's chrY: the md5 is the sequence's identity, so
    chrY takes that sequence's spans, the other five the sets' own, and no contig is left unmasked for its md5."""
    loaded = _load(tmp_path / "both.vcf", _header(NO_ALT, md5s={"Y": ENSEMBL_Y_M5}))
    table = masked_contigs()
    assert _spans(loaded) == {**{chrom: list(contig.spans) for chrom, contig in table.items()}, "Y": list(_ensembl_y().spans)}
    assert not [w for w in loaded.warnings if "states another md5" in w]
    [warning] = [w for w in loaded.warnings if "hard-masked span" in w]
    assert masked_module.EDITION in warning and "Ensembl" in warning


def test_ensembl_s_chrY_spans_round_trip_through_write_vcf(tmp_path: Path) -> None:
    """Written out, the `##contig` line keeps Ensembl's md5 and restates its 80 spans: none is written as a `./.` record
    (which would read as a gVCF), and the reload masks the same spans. Beside the analysis set's name too."""
    for name, reference in (("md5", None), ("both", NO_ALT)):
        loaded = _load(tmp_path / f"{name}.vcf", _header(reference, md5s={"Y": ENSEMBL_Y_M5}))
        spans = sum(len(s) for s in _spans(loaded).values())
        written, meta, again = _written(loaded, tmp_path / f"{name}.out.vcf")
        assert f"##contig=<ID=Y,length={GRCH38['Y']},md5={ENSEMBL_Y_M5}>" in meta
        assert (written.blocks_restated, written.blocks_not_written, written.blocks_written) == (spans, 0, 0), name
        assert _spans(again) == _spans(loaded), name
        assert len(_spans(again)["Y"]) == 2 + ENSEMBL_Y_RUNS


def test_a_zarr_store_does_not_restate_ensembl_s_chrY(tmp_path: Path) -> None:
    """VCF Zarr keeps no contig md5, so Ensembl's chrY is not restated: by its md5 alone the reload masks nothing on Y,
    and beside the analysis set's name it masks NCBI's two PARs, not Ensembl's 80 spans. Either way the 80 blocks count
    among those the store lacks, and none is claimed restated."""
    alone = _load(tmp_path / "md5.vcf", _header(md5s={"Y": ENSEMBL_Y_M5}))
    written = write_vcf_zarr(alone, tmp_path / "md5.zarr")
    assert (written.blocks_restated, written.blocks_not_written) == (0, 2 + ENSEMBL_Y_RUNS)
    reloaded = load(written.path)
    assert _spans(reloaded) == {}
    assert reloaded.facets.collect()["absence_means"][0] == "unknown", "the runs do not come back as the silence"
    both = _load(tmp_path / "both.vcf", _header(NO_ALT, md5s={"Y": ENSEMBL_Y_M5}))
    others = sum(len(contig.spans) for chrom, contig in masked_contigs().items() if chrom != "Y")
    written = write_vcf_zarr(both, tmp_path / "both.zarr")
    assert (written.blocks_restated, written.blocks_not_written) == (others, 2 + ENSEMBL_Y_RUNS)
    reloaded = load(written.path)
    assert _spans(reloaded)["Y"] == list(Y_PARS)
    assert reloaded.facets.collect()["absence_means"][0] == "unknown"


def test_ensembl_s_chrY_is_ucsc_s_chrY_with_the_packaged_spans_written_n(tmp_path: Path, test_reference_dir: Path) -> None:
    """Opt-in (`JUST_VCF_TEST_REFERENCE_DIR`, a store holding UCSC hg38's unmasked chrY): the packaged spans written `N`
    over that chrY give Ensembl 76 to 78's md5, measured on Ensembl's own file, and the two PARs alone give NCBI's `M5:`.
    A store holding the sequence so made lists it as masked."""
    store = ReferenceStore.open(test_reference_dir)
    unmasked = [contig for digest in store.collections() for contig in store.contigs(digest) if contig.md5 == CHR_Y_UNMASKED_M5]
    if not unmasked:
        pytest.skip("the store holds no unmasked chrY (UCSC hg38's)")
    (sequence,) = store.fetch(unmasked[0], [(0, unmasked[0].length)])

    def written_n(spans: tuple[tuple[int, int], ...]) -> bytes:
        bases = bytearray(sequence.upper().encode())
        for start, end in spans:
            bases[start - 1 : end] = b"N" * (end - start + 1)
        return bytes(bases)

    assert hashlib.md5(written_n(Y_PARS)).hexdigest() == CHR_Y_M5
    ensembl = written_n(_ensembl_y().spans)
    assert hashlib.md5(ensembl).hexdigest() == ENSEMBL_Y_M5
    # The md5 makes `ensembl` Ensembl 76 to 78's own chrY: from its first centromeric run to its last it is `N` on the
    # runs alone, so the bases between them, `BETWEEN_RUNS` among them, are sequence there and read as the silence.
    runs = [span for span in _ensembl_y().spans if span not in Y_PARS]
    assert ensembl[runs[0][0] - 1 : runs[-1][1]].count(b"N") == ENSEMBL_Y_RUN_BASES
    assert ensembl[BETWEEN_RUNS - 1] != ord("N")
    fasta = tmp_path / "y.fa"
    fasta.write_bytes(b">Y\n" + b"\n".join(ensembl[i : i + 1_000_000] for i in range(0, len(ensembl), 1_000_000)) + b"\n")
    held = ReferenceStore.in_memory()
    digest = held.add_fasta(fasta, assembly_label="GRCh38")
    assert {chrom: contig.md5 for chrom, contig in held.masked_contigs(digest).items()} == {"Y": ENSEMBL_Y_M5}
