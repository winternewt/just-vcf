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

from just_vcf import FACETS, Loaded, load, query, reference_support
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.callset import MIN_WGS_SITES
from just_vcf.masked import DEFLINES_FILE, MASKS_FILE, masked_contigs, names_masked_edition
from just_vcf.site_genotypes import SiteBasis, facet_of, panel_sites, read_site_genotypes
from just_vcf.source import detect_source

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
