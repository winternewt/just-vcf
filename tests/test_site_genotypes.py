"""`site_genotypes.read_site_genotypes`, the panel-site reading ancestry and relatedness share, against a
facet that carries no allele of a panel site's class (RM302), and with a file of regions to leave out (RM392).

The facets are small VCFs written here and read through `load`, which counts their `variant_classes`
from their ALT alleles; the panel is two SNV sites on contig 1. The finer rules (no-calls, split rows,
absence on the autosomes) are pinned in `tests/test_ancestry.py` through `site_dosages`.
"""

import gzip
from pathlib import Path

import polars as pl
import pytest

from just_vcf import FACETS, Loaded, ReferenceStore, load, resolve_ref
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.schema import BLOCKS, conform
from just_vcf.site_genotypes import SiteBasis, facet_of, panel_sites, read_site_genotypes
from test_reference import SEQ, base, homref_table, other, write_fasta

PANEL = panel_sites(pl.DataFrame({"chrom": ["1", "1"], "pos": [100, 800], "ref_allele": ["A", "A"], "effect_allele": ["G", "G"]}))
"""Site 0 at 1:100, where the facets below write a row; site 1 at 1:800, where none does."""

HOM_REF_INSERTION = "1\t100\t.\tA\tAT\t.\tPASS\t.\tGT\t0/0"
"""A hom-ref insertion row at the panel's SNV site: its haplotypes are the base `A` twice, which read as
zero copies of the panel's `G` wherever the row is read."""

INDELS = ["1\t300\t.\tC\tCT\t.\tPASS\t.\tGT\t0/1", "1\t500\t.\tGTT\tG\t.\tPASS\t.\tGT\t1/1"]
SNV_ELSEWHERE = "1\t700\t.\tA\tG\t.\tPASS\t.\tGT\t0/1"


def vcf(path: Path, records: list[str]) -> Loaded:
    length = next(iter(ASSEMBLY_LENGTHS["GRCh37"]["1"]))
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=1,length={length}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"]),
        *records,
    ]
    path.write_text("\n".join(lines) + "\n")
    return load(path)


def classes(loaded: Loaded) -> set[str] | None:
    counted = loaded.facets.collect()["variant_classes"][0]
    return None if counted is None else {entry["variant_class"] for entry in counted if entry["alleles"]}


def with_columns(loaded: Loaded, **values: object) -> Loaded:
    facets = loaded.facets.with_columns(*[pl.lit(value).cast(FACETS[name]).alias(name) for name, value in values.items()])
    return Loaded(facets=facets, calls=loaded.calls, blocks=loaded.blocks)


def read(loaded: Loaded) -> list[tuple[int | None, str]]:
    got = read_site_genotypes(loaded, facet_of(loaded), PANEL)
    return list(zip(got["count"].to_list(), got["basis"].to_list(), strict=True))


def test_an_indel_only_facet_row_says_nothing_of_a_panel_snv(tmp_path: Path) -> None:
    """RM302. A facet that wrote no SNV (its `variant_classes` hold only indels) has a hom-ref insertion
    row at a panel SNV's position. The row's haplotypes are `A`/`A`, both panel alleles, so it read as
    zero copies of `G`, `observed`; but the facet carries no SNV, so its rows say no more of the panel's
    SNV than its silence does (`callset.class_gate`, RM299's rule): unknown, `class_not_carried`. Read
    as a whole genome too, its silence at 1:800 stays unknown, as before."""
    indels = vcf(tmp_path / "indels.vcf", [HOM_REF_INSERTION, *INDELS])
    assert classes(indels) == {"indel"}
    assert read(indels) == [(None, SiteBasis.CLASS_NOT_CARRIED.value), (None, SiteBasis.ABSENT.value)]
    genome = with_columns(indels, callset_type="wgs", absence_means="weak_reference")
    assert read(genome) == [(None, SiteBasis.CLASS_NOT_CARRIED.value), (None, SiteBasis.ABSENT.value)]


def test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue(tmp_path: Path) -> None:
    """A genome cut to its indels (`.indel.` names the cut; the rows are too few to settle it) keeps an
    SNV residue, a het at the panel site, so `snv` is among its `variant_classes`; the filter alone says
    its rows speak for no SNV (`class_cut_by_filter`), as `absence_is_reference` reads its silence."""
    cut = vcf(tmp_path / "cut.indel.vcf", ["1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1", *INDELS])
    row = cut.facets.collect().row(0, named=True)
    assert row["content_filter"] == "indel_only"
    assert classes(cut) == {"snv", "indel"}
    assert read(cut) == [(None, SiteBasis.CLASS_NOT_CARRIED.value), (None, SiteBasis.ABSENT.value)]


def test_a_facet_that_carries_snvs_or_was_not_counted_is_read_as_before(tmp_path: Path) -> None:
    """The control: a facet that carries SNVs (one elsewhere, no filter) has its hom-ref insertion row at
    the panel site read as zero copies, `observed`. A facet whose classes were not counted (null
    `variant_classes`) is unknown, not a facet that lacks SNVs, and its row is read the same."""
    mixed = vcf(tmp_path / "mixed.vcf", [HOM_REF_INSERTION, *INDELS, SNV_ELSEWHERE])
    assert classes(mixed) == {"snv", "indel"}
    assert read(mixed) == [(0, SiteBasis.OBSERVED.value), (None, SiteBasis.ABSENT.value)]
    uncounted = with_columns(vcf(tmp_path / "indels.vcf", [HOM_REF_INSERTION, *INDELS]), variant_classes=None)
    assert classes(uncounted) is None
    assert read(uncounted) == [(0, SiteBasis.OBSERVED.value), (None, SiteBasis.ABSENT.value)]


def test_a_facet_that_wrote_no_variant_allele_has_its_rows_read(tmp_path: Path) -> None:
    """Audit 18. A 23andMe-style table whose every row is hom-ref counts no class once `resolve_ref` reads
    REF (`variant_classes` is `[]`). That list says nothing of which classes the table carries, so its
    hom-ref row at a panel SNV is read, zero copies of the panel's ALT, `observed`: it is not a facet
    that carries no SNV. Its silence at the other site is an array's, unknown, as before."""
    store = ReferenceStore.open(tmp_path / "grch37")
    store.add_fasta(write_fasta(tmp_path / "grch37.fa", SEQ), assembly_label="GRCh37")
    table = resolve_ref(load(homref_table(tmp_path / "genome.txt")), store)
    assert classes(table) == set()
    ref = {pos: base("1", pos) for pos in (10, 30)}
    panel = panel_sites(pl.DataFrame({"chrom": ["1", "1"], "pos": [10, 30], "ref_allele": [ref[10], ref[30]], "effect_allele": [other(ref[10]), other(ref[30])]}))
    got = read_site_genotypes(table, facet_of(table), panel)
    assert list(zip(got["count"].to_list(), got["basis"].to_list(), strict=True)) == [(0, SiteBasis.OBSERVED.value), (None, SiteBasis.ABSENT.value)]


# Regions left out (RM392): a BED file the caller passes, 0-based half-open, read as 1-based closed.

REGION_RECORDS = [
    "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1",
    "1\t301\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
    "1\t310\t.\tA\tG\t.\tPASS\t.\tGT\t0/1",
    "MT\t50\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
    "MT\t60\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
]
"""Rows at 1:100, 1:301, 1:310, MT:50 and MT:60; nothing at 1:200, 1:300, 1:311 or 1:400."""

REGION_PANEL = panel_sites(
    pl.DataFrame(
        {
            "chrom": ["MT", "1", "1", "1", "1", "1", "1", "1", "chrM"],
            "pos": [50, 100, 200, 300, 301, 310, 311, 400, 60],
            "ref_allele": ["A"] * 9,
            "effect_allele": ["G"] * 9,
        }
    )
)
"""Out of order on purpose (MT first, `chrM` last), so the answer's order is the panel's, not the BED's."""

REGION_BED = [
    "# regions to leave out",
    "track name=hard description=\"two words\"",
    "chr1\t150\t250\tsegdup",
    "1\t120\t160",
    "chr1\t300\t310",
    "chrM\t49\t50",
]
"""Overlapping and unsorted on 1 (121-250 once merged), `chr1` beside `1`, then 1:301-310, `[300, 310)`
read as 1-based 301 to 310: 1:300 is outside, 1:301 and 1:310 inside, 1:311 outside. `chrM`'s `[49, 50)`
is MT:50 alone, so MT:60 (the panel's `chrM`) is outside."""


def region_genome(path: Path) -> Loaded:
    lengths = ASSEMBLY_LENGTHS["GRCh37"]
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=1,length={next(iter(lengths['1']))}>",
        f"##contig=<ID=MT,length={next(iter(lengths['MT']))}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"]),
        *REGION_RECORDS,
    ]
    path.write_text("\n".join(lines) + "\n")
    return with_columns(load(path), callset_type="wgs", absence_means="weak_reference")


def read_regions(loaded: Loaded, regions: Path | None) -> list[tuple[int | None, str]]:
    got = read_site_genotypes(loaded, facet_of(loaded), REGION_PANEL, exclude_regions=regions)
    return list(zip(got["count"].to_list(), got["basis"].to_list(), strict=True))


OBSERVED, ABSENT_REF, EXCLUDED = SiteBasis.OBSERVED.value, SiteBasis.ABSENT_AS_REFERENCE.value, SiteBasis.EXCLUDED_REGION.value
WITHOUT_REGIONS = [(2, OBSERVED), (1, OBSERVED), (0, ABSENT_REF), (0, ABSENT_REF), (2, OBSERVED), (1, OBSERVED), (0, ABSENT_REF), (0, ABSENT_REF), (2, OBSERVED)]
"""The panel read with no region file. MT's rows are read (a row is read on any contig); only an absence
is limited to the autosomes, and every absent site here is on 1."""


def test_sites_inside_a_region_are_left_out_whatever_the_facet_shows(tmp_path: Path) -> None:
    """RM392. A site inside a region is `excluded_region`, unknown: the observed rows at 1:301, 1:310 and
    MT:50 as much as the silence at 1:200. Each edge of `[300, 310)` falls on its 1-based side: 1:300
    (the BED start itself) and 1:311 are outside. `chr1` and `1` are one contig, and so are `chrM` and
    `MT`. Without a region file the reading is as before (the control)."""
    loaded = region_genome(tmp_path / "genome.vcf")
    bed = tmp_path / "regions.bed"
    bed.write_text("\n".join(REGION_BED) + "\n")
    assert read_regions(loaded, None) == WITHOUT_REGIONS
    expected = list(WITHOUT_REGIONS)
    for at in (0, 2, 4, 5):  # MT:50, 1:200, 1:301, 1:310
        expected[at] = (None, EXCLUDED)
    assert read_regions(loaded, bed) == expected


def test_a_bed_start_is_the_base_before_the_region(tmp_path: Path) -> None:
    """The conversion at the edge, both ways: `[300, 310)` leaves 1:300 outside, and `[299, 310)`, one
    base earlier, takes it. A reader that took BED's start as the first base (no `+ 1`) would read the
    first as the second and leave 1:300 out."""
    loaded = region_genome(tmp_path / "genome.vcf")
    exact, earlier = tmp_path / "exact.bed", tmp_path / "earlier.bed"
    exact.write_text("1\t300\t310\n")
    earlier.write_text("1\t299\t310\n")
    assert read_regions(loaded, exact)[3] == WITHOUT_REGIONS[3]
    assert read_regions(loaded, earlier)[3] == (None, EXCLUDED)


def test_a_region_file_is_read_through_gzip_whatever_its_name(tmp_path: Path) -> None:
    """GIAB ships its regions gzipped; the file is read by its bytes, so a gzipped file named `.bed`
    gives the plain file's answer."""
    loaded = region_genome(tmp_path / "genome.vcf")
    plain, packed = tmp_path / "regions.bed", tmp_path / "packed.bed"
    plain.write_text("\n".join(REGION_BED) + "\n")
    packed.write_bytes(gzip.compress(plain.read_bytes()))
    assert read_regions(loaded, packed) == read_regions(loaded, plain)


def test_a_region_file_of_comments_alone_leaves_out_nothing(tmp_path: Path) -> None:
    loaded = region_genome(tmp_path / "genome.vcf")
    empty = tmp_path / "empty.bed"
    empty.write_text("# nothing\ntrack name=none\n")
    assert read_regions(loaded, empty) == WITHOUT_REGIONS


@pytest.mark.parametrize(
    ("text", "error"),
    [
        ("1\t310\t300\n", ValueError),
        ("1\t-5\t10\n", ValueError),
        ("1\tten\t20\n", pl.exceptions.PolarsError),
        ("1 99 100\n", ValueError),
        ("1\t99\t100\n1\t100\n", ValueError),
        ("\t99\t100\n", ValueError),
    ],
    ids=["end_before_start", "negative_start", "not_a_number", "space_separated", "two_fields", "no_contig"],
)
def test_a_malformed_region_file_is_refused(tmp_path: Path, text: str, error: type[Exception]) -> None:
    """A line that cannot be an interval is refused, never read as no region; so is a missing file."""
    loaded = region_genome(tmp_path / "genome.vcf")
    bad = tmp_path / "bad.bed"
    bad.write_text(text)
    with pytest.raises(error):
        read_regions(loaded, bad)
    with pytest.raises(FileNotFoundError):
        read_regions(loaded, tmp_path / "missing.bed")


def test_regions_leave_out_an_array_s_probes_and_a_gvcf_s_blocks_too(tmp_path: Path) -> None:
    """The region file is the caller's: it leaves sites out on every kind of facet. An array's probe row
    at 1:100 and a gVCF's `ref` block over 1:400 read as before without it, and are left out with it."""
    loaded = region_genome(tmp_path / "genome.vcf")
    bed = tmp_path / "regions.bed"
    bed.write_text("1\t99\t100\n1\t399\t400\n")
    array = with_columns(loaded, callset_type="array", absence_means="unknown")
    facet_id = facet_of(loaded).facet_id
    blocks = pl.LazyFrame(
        {"facet_id": [facet_id], "chrom": ["1"], "pos": [390], "end_pos": [410], "kind": ["ref"]},
        schema_overrides={"pos": pl.UInt32, "end_pos": pl.UInt32},
    )
    gvcf = with_columns(Loaded(facets=loaded.facets, calls=loaded.calls, blocks=conform(blocks, BLOCKS)), absence_means="blocks")
    assert read_regions(array, None)[1] == (1, OBSERVED) and read_regions(array, bed)[1] == (None, EXCLUDED)
    assert read_regions(gvcf, None)[7] == (0, ABSENT_REF) and read_regions(gvcf, bed)[7] == (None, EXCLUDED)


def test_a_row_that_failed_its_filters_is_read_as_written(tmp_path: Path) -> None:
    """RM392 pins the reading docs/ANCESTRY_PANELS.md ("Absent sites") tables against just-dna-lite's, which
    drops such rows: a `LowQual` `0/1` reads one copy, a `RefCall` `0/0` zero, a `RefCall` `./.` is unusable.
    None of them is an absence, so a whole genome's silence is read only at the site with no row."""
    records = [
        "1\t100\t.\tA\tG\t.\tLowQual\t.\tGT\t0/1",
        "1\t200\t.\tA\tG\t.\tRefCall\t.\tGT\t0/0",
        "1\t300\t.\tA\tG\t.\tRefCall\t.\tGT\t./.",
    ]
    panel = panel_sites(pl.DataFrame({"chrom": ["1"] * 4, "pos": [100, 200, 300, 400], "ref_allele": ["A"] * 4, "effect_allele": ["G"] * 4}))
    genome = with_columns(vcf(tmp_path / "filtered.vcf", records), callset_type="wgs", absence_means="weak_reference")
    got = read_site_genotypes(genome, facet_of(genome), panel)
    assert list(zip(got["count"].to_list(), got["basis"].to_list(), strict=True)) == [
        (1, SiteBasis.OBSERVED.value),
        (0, SiteBasis.OBSERVED.value),
        (None, SiteBasis.UNUSABLE.value),
        (0, SiteBasis.ABSENT_AS_REFERENCE.value),
    ]


# A row of another REF at a panel site (RM405): the panel's site and the row disagree about the
# reference, so the row's haplotypes name other alleles than the panel's, however they are spelled.

INDEL_PANEL = panel_sites(pl.DataFrame({"chrom": ["1"], "pos": [100], "ref_allele": ["A"], "effect_allele": ["AT"]}))
"""One insertion site, `A` > `AT` at 1:100: the reference holds `A` there and the panel's allele adds a `T`."""


def indel_genome(path: Path, record: str) -> Loaded:
    """A whole genome carrying both classes, with `record` at 1:100 and an SNV and an indel elsewhere."""
    return with_columns(vcf(path, [record, *INDELS, SNV_ELSEWHERE]), callset_type="wgs", absence_means="weak_reference")


def read_indel(loaded: Loaded) -> tuple[int | None, str]:
    got = read_site_genotypes(loaded, facet_of(loaded), INDEL_PANEL)
    return (got["count"].to_list()[0], got["basis"].to_list()[0])


def test_a_hom_ref_deletion_row_is_not_read_as_the_panel_s_insertion(tmp_path: Path) -> None:
    """RM405, the reproduction. At the panel's `A` > `AT` site the facet writes a deletion row, `AT` > `A`,
    hom-ref: it says the person carries the reference `AT` of its own spelling, two bases, where the panel's
    site says the reference is the one base `A`. The two disagree about the reference. Read by position
    alone, both haplotypes spell `AT`, which is the panel's effect allele as a string, and the site read as
    two copies of the panel's insertion, the opposite of what the row says. The row's REF is not the panel's,
    so the site is unknown."""
    hom_ref_deletion = indel_genome(tmp_path / "homref.vcf", "1\t100\t.\tAT\tA\t.\tPASS\t.\tGT\t0/0")
    assert read_indel(hom_ref_deletion) == (None, SiteBasis.PANEL_REF_MISMATCH.value)


def test_a_het_and_a_hom_alt_deletion_row_are_unknown_at_the_panel_s_insertion(tmp_path: Path) -> None:
    """The same disagreement in the row's other two genotypes. Read by position alone the het `AT`/`A` gave
    one copy of the panel's insertion and the hom-alt `A`/`A` gave zero, the second right only by accident:
    the person's deleted `T` is not the panel's inserted one. Both are unknown now."""
    het = indel_genome(tmp_path / "het.vcf", "1\t100\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1")
    hom_alt = indel_genome(tmp_path / "homalt.vcf", "1\t100\t.\tAT\tA\t.\tPASS\t.\tGT\t1/1")
    assert read_indel(het) == (None, SiteBasis.PANEL_REF_MISMATCH.value)
    assert read_indel(hom_alt) == (None, SiteBasis.PANEL_REF_MISMATCH.value)


def test_the_panel_s_own_insertion_spelling_is_read_as_before(tmp_path: Path) -> None:
    """The control. A row spelled as the panel spells the site, `A` > `AT`, has the panel's REF, and its
    genotypes read as they did: a het one copy, a hom-alt two, a hom-ref zero."""
    for genotype, count in (("0/1", 1), ("1/1", 2), ("0/0", 0)):
        loaded = indel_genome(tmp_path / f"panel{count}.vcf", f"1\t100\t.\tA\tAT\t.\tPASS\t.\tGT\t{genotype}")
        assert read_indel(loaded) == (count, SiteBasis.OBSERVED.value)


def test_another_spelling_of_the_panel_s_insertion_is_unknown(tmp_path: Path) -> None:
    """The same insertion of a `T`, spelled against a two-base REF: `AT` > `ATT` at 1:100 is the panel's
    `A` > `AT` with one more reference base carried along. Neither haplotype string is a panel allele, so
    the row was already unusable before RM405 and stays unknown; the REF test does not make it worse. A
    reading that compared the alleles after normalizing them would have to read the reference sequence,
    which a panel site does not carry."""
    loaded = indel_genome(tmp_path / "padded.vcf", "1\t100\t.\tAT\tATT\t.\tPASS\t.\tGT\t0/1")
    assert read_indel(loaded) == (None, SiteBasis.PANEL_REF_MISMATCH.value)


def test_a_snv_panel_site_is_read_as_before(tmp_path: Path) -> None:
    """An SNV panel site, `A` > `G`: every row there spells the panel's REF, so nothing changes. The
    hom-ref insertion row of `HOM_REF_INSERTION` keeps its REF `A` too."""
    snv = indel_genome(tmp_path / "snv.vcf", "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1")
    assert read(snv)[0] == (1, SiteBasis.OBSERVED.value)
    insertion = indel_genome(tmp_path / "insertion.vcf", HOM_REF_INSERTION)
    assert read(insertion)[0] == (0, SiteBasis.OBSERVED.value)


def test_a_multi_allelic_row_at_the_panel_s_site(tmp_path: Path) -> None:
    """A row of the panel's REF whose ALTs hold the panel's allele beside another reads as before: `A` >
    `AT,AG`, `1/2`, has one haplotype `AT` and one `AG`, and `AG` is neither panel allele, so the row is
    unusable. `2/2` likewise. With the panel's REF and a `0/1`, the panel's allele is read: one copy. A
    multi-allelic row of another REF is a REF mismatch, as a bi-allelic one is."""
    mixed_haplotypes = indel_genome(tmp_path / "multi12.vcf", "1\t100\t.\tA\tAT,AG\t.\tPASS\t.\tGT\t1/2")
    other_alt = indel_genome(tmp_path / "multi22.vcf", "1\t100\t.\tA\tAT,AG\t.\tPASS\t.\tGT\t2/2")
    panel_alt = indel_genome(tmp_path / "multi01.vcf", "1\t100\t.\tA\tAT,AG\t.\tPASS\t.\tGT\t0/1")
    other_ref = indel_genome(tmp_path / "multiref.vcf", "1\t100\t.\tAT\tA,ATT\t.\tPASS\t.\tGT\t1/2")
    assert read_indel(mixed_haplotypes) == (None, SiteBasis.UNUSABLE.value)
    assert read_indel(other_alt) == (None, SiteBasis.UNUSABLE.value)
    assert read_indel(panel_alt) == (1, SiteBasis.OBSERVED.value)
    assert read_indel(other_ref) == (None, SiteBasis.PANEL_REF_MISMATCH.value)


def test_a_row_whose_ref_matches_but_whose_alt_does_not(tmp_path: Path) -> None:
    """The panel's REF with another ALT: `A` > `AG` at the `A` > `AT` site. The row states the panel's
    reference, so it is no REF mismatch; its `AG` haplotype is neither panel allele, so a het is unusable,
    as it was. A hom-ref `0/0` of it names `A` twice, both the panel's reference allele, and reads as zero
    copies of the panel's insertion, which is what the row says."""
    het = indel_genome(tmp_path / "altonly.vcf", "1\t100\t.\tA\tAG\t.\tPASS\t.\tGT\t0/1")
    hom_ref = indel_genome(tmp_path / "altonlyref.vcf", "1\t100\t.\tA\tAG\t.\tPASS\t.\tGT\t0/0")
    assert read_indel(het) == (None, SiteBasis.UNUSABLE.value)
    assert read_indel(hom_ref) == (0, SiteBasis.OBSERVED.value)


# Every SNV-only panel reading, unchanged by RM405. The expectations below were dumped from the source
# as it stood before the fix and compared byte for byte with the same dump after it: identical. An SNV
# site's REF is one base, which every row that was usable there already spelled, so the REF test takes
# nothing away; this pins that for each kind of facet the reading branches on.

SNV_PANEL = panel_sites(
    pl.DataFrame({"chrom": ["1"] * 8, "pos": [100, 200, 300, 400, 500, 600, 700, 800], "ref_allele": ["A"] * 8, "effect_allele": ["G"] * 8})
)

SNV_ROWS = [
    "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1",
    "1\t200\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
    "1\t300\t.\tA\tG\t.\tPASS\t.\tGT\t0/0",
    "1\t400\t.\tA\tG\t.\tPASS\t.\tGT\t./.",
    "1\t500\t.\tA\tG,C\t.\tPASS\t.\tGT\t1/2",
    "1\t600\t.\tA\tC\t.\tPASS\t.\tGT\t0/1",
    "1\t700\t.\tA\tAT\t.\tPASS\t.\tGT\t0/0",
]
"""A het, a hom-alt, a hom-ref, a no-call, a multi-allelic row one of whose haplotypes is off the panel,
another ALT entirely, and a hom-ref insertion. 1:800 has no row, so the facet's silence decides it."""

CODES = {"1o": (1, "observed"), "2o": (2, "observed"), "0o": (0, "observed"), "Xu": (None, "unusable"),
         "0r": (0, "absent_as_reference"), "Xa": (None, "absent"), "Xc": (None, "class_not_carried")}

SNV_READINGS = {
    "weak_reference": "1o 2o 0o Xu Xu Xu 0o 0r",
    "reference": "1o 2o 0o Xu Xu Xu 0o 0r",
    "unknown": "1o 2o 0o Xu Xu Xu 0o Xa",
    "exome": "1o 2o 0o Xu Xu Xu 0o Xa",
    "array": "1o 2o 0o Xu Xu Xu Xc Xa",
    "gvcf": "1o 2o 0o Xu Xu Xu 0o 0r",
    "indel_only": "Xa Xa Xa Xa Xa Xa Xc Xa",
    "filtered_rows": "1o 0o 0r 0r 0r 0r 0r 0r",
    "two_rows": "Xu 0r 0r 0r 0r 0r 0r 0r",
}
"""Per facet shape, the eight sites' `(count, basis)` as `CODES` spells them."""


def snv_shapes(tmp_path: Path) -> dict[str, Loaded]:
    plain = vcf(tmp_path / "plain.vcf", SNV_ROWS)
    facet_id = facet_of(plain).facet_id
    blocks = pl.LazyFrame(
        {"facet_id": [facet_id], "chrom": ["1"], "pos": [790], "end_pos": [810], "kind": ["ref"]},
        schema_overrides={"pos": pl.UInt32, "end_pos": pl.UInt32},
    )
    gvcf = Loaded(facets=plain.facets, calls=plain.calls, blocks=conform(blocks, BLOCKS))
    return {
        "weak_reference": with_columns(plain, callset_type="wgs", absence_means="weak_reference"),
        "reference": with_columns(plain, callset_type="wgs", absence_means="reference"),
        "unknown": with_columns(plain, absence_means="unknown"),
        "exome": with_columns(plain, callset_type="wes", absence_means="unknown"),
        "array": with_columns(plain, callset_type="array", absence_means="unknown"),
        "gvcf": with_columns(gvcf, absence_means="blocks"),
        "indel_only": with_columns(
            vcf(tmp_path / "indels.vcf", ["1\t700\t.\tA\tAT\t.\tPASS\t.\tGT\t0/0", "1\t900\t.\tC\tCT\t.\tPASS\t.\tGT\t0/1"]),
            callset_type="wgs", absence_means="weak_reference",
        ),
        "filtered_rows": with_columns(
            vcf(tmp_path / "filtered.vcf", ["1\t100\t.\tA\tG\t.\tLowQual\t.\tGT\t0/1", "1\t200\t.\tA\tG\t.\tRefCall\t.\tGT\t0/0"]),
            callset_type="wgs", absence_means="weak_reference",
        ),
        "two_rows": with_columns(
            vcf(tmp_path / "two.vcf", ["1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1", "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1/1"]),
            callset_type="wgs", absence_means="weak_reference",
        ),
    }


def test_every_snv_only_panel_reading_is_unchanged_by_rm405(tmp_path: Path) -> None:
    """RM405 takes nothing from an SNV panel. Nine facet shapes over the same eight `A` > `G` sites: a
    whole genome under each silence rule, a callset of unknown silence, an exome, an array, a gVCF with a
    `ref` block, an indel-only facet, rows that failed their filters, and two usable rows at one site.
    No site reads `panel_ref_mismatch`, and none of them loses a count."""
    got = {}
    for name, loaded in snv_shapes(tmp_path).items():
        read = read_site_genotypes(loaded, facet_of(loaded), SNV_PANEL)
        got[name] = list(zip(read["count"].to_list(), read["basis"].to_list(), strict=True))
    assert got == {name: [CODES[code] for code in codes.split()] for name, codes in SNV_READINGS.items()}
    assert not any(basis == SiteBasis.PANEL_REF_MISMATCH.value for sites in got.values() for _, basis in sites)


def test_a_snv_row_that_calls_the_panel_s_effect_allele_its_ref_is_read_by_its_bases(tmp_path: Path) -> None:
    """A panel whose reference allele is not the assembly's (Privé's, at 252 sites): the row `G` > `A` at an
    `A`/`G` site names the panel's two bases, so each genotype reads the copies of `G` it holds. An indel row
    whose REF is that same base twice over is still another reference."""
    for genotype, count in (("0/0", 2), ("0/1", 1), ("1/1", 0)):
        loaded = indel_genome(tmp_path / f"swapped{count}.vcf", f"1\t100\t.\tG\tA\t.\tPASS\t.\tGT\t{genotype}")
        assert read(loaded)[0] == (count, SiteBasis.OBSERVED.value)
    for code in ("N", "R"):  # one letter, and no base: the row does not say what its REF is
        unread = indel_genome(tmp_path / f"{code}.vcf", f"1\t100\t.\t{code}\tA\t.\tPASS\t.\tGT\t1/1")
        assert read(unread)[0] == (None, SiteBasis.PANEL_REF_MISMATCH.value)
    longer = indel_genome(tmp_path / "longer.vcf", "1\t100\t.\tGG\tG\t.\tPASS\t.\tGT\t1/1")
    assert read(longer)[0] == (None, SiteBasis.PANEL_REF_MISMATCH.value)
