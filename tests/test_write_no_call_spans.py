"""RM382: a whole genome's no-call spans written with `blocks=False` must never reload stronger than the
facet read them.

Two synthetic whole genomes over a small reference (22 autosomes of 100 kb, so `resolve_ref` and
`write_vcf(blocks=True)` read a real store): a gVCF (`absence_means = blocks`) and a Complete Genomics
vcfBeta (`absence_means = reference`, its no-call span a `<CGA_NOCALL>` record). Each holds one no-call
span on chromosome 1, past its last call. The rows are spread as RM4's `wgs` band asks (at least
`MIN_WGS_SITES` sites on every autosome), so a reload of the written calls reads its silence as a whole
genome's, which is what makes the dropped span read as weak reference. Expectations are read from the
first load through `reference_support`, the public reader.
"""

import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import NoCallSpansError, ReferenceStore, load, reference_support, resolve_ref, write_vcf
from just_vcf.callset import MIN_WGS_SITES
from just_vcf.loading import Loaded

AUTOSOMES = [str(n) for n in range(1, 23)]
LENGTH = 100_000
rng = random.Random(382)
SEQ = {chrom: "".join(rng.choice("ACGT") for _ in range(LENGTH)) for chrom in AUTOSOMES}
PER = MIN_WGS_SITES // len(AUTOSOMES) + 1
"""Calls per autosome, two bases apart from 1,001: the last one lands near 92 kb."""
FIRST, STEP = 1_001, 2
SPAN = (95_001, 95_500)
"""The no-call span, on chromosome 1 past its last call."""
INSIDE = ("1", 95_200)
GAP = ("1", 97_000)
"""Covered by no record in either file: outside the gVCF's blocks, the CGA genome's reference call."""

GVCF_HEADER = [
    "##fileformat=VCFv4.2",
    *[f"##contig=<ID={chrom},length={LENGTH}>" for chrom in AUTOSOMES],
    '##ALT=<ID=NON_REF,Description="Any other allele">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Block minimum depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC_SAMPLE",
]
CGA_HEADER = [
    "##fileformat=VCFv4.1",
    "##center=Complete Genomics",
    "##source=CGAPipeline_2.5.0.37",
    *[f"##contig=<ID={chrom},length={LENGTH}>" for chrom in AUTOSOMES],
    '##ALT=<ID=CGA_NOCALL,Description="No-called record">',
    '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Read Depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGS000000000-ASM",
]


def at(chrom: str, pos: int) -> str:
    return SEQ[chrom][pos - 1]


def calls_text(info: str) -> pl.DataFrame:
    """The calls as VCF columns: an SNV at each site, an insertion at every eighth (a whole genome carries
    both classes, so no content filter is inferred)."""
    rows = pl.concat(
        pl.DataFrame({"chrom": pl.repeat(chrom, PER, eager=True), "pos": pl.int_range(0, PER, eager=True) * STEP + FIRST}) for chrom in AUTOSOMES
    ).with_row_index()
    refs = [at(chrom, pos) for chrom, pos in zip(rows["chrom"], rows["pos"], strict=True)]
    rows = rows.with_columns(pl.Series("ref", refs))
    other = pl.col("ref").replace_strict({"A": "C", "C": "G", "G": "T", "T": "A"})
    return rows.select(
        "chrom",
        "pos",
        pl.lit(".").alias("id"),
        "ref",
        pl.when(pl.col("index") % 8 == 0).then(pl.col("ref") + "T").otherwise(other).alias("alt"),
        pl.lit("40").alias("qual"),
        pl.lit("PASS").alias("filter"),
        pl.lit(info).alias("info"),
        pl.lit("GT:GQ:DP").alias("format"),
        pl.lit("0/1:40:30").alias("sample"),
    )


def write_genome(path: Path, header: list[str], info: str, tail: list[str]) -> Path:
    """`header`, the calls, then `tail` (records on chromosome 1 past the calls, then on 2): the order a VCF
    needs, the calls being written per contig."""
    rows = calls_text(info)
    with path.open("w") as handle:
        handle.write("\n".join(header) + "\n")
        for chrom in AUTOSOMES:
            rows.filter(pl.col("chrom") == chrom).write_csv(handle, separator="\t", include_header=False)
            handle.write("".join(line + "\n" for line in tail if line.split("\t")[0] == chrom))
    return path


@pytest.fixture(scope="module")
def genomes(tmp_path_factory: pytest.TempPathFactory) -> tuple[ReferenceStore, dict[str, Path]]:
    root = tmp_path_factory.mktemp("rm382")
    fasta = root / "ref.fa"
    fasta.write_text("".join(f">{chrom}\n{seq}\n" for chrom, seq in SEQ.items()))
    store = ReferenceStore.open(root / "store")
    store.add_fasta(fasta)
    start, end = SPAN
    gvcf = write_genome(
        root / "genome.g.vcf",
        GVCF_HEADER,
        ".",
        [
            f"1\t{start}\t.\t{at('1', start)}\t<NON_REF>\t.\t.\tEND={end}\tGT:GQ:MIN_DP\t./.:.:.",
            f"2\t95001\t.\t{at('2', 95001)}\t<NON_REF>\t.\t.\tEND=99000\tGT:GQ:MIN_DP\t0/0:30:12",
        ],
    )
    cga = write_genome(
        root / "vcfBeta-GS000000000-ASM.vcf",
        CGA_HEADER,
        "NS=1;AN=2;AC=1",
        [f"1\t{start}\t.\t{at('1', start)}\t<CGA_NOCALL>\t.\t.\tEND={end};NS=1;AN=0\tGT\t./."],
    )
    return store, {"gvcf": gvcf, "cga": cga}


def support(loaded: Loaded, *sites: tuple[str, int]) -> list[str]:
    asked = pl.DataFrame({"chrom": [chrom for chrom, _ in sites], "pos": [pos for _, pos in sites]})
    found = reference_support(loaded, asked, variant_class="snv").collect()
    by_site = {(row["chrom"], row["pos"]): row["support"] for row in found.iter_rows(named=True)}
    return [by_site[site] for site in sites]


FIRST_LOAD = {"gvcf": ("blocks", ["block", "none"]), "cga": ("reference", ["block", "absence"])}


@pytest.mark.parametrize("kind", ["gvcf", "cga"])
def test_a_whole_genomes_no_call_span_never_reloads_as_weak_reference(tmp_path: Path, genomes, kind: str) -> None:
    """`blocks=False` is refused while the span would be left out; `drop_no_calls=True` leaves it out and its
    warning says what the reload then reads there; `blocks=True` writes it, and the reload finds it no call."""
    store, paths = genomes
    first = load(paths[kind])
    facet = first.facets.collect().row(0, named=True)
    means, answers = FIRST_LOAD[kind]
    assert (facet["callset_type"], facet["absence_means"]) == ("wgs", means), "the test needs a whole genome"
    assert support(first, INSIDE, GAP) == answers, "the span is a no call, so its positions say nothing of reference"

    with pytest.raises(NoCallSpansError) as refused:
        write_vcf(first, tmp_path / "out.vcf.gz")
    assert refused.value.count == 1
    assert not (tmp_path / "out.vcf.gz").exists()

    dropped = write_vcf(first, tmp_path / "dropped.vcf.gz", drop_no_calls=True)
    [said] = [w for w in dropped.warnings if "drop_no_calls=True" in w]
    assert said.startswith("1 no-call block(s)") and "weak reference" in said
    back = load(dropped.path)
    assert back.facets.collect().select("callset_type", "absence_means").row(0) == ("wgs", "weak_reference")
    assert support(back, INSIDE) == ["absence"], "what the warning says a load reads there"

    resolved = resolve_ref(first, store)
    kept = write_vcf(resolved, tmp_path / "kept.g.vcf.gz", blocks=True, reference=store)
    assert kept.blocks_written == first.blocks.select(pl.len()).collect().item()
    again = load(kept.path)
    assert again.facets.collect().select("callset_type", "absence_means").row(0) == ("wgs", "blocks")
    assert support(again, INSIDE) == ["block"], "the span reloads as the no call the caller wrote"


def test_a_whole_genome_gvcfs_positions_outside_every_block_never_reload_as_weak_reference(tmp_path: Path, genomes) -> None:
    """RM383: a gVCF's position outside every block is unknown, and a file written without blocks reloads it as a
    whole genome's silence. The gVCF cut to its reference blocks holds no no-call block, so only that gap is
    at stake: refused without blocks; `drop_no_calls=True` writes it, and its warning says what the reload
    reads at the gap, which the reload then reads."""
    _, paths = genomes
    whole = load(paths["gvcf"])
    first = whole.model_copy(update={"blocks": whole.blocks.filter(pl.col("kind") == "ref")})
    facet = first.facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"]) == ("wgs", "blocks"), "the test needs a whole-genome gVCF"
    assert first.blocks.filter(pl.col("kind") == "no_call").select(pl.len()).collect().item() == 0
    assert support(first, GAP, INSIDE) == ["none", "none"], "outside every block, the gVCF says nothing"

    with pytest.raises(NoCallSpansError) as refused:
        write_vcf(first, tmp_path / "out.vcf.gz")
    assert (refused.value.count, refused.value.outside_blocks) == (0, True)
    assert not (tmp_path / "out.vcf.gz").exists()

    dropped = write_vcf(first, tmp_path / "dropped.vcf.gz", drop_no_calls=True)
    [said] = [w for w in dropped.warnings if "drop_no_calls=True" in w]
    assert "outside every block" in said and "weak reference" in said
    back = load(dropped.path)
    assert back.facets.collect().select("callset_type", "absence_means").row(0) == ("wgs", "weak_reference")
    assert support(back, GAP, INSIDE) == ["absence", "absence"], "what the warning says a load reads there"
