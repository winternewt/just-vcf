"""PLINK's contig codes 23 to 26 belong to the formats that use them (RM357, S13).

PLINK numbers X, Y, the X pseudo-autosomal region and the mitochondrion 23, 24, 25 and 26, and its text tables
and the array exports write them so. A VCF, a BAM or a coverage file names its contigs in its own header: a
genome with more than 22 numbered autosomes (every non-human one) has a contig 23 of its own, which must stay
`23`, never become `X`. Such a file is no human genome, and its load says so in a warning.
"""

from pathlib import Path

import polars as pl
import pytest

from just_vcf import ContigNames, load, write_vcf, write_vcf_zarr
from just_vcf.coverage import alignment_coverage, read_coverage
from just_vcf.karyotype import sex_chromosome_evidence
from just_vcf.schema import CONTIG_ALIASES, PLINK_CONTIG_CODES, canonical_chrom, canonical_chrom_expr, contig_map, numbered_past_autosomes

CODES = {"23": "X", "24": "Y", "25": "XY", "26": "MT"}

# A synthetic genome of 38 numbered autosomes and an X (a dog's count), each 1 Mb: no human assembly's lengths.
NON_HUMAN = [*(str(n) for n in range(1, 39)), "X"]


def non_human_vcf(path: Path, records: list[str], contigs: list[str] = NON_HUMAN) -> Path:
    meta = [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={name},length=1000000>" for name in contigs),
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    ]
    columns = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    path.write_text("\n".join([*meta, columns, *records]) + "\n")
    return path


# One call per contig around the codes, X included, and a breakend on 22 whose mate is on 23.
SITES = [("22", 100), ("23", 200), ("24", 300), ("25", 400), ("26", 500), ("38", 600), ("X", 700)]
RECORDS = [f"{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1" for chrom, pos in SITES]
RECORDS.insert(1, "22\t150\tbnd1\tA\tA]23:250]\t50\tPASS\tSVTYPE=BND\tGT\t0/1")


def test_the_codes_are_their_own_table() -> None:
    assert PLINK_CONTIG_CODES == CODES
    assert not set(PLINK_CONTIG_CODES) & set(CONTIG_ALIASES), "no spelling table maps a code"
    for code, name in CODES.items():
        assert canonical_chrom(code) == code
        assert canonical_chrom(code, plink_codes=True) == name
    # Every spelling reads alike either way: the codes add, they change nothing else.
    for name, canonical in CONTIG_ALIASES.items():
        assert canonical_chrom(name, plink_codes=True) == canonical_chrom(name) == canonical


@pytest.mark.parametrize("plink_codes", [False, True])
def test_the_expression_and_the_map_follow_the_scalar(plink_codes: bool) -> None:
    names = [*CONTIG_ALIASES, *CODES, "27", "chr23", "chrUn_KI270302v1", "", None]
    got = pl.LazyFrame({"chrom": names}).select(canonical_chrom_expr("chrom", plink_codes=plink_codes)).collect(engine="streaming")["chrom"]
    assert got.to_list() == [None if n is None else canonical_chrom(n, plink_codes=plink_codes) for n in names]
    seen = [n for n in names if n is not None]
    assert contig_map(seen, plink_codes=plink_codes) == [
        {"source": n, "chrom": canonical_chrom(n, plink_codes=plink_codes)} for n in sorted(set(seen))
    ]


def test_numbered_past_autosomes_reads_canonical_names() -> None:
    names = ["1", "22", "X", "MT", "XY", "chr23", "023", "chr023", "23", "38", "100", "chrUn_KI270302v1", "NKLS02000880.1", "chr", "chrchr23"]
    assert numbered_past_autosomes(names) == ["23", "chr23", "38", "100"]
    assert numbered_past_autosomes([]) == []


def test_a_vcf_keeps_its_contigs_past_22(tmp_path: Path) -> None:
    """Fails on the unfixed code: 23 to 26 came back as X, Y, XY and MT, beside the file's own X."""
    loaded = load(non_human_vcf(tmp_path / "nonhuman.vcf", RECORDS))
    calls = loaded.calls.collect()
    snvs = calls.filter(pl.col("sv_type").is_null())
    assert sorted(zip(snvs["chrom"], snvs["pos"])) == sorted(SITES), "every call on the contig the file names"
    facet = loaded.facets.collect().row(0, named=True)
    seen = {chrom for chrom, _ in SITES}
    assert facet["contig_map"] == [{"source": c, "chrom": c} for c in sorted(seen)]
    # One warning, by the rule, over the header's contigs and the rows': 23 to 38 declared, counted, the first eight named.
    past = [w for w in loaded.warnings if "numbered past 22" in w]
    assert len(past) == 1, loaded.warnings
    assert "16 contig(s) numbered past 22 (23, 24, 25, 26, 27, 28, 29, 30, ...)" in past[0]
    # Nothing reads it as a human genome: no build from the lengths, and no karyotype without one.
    assert facet["assembly_label"] is None
    # Seven calls say nothing of a whole genome: no callset type, so an absent position is unknown.
    assert (facet["callset_type"], facet["absence_means"]) == (None, "unknown")
    (evidence,) = sex_chromosome_evidence(loaded)
    assert not evidence
    assert evidence.reason == "no_build"


def test_a_dense_genome_past_22_gets_no_inferred_callset_type(tmp_path: Path) -> None:
    """Rows enough for the inference to type them (a `panel` on the code before, by the human rules' counts): a
    file numbered past 22 gets no inferred type, and so no reading of absence. A type the header states stands."""
    rows = [f"{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30" for c in NON_HUMAN for p in range(1000, 1_000_000, 9000)]
    loaded = load(non_human_vcf(tmp_path / "dense.vcf", rows))
    facet = loaded.facets.collect().row(0, named=True)
    assert loaded.calls.select(pl.len()).collect().item() == len(rows)
    assert (facet["callset_type"], facet["absence_means"]) == (None, "unknown")
    # The control: the same rows on 22 numbered contigs and X are typed, so the withholding is the contigs' doing.
    names = [*(str(n) for n in range(1, 23)), "X"]
    human = [r for r in rows if r.split("\t", 1)[0] in names]
    typed = load(non_human_vcf(tmp_path / "dense22.vcf", human, names)).facets.collect().row(0, named=True)
    assert typed["callset_type"] is not None


def test_a_vcf_zarr_store_past_22_is_read_as_a_vcf_is(tmp_path: Path) -> None:
    """A VCF Zarr store (RM359) is loaded by the VCF's rules: its contigs past 22 keep their names, warn once, and
    leave the callset type uninferred. Written from the dense non-human VCF above, with the 22-contig store as the
    control that the inference does type."""
    rows = [f"{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30" for c in NON_HUMAN for p in range(1000, 1_000_000, 9000)]
    store = write_vcf_zarr(load(non_human_vcf(tmp_path / "dense.vcf", rows)), tmp_path / "dense.vcz").path
    loaded = load(store)
    facet = loaded.facets.collect().row(0, named=True)
    assert facet["format_id"] == "vcf_zarr"
    assert {entry["chrom"] for entry in facet["contig_map"]} == set(NON_HUMAN)
    past = [w for w in loaded.warnings if "numbered past 22" in w]
    assert len(past) == 1 and past[0].startswith("16 contig(s) numbered past 22 (23, 24, 25, 26,"), loaded.warnings
    assert (facet["callset_type"], facet["absence_means"]) == (None, "unknown")
    names = [*(str(n) for n in range(1, 23)), "X"]
    human = [r for r in rows if r.split("\t", 1)[0] in names]
    control = load(write_vcf_zarr(load(non_human_vcf(tmp_path / "dense22.vcf", human, names)), tmp_path / "dense22.vcz").path)
    assert not [w for w in control.warnings if "numbered past 22" in w]
    assert control.facets.collect().row(0, named=True)["callset_type"] is not None


def test_a_chr_named_genome_past_22_is_warned_of_too(tmp_path: Path) -> None:
    """A dog's VCF says `chr1` to `chr38`: the table strips `chr` from the human names only, so `chr23` stays as
    written, and the load warns as for a bare `23`."""
    path = tmp_path / "dog.vcf"
    meta = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    meta += [f"##contig=<ID=chr{name},length=1000000>" for name in NON_HUMAN]
    rows = [f"chr{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1" for c, p in SITES]
    path.write_text("\n".join([*meta, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1", *rows]) + "\n")
    loaded = load(path)
    calls = loaded.calls.collect()
    assert sorted(zip(calls["chrom"], calls["pos"])) == sorted((canonical_chrom(f"chr{c}"), p) for c, p in SITES)
    assert {"22", "chr23", "chr38", "X"} <= set(calls["chrom"])
    past = [w for w in loaded.warnings if "numbered past 22" in w]
    assert len(past) == 1 and past[0].startswith("16 contig(s) numbered past 22 (chr23, chr24,"), loaded.warnings


def test_a_breakend_mate_on_23_stays_on_23_through_a_write(tmp_path: Path) -> None:
    loaded = load(non_human_vcf(tmp_path / "nonhuman.vcf", RECORDS))
    # `chr` prefixes the human names only (chr22, chrX); a contig past 22 is written as stored.
    chr_names = {"22": "chr22", "X": "chrX"}
    for names in (ContigNames.STORED, ContigNames.SOURCE, ContigNames.CHR):
        out = tmp_path / f"out-{names.value}.vcf"
        write_vcf(loaded, out, contig_names=names, compress=False)
        body = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]
        written = {(c, p) if names is not ContigNames.CHR else (chr_names.get(c, c), p) for c, p in SITES}
        assert {(f[0], int(f[1])) for f in body if f[4] == "G"} == written, names
        assert [f[4] for f in body if f[2] == "bnd1"] == ["A]23:250]"], names
        again = load(out).calls.collect()
        assert sorted(zip(again["chrom"], again["pos"])) == sorted(zip(loaded.calls.collect()["chrom"], loaded.calls.collect()["pos"])), names


def test_a_human_vcf_is_unaffected(tmp_path: Path) -> None:
    path = tmp_path / "human.vcf"
    meta = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    meta += [f"##contig=<ID={c}>" for c in ("chr1", "chr22", "chrX", "chrY", "chrM")]
    rows = [f"{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1" for c, p in (("chr1", 10), ("chr22", 20), ("chrX", 30), ("chrY", 40), ("chrM", 50))]
    path.write_text("\n".join([*meta, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1", *rows]) + "\n")
    loaded = load(path)
    assert loaded.calls.collect()["chrom"].to_list() == ["1", "22", "X", "Y", "MT"]
    assert not [w for w in loaded.warnings if "numbered past 22" in w]


PLINK_HEAD = (
    "# This data file generated by PLINK at: Mon Mar 16 03:53:37 2015\n"
    "#\n"
    "# Below is a text version of your data.  Fields are TAB-separated.\n"
    "# For further information (e.g. which reference build was used), consult the\n"
    "# original source of your data.\n"
    "#\n"
    "# rsid\tchromosome\tposition\tgenotype\n"
)


def test_a_plink_recode_23_table_still_reads_the_codes(tmp_path: Path) -> None:
    """The control: PLINK's own `--recode 23` table writes X as 23, and keeps being read so."""
    body = "rs1\t1\t100\tAG\nrs2\t23\t200\tAA\nrs3\t24\t300\tC\nrs4\t25\t400\tAG\nrs5\t26\t500\tT\n"
    path = tmp_path / "plink.txt"
    path.write_text(PLINK_HEAD + body)
    loaded = load(path)
    facet = loaded.facets.collect().row(0, named=True)
    assert facet["format_id"] == "plink_23"
    assert dict(zip(loaded.calls.collect()["ids"].list.first(), loaded.calls.collect()["chrom"])) == {
        "rs1": "1", "rs2": "X", "rs3": "Y", "rs4": "XY", "rs5": "MT"
    }  # fmt: skip
    assert facet["contig_map"] == [{"source": "1", "chrom": "1"}, *({"source": c, "chrom": n} for c, n in CODES.items())]
    assert not [w for w in loaded.warnings if "numbered past 22" in w]


def test_an_ancestrydna_export_still_reads_the_codes(tmp_path: Path) -> None:
    head = "#AncestryDNA raw data download\n#array version: V2.0\n#converter version: V1.0\nrsid\tchromosome\tposition\tallele1\tallele2\n"
    body = "rs1\t1\t100\tA\tG\nrs2\t23\t200\tA\tA\nrs3\t24\t300\tC\tC\nrs4\t25\t400\tA\tG\nrs5\t26\t500\tT\tT\n"
    path = tmp_path / "ancestry.txt"
    path.write_text(head + body)
    loaded = load(path)
    assert loaded.facets.collect()["format_id"].to_list() == ["ancestrydna"]
    assert sorted(loaded.calls.collect()["chrom"].to_list()) == sorted(["1", "X", "Y", "XY", "MT"])


def test_a_coverage_file_keeps_its_contigs_past_22(tmp_path: Path) -> None:
    lines = ["chrom\tlength\tbases\tmean\tmin\tmax", *(f"{c}\t1000\t30000\t30.00\t0\t90" for c in ("22", "23", "26", "X"))]
    lines.append("total\t4000\t120000\t30.00\t0\t90")
    path = tmp_path / "s.mosdepth.summary.txt"
    path.write_text("\n".join(lines) + "\n")
    coverage = read_coverage(path)
    assert coverage.intervals.collect()["chrom"].to_list() == ["22", "X", "23", "26"]
    assert [entry["chrom"] for entry in coverage.facet.contig_lengths] == ["22", "23", "26", "X"]
    assert any("2 contig(s) numbered past 22 (23, 26)" in w for w in coverage.facet.warnings), coverage.facet.warnings


def test_a_bam_keeps_its_contigs_past_22(tmp_path: Path) -> None:
    pysam = pytest.importorskip("pysam")
    contigs = [("22", 100), ("23", 100), ("X", 100)]
    path = tmp_path / "a.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": length} for n, length in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as handle:
        for i, (ref, start) in enumerate([(0, 10), (1, 20), (2, 30)]):
            record = pysam.AlignedSegment()
            record.query_name, record.flag, record.reference_id, record.reference_start = f"r{i}", 0, ref, start
            record.mapping_quality, record.cigarstring = 60, "10M"
            record.query_sequence = "A" * 10
            record.query_qualities = pysam.qualitystring_to_array("I" * 10)
            handle.write(record)
    pysam.index(str(path))
    coverage = alignment_coverage(path, window=50)
    assert set(coverage.intervals.collect()["chrom"].to_list()) == {"22", "23", "X"}
    assert any("1 contig(s) numbered past 22 (23)" in w for w in coverage.facet.warnings), coverage.facet.warnings
