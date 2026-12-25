"""PLINK's contig codes 23 to 26 belong to the formats that use them (RM357, S13).

PLINK numbers X, Y, the X pseudo-autosomal region and the mitochondrion 23, 24, 25 and 26, and its text tables
and the array exports write them so. A VCF, a BAM or a coverage file names its contigs in its own header: a
genome with more than 22 numbered autosomes (every non-human one) has a contig 23 of its own, which must stay
`23`, never become `X`. Such a file is no human genome, and its load says so in a warning.
"""

import json
from pathlib import Path

import polars as pl
import pytest

from just_vcf.assembly import HUMAN_LONGEST, codes_longer_than_human
from just_vcf import ContigNames, ReferenceStore, load, resolve_ref, write_vcf, write_vcf_zarr
from just_vcf.coverage import alignment_coverage, read_coverage
from just_vcf.karyotype import sex_chromosome_evidence
from just_vcf.loading import Loaded
from just_vcf.query import query
from test_reference import SEQ, array_text, base, write_fasta
from just_vcf.schema import CONTIG_ALIASES, PLINK_CHR_CODES, PLINK_CONTIG_CODES, canonical_chrom, canonical_chrom_expr, contig_map, header_chrom, numbered_past_autosomes, reads_plink_codes
from pgen_files import HET, Variant, write_fileset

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
    assert PLINK_CHR_CODES == {f"chr{code}": name for code, name in CODES.items()}
    assert not (set(PLINK_CONTIG_CODES) | set(PLINK_CHR_CODES)) & set(CONTIG_ALIASES), "no spelling table maps a code"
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


def test_an_array_written_with_source_names_keeps_its_contigs(tmp_path: Path) -> None:
    """Fails on the unfixed code: `source` wrote the export's `23` and `25` as CHROM and `##contig`, and the reload,
    reading a VCF's `23` as a genome's 23rd contig, came back on 23 and 25 with the past-22 warning. The codes are
    written by name, with a warning that the spelling is not kept, and the round trip holds the contigs."""
    store = ReferenceStore.open(tmp_path / "grch37")
    store.add_fasta(write_fasta(tmp_path / "grch37.fa", SEQ), assembly_label="GRCh37")
    rows = [("rs1", "1", 10, base("1", 10) * 2), ("rs2", "23", 5, base("X", 5)), ("rs3", "25", 6, base("X", 6) * 2)]
    path = tmp_path / "genome.txt"
    path.write_text(array_text(rows))
    loaded = resolve_ref(load(path), store)
    assert {e["source"]: e["chrom"] for e in loaded.facets.collect().row(0, named=True)["contig_map"]} == {"1": "1", "23": "X", "25": "XY"}
    out = tmp_path / "out.vcf"
    written = write_vcf(loaded, out, contig_names=ContigNames.SOURCE, compress=False)
    assert written.rows_written == len(rows)
    lines = out.read_text().splitlines()
    assert {line.split("\t", 1)[0] for line in lines if not line.startswith("#")} == {"1", "X", "XY"}
    assert sorted(line for line in lines if line.startswith("##contig=")) == ["##contig=<ID=1>", "##contig=<ID=X>", "##contig=<ID=XY>"]
    (coded,) = [w for w in written.warnings if "PLINK's codes written by name" in w]
    assert "23→X" in coded and "25→XY" in coded
    again = load(out)
    assert sorted(zip(again.calls.collect()["chrom"], again.calls.collect()["pos"])) == sorted(zip(loaded.calls.collect()["chrom"], loaded.calls.collect()["pos"]))
    assert not [w for w in again.warnings if "numbered past 22" in w], again.warnings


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


# RM364: a VCF PLINK wrote. PLINK 1.9's `--recode vcf` names X, Y, XY and MT 23 to 26 by default (`--output-chr 26`)
# and writes `##source=PLINKv1.9` and never a `##chrSet` line; PLINK 2's `--export vcf` writes `##source=PLINKv2.0`,
# the names by default and the codes under `--output-chr 26`, and a `##chrSet` line for any chromosome set but the
# human default (plink-ng: 1.9 `plink_data.c`, 2.0 `plink2_data.cc` `AppendVcfHeaderStart`, `AppendChrsetLine`).
HUMAN_CODED = [*(str(n) for n in range(1, 23)), "23", "24", "25", "26"]
PLINK_CODED = {**{str(n): str(n) for n in range(1, 23)}, **CODES}


def plink_vcf(
    path: Path, source: str | None, contigs: list[str] = HUMAN_CODED, chr_set: str | None = None, dense: bool = False, long_26: bool = False
) -> Path:
    """A VCF in the shape PLINK writes it: `##contig` lines with the last position plus one as the length, GT only
    (with DP added where `dense`, so the callset inference has read evidence to type the rows by). Contig 26's sites
    stay within a human mitochondrion's 16,569 bases unless `long_26` (a non-human autosome 26)."""
    step = 9000 if dense else 1_000_000
    short = {"26", "chr26"} if not long_26 else set()
    sites = {name: list(range(1000, 16_000, 500)) if name in short else list(range(1000, 1_000_000, step)) for name in contigs}
    meta = ["##fileformat=VCFv4.2", "##fileDate=20261225"]
    meta += [f"##source={source}"] if source is not None else []
    meta += [f"##chrSet={chr_set}"] if chr_set is not None else []
    meta += [f"##contig=<ID={name},length={sites[name][-1] + 1}>" for name in contigs]
    meta.append('##INFO=<ID=PR,Number=0,Type=Flag,Description="Provisional reference allele, may not be based on real reference genome">')
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if dense:
        meta.append('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">')
    form, value = ("GT:DP", "0/1:30") if dense else ("GT", "0/1")
    rows = [f"{name}\t{pos}\trs{index}{pos}\tA\tG\t.\t.\tPR\t{form}\t{value}" for index, name in enumerate(contigs) for pos in sites[name]]
    columns = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    path.write_text("\n".join([*meta, columns, *rows]) + "\n")
    return path


def _chroms(loaded) -> list[str]:
    return sorted(set(loaded.calls.collect()["chrom"].to_list()), key=lambda c: (len(c), c))


@pytest.mark.parametrize("source", ["PLINKv1.9", "PLINKv2.0"])
def test_a_human_vcf_plink_wrote_reads_its_codes(tmp_path: Path, source: str) -> None:
    """Fails on the unfixed code: the codes stayed 23 to 26, the load warned of contigs past 22, and the callset type
    was withheld for them. A human VCF PLINK wrote, with no `##chrSet`, reads 23 to 26 as X, Y, XY and MT."""
    loaded = load(plink_vcf(tmp_path / "plink.vcf", source, dense=True))
    facet = loaded.facets.collect().row(0, named=True)
    assert set(loaded.calls.collect()["chrom"]) == set(PLINK_CODED.values())
    assert facet["contig_map"] == [{"source": s, "chrom": c} for s, c in sorted(PLINK_CODED.items())]
    assert not [w for w in loaded.warnings if "numbered past 22" in w], loaded.warnings
    assert [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w], loaded.warnings
    # Dense rows on 22 autosomes are typed by the inference, as any human VCF's are: nothing withholds it now.
    assert facet["callset_type"] is not None
    # The header keeps its contigs as written; the facet reads them as its rows are read.
    assert [contig["name"] for contig in facet["header_contigs"]] == HUMAN_CODED


@pytest.mark.parametrize("names", [ContigNames.STORED, ContigNames.SOURCE, ContigNames.CHR])
def test_a_plink_vcf_round_trips_on_its_named_contigs(tmp_path: Path, names: ContigNames) -> None:
    """A PLINK VCF's `##contig=<ID=23>` is the X its rows are on: one `##contig` line for it, never a second beside
    it, under every naming; and the written file reloads on the same contigs. Under `source` the codes are written
    by name, with a warning: just-vcf's own `##source` is no PLINK's, so a written `23` would reload as contig 23."""
    loaded = load(plink_vcf(tmp_path / "plink.vcf", "PLINKv1.9"))
    out = tmp_path / f"out-{names.value}.vcf"
    written = write_vcf(loaded, out, contig_names=names, compress=False)
    declared = [line.split("ID=", 1)[1].split(",")[0].rstrip(">") for line in out.read_text().splitlines() if line.startswith("##contig=")]
    assert len(declared) == len(set(declared)) == len(HUMAN_CODED), declared
    assert not set(declared) & set(CODES), declared
    coded = [w for w in written.warnings if "PLINK's codes written by name" in w]
    assert (len(coded) == 1) is (names is ContigNames.SOURCE), written.warnings
    again = load(out)
    assert _chroms(again) == _chroms(loaded)
    assert not [w for w in again.warnings if "numbered past 22" in w], again.warnings


def test_a_plink_2_vcf_with_named_contigs_gets_no_codes_warning(tmp_path: Path) -> None:
    """PLINK 2's default (`--output-chr MT`) writes X, Y and MT by name: nothing is read as a code, and neither the
    codes warning nor the past-22 one is said."""
    loaded = load(plink_vcf(tmp_path / "named.vcf", "PLINKv2.0", contigs=[*(str(n) for n in range(1, 23)), "X", "Y", "MT"]))
    assert {"X", "Y", "MT"} <= set(loaded.calls.collect()["chrom"])
    assert not [w for w in loaded.warnings if "PLINK's codes" in w or "numbered past 22" in w], loaded.warnings


CHR26 = [*(f"chr{n}" for n in range(1, 23)), "chr23", "chr24", "chr25", "chr26"]
"""`--output-chr chr26`'s names: "'chr' followed by a numeric code" (cog-genomics.org/plink/2.0/data)."""


@pytest.mark.parametrize("source", ["PLINKv1.9", "PLINKv2.0"])
def test_plink_chr26_codes_read_as_the_bare_codes(tmp_path: Path, source: str) -> None:
    """Fails on the unfixed code, where `chr23` to `chr26` stayed as named with the past-22 warning (RM368 item 1).
    `--output-chr chr26` writes PLINK's codes with the prefix; they read under the same rule as the bare codes: X, Y,
    XY and MT, with the codes warning, and the map shows the codes read."""
    loaded = load(plink_vcf(tmp_path / "chr26.vcf", source, contigs=CHR26))
    assert set(loaded.calls.collect()["chrom"]) == set(PLINK_CODED.values())
    facet = loaded.facets.collect().row(0, named=True)
    assert {entry["source"]: entry["chrom"] for entry in facet["contig_map"]}["chr23"] == "X"
    assert reads_plink_codes(facet["contig_map"])
    assert not [w for w in loaded.warnings if "numbered past 22" in w], loaded.warnings
    assert [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w], loaded.warnings
    # Under `source` the coded names are written by name, as the bare codes are, so the file reloads on X; by the
    # file's own prefixed name (RM376 item 2: `chrX` beside `chr1`, not `X`), and `XY`, which has no such name.
    out = tmp_path / "out.vcf"
    written = write_vcf(loaded, out, contig_names=ContigNames.SOURCE, compress=False)
    assert [w for w in written.warnings if "chr23→chrX" in w and "chr25→XY" in w and "chr26→chrM" in w], written.warnings
    chroms = {line.split("\t", 1)[0] for line in out.read_text().splitlines() if not line.startswith("#")}
    assert chroms == {*(f"chr{n}" for n in range(1, 23)), "chrX", "chrY", "chrM", "XY"}
    assert _chroms(load(out)) == _chroms(loaded)


def test_chr26_names_a_vcf_plink_did_not_write_stay(tmp_path: Path) -> None:
    """The control: without PLINK's `##source`, `chr23` is a genome's 23rd contig, as `23` is."""
    loaded = load(plink_vcf(tmp_path / "other.vcf", None, contigs=CHR26))
    assert {"chr23", "chr24", "chr25", "chr26"} <= set(loaded.calls.collect()["chrom"])
    assert [w for w in loaded.warnings if "numbered past 22" in w]


def test_a_vcf_zarr_store_plink_wrote_reads_its_chr26_codes(tmp_path: Path) -> None:
    store = write_vcf_zarr(load(plink_vcf(tmp_path / "other.vcf", None, contigs=CHR26)), tmp_path / "s.vcz").path
    attrs_path = store / ".zattrs"
    attrs = json.loads(attrs_path.read_text())
    attrs["vcf_meta_information"].append(["source", "PLINKv2.0"])
    attrs_path.write_text(json.dumps(attrs))
    assert set(load(store).calls.collect()["chrom"]) == set(PLINK_CODED.values())


def test_a_pvar_reads_its_chr26_codes_unless_a_chr_set_says_otherwise(tmp_path: Path) -> None:
    variants = [Variant(chrom, 10 * (i + 1), f"rs{i}", "A", "G", [HET]) for i, chrom in enumerate(["chr1", "chr23", "chr24", "chr25", "chr26"])]
    human = load(write_fileset(tmp_path, "human", variants, ["S"]))
    assert sorted(human.calls.collect()["chrom"].to_list()) == sorted(["1", "X", "Y", "XY", "MT"])
    assert reads_plink_codes(human.facets.collect()["contig_map"][0].to_list())
    cattle = load(write_fileset(tmp_path, "cattle", variants, ["S"], meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",)))
    assert {"chr23", "chr24", "chr25", "chr26"} <= set(cattle.calls.collect()["chrom"].to_list())


def test_a_plink_vcf_with_a_chromosome_set_keeps_its_codes(tmp_path: Path) -> None:
    """The control: PLINK 2 writes `##chrSet` for any set but the human default, where a code is a contig of its own."""
    loaded = load(plink_vcf(tmp_path / "chrset.vcf", "PLINKv2.0", chr_set="<ID=1,autosomePairCt=26,X,Y>"))
    assert set(CODES) <= set(loaded.calls.collect()["chrom"])
    assert [w for w in loaded.warnings if "numbered past 22" in w]
    assert not [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w]


@pytest.mark.parametrize("source", [None, "freeBayes v1.3.6", "PLINK-like converter"])
def test_a_vcf_plink_did_not_write_keeps_23(tmp_path: Path, source: str | None) -> None:
    """The control: a `##source` that is not PLINK's (or none) leaves 23 to 26 as named, with the past-22 warning."""
    loaded = load(plink_vcf(tmp_path / "other.vcf", source))
    assert set(CODES) <= set(loaded.calls.collect()["chrom"])
    assert [w for w in loaded.warnings if "numbered past 22" in w]


def test_a_non_human_plink_1_9_vcf_keeps_its_contigs(tmp_path: Path) -> None:
    """PLINK 1.9 writes no `##chrSet`, even under `--dog`: its dog VCF numbers 38 autosomes and X as 39. A contig past
    26 says the set is not human's, so 23 to 26 stay autosomes. The rule holds over the rows too: a part whose rows
    name a contig past 26 the header did not declare keeps them."""
    dog = [*(str(n) for n in range(1, 39)), "39"]
    loaded = load(plink_vcf(tmp_path / "dog.vcf", "PLINKv1.9", contigs=dog))
    assert set(CODES) <= set(loaded.calls.collect()["chrom"])
    assert not [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w]
    path = plink_vcf(tmp_path / "undeclared.vcf", "PLINKv1.9")
    path.write_text(path.read_text() + "27\t5000\trs27\tA\tG\t.\t.\tPR\tGT\t0/1\n")
    loaded = load(path)
    assert set(CODES) <= set(loaded.calls.collect()["chrom"])


def test_a_non_human_plink_1_9_vcf_cut_to_26_is_told_by_its_lengths(tmp_path: Path) -> None:
    """Fails on the unfixed code, which read this file's 23 to 26 as X, Y, XY and MT (RM368 item 2). A dog's or cow's
    VCF that PLINK 1.9 wrote, cut to contigs 1 to 26, has no `##chrSet` and no contig past 26, but its 26 is an
    autosome of a megabase where a human mitochondrion is 16,571 bases at most: its stated length says the set is not
    human's, and every contig stays as named, with a warning saying why."""
    loaded = load(plink_vcf(tmp_path / "cut.vcf", "PLINKv1.9", dense=True, long_26=True))
    assert set(CODES) <= set(loaded.calls.collect()["chrom"])
    assert [w for w in loaded.warnings if "PLINK's codes not read: contig(s) 26 longer" in w], loaded.warnings
    assert [w for w in loaded.warnings if "numbered past 22" in w]
    assert not [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w]
    # The control is the human file of the same shape (contig 26 within the mitochondrion), read with the codes by
    # `test_a_human_vcf_plink_wrote_reads_its_codes`; and the limit: cut to 1 to 25, nothing the file carries tells
    # a dog's 23 to 25 (each within X's or Y's length) from a human X, Y and XY, so they are read as codes.
    loaded = load(plink_vcf(tmp_path / "cut25.vcf", "PLINKv1.9", contigs=HUMAN_CODED[:-1]))
    assert {"X", "Y", "XY"} <= set(loaded.calls.collect()["chrom"])


def test_codes_longer_than_human_is_an_upper_bound() -> None:
    """Only a coded contig longer than any human contig it numbers says the set is not human's (XY on X's
    coordinates), with PLINK's one base of last-position-plus-one; shorter says nothing, and other names are not codes."""
    assert HUMAN_LONGEST == {"X": 156_040_895, "Y": 62_460_029, "MT": 16_571}
    spans = {"26": 16_572, "chr26": 16_573, "25": 156_040_896, "chr23": 156_040_897, "24": 62_460_031, "23": 1_000, "1": 10**9, "MT": 10**6}
    assert codes_longer_than_human(spans) == ["24", "chr23", "chr26"]
    # PLINK 1.9's length for an unsorted map's contig is no length.
    assert codes_longer_than_human({"26": 2_147_483_645}) == []


def test_a_headerless_bim_of_another_species_keeps_its_codes(tmp_path: Path) -> None:
    """Fails on the unfixed code, which read a headerless `.pvar`'s 23 to 26 as human whatever else it held. PLINK 1.9's
    `.bim` for a dog numbers X 39 and writes no header: a contig past 26 says the set is not human's (RM368 item 2).
    Cut to 26, its 26's highest position, past a human mitochondrion, says so too. The control: a human fileset of the
    same shape, its 26 within 16,569 bases, reads the codes."""
    def fileset(name: str, chroms: list[str], end_26: int) -> Path:
        variants = [Variant(chrom, end_26 if chrom == "26" else 1000 * (i + 1), f"rs{i}", "A", "G", [HET]) for i, chrom in enumerate(chroms)]
        return write_fileset(tmp_path, name, variants, ["S"], pvar_columns=())

    dog = load(fileset("dog", [*(str(n) for n in range(1, 39)), "39"], 5_000))
    assert set(CODES) <= set(dog.calls.collect()["chrom"].to_list())
    assert [w for w in dog.warnings if "numbered past 22" in w], dog.warnings
    cut = load(fileset("cut", [str(n) for n in range(1, 27)], 5_000_000))
    assert set(CODES) <= set(cut.calls.collect()["chrom"].to_list())
    assert [w for w in cut.warnings if "PLINK's codes not read: contig(s) 26 longer" in w], cut.warnings
    human = load(fileset("human", [str(n) for n in range(1, 27)], 16_000))
    assert set(CODES.values()) <= set(human.calls.collect()["chrom"].to_list())


def _old_stated(entry: dict, mapping: list[dict]) -> str:
    """How `resolve_ref` read a header contig's stated length before RM364: by the map, else without the codes."""
    return {e["source"]: e["chrom"] for e in mapping}.get(entry["name"], canonical_chrom(entry["name"]))


def test_resolve_ref_reads_stated_lengths_as_before_on_every_plink_facet(tmp_path: Path) -> None:
    """RM368 item 4: `RESOLVE_VERSION` stays, because `resolve_ref`'s reading of the stated lengths through
    `header_chrom` (RM364) names every contig it checks, one with rows, as the old reading did, on every facet the
    loaders make of a PLINK file. The two differ only for a coded `##contig` with no row of its name beside rows on its
    contig under another name, which no PLINK file writes: shown last, so a reader sees what the version would cover."""
    vcf_variants = [Variant(chrom, 10 * (i + 1), f"rs{i}", "A", "G", [HET]) for i, chrom in enumerate(["1", "23", "24", "26"])]
    facets = [
        load(plink_vcf(tmp_path / "codes.vcf", "PLINKv1.9")),
        load(plink_vcf(tmp_path / "chr26.vcf", "PLINKv2.0", contigs=CHR26)),
        load(plink_vcf(tmp_path / "named.vcf", "PLINKv2.0", contigs=[*(str(n) for n in range(1, 23)), "X", "Y", "MT"])),
        load(write_fileset(tmp_path, "fileset", vcf_variants, ["S"], meta=tuple(f"##contig=<ID={c},length=1000>" for c in ["1", "23", "24", "25", "26"]))),
    ]
    checked = 0
    for loaded in facets:
        facet = loaded.facets.collect().row(0, named=True)
        with_rows = set(loaded.calls.collect()["chrom"])
        for entry in facet["header_contigs"] or []:
            if header_chrom(entry["name"], facet["contig_map"]) in with_rows or _old_stated(entry, facet["contig_map"]) in with_rows:
                assert header_chrom(entry["name"], facet["contig_map"]) == _old_stated(entry, facet["contig_map"]), entry
                checked += 1
    assert checked > 50
    hand_made = [{"source": "X", "chrom": "X"}, {"source": "24", "chrom": "Y"}]
    assert (header_chrom("23", hand_made), _old_stated({"name": "23"}, hand_made)) == ("X", "23")


def test_a_vcf_zarr_store_plink_wrote_reads_its_codes(tmp_path: Path) -> None:
    """A store whose meta information names PLINK as its source (as bio2zarr keeps a VCF's header) is read by the
    VCF's rule. Made from a store of a VCF that kept 23 to 26, with PLINK's `##source` added to its attributes."""
    store = write_vcf_zarr(load(plink_vcf(tmp_path / "other.vcf", None)), tmp_path / "s.vcz").path
    kept = load(store)
    assert set(CODES) <= set(kept.calls.collect()["chrom"])
    attrs_path = store / ".zattrs"
    attrs = json.loads(attrs_path.read_text())
    attrs["vcf_meta_information"].append(["source", "PLINKv1.9"])
    attrs_path.write_text(json.dumps(attrs))
    loaded = load(store)
    assert set(loaded.calls.collect()["chrom"]) == set(PLINK_CODED.values())
    assert not [w for w in loaded.warnings if "numbered past 22" in w], loaded.warnings


def test_query_reads_a_code_as_each_facet_read_its_contigs(tmp_path: Path) -> None:
    """Fails on the unfixed code: `carries(chrom="23")` asked every facet for contig 23, so the array export, whose
    `23` was read as X, answered as if it had no row there. Each facet now reads the asked name as it read its own
    contigs: X in the array, contig 23 in a VCF that kept it. Asked by name, `X`, the VCF has nothing there."""
    store = ReferenceStore.open(tmp_path / "grch37")
    store.add_fasta(write_fasta(tmp_path / "grch37.fa", SEQ), assembly_label="GRCh37")
    ref = base("X", 5)
    alt = next(b for b in "ACGT" if b != ref)
    rows = [("rs1", "1", 10, base("1", 10) * 2), ("rs2", "23", 5, ref)]
    array_path = tmp_path / "genome.txt"
    array_path.write_text(array_text(rows))
    array = resolve_ref(load(array_path), store)
    vcf_loaded = load(non_human_vcf(tmp_path / "nonhuman.vcf", [f"23\t5\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t0/1"]))
    both = Loaded(
        facets=pl.concat([array.facets, vcf_loaded.facets], how="diagonal_relaxed"),
        calls=pl.concat([array.calls, vcf_loaded.calls], how="diagonal_relaxed"),
        blocks=pl.concat([array.blocks, vcf_loaded.blocks], how="diagonal_relaxed"),
    )
    array_id = array.facets.collect()["facet_id"].item()
    vcf_id = vcf_loaded.facets.collect()["facet_id"].item()
    by_code = {p.facet_id: p for p in query(both).carries(chrom="23", pos=5, ref=ref, alt=alt)}
    # The array genotyped X:5 as its reference base: the asked ALT is not carried, read off its row.
    assert (by_code[array_id].carried, by_code[array_id].rows) == (False, 1), by_code[array_id]
    assert (by_code[vcf_id].carried, by_code[vcf_id].copies) == (True, 1), by_code[vcf_id]
    by_name = {p.facet_id: p for p in query(both).carries(chrom="X", pos=5, ref=ref, alt=alt)}
    assert (by_name[array_id].carried, by_name[array_id].rows) == (False, 1)
    assert by_name[vcf_id].rows == 0 and by_name[vcf_id].carried is not True


def test_query_reads_a_fileset_s_format_where_its_rows_name_no_code(tmp_path: Path) -> None:
    """Fails on the unfixed code (RM368 item 3): PLINK 2 names X `X` by default, so a fileset read with the codes has
    no row on a coded contig, its `contig_map` shows none read, and `carries(chrom="23")` asked it for a contig 23 it
    does not have. A fileset's format is PLINK's own, so `23` is read as X there unless the facet shows another set: a
    code kept as itself (a `##chrSet`, or a contig too long to be human) or a contig numbered past 26. The controls: a
    cattle fileset (contigs to 29, its X named `X`) and a VCF PLINK did not write keep 23 as contig 23."""
    named = [Variant("1", 100, "rs1", "A", "G", [HET]), Variant("X", 200, "rs2", "C", "T", [HET])]
    human = load(write_fileset(tmp_path, "human", named, ["S"]))
    (answer,) = query(human).carries(chrom="23", pos=200, ref="C", alt="T")
    assert (answer.carried, answer.rows) == (True, 1), answer
    cattle_variants = [*named, Variant("29", 300, "rs3", "A", "G", [HET])]
    cattle = load(write_fileset(tmp_path, "cattle", cattle_variants, ["S"], meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",)))
    (answer,) = query(cattle).carries(chrom="23", pos=200, ref="C", alt="T")
    assert answer.rows == 0 and answer.carried is not True, answer
    headed = load(write_fileset(tmp_path, "headed", named, ["S"], meta=("##contig=<ID=1,length=1000>", "##contig=<ID=26,length=5000000>")))
    (answer,) = query(headed).carries(chrom="23", pos=200, ref="C", alt="T")
    assert answer.rows == 0 and answer.carried is not True, answer
    vcf_loaded = load(plink_vcf(tmp_path / "other.vcf", None, contigs=["1", "X"]))
    (answer,) = query(vcf_loaded).carries(chrom="23", pos=1000, ref="A", alt="G")
    assert answer.rows == 0, answer
    # The cost, pinned: a `##chrSet` fileset whose rows name no code and nothing past 26 (a mouse's 19 autosomes and
    # X) shows no other set on its facet, which keeps no `##chrSet` line, so `23` is read as its X. Before RM368 it was
    # contig 23, with no row. Only a facet field recording the reading would tell them apart.
    mouse = load(write_fileset(tmp_path, "mouse", named, ["S"], meta=("##chrSet=<autosomePairCt=19,X,Y,MT>",)))
    (answer,) = query(mouse).carries(chrom="23", pos=200, ref="C", alt="T")
    assert (answer.carried, answer.rows) == (True, 1), answer


# RM364 item 4: site tables, CGI's native files, the key=value table and Nirvana's JSON keep their chromosome field as
# written, so a file of theirs can name contigs past 22; the callset type their rows would give is then withheld, as a
# VCF's is. Each format gets a dense synthetic file whose rows the inference types (`panel`) on 22 autosomes and X.
DENSE_SITES = range(1000, 1_000_000, 9000)
HUMAN_NAMES = [*(str(n) for n in range(1, 23)), "X"]


def _casava(names: list[str]) -> str:
    head = "Index\tSample Name\tChr Id\tPosition\tA Bases\tC Bases\tG Bases\tT Bases\tCall\tTotal Bases\tBases Used\tCall 1 Score\tCall 2 Score\tRef Base\tCall Type\tdbSNP SNP Name\tGenes\n"
    rows = [f"{i}\tS1\t{c}\t{p}\t14\t0\t12\t0\tGA\t26\t26\t120.5\t98.2\tG\tHet1\t\t" for i, (c, p) in enumerate(((c, p) for c in names for p in DENSE_SITES), 1)]
    return head + "\n".join(rows) + "\n"


def _keyvalue(names: list[str]) -> str:
    fields = "FBGenoType=0/1\tFBRefAlleleCount=12\tFBReferenceAlleleQ=475\tFBTotalDepth=33\tVSGenoType=0/1\tVSRefAlleleCount=12\tVSReferenceAlleleQ=39\tVSTotalDepth=31"
    return "".join(f"chr{c}\t{p}\tG\tA\t{fields}\n" for c in names for p in DENSE_SITES)


def _nirvana(names: list[str]) -> str:
    header = {"annotator": "Illumina Annotation Engine 1.5.1.0", "creationTime": "2016-12-02 12:36:47", "schemaVersion": 4, "dataVersion": "84.22.36", "samples": ["S1"]}
    positions = [
        json.dumps({
            "chromosome": f"chr{c}", "refAllele": "G", "position": p, "quality": 40.0, "filters": ["PASS"], "altAlleles": ["A"],
            "samples": [{"variantFreq": 0.5, "totalDepth": 30, "genotypeQuality": 40, "alleleDepths": [15, 15], "genotype": "0/1"}],
        })
        for c in names for p in DENSE_SITES
    ]  # fmt: skip
    return '{"header":' + json.dumps(header, separators=(",", ":")) + ',"positions":[\n' + ",\n".join(positions) + "\n]}\n"


def _cgi_var(names: list[str]) -> str:
    head = (
        "#GENERATED_BY\tcgatools\n#SOFTWARE_VERSION\t2.5.0.24\n#FORMAT_VERSION\t2.5\n#GENOME_REFERENCE\tNCBI build 37\n#TYPE\tVAR-ANNOTATION\n\n"
        ">locus\tploidy\tallele\tchromosome\tbegin\tend\tvarType\treference\talleleSeq\tvarScoreVAF\tvarScoreEAF\tvarFilter\thapLink\txRef\talleleFreq\talternativeCalls\n"
    )
    rows, locus = [], 0
    for c in names:
        for p in DENSE_SITES:
            locus += 1
            rows.append(f"{locus}\t2\t1\tchr{c}\t{p - 1}\t{p}\tsnp\tG\tA\t120\t120\tPASS\t\t\t\t")
            rows.append(f"{locus}\t2\t2\tchr{c}\t{p - 1}\t{p}\tref\tG\tG\t98\t98\tPASS\t\t\t\t")
    return head + "\n".join(rows) + "\n"


@pytest.mark.parametrize(
    ("format_id", "make", "name"),
    [("casava_snp_table", _casava, "snps.txt"), ("freebayes_varscan2_keyvalue", _keyvalue, "calls.tsv"), ("nirvana_json", _nirvana, "s.json"), ("cgi_var", _cgi_var, "var.tsv")],
)
def test_other_callset_formats_past_22_get_no_inferred_type(tmp_path: Path, format_id: str, make, name: str) -> None:
    """Fails on the unfixed code: these loaders warned of the contigs past 22 and typed the rows (`panel`) anyway. The
    control, the same rows on 22 autosomes and X, is typed, so the withholding is the contigs' doing."""
    past = tmp_path / "past" / name
    past.parent.mkdir()
    past.write_text(make(NON_HUMAN))
    loaded = load(past)
    facets = loaded.facets.collect()
    assert set(facets["format_id"]) == {format_id}
    assert [w for w in loaded.warnings if "numbered past 22" in w], loaded.warnings
    assert facets["callset_type"].to_list() == [None] * facets.height
    assert set(facets["absence_means"]) <= {"unknown", "blocks"}
    human = tmp_path / "human" / name
    human.parent.mkdir()
    human.write_text(make(HUMAN_NAMES))
    control = load(human).facets.collect()
    assert None not in control["callset_type"].to_list(), control.select("callset_type")


def test_a_cgi_file_that_states_a_whole_genome_keeps_it_past_22(tmp_path: Path) -> None:
    """A type the file states stands, as a VCF header's does: only the inference is withheld."""
    path = tmp_path / "var.tsv"
    path.write_text(_cgi_var(NON_HUMAN).replace("#TYPE\tVAR-ANNOTATION\n", "#TYPE\tVAR-ANNOTATION\n#TITLE\tWhole Human Genome Sequencing\n", 1))
    loaded = load(path)
    assert [w for w in loaded.warnings if "numbered past 22" in w]
    assert loaded.facets.collect()["callset_type"].to_list() == ["wgs"]


def test_a_plink_vcf_naming_chrxy_reads_it_as_xy_and_says_so(tmp_path: Path) -> None:
    """RM376 item 3: `--output-chr chrM` writes code 25 as `chrXY`. A VCF PLINK wrote so reads it as `XY`, and the
    facet's map shows the codes read, so the load says so as it does for `23`; a VCF PLINK did not write keeps it."""
    contigs = [*(f"chr{n}" for n in range(1, 23)), "chrX", "chrY", "chrXY", "chrM"]
    loaded = load(plink_vcf(tmp_path / "chrm.vcf", "PLINKv2.0", contigs=contigs))
    facet = loaded.facets.collect().row(0, named=True)
    assert {entry["source"]: entry["chrom"] for entry in facet["contig_map"]}["chrXY"] == "XY"
    assert reads_plink_codes(facet["contig_map"])
    assert [w for w in loaded.warnings if "PLINK's codes for X, Y, XY and MT" in w], loaded.warnings
    other = load(plink_vcf(tmp_path / "other.vcf", None, contigs=contigs))
    assert "chrXY" in set(other.calls.collect()["chrom"])
