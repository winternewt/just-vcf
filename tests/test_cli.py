"""RM272: the `just-vcf` command line, through Typer's CliRunner on synthetic files.

Every expected count is recomputed from the library's own frames or from the synthetic reference, and
every test that names a sample or a person-like file checks the name never reaches the output.
"""

import json
import logging
import gzip
import os
import subprocess
import sys
import zipfile
from collections import Counter
from importlib.metadata import entry_points
from pathlib import Path

import polars as pl
import pytest
from typer.testing import CliRunner

from just_vcf import ReferenceStore, load, normalize, resolve_ref, write_vcf_zarr
from just_vcf import cli
from just_vcf.callset import MIN_WGS_INDEL_SITES
from just_vcf.cli import ExitCode, app
from just_vcf.formats import get_spec
from just_vcf.normalize import RELATION as NORMALIZED
from just_vcf.sniff import sniff
from test_bgzf import _damaged, _vcf_bgzf
import test_liftover
import test_write_gvcf
from test_load_rsid import _two_exports
from test_write_vcf import as_set
from test_reference import LENGTHS, SEQ, base, contig_lines, other, write_fasta
from pgen_files import HET, HOM_ALT, Variant, write_fileset

runner = CliRunner()

AUTOSOMES = [str(n) for n in range(1, 23)]

PERSON = "Jane_Roe"
"""A person-like label used as a file name, a sample name and an archive member name."""


def run(*args: str | Path) -> object:
    return runner.invoke(app, [str(arg) for arg in args])


def report(result) -> dict:
    assert result.exit_code == 0, (result.exit_code, result.stdout, result.stderr)
    return json.loads(result.stdout)


def assert_private(result, *labels: str) -> None:
    for label in labels:
        assert label not in result.stdout
        assert label not in result.stderr


def vcf(path: Path, records: list[tuple[str, int, str, str, str]], samples: tuple[str, ...] = (PERSON,), contigs: list[str] | None = None) -> Path:
    """A VCF of `(chrom, pos, ref, alt, gt)` records, the same genotype for every sample."""
    meta = ["##fileformat=VCFv4.2", *(contigs if contigs is not None else contig_lines(LENGTHS)), '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", *(["FORMAT", *samples] if samples else [])])
    body = ["\t".join([c, str(p), ".", r, a, ".", "PASS", ".", *(["GT", *([g] * len(samples))] if samples else [])]) for c, p, r, a, g in records]
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


# Positions on the synthetic reference: REF as the sequence has it, and two rows whose REF disagrees.
MATCHING = [("1", 100, "A", "0/1"), ("1", 250, "C", "1/1"), ("2", 40, "G", "0/1"), ("X", 77, "T", "0/1")]
MISMATCHING = [("1", 500, "1/1"), ("2", 900, "0/1")]


def checked_vcf(path: Path) -> Path:
    records = [(c, p, base(c, p), other(base(c, p)), g) for c, p, _, g in MATCHING]
    # A REF the sequence contradicts, with the sequence's own base as the ALT.
    records += [(c, p, other(base(c, p)), base(c, p), g) for c, p, g in MISMATCHING]
    records.sort(key=lambda r: (list(LENGTHS).index(r[0]), r[1]))
    return vcf(path, records)


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "ref.fa", SEQ)


# --- sniff --------------------------------------------------------------------------------------------


def test_sniff_reports_the_format_and_exits_zero(tmp_path: Path) -> None:
    path = vcf(tmp_path / f"{PERSON}.vcf", [("1", 100, "A", "G", "0/1")])
    found = report(run("sniff", path, "--json"))
    sniffed = sniff(path)
    assert (found["outcome"], found["format"], found["family"], found["loadable"]) == ("detected", sniffed.format, sniffed.family.value, True)
    text = run("sniff", path)
    assert text.exit_code == 0 and "format: vcf" in text.stdout
    assert_private(text, PERSON, str(tmp_path))


def test_sniff_of_something_not_recognised_exits_with_the_unsupported_code(tmp_path: Path) -> None:
    path = tmp_path / f"{PERSON}.txt"
    path.write_text("just some notes\n")
    result = run("sniff", path, "--json")
    assert result.exit_code == ExitCode.UNSUPPORTED
    assert json.loads(result.stdout)["outcome"] == "unknown"
    assert_private(result, PERSON)


def test_sniff_does_not_name_an_archive_member(tmp_path: Path) -> None:
    path = tmp_path / "export.zip"
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(f"{PERSON}_genome.txt", get_spec("23andme").example)
    result = run("sniff", path, "--json")
    assert report(result)["format"] == "23andme"
    assert_private(result, PERSON)


# --- load ---------------------------------------------------------------------------------------------


def test_load_summarises_each_facet_with_the_library_s_counts(tmp_path: Path) -> None:
    path = vcf(tmp_path / f"{PERSON}.vcf", [("1", 100, "A", "G", "0/1"), ("1", 200, "C", "T", "1/1"), ("2", 300, "G", "GA", "0/1")])
    result = run("load", path, "--json")
    summary = report(result)
    loaded = load(path)
    facets, calls = pl.collect_all([loaded.facets, loaded.calls])
    [facet] = summary["facets"]
    assert facet["facet_id"] == facets["facet_id"].item()
    assert facet["rows"] == calls.height
    assert facet["contigs"] == calls["chrom"].n_unique()
    assert facet["blocks"] == 0
    assert facet["absence_means"] == facets["absence_means"].item()
    assert facet["variant_classes"] == {e["variant_class"]: e["alleles"] for e in facets["variant_classes"].item()}
    assert not {"source_path", "sample", "member", "sample_meta"} & facet.keys()
    assert_private(result, PERSON, str(tmp_path))


def test_load_of_several_facets_lists_each(tmp_path: Path) -> None:
    text, _, _ = _two_exports()
    path = tmp_path / "genome.txt"
    path.write_text(text)
    summary = report(run("load", path, "--json"))
    calls = load(path).calls.collect()
    expected = dict(calls.group_by("facet_id").len().iter_rows())
    assert {f["facet_id"]: f["rows"] for f in summary["facets"]} == expected
    assert [f["index"] for f in summary["facets"]] == list(range(len(expected)))


def test_sample_choice_is_taken_and_never_echoed(tmp_path: Path) -> None:
    other_person = "John_Doe"
    path = vcf(tmp_path / "family.vcf", [("1", 100, "A", "G", "0/1")], samples=(PERSON, other_person))

    several = run("load", path)
    assert several.exit_code == ExitCode.MULTI_SAMPLE and "--sample" in several.stderr
    assert_private(several, PERSON, other_person)

    chosen = run("load", path, "--sample", other_person, "--json")
    assert report(chosen)["facets"][0]["rows"] == 1
    assert_private(chosen, PERSON, other_person)

    absent = run("load", path, "--sample", "Nobody_Here")
    assert absent.exit_code == ExitCode.MULTI_SAMPLE
    assert_private(absent, PERSON, other_person, "Nobody_Here")


def test_refusals_have_their_own_exit_codes(tmp_path: Path) -> None:
    sites_only = vcf(tmp_path / "sites.vcf", [("1", 100, "A", "G", "0/1")], samples=())
    assert run("load", sites_only).exit_code == ExitCode.NO_SAMPLE

    no_loader = tmp_path / f"{PERSON}_summary.tsv"
    no_loader.write_text(get_spec("cgi_summary").example)
    refused = run("load", no_loader)
    assert refused.exit_code == ExitCode.UNSUPPORTED and "no loader" in refused.stderr
    assert_private(refused, PERSON, str(tmp_path))

    damaged = tmp_path / f"{PERSON}.vcf.gz"
    starts = _vcf_bgzf(damaged)
    offset = _damaged(damaged, starts, len(starts) // 2, "crc32")
    result = run("load", damaged)
    assert result.exit_code == ExitCode.DAMAGED_BGZF and str(offset) in result.stderr
    assert_private(result, PERSON, str(tmp_path))

    assert run("load", tmp_path / "absent.vcf").exit_code == ExitCode.USAGE
    assert logging.root.manager.disable == logging.NOTSET


def test_a_plink2_fileset_loads_by_sample_and_its_refusals_name_no_one(tmp_path: Path) -> None:
    """RM358 through the CLI: `--sample` picks one; a fileset missing its `.psam` exits 13, without the path."""
    other_person = "John_Doe"
    variants = [Variant("1", 100, "rs1", "A", "G", [HET, HOM_ALT])]
    path = write_fileset(tmp_path / PERSON, "set", variants, [PERSON, other_person])
    several = run("load", path)
    assert several.exit_code == ExitCode.MULTI_SAMPLE
    chosen = run("load", path, "--sample", other_person, "--json")
    assert report(chosen)["facets"][0]["rows"] == 1
    assert_private(chosen, PERSON, other_person)
    (tmp_path / PERSON / "set.psam").unlink()
    missing = run("load", path, "--sample", other_person)
    assert missing.exit_code == ExitCode.PGEN_FILESET and ".psam" in missing.stderr
    assert_private(missing, PERSON, other_person, str(tmp_path))


def test_a_crash_is_told_from_a_refusal_and_its_message_withheld(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = vcf(tmp_path / "in.vcf", [("1", 100, "A", "G", "0/1")])

    def broken(*args, **kwargs):
        raise RuntimeError(f"cannot read {tmp_path}/{PERSON}.vcf")

    monkeypatch.setattr(cli, "load", broken)
    result = run("load", path)
    assert result.exit_code == ExitCode.CRASH and "RuntimeError" in result.stderr
    assert_private(result, PERSON, str(tmp_path))
    with pytest.raises(RuntimeError):
        runner.invoke(app, ["--traceback", "load", str(path)], catch_exceptions=False)


def test_library_logging_is_off_while_a_command_runs(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """With no handler configured, Python's last-resort handler prints a library warning to stderr as
    logged, past the redaction; the CLI prints it itself, once. Here pytest's own handler stands in for
    any handler: the warning must not reach it either."""
    text, _, _ = _two_exports()
    path = tmp_path / "genome.txt"
    path.write_text(text)
    with caplog.at_level(logging.WARNING):
        summary = report(run("load", path, "--json"))
    assert summary["warnings"] and not [r for r in caplog.records if r.name.startswith("just_vcf")]
    assert logging.root.manager.disable == logging.NOTSET


def test_a_command_s_stderr_holds_no_library_warning_outside_pytest(tmp_path: Path) -> None:
    """The command in a process of its own, where no handler is configured (pytest configures its own):
    a library warning would go to Python's last-resort handler, which prints it to stderr unredacted.
    The warnings are on stdout, in the report, and stderr stays empty."""
    text, _, _ = _two_exports()
    path = tmp_path / f"{PERSON}.txt"
    path.write_text(text)
    env = os.environ | {"JUST_VCF_CACHE_DIR": str(tmp_path / "cache")}
    done = subprocess.run(
        [sys.executable, "-c", "from just_vcf.cli import app; app()", "load", str(path), "--json"], capture_output=True, text=True, env=env, cwd=tmp_path
    )
    assert done.returncode == 0, done.stderr
    assert json.loads(done.stdout)["warnings"], "the export makes the library warn"
    assert done.stderr == ""


PLANTED = {
    # Every header line whose text reaches a field the CLI prints, each naming someone else inside a path.
    "##reference=file:///home/Quill_Reference/refs/GRCh38.fa": "Quill_Reference",
    "##DeepVariant_version=/home/Quill_Deep/bin/deepvariant-1.6.0": "Quill_Deep",
    "##center=/srv/Quill_Center/sequencing": "Quill_Center",
    "##eagleVersion=~/Quill_Eagle": "Quill_Eagle",
}
WITHHELD = {"Quill_Eagle", "Quill_Deep", "Quill_Version_A", "Quill_Version_B"}
"""Planted names the library itself withholds: a method step's or a caller's version written as a path
is `<path>`, in the field and in the warning that quotes two of them."""
CONFLICTING = {
    # The same fields stated twice: the library's warnings quote both values.
    "##DeepVariant_version=/home/Quill_Version_A/dv": "Quill_Version_A",
    "##DeepVariant_version=C:\\Users\\Quill_Version_B\\dv": "Quill_Version_B",
    "##center=/srv/Quill_Vendor_A/x": "Quill_Vendor_A",
    "##dataAnalysisProvider=//nas/Quill_Vendor_B/y": "Quill_Vendor_B",
}


@pytest.mark.parametrize("planted", [PLANTED, CONFLICTING], ids=["fields", "warnings"])
def test_header_text_reaches_no_output_with_a_name_in_it(tmp_path: Path, fasta: Path, planted: dict[str, str]) -> None:
    records = [(c, p, base(c, p), other(base(c, p)), g) for c, p, _, g in MATCHING]
    path = vcf(tmp_path / f"{PERSON}.vcf", records, contigs=[*contig_lines(LENGTHS), *planted])
    loaded = load(path)
    shown = loaded.facets.collect().row(0, named=True)
    text = " ".join(str(shown[name]) for name in ("vendor", "caller_version", "phasing_method")) + " ".join(loaded.warnings)
    names = list(planted.values())
    reached = [name for name in names if name in text] + [n for n in names if n == "Quill_Reference" and n in (sniff(path).build_evidence or "")]
    assert sorted(reached) == sorted(set(names) - WITHHELD), "each planted name reaches the library's fields or warnings, so the CLI must redact it"
    if "Quill_Eagle" in names:
        assert shown["phasing_method"] == "Eagle <path>"
    runs = [
        run("sniff", path), run("sniff", path, "--json"),
        run("load", path), run("load", path, "--json"),
        run("check", path, "--reference", fasta), run("check", path, "--reference", fasta, "--json"),
        run("convert", path, tmp_path / "out.vcf", "--plain", "--json"), run("convert", path, tmp_path / "out2.vcf", "--plain"),
    ]  # fmt: skip
    for result in runs:
        assert result.exit_code == 0, (result.exit_code, result.stdout, result.stderr)
        assert_private(result, PERSON, str(tmp_path), *names)
    if "Quill_Reference" in names:
        assert report(runs[1])["build_hint"] == {"kind": "##reference", "label": "GRCh38"}
        assert "<path>" in report(runs[3])["facets"][0]["caller_version"]


def test_narrowing_to_one_facet_keeps_the_links(tmp_path: Path) -> None:
    """`convert --facet` narrows the load; the facet's kin link must survive into the steps after it."""
    text, _, _ = _two_exports()
    path = tmp_path / "genome.txt"
    path.write_text(text)
    loaded = load(path)
    expected = loaded.links.collect()
    assert expected.height == 1
    for facet_id in loaded.facets.collect()["facet_id"].to_list():
        assert cli._one_facet(loaded, facet_id).links.collect().equals(expected)


def test_redaction_leaves_ordinary_words_alone(tmp_path: Path) -> None:
    """A file named `export.txt` written to `out.vcf` must not cut "export" or "out" out of a warning."""
    text, _, _ = _two_exports()
    path = tmp_path / "export.txt"
    path.write_text(text)
    written = report(run("convert", path, tmp_path / "out.vcf", "--facet", "0", "--resolved-only", "--json"))
    expected = [w for w in load(path).warnings]
    assert all(warning in written["warnings"] for warning in expected)
    assert cli.REDACTED not in json.dumps(written)


def test_a_library_warning_that_names_a_label_is_redacted() -> None:
    redact = cli._Redactor()
    redact.add_path(Path(f"/data/genomes/{PERSON}.vcf.gz"))
    redact.add("SAMPLE_7")
    redact.add("1")
    warnings = (
        f"/data/genomes/{PERSON}.vcf.gz: 3 rows dropped",
        f"{PERSON} and {PERSON}.vcf.gz named",
        "SAMPLE_7 has no GT",
        "SAMPLE_7 has no GT",
        "2 rows past the end of SAMPLE_70",
        "1 row on contig 1",
    )
    assert cli._warnings(warnings, redact) == [
        f"{cli.REDACTED}: 3 rows dropped",
        f"{cli.REDACTED} and {cli.REDACTED} named",
        f"{cli.REDACTED} has no GT (x2)",
        "2 rows past the end of SAMPLE_70",
        "1 row on contig 1",
    ]


# --- check --------------------------------------------------------------------------------------------


def test_check_counts_ref_check_against_the_reference(tmp_path: Path, fasta: Path) -> None:
    path = checked_vcf(tmp_path / f"{PERSON}.vcf")
    result = run("check", path, "--reference", fasta, "--json")
    [facet] = report(result)["facets"]
    assert facet["ref_check"] == {"match": len(MATCHING), "mismatch": len(MISMATCHING)}
    assert facet["rows"] == len(MATCHING) + len(MISMATCHING)
    assert facet["ref_seqcol_digest"] == ReferenceStore.open().add_fasta(fasta)
    # Not minted: every slot is withheld, the mismatching rows for their REF, the rest as not run.
    withheld = facet["vrs"]["withheld_by_reason"]
    assert facet["vrs"]["minted"] == 0
    assert withheld == {"not_run": 2 * len(MATCHING), "ref_mismatch": 2 * len(MISMATCHING)}
    assert_private(result, PERSON, str(tmp_path))


def test_check_with_vrs_mints_the_matching_rows(tmp_path: Path, fasta: Path) -> None:
    path = checked_vcf(tmp_path / "in.vcf")
    [facet] = report(run("check", path, "--reference", fasta, "--vrs", "--json"))["facets"]
    assert facet["vrs"]["minted"] == 2 * len(MATCHING)
    assert facet["vrs"]["withheld_by_reason"] == {"ref_mismatch": 2 * len(MISMATCHING)}


def test_check_reads_the_reference_store_a_dotenv_names(tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(fasta)
    path = checked_vcf(tmp_path / "in.vcf")
    monkeypatch.delenv("JUST_VCF_REFERENCE_DIR")
    monkeypatch.chdir(tmp_path)
    (tmp_path / ".env").write_text(f"JUST_VCF_REFERENCE_DIR={tmp_path / 'store'}\n")
    [facet] = report(run("check", path, "--json"))["facets"]
    assert facet["ref_check"]["match"] == len(MATCHING)


def test_check_refuses_a_reference_of_another_assembly(tmp_path: Path, fasta: Path) -> None:
    longer = {**LENGTHS, "1": LENGTHS["1"] + 10}
    path = vcf(tmp_path / "in.vcf", [("1", 100, base("1", 100), other(base("1", 100)), "0/1")], contigs=contig_lines(longer))
    assert run("check", path, "--reference", fasta).exit_code == ExitCode.REFERENCE_MISMATCH
    # An empty store is a refusal too, not a crash.
    assert run("check", path).exit_code == ExitCode.REFERENCE_MISMATCH


# --- convert ------------------------------------------------------------------------------------------


def test_convert_writes_a_vcf_that_loads_back_with_the_same_rows(tmp_path: Path) -> None:
    path = vcf(tmp_path / f"{PERSON}.vcf", [("1", 100, "A", "G", "0/1"), ("1", 200, "C", "T", "1/1"), ("2", 300, "G", "GA", "0/1")])
    out = tmp_path / "out.vcf.gz"
    result = run("convert", path, out, "--json")
    written = report(result)
    source, back = load(path).calls.collect(), load(out).calls.collect()
    columns = ["chrom", "pos", "source_ref", "alts", "gt"]
    assert written["written"]["rows_written"] == source.height
    assert as_set(back, columns) == as_set(source, columns)
    assert written["written"]["indexed"] and (tmp_path / "out.vcf.gz.tbi").is_file()
    assert written["steps"] == ["load", "write_vcf"]
    assert_private(result, PERSON, str(tmp_path))


def test_convert_of_an_array_needs_its_ref_read(tmp_path: Path, fasta: Path) -> None:
    path = tmp_path / "genome.txt"
    path.write_text(get_spec("23andme").example)
    unread = run("convert", path, tmp_path / "out.vcf.gz")
    assert unread.exit_code == ExitCode.UNWRITABLE_ROWS and "--resolved-only" in unread.stderr
    assert not (tmp_path / "out.vcf.gz").exists()


def test_convert_normalizes_through_the_reference(tmp_path: Path, fasta: Path) -> None:
    path = checked_vcf(tmp_path / "in.vcf")
    out = tmp_path / "out.vcf"
    assert run("convert", path, out, "--reference", fasta, "--normalize").exit_code == ExitCode.UNWRITABLE_ROWS
    written = report(run("convert", path, out, "--reference", fasta, "--normalize", "--vrs", "--plain", "--resolved-only", "--json"))
    assert written["steps"] == ["load", "resolve_ref", "normalize", "mint_vrs_ids", "write_vcf"]
    expected = normalize(resolve_ref(load(path), fasta)).calls.collect()
    mismatched = expected.filter(pl.col("ref_check") == "mismatch").height
    assert written["written"]["rows_skipped"] == {"ref_mismatch": mismatched}
    assert written["written"]["rows_written"] == expected.height - mismatched
    assert written["facet"]["relation"] == NORMALIZED
    assert not written["written"]["indexed"] and out.read_text().startswith("##fileformat=VCFv4.3")
    assert written["vrs"]["minted"] == 2 * len(MATCHING)


def test_convert_writes_the_blocks_as_gvcf(tmp_path: Path) -> None:
    fasta = test_write_gvcf.write_fasta(tmp_path / "ref.fa")
    path = tmp_path / "in.g.vcf"
    path.write_text("\n".join([*test_write_gvcf.HEADER, *test_write_gvcf.RECORDS]) + "\n")
    out = tmp_path / "out.g.vcf.gz"
    written = report(run("convert", path, out, "--reference", fasta, "--gvcf", "--json"))
    loaded = load(path)
    blocks, calls = pl.collect_all([loaded.blocks, loaded.calls])
    assert written["written"]["blocks_written"] == blocks.height and written["written"]["blocks_not_written"] == 0
    assert written["written"]["rows_written"] == calls.height
    back = load(out).blocks.collect()
    assert back.select(test_write_gvcf.BLOCK_COLUMNS).equals(blocks.select(test_write_gvcf.BLOCK_COLUMNS))


def whole_genome_indel_gvcf(path: Path) -> Path:
    """The smallest whole genome RM4's classifier accepts: a gVCF of indels only, so its rows show a genome cut to
    its indels (`content_filter = indel_only`, more than `MIN_FILTER_ALLELES` of one class) and it needs
    `MIN_WGS_INDEL_SITES` sites where an uncut one needs `MIN_WGS_SITES`, nine times as many, spread over every
    autosome two bases apart (breadth 1). Chromosome 1 ends in a no-call block, chromosome 2 in a reference block."""
    per = -(-MIN_WGS_INDEL_SITES // len(AUTOSOMES))
    contigs = "".join(f"##contig=<ID={chrom},length=100000>\n" for chrom in AUTOSOMES)
    meta = (
        "##fileformat=VCFv4.2\n" + contigs + '##ALT=<ID=NON_REF,Description="Any other allele">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Block minimum depth">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{PERSON}\n"
    )
    tails = {
        "1": "1\t95001\t.\tA\t<NON_REF>\t.\t.\tEND=95500\tGT:GQ:MIN_DP\t./.:.:.\n",
        "2": "2\t95001\t.\tC\t<NON_REF>\t.\t.\tEND=99000\tGT:GQ:MIN_DP\t0/0:30:12\n",
    }
    with path.open("w") as handle:
        handle.write(meta)
        for chrom in AUTOSOMES:
            rows = pl.DataFrame({"pos": pl.int_range(0, per, eager=True) * 2 + 1001}).select(
                pl.lit(chrom).alias("chrom"), "pos", pl.lit(".").alias("id"), pl.lit("A").alias("ref"), pl.lit("AT").alias("alt"),
                pl.lit("40").alias("qual"), pl.lit("PASS").alias("filter"), pl.lit(".").alias("info"), pl.lit("GT:GQ").alias("format"),
                pl.lit("0/1:40").alias("sample"),
            )  # fmt: skip
            rows.write_csv(handle, separator="\t", include_header=False)
            handle.write(tails.get(chrom, ""))
    return path


def test_convert_of_a_whole_genome_refuses_to_drop_its_no_calls_unless_told(tmp_path: Path) -> None:
    """RM383: `convert` without `--gvcf` on a whole genome would leave out its no-call block and its positions
    outside every block, which a load of the VCF reads as weak reference: exit 16 and no file; `--drop-no-calls`
    writes it and says so."""
    path = whole_genome_indel_gvcf(tmp_path / f"{PERSON}.g.vcf")
    loaded = load(path)
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"], facet["content_filter"]) == ("wgs", "blocks", "indel_only")
    blocks, calls = pl.collect_all([loaded.blocks, loaded.calls])
    assert blocks["kind"].to_list() == ["no_call", "ref"]

    out = tmp_path / "out.vcf.gz"
    refused = run("convert", path, out)
    assert refused.exit_code == ExitCode.NO_CALL_SPANS
    assert refused.stderr.startswith("refused: 1 no-call block(s) and the positions outside every block of a gVCF")
    assert "--drop-no-calls" in refused.stderr and not out.exists()
    assert_private(refused, PERSON, str(tmp_path))

    dropped = run("convert", path, out, "--drop-no-calls", "--json")
    written = report(dropped)
    assert written["facet"]["callset_type"] == "wgs"
    assert written["written"]["rows_written"] == calls.height
    assert (written["written"]["blocks_written"], written["written"]["blocks_not_written"]) == (0, blocks.height)
    assert [w for w in written["warnings"] if "drop_no_calls=True" in w and "weak reference" in w]
    assert out.is_file()
    assert_private(dropped, PERSON, str(tmp_path))


def test_convert_lifts_to_a_target_fasta_added_to_the_store(tmp_path: Path) -> None:
    store_dir = tmp_path / "store"
    ReferenceStore.open(store_dir).add_fasta(test_liftover.write_fasta(tmp_path / "source.fa", test_liftover.SOURCE), assembly_label="GRCh37")
    target = test_liftover.write_fasta(tmp_path / "target.fa", test_liftover.TARGET)
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(test_liftover.chain_text().encode()))
    order = sorted(test_liftover.CASES.values(), key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))
    path = tmp_path / f"{PERSON}.vcf"
    path.write_text("\n".join([*test_liftover.HEADER, *order]) + "\n")

    out = tmp_path / "out.vcf"
    args = ("convert", path, out, "--reference", store_dir, "--lift", chain, "--target-reference", target, "--resolved-only", "--plain", "--json")
    result = run(*args)
    written = report(result)
    expected = Counter(reason for reason in test_liftover.EXPECTED_REASON.values() if reason is not None)
    assert written["liftover"]["unlifted_by_reason"] == dict(sorted(expected.items()))
    assert written["steps"] == ["load", "resolve_ref", "liftover", "write_vcf"]
    assert written["facet"]["relation"] == "liftover_to"
    assert written["facet"]["ref_seqcol_digest"] == ReferenceStore.open(store_dir).add_fasta(target)
    lifted = len(test_liftover.CASES) - sum(expected.values())
    assert written["written"]["rows_written"] + sum(written["written"]["rows_skipped"].values()) == lifted
    assert_private(result, PERSON, str(tmp_path))


def test_convert_of_several_facets_takes_one_chosen(tmp_path: Path) -> None:
    text, _, _ = _two_exports()
    path = tmp_path / "genome.txt"
    path.write_text(text)
    out = tmp_path / "out.vcf"
    assert run("convert", path, out).exit_code == ExitCode.SEVERAL_FACETS
    facet_ids = load(path).facets.collect()["facet_id"].to_list()
    by_index = report(run("convert", path, out, "--facet", "1", "--resolved-only", "--plain", "--json"))
    assert by_index["facet"]["facet_id"] == facet_ids[1]
    by_id = report(run("convert", path, out, "--facet", facet_ids[0], "--resolved-only", "--plain", "--json"))
    assert by_id["facet"]["facet_id"] == facet_ids[0]
    assert run("convert", path, out, "--facet", "7").exit_code == ExitCode.USAGE


def test_convert_options_that_do_not_fit_are_usage_errors(tmp_path: Path, fasta: Path) -> None:
    path = vcf(tmp_path / "in.vcf", [("1", 100, "A", "G", "0/1")])
    out = tmp_path / "out.vcf.gz"
    assert run("convert", path, out, "--target-reference", fasta).exit_code == ExitCode.USAGE
    assert run("convert", path, out, "--reference", tmp_path).exit_code == ExitCode.USAGE


def test_the_entry_point_is_registered() -> None:
    [script] = [ep for ep in entry_points(group="console_scripts") if ep.name == "just-vcf"]
    assert script.value == "just_vcf.cli:app"


def test_load_summary_names_the_method_chain_without_its_options(tmp_path: Path) -> None:
    path = vcf(tmp_path / f"{PERSON}.vcf", [("1", 100, "A", "G", "0/1")])
    text = path.read_text().replace(
        "##fileformat=VCFv4.2\n",
        "##fileformat=VCFv4.2\n##reference=file:///home/Jane_Roe/ref/hg38.fa\n##DeepVariant_version=1.6.0\n"
        f"##bcftools_normVersion=1.23.1\n##bcftools_normCommand=norm -m -both -f /home/{PERSON}/hg38.fa -o /home/{PERSON}/out.vcf.gz; "
        "Date=Tue Mar 19 03:39:45 2024\n",
    )
    path.write_text(text)
    result = run("load", path, "--json")
    facet = report(result)["facets"][0]
    assert facet["method_steps"] == ["call DeepVariant 1.6.0", "normalize bcftools norm 1.23.1"]
    assert (facet["reference"], facet["aligner"]) == ("hg38.fa", None)
    assert_private(result, PERSON)


# --- --keep-field (RM312) -------------------------------------------------------------------------


def kept_vcf(path: Path) -> Path:
    """A one-sample VCF with INFO DP beside FORMAT DP and a FORMAT JDP, as DRAGEN writes them, a text tag
    holding the sample's name, and a per-ALT list."""
    meta = [
        "##fileformat=VCFv4.2",
        *contig_lines(LENGTHS),
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
        '##INFO=<ID=TAG,Number=1,Type=String,Description="A text tag">',
        '##INFO=<ID=XAF,Number=A,Type=Float,Description="Per-ALT fraction">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">',
        '##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Joint depth">',
    ]
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", PERSON])
    body = [
        f"1\t100\t.\tA\tG\t50\tPASS\tDP=14;TAG={PERSON};XAF=0.5\tGT:DP:JDP\t0/1:8:9",
        "1\t200\t.\tC\tT,G\t50\tPASS\tDP=30;XAF=0.25,0.5\tGT:DP\t1/2:25",
        "2\t300\t.\tG\tGA\t50\tPASS\t.\tGT:JDP\t0/1:12",
    ]
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


KEEP_ARGS = ("--keep-field", "info.DP", "--keep-field", "format.JDP", "--keep-field", "info.TAG", "--keep-field", "info.XAF")


def test_load_keeps_fields_and_counts_the_rows_holding_each_never_a_value(tmp_path: Path) -> None:
    path = kept_vcf(tmp_path / f"{PERSON}.vcf")
    result = run("load", path, *KEEP_ARGS, "--json")
    [facet] = report(result)["facets"]
    extra = load(path, keep_fields=["info.DP", "format.JDP", "info.TAG", "info.XAF"]).calls.select(pl.col("extra").struct.unnest()).collect()
    assert facet["kept_fields"] == {name: extra[name].is_not_null().sum() for name in extra.columns}
    assert "INFO/DP" not in facet["dropped_fields"] and "FORMAT/JDP" not in facet["dropped_fields"]
    # The text tag holds the sample's name: its count is printed, its value never.
    assert_private(result, PERSON, str(tmp_path))
    assert "kept_fields" not in report(run("load", path, "--json"))["facets"][0]


def test_a_keep_field_the_library_refuses_is_a_usage_error_in_the_cli_s_words(tmp_path: Path) -> None:
    path = kept_vcf(tmp_path / f"{PERSON}.vcf")
    for args in (("--keep-field", "DP"), ("--keep-field", "format.DP"), ("--keep-field", "info.DP", "--keep-field", "info.DP")):
        result = run("load", path, *args)
        assert result.exit_code == ExitCode.USAGE and "--keep-field" in result.stderr, (args, result.stderr)
        # The library's own message ("carried already, as calls.dp") is not what is printed.
        assert "carried already" not in result.stderr and "given more than once" not in result.stderr
    table = tmp_path / f"{PERSON}.txt"
    table.write_text(get_spec("23andme").example)
    refused = run("load", table, "--keep-field", "info.DP")
    assert refused.exit_code == ExitCode.USAGE and "VCF and gVCF files only" in refused.stderr
    assert_private(refused, PERSON, str(tmp_path))


def test_a_keep_field_naming_the_file_s_split_marker_is_refused_with_its_code(tmp_path: Path) -> None:
    path = tmp_path / f"{PERSON}.vcf"
    marker = '##INFO=<ID=OLD_REC,Number=1,Type=String,Description="Original variant. Format: CHR|POS|REF|ALT|USED_ALT_IDX">'
    text = kept_vcf(path).read_text().replace("##FORMAT=<ID=GT", f"{marker}\n##FORMAT=<ID=GT", 1)
    path.write_text(text)
    result = run("load", path, "--keep-field", "info.OLD_REC")
    assert result.exit_code == ExitCode.KEEP_FIELDS and "split records" in result.stderr
    assert_private(result, PERSON, str(tmp_path))


def test_convert_writes_the_kept_fields_back_under_their_own_lines(tmp_path: Path) -> None:
    path = kept_vcf(tmp_path / f"{PERSON}.vcf")
    out = tmp_path / "out.vcf.gz"
    result = run("convert", path, out, *KEEP_ARGS, "--json")
    written = report(result)
    names = ["format.JDP", "info.DP", "info.TAG", "info.XAF"]
    source, back = (load(p, keep_fields=names) for p in (path, out))
    def by_site(loaded):
        return {(r["chrom"], r["pos"], tuple(r["alts"])): r["extra"] for r in loaded.calls.collect().iter_rows(named=True)}

    assert by_site(back) == by_site(source)
    assert back.extra_declarations == source.extra_declarations
    assert written["facet"]["kept_fields"] == {name: source.calls.select(pl.col("extra").struct.field(name).is_not_null().sum()).collect().item() for name in names}
    assert not any("not written" in warning for warning in written["warnings"])
    assert_private(result, PERSON, str(tmp_path))


def _store(tmp_path: Path, name: str = f"{PERSON}.vcz") -> Path:
    """A VCF Zarr store `write_vcf_zarr` wrote from a VCF whose sample is the person-like label (RM359)."""
    source = vcf(tmp_path / "source.vcf", [("1", 100, "A", "G", "0/1"), ("1", 200, "C", "T", "1/1"), ("2", 300, "G", "GA", "0/1")])
    return write_vcf_zarr(load(source), tmp_path / name).path


def test_sniff_and_load_take_a_vcf_zarr_store_and_name_no_label(tmp_path: Path) -> None:
    store = _store(tmp_path)
    found = report(run("sniff", store, "--json"))
    assert found["format"] == "vcf_zarr"
    result = run("load", store, "--json")
    [facet] = report(result)["facets"]
    loaded = load(store)
    facets, calls = pl.collect_all([loaded.facets, loaded.calls])
    assert facet["facet_id"] == facets["facet_id"].item() and facet["rows"] == calls.height
    assert_private(result, PERSON, str(tmp_path))


def test_a_directory_that_is_no_store_is_a_usage_error_naming_no_path(tmp_path: Path) -> None:
    folder = tmp_path / PERSON
    folder.mkdir()
    (folder / "genome.vcf").write_text("##fileformat=VCFv4.2\n")
    for command in ("sniff", "load"):
        result = run(command, folder)
        assert result.exit_code == ExitCode.USAGE and "not a VCF Zarr store" in result.stderr
        assert_private(result, PERSON, str(tmp_path))


def test_a_store_polars_bio_cannot_read_has_its_own_exit_code_and_no_library_message(tmp_path: Path) -> None:
    store = _store(tmp_path)
    attrs = json.loads((store / ".zattrs").read_text())
    (store / ".zattrs").write_text(json.dumps({**attrs, "vcf_zarr_version": "0.3"}))
    result = run("load", store)
    assert result.exit_code == ExitCode.VCF_ZARR_STORE == 14, "14: 13 is the PLINK 2 fileset's (RM358)"
    assert "refused:" in result.stderr and "0.3" in result.stderr
    assert_private(result, PERSON, str(tmp_path), f"{PERSON}.vcz")
    assert "polars-bio reads version" not in result.stderr, "the library's own message is never printed"


def test_a_zipped_store_is_refused_with_the_store_exit_code(tmp_path: Path) -> None:
    """RM362 (2): polars-bio reads a store only as a directory; the CLI says so in its own words."""
    store = _store(tmp_path)
    archive = tmp_path / f"{PERSON}.vcz.zip"
    with zipfile.ZipFile(archive, "w") as zipped:
        for file in sorted(p for p in store.rglob("*") if p.is_file()):
            zipped.write(file, file.relative_to(store).as_posix())
    result = run("load", archive)
    assert result.exit_code == ExitCode.VCF_ZARR_STORE
    assert "refused: a zipped VCF Zarr store" in result.stderr
    assert_private(result, PERSON, str(tmp_path))
