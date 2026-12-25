"""An engine's input and output, checked on both sides (A5, B8, C2)."""

import gzip
import random
from pathlib import Path

import polars as pl
import pysam
import pytest

from imputation_fixtures import CONTIG, StubEngine, make_panel
from just_vcf.imputation.contract import ENGINE_ROWS, TARGET, EngineError, EngineJob, FailureReason, Panel
from just_vcf.imputation.engine_io import check_engine_rows, check_target, read_engine_rows, write_target

KEY = ["pos", "ref", "alt"]


@pytest.fixture
def panel(tmp_path: Path) -> tuple[Panel, pl.DataFrame, list[list[int]]]:
    made, haplotypes = make_panel(tmp_path / "panel")
    return made, pl.read_parquet(made.sites), haplotypes["P003"]


def target_of(sites: pl.DataFrame, person: list[list[int]], every: int = 3) -> pl.DataFrame:
    copies = [a + b for a, b in zip(*person, strict=True)]
    whole = sites.select("chrom", *KEY, pl.Series("copies", copies, dtype=pl.UInt8), (pl.int_range(pl.len()) + 1000).cast(pl.UInt32).alias("source_row"))
    return whole.gather_every(every).match_to_schema(TARGET)


def swapped(frame: pl.DataFrame, first: int) -> pl.DataFrame:
    order = list(range(frame.height))
    order[first], order[first + 1] = order[first + 1], order[first]
    return frame[order]


def trimmed(value: float, digits: int) -> str:
    return f"{value:.{digits}f}".rstrip("0").rstrip(".")


def engine_file(path: Path, sites: pl.DataFrame, target: pl.DataFrame, *, glimpse: bool = False, seed: int = 5) -> list[dict]:
    """A file as Beagle writes one when it imputes, or GLIMPSE2; and what each line says, as the numbers printed."""
    draw, digits, sent, lines, said = random.Random(seed), 3 if glimpse else 2, set(target.select(KEY).iter_rows()), [], []
    for pos, ref, alt in sites.select(KEY).iter_rows():
        ap = [round(draw.random(), digits) for _ in range(2)] if (pos, ref, alt) not in sent else [1.0, 0.0]
        gp = [round((1 - ap[0]) * (1 - ap[1]), digits), round(ap[0] * (1 - ap[1]) + ap[1] * (1 - ap[0]), digits)]
        gp.append(round(1 - sum(gp), digits))
        r2, imputed = round(draw.random(), 2), (pos, ref, alt) not in sent
        values = {"GT": f"{round(ap[0])}|{round(ap[1])}", "DS": trimmed(sum(ap), digits)}
        if not glimpse:
            values |= {"AP1": trimmed(ap[0], digits), "AP2": trimmed(ap[1], digits)}
        values["GP"] = ",".join(trimmed(p, digits) for p in gp)
        info = f"RAF=0.1;AF=0.2;INFO={r2}" if glimpse else f"DR2={r2:.2f};AF=0.1" + (";IMP" if imputed else "")
        lines.append(f"chr{CONTIG}\t{pos}\t{CONTIG}:{pos + 1}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t{info}\t{':'.join(values)}\t{':'.join(values.values())}")
        said.append(
            {
                "chrom": CONTIG, "pos": pos, "ref": ref, "alt": alt, "sent": not imputed, "imputed": imputed and not glimpse, "hap1": round(ap[0]), "hap2": round(ap[1]), "phased": True, "starts_set": False,
                "gp0": gp[0], "gp1": gp[1], "gp2": gp[2], "ap1": None if glimpse else ap[0], "ap2": None if glimpse else ap[1], "dosage": round(sum(ap), digits), "engine_r2": r2,
            }
        )
    write_file(path, lines)
    return said


def write_file(path: Path, lines: list[str], sample: str = "sample") -> Path:
    head = ["##fileformat=VCFv4.2", '##INFO=<ID=IMP,Number=0,Type=Flag,Description="Imputed marker">', f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"]
    path.write_bytes(gzip.compress(("\n".join(head + lines) + "\n").encode()))
    return path


def refused(reason: FailureReason, match: str, call, *args, **keywords) -> EngineError:
    with pytest.raises(EngineError, match=match) as caught:
        call(*args, **keywords)
    assert caught.value.reason is reason
    return caught.value


# --- what is sent ---


@pytest.mark.parametrize("likelihoods", [False, True])
def test_the_file_sent_says_what_the_target_says(tmp_path: Path, panel: tuple, likelihoods: bool) -> None:
    """A5, B2. Read back by pysam, whole and through the index."""
    _, sites, person = panel
    target = target_of(sites, person)
    path = write_target(target, tmp_path / "target.vcf.gz", contig_name="chr22", likelihoods=likelihoods)
    with pysam.VariantFile(str(path)) as file:
        assert list(file.header.samples) == ["sample"]
        assert file.header.contigs["chr22"].length == 50_818_468
        records = list(file)
        found = [(CONTIG, r.pos, r.ref, r.alts[0], sum(r.samples[0]["GT"])) for r in records]
        assert not any(r.samples[0].phased for r in records if None not in r.samples[0]["GT"] and len(set(r.samples[0]["GT"])) > 1)
        assert found == target.drop("source_row").rows()
        if likelihoods:
            assert all(r.samples[0]["PL"] == tuple(0 if i == sum(r.samples[0]["GT"]) else 255 for i in range(3)) for r in records)
        else:
            assert "PL" not in file.header.formats
        low, high = target["pos"][10], target["pos"][30]
        within = target.filter(pl.col("pos").is_between(low, high))
        assert [r.pos for r in file.fetch("chr22", low - 1, high)] == within["pos"].to_list()


def test_a_target_from_the_panel_passes(panel: tuple) -> None:
    _, sites, person = panel
    check_target(target_of(sites, person), sites)
    other_contig = sites.with_columns(pl.lit("21").alias("chrom"))
    check_target(target_of(sites, person, 1), pl.concat([other_contig, sites]))


def test_the_refusal_of_a_target_gives_source_rows_and_shows_no_allele(panel: tuple) -> None:
    """A5."""
    _, sites, person = panel
    good = target_of(sites, person)
    row = pl.int_range(pl.len())
    longer = good.with_columns(pl.when(row == 4).then(pl.lit("TTTTTTTT")).otherwise("alt").alias("alt"))
    bad = {
        "matching no record of the panel": (longer, [4]),
        "placed before a record the panel has earlier": (swapped(good, 7), [7]),
        "sent more than once": (pl.concat([good[:6], good[5:]]), [5]),
        "without 0, 1 or 2 copies": (good.with_columns(pl.when(row == 9).then(3).when(row == 11).then(None).otherwise("copies").cast(pl.UInt8).alias("copies")), [9, 11]),
    }
    for what, (target, places) in bad.items():
        error = refused(FailureReason.INPUT_INVALID, what, check_target, target, sites)
        assert error.source_rows == tuple(good["source_row"][place] for place in places), what
        assert all(str(row) in str(error) for row in error.source_rows) and "TTTTTTTT" not in str(error)


def test_a_target_of_nothing_of_two_contigs_or_of_another_shape_is_refused(panel: tuple) -> None:
    _, sites, person = panel
    good = target_of(sites, person)
    refused(FailureReason.INPUT_INVALID, "no marker", check_target, good.clear(), sites)
    two = pl.concat([good, good.with_columns(pl.lit("21").alias("chrom"))])
    refused(FailureReason.INPUT_INVALID, "more than one contig", check_target, two, sites)
    refused(FailureReason.INPUT_INVALID, "schema", check_target, good.drop("copies"), sites)


def test_a_file_is_not_written_from_a_row_without_a_genotype(tmp_path: Path, panel: tuple) -> None:
    _, sites, person = panel
    target = target_of(sites, person).with_columns(pl.when(pl.int_range(pl.len()) == 3).then(None).otherwise("copies").alias("copies"))
    refused(FailureReason.INPUT_INVALID, "copy number", write_target, target, tmp_path / "t.vcf.gz", contig_name="chr22")
    refused(FailureReason.INPUT_INVALID, "primary", write_target, target_of(sites, person), tmp_path / "t.vcf.gz", contig_name="chrUn_1")


# --- what comes back ---


@pytest.mark.parametrize("glimpse", [False, True])
def test_an_engines_file_is_read_as_printed(tmp_path: Path, panel: tuple, glimpse: bool) -> None:
    """B8, C2. The ids in the file name another position than their row, as the real panel's can: they are not read."""
    _, sites, person = panel
    target = target_of(sites, person)
    said = engine_file(tmp_path / "out.vcf.gz", sites, target, glimpse=glimpse)
    rows, decimals = read_engine_rows(tmp_path / "out.vcf.gz", target, chrom=CONTIG)
    assert rows.schema == ENGINE_ROWS and rows.equals(pl.DataFrame(said, schema=ENGINE_ROWS))
    assert decimals == (3 if glimpse else 2)
    assert rows.filter("sent").select(KEY).equals(target.select(KEY))
    check_engine_rows(rows, sites, decimals, need_haplotypes=not glimpse, marks_imputed=not glimpse)


def test_a_phasing_run_prints_no_probabilities_and_is_held_to_what_was_sent(tmp_path: Path, panel: tuple) -> None:
    """P2, C2: no decimals, not 0 decimals. Against the whole panel the same rows are incomplete."""
    _, sites, person = panel
    target = target_of(sites, person)
    lines = [f"chr{CONTIG}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t{gt}" for (pos, ref, alt), gt in zip(target.select(KEY).iter_rows(), ["0|1", "1|0", "0/1", ".|."] * target.height)]
    rows, decimals = read_engine_rows(write_file(tmp_path / "phased.vcf.gz", lines), target, chrom=CONTIG)
    assert decimals is None and rows["sent"].all() and not rows["imputed"].any()
    assert rows["starts_set"].to_list() == [False] * rows.height, "a missing order is not a break"
    assert rows.head(4).select("hap1", "hap2", "phased").rows() == [(0, 1, True), (1, 0, True), (0, 1, False), (None, None, True)]
    assert rows.select("gp0", "gp1", "gp2", "ap1", "ap2", "dosage", "engine_r2").null_count().row(0) == (rows.height,) * 7
    check_engine_rows(rows, target, decimals, need_haplotypes=False)
    refused(FailureReason.ENGINE_OUTPUT_INVALID, f"{sites.height - target.height} row\\(s\\) missing", check_engine_rows, rows, sites, decimals, need_haplotypes=False)


@pytest.mark.parametrize(("printed", "decimals"), [("1,0,0", 0), ("0.5,0.5,0", 1), ("0.25,0.7,0.05", 2), ("1,1.5e-4,0", 5), ("1,2E-3,0", 3)])
def test_the_decimals_are_the_most_printed(tmp_path: Path, panel: tuple, printed: str, decimals: int) -> None:
    """C2: trailing zeros are dropped, so one full value among short ones gives the precision."""
    _, sites, person = panel
    lines = [f"22\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT:GP\t0|0:{'1,0,0' if i else printed}" for i, (pos, ref, alt) in enumerate(sites.select(KEY).iter_rows())]
    assert read_engine_rows(write_file(tmp_path / "x.vcf.gz", lines), target_of(sites, person), chrom=CONTIG)[1] == decimals


def test_a_file_that_is_not_the_answer_is_refused(tmp_path: Path, panel: tuple) -> None:
    """B8. The message names the file, never a line of it."""
    _, sites, person = panel
    target = target_of(sites, person)
    path = tmp_path / "out.vcf.gz"
    good = "chr22\t20000000\t.\tA\tC\t.\t.\t.\tGT:DS:GP\t0|1:1:0,1,0"

    def reads_badly(match: str) -> None:
        error = refused(FailureReason.ENGINE_OUTPUT_INVALID, match, read_engine_rows, path, target, chrom=CONTIG)
        assert "20000000" not in str(error) and "0|" not in str(error)

    reads_badly("wrote no")
    write_file(path, [good])
    assert read_engine_rows(path, target, chrom=CONTIG)[0].height == 1
    path.write_bytes(path.read_bytes()[:-20])
    reads_badly("whole gzip")
    path.write_bytes(b"not gzip")
    reads_badly("whole gzip")
    path.write_bytes(gzip.compress(good.encode()))
    reads_badly("no VCF header")
    write_file(path, [good], sample="another")
    reads_badly("one sample")
    write_file(path, [good + "\t0|0:0:1,0,0"], sample="sample\tsecond")
    reads_badly("one sample")
    for broken, match in (
        (good.replace("chr22", "chr21"), "another contig"),
        (good.replace("20000000", "x"), "readable position"),
        (good.replace("0|1", "0|2"), "two copies"),
        (good.replace("0|1", "1"), "two copies"),
        (good.replace("0,1,0", "0,1"), "three numbers"),
        (good.replace("0,1,0", "0,1,0,0"), "three numbers"),
        (good.replace("0,1,0", "0,nan,0"), "no number"),
        (good.replace(":1:", ":one:"), "no number"),
        (good + "\t0|0", "10 columns"),
        (good.replace("GT:DS:GP", "DS:GP").replace("0|1:", ""), "no GT"),
    ):
        write_file(path, [broken])
        reads_badly(match)
    write_file(path, [good, good.replace("GT:DS:GP", "GT:GP:DS")])
    reads_badly("one FORMAT")
    write_file(path, [])
    empty, decimals = read_engine_rows(path, target, chrom=CONTIG)
    assert empty.is_empty() and empty.schema == ENGINE_ROWS and decimals is None
    refused(FailureReason.ENGINE_OUTPUT_INVALID, "no rows", check_engine_rows, empty, sites, None, need_haplotypes=False)


def test_a_phase_set_the_file_names_is_not_joined_to_another(tmp_path: Path) -> None:
    """P2, P3: a change of `PS` from one ordered heterozygote to the next is a break; what stands between them says nothing."""
    samples = ["0|1:10", "0|0:20", "1|0:10", "0/1:20", "0|1:10", "0|1:20", "1|1:.", "1|0:20", "0|1:.", "0|1:.", "0|1:10"]
    lines = [f"chr22\t{1000 + i}\t.\tA\tC\t.\t.\t.\tGT:PS\t{sample}" for i, sample in enumerate(samples)]
    target = pl.DataFrame(schema=TARGET)
    rows, _ = read_engine_rows(write_file(tmp_path / "out.vcf.gz", lines), target, chrom=CONTIG)
    assert rows.filter("starts_set")["pos"].to_list() == [1005, 1008, 1010]
    unnamed = [line.rsplit(":", 1)[0] + ":." for line in lines]
    rows, _ = read_engine_rows(write_file(tmp_path / "none.vcf.gz", unnamed), target, chrom=CONTIG)
    assert not rows["starts_set"].any(), "the control: a declared field that names nothing"


@pytest.mark.parametrize("field", ["PSL", "HP", "PID"])
def test_a_phase_set_named_in_another_field_is_refused(tmp_path: Path, field: str) -> None:
    line = f"chr22\t1000\t.\tA\tC\t.\t.\t.\tGT:{field}\t0|1:"
    target = pl.DataFrame(schema=TARGET)
    error = refused(FailureReason.ENGINE_OUTPUT_INVALID, "phase set", read_engine_rows, write_file(tmp_path / "out.vcf.gz", [line + "secret"]), target, chrom=CONTIG)
    assert "secret" not in str(error)
    assert read_engine_rows(write_file(tmp_path / "none.vcf.gz", [line + ".,."]), target, chrom=CONTIG)[0].height == 1


def stub_rows(panel: tuple, tmp_path: Path, **switches) -> pl.DataFrame:
    made, sites, person = panel
    job = EngineJob(panel=made.contigs[CONTIG], target=target_of(sites, person), genetic_map=None, folder=tmp_path, impute=True, seed=1)
    return StubEngine(sites, person, **switches).run(job).rows


def test_a_whole_answer_passes_and_each_broken_promise_is_refused(tmp_path: Path, panel: tuple) -> None:
    """B8. The stub's own answer is the control; each other case differs from it in one thing."""
    _, sites, _ = panel
    rows = stub_rows(panel, tmp_path)
    check_engine_rows(rows, sites, 2, need_haplotypes=True)
    at = rows.with_row_index("i").filter("imputed")["i"][5]
    row = pl.int_range(pl.len()) == at

    def put(name: str, value: float | None) -> pl.DataFrame:
        return rows.with_columns(pl.when(row).then(pl.lit(value)).otherwise(name).cast(ENGINE_ROWS[name]).alias(name))

    broken = {
        "without all three genotype probabilities": stub_rows(panel, tmp_path, leave_out_probabilities=True),
        "filled in without the engine's mark": stub_rows(panel, tmp_path, unmarked=True),
        r"1 row\(s\) missing": rows.filter(~row),
        "returned more than once": pl.concat([rows[: at + 1], rows[at:]]),
        "that were not asked for": put("pos", 1),
        "another order": swapped(rows, at),
        "imputed without a genotype": put("hap2", None),
        "1 row.* without all three genotype probabilities": put("gp1", None),
        "without both haplotype probabilities": put("ap2", None),
        "without a dosage": put("dosage", None),
        "outside its range": put("gp0", -0.01),
        "2 contigs": put("chrom", None).with_columns(pl.col("chrom").fill_null("21")),
    }
    for match, answer in broken.items():
        refused(FailureReason.ENGINE_OUTPUT_INVALID, match, check_engine_rows, answer, sites, 2, need_haplotypes=True)
    check_engine_rows(put("ap2", None), sites, 2, need_haplotypes=False)
    refused(FailureReason.ENGINE_OUTPUT_INVALID, "missing", check_engine_rows, rows, pl.concat([sites, sites[-1:].with_columns(pos=pl.col("pos") + 1)]), 2, need_haplotypes=True)


def test_an_engine_that_marks_nothing_has_its_unsent_rows_held_as_imputed(tmp_path: Path, panel: tuple) -> None:
    """B8, for GLIMPSE2: saying so lifts the mark, not the probabilities."""
    _, sites, _ = panel
    check_engine_rows(stub_rows(panel, tmp_path, unmarked=True), sites, 2, need_haplotypes=True, marks_imputed=False)
    bare = stub_rows(panel, tmp_path, unmarked=True, leave_out_probabilities=True)
    refused(FailureReason.ENGINE_OUTPUT_INVALID, "probabilities", check_engine_rows, bare, sites, 2, need_haplotypes=False, marks_imputed=False)


def test_only_records_of_one_position_may_change_places_and_only_where_allowed(tmp_path: Path, panel: tuple) -> None:
    """GLIMPSE2 moves records within a position. Two positions changing places is refused either way."""
    _, sites, _ = panel
    rows = stub_rows(panel, tmp_path)
    twice = next(i for i in range(rows.height - 1) if rows["pos"][i] == rows["pos"][i + 1])
    apart = next(i for i in range(rows.height - 1) if rows["pos"][i] != rows["pos"][i + 1])
    refused(FailureReason.ENGINE_OUTPUT_INVALID, "another order", check_engine_rows, swapped(rows, twice), sites, 2, need_haplotypes=True)
    check_engine_rows(swapped(rows, twice), sites, 2, need_haplotypes=True, order_within_position=False)
    refused(FailureReason.ENGINE_OUTPUT_INVALID, "another order", check_engine_rows, swapped(rows, apart), sites, 2, need_haplotypes=True, order_within_position=False)


@pytest.mark.parametrize(
    ("values", "decimals", "match"),
    [
        ({"gp0": 0.33, "gp1": 0.33, "gp2": 0.33, "dosage": 1.0}, 2, None),
        ({"gp0": 0.33, "gp1": 0.33, "gp2": 0.32, "dosage": 0.98}, 2, "sum to 1"),
        ({"gp0": 0.443, "gp1": 0.556, "gp2": 0.001, "dosage": 0.555}, 3, None),
        ({"gp0": 0.443, "gp1": 0.556, "gp2": 0.001, "dosage": 0.554}, 3, "dosage disagrees with the genotype"),
        ({"gp0": 0.0, "gp1": 0.0, "gp2": 0.0, "dosage": 0.0}, 0, "sum to 1"),
        ({"gp0": 0.25, "gp1": 0.5, "gp2": 0.25, "ap1": 0.5, "ap2": 0.49, "dosage": 1.0}, 2, None),
        ({"gp0": 0.5, "gp1": 0.0, "gp2": 0.5, "ap1": 1.0, "ap2": 0.0, "dosage": 1.0}, 2, "do not follow from the haplotype"),
        ({"gp0": 0.5, "gp1": 0.0, "gp2": 0.5, "ap1": 0.5, "ap2": 0.5, "dosage": 1.0}, 2, "do not follow from the haplotype"),
        ({"gp0": 0.0, "gp1": 1.0, "gp2": 0.0, "ap1": 1.0, "ap2": 0.0, "dosage": 1.0}, 0, None),
        ({"gp0": 0.01, "gp1": 0.98, "gp2": 0.01, "ap1": 0.99, "ap2": 0.01, "dosage": 1.0}, 2, None),
        ({"gp0": 0.03, "gp1": 0.94, "gp2": 0.03, "ap1": 0.99, "ap2": 0.01, "dosage": 1.0}, 2, "do not follow from the haplotype"),
        ({"gp0": 0.25, "gp1": 0.5, "gp2": 0.25, "ap1": 0.5, "ap2": 0.48, "dosage": 1.0}, 2, "dosage disagrees with the haplotype"),
    ],
)
def test_probabilities_may_miss_by_rounding_and_no_more(values: dict[str, float], decimals: int, match: str | None) -> None:
    """B8, C2: each accepted case has a neighbour one step further that is refused. With no decimals printed there is no rounding to forgive."""
    row = {"chrom": CONTIG, "pos": 1, "ref": "A", "alt": "C", "sent": False, "imputed": True, "hap1": 0, "hap2": 1, "phased": True, **values}
    rows = pl.DataFrame([{name: row.get(name) for name in ENGINE_ROWS.names()}], schema=ENGINE_ROWS)
    if match is None:
        check_engine_rows(rows, rows, decimals, need_haplotypes=False)
    else:
        refused(FailureReason.ENGINE_OUTPUT_INVALID, match, check_engine_rows, rows, rows, decimals, need_haplotypes=False)


def test_every_answer_two_copies_can_give_passes_however_it_was_rounded() -> None:
    """C2: true chances drawn at random, each number rounded by itself to the nearest, as Beagle does. The control: a record
    whose haplotype chances are another's is refused in most cases."""
    draw = random.Random(11)
    for digits in (2, 3):
        true = [(draw.random(), draw.random()) for _ in range(20_000)] + [(draw.choice((0, 0.004, 0.005, 0.5, 0.995, 1)), draw.random()) for _ in range(2_000)]
        rows = pl.DataFrame({"a": [a for a, _ in true], "b": [b for _, b in true]}).select(
            pl.lit(CONTIG).alias("chrom"), pl.int_range(1, pl.len() + 1).alias("pos"), pl.lit("A").alias("ref"), pl.lit("C").alias("alt"),
            pl.lit(False).alias("sent"), pl.lit(True).alias("imputed"), pl.lit(0).alias("hap1"), pl.lit(1).alias("hap2"), pl.lit(True).alias("phased"), pl.lit(False).alias("starts_set"),
            ((1 - pl.col("a")) * (1 - pl.col("b"))).round(digits).alias("gp0"), (pl.col("a") + pl.col("b") - 2 * pl.col("a") * pl.col("b")).round(digits).alias("gp1"),
            (pl.col("a") * pl.col("b")).round(digits).alias("gp2"), pl.col("a").round(digits).alias("ap1"), pl.col("b").round(digits).alias("ap2"),
            (pl.col("a") + pl.col("b")).round(digits).alias("dosage"), pl.lit(None).alias("engine_r2"),
        ).select(ENGINE_ROWS.names()).cast(dict(ENGINE_ROWS))
        check_engine_rows(rows, rows, digits, need_haplotypes=True)
        others = rows.with_columns(pl.col("ap1", "ap2").shift(1).fill_null(0))
        error = refused(FailureReason.ENGINE_OUTPUT_INVALID, "do not follow", check_engine_rows, others, rows, digits, need_haplotypes=True)
        assert int(str(error).split(" row(s) whose genotype probabilities do not follow")[0].split()[-1]) > 0.9 * rows.height
