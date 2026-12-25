"""Beagle behind the engine interface (`just_vcf.imputation.beagle`): its command line, what it refuses, what it checks.

Synthetic people only. Most tests hand the adapter a small VCF written here in Beagle's form in place of a run; the
last ones run the user's own jar on the synthetic panel (opt-in, `JUST_VCF_IMPUTATION_DIR`).
"""

import gzip
import hashlib
from pathlib import Path

import polars as pl
import pysam.bcftools
import pytest
from imputation_fixtures import CONTIG, make_panel

from just_vcf.imputation import beagle
from just_vcf.imputation.beagle import BEAGLE_SHA256, Beagle
from just_vcf.imputation.contract import TARGET, Engine, EngineError, EngineJob, FailureReason, Panel, ProgramRun
from just_vcf.imputation.runner import redact

PERSON = "P003"
KEY = ["chrom", "pos", "ref", "alt"]
FAKE_JAR = b"not a program"
FAKE_DIGEST = hashlib.sha256(FAKE_JAR).hexdigest()


def _target(panel: Panel, haplotypes: dict[str, list[list[int]]], every: int = 3) -> pl.DataFrame:
    first, second = haplotypes[PERSON]
    return (
        pl.read_parquet(panel.sites)
        .select(KEY)
        .with_columns(
            pl.Series("copies", [a + b for a, b in zip(first, second, strict=True)], dtype=pl.UInt8),
            pl.int_range(100, 100 + pl.len(), dtype=pl.UInt32).alias("source_row"),
        )
        .gather_every(every)
        .select(TARGET.names())
    )


def _output_lines(sites: pl.DataFrame, target: pl.DataFrame, haplotypes: list[list[int]], *, impute: bool) -> list[str]:
    """The records Beagle would write: every site with chances when imputing, the sent ones with `GT` alone when phasing."""
    sent = set(target.select(KEY).iter_rows())
    lines = []
    for i, key in enumerate(sites.select(KEY).iter_rows()):
        a, b = haplotypes[0][i], haplotypes[1][i]
        site = f"chr{key[0]}\t{key[1]}\t.\t{key[2]}\t{key[3]}\t."
        if not impute:
            if key in sent:
                lines.append(f"{site}\t.\t.\tGT\t{a}|{b}")
            continue
        chances = ",".join(str(int(a + b == copies)) for copies in range(3))
        flag = "" if key in sent else ";IMP"
        lines.append(f"{site}\tPASS\tDR2=1.00;AF=0.5000{flag}\tGT:DS:AP1:AP2:GP\t{a}|{b}:{a + b}:{a}:{b}:{chances}")
    return lines


def _write_output(path: Path, lines: list[str]) -> None:
    head = [
        "##fileformat=VCFv4.2",
        '##source="beagle.27Feb25.75f.jar"',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Estimated ALT Allele Frequencies">',
        '##INFO=<ID=DR2,Number=A,Type=Float,Description="Dosage R-Squared">',
        '##INFO=<ID=IMP,Number=0,Type=Flag,Description="Imputed marker">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DS,Number=A,Type=Float,Description="estimated ALT dose">',
        '##FORMAT=<ID=AP1,Number=A,Type=Float,Description="estimated ALT dose on first haplotype">',
        '##FORMAT=<ID=AP2,Number=A,Type=Float,Description="estimated ALT dose on second haplotype">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Estimated Genotype Probability">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample",
    ]
    path.write_bytes(gzip.compress(("\n".join(head + lines) + "\n").encode()))


class FakeRun:
    """Stands where the program would run: keeps the arguments, writes the lines it was given, or fails with a text."""

    def __init__(self) -> None:
        self.argv: list[str] = []
        self.target_text = ""
        self.lines: list[str] | None = None
        self.raises: EngineError | None = None
        self.exit_code, self.stderr = 0, ""

    def __call__(self, argv: list[str], *, folder: Path, env: dict[str, str] | None = None, timeout_s: float | None = None) -> ProgramRun:
        self.argv = list(argv)
        named = dict(part.split("=", 1) for part in argv if "=" in part)
        self.target_text = gzip.decompress(Path(named["gt"]).read_bytes()).decode()
        if self.raises is not None:
            raise self.raises
        if self.lines is not None:
            _write_output(Path(f"{named['out']}.vcf.gz"), self.lines)
        return ProgramRun(argv=tuple(argv), exit_code=self.exit_code, seconds=0.0, peak_memory_mb=None, offline=True, stderr_tail=self.stderr)


@pytest.fixture
def fake_java(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A `java` that prints Beagle's first line and leaves a file behind, to show that it was started."""
    monkeypatch.setattr(beagle, "offline_prefix", lambda: [])
    script = tmp_path / "java.sh"
    script.write_text(f"#!/bin/sh\ntouch '{tmp_path}/started'\necho 'beagle.27Feb25.75f.jar (version 5.5)'\necho 'Usage: java -jar'\n")
    script.chmod(0o755)
    return script


@pytest.fixture
def jar(tmp_path: Path) -> Path:
    path = tmp_path / "some.jar"
    path.write_bytes(FAKE_JAR)
    return path


@pytest.fixture
def engine(jar: Path, fake_java: Path) -> Beagle:
    return Beagle(jar, str(fake_java), expected_sha256=FAKE_DIGEST)


@pytest.fixture
def fake_run(monkeypatch: pytest.MonkeyPatch) -> FakeRun:
    run = FakeRun()
    monkeypatch.setattr(beagle, "run_program", run)
    return run


@pytest.fixture
def people(tmp_path: Path) -> tuple[Panel, dict[str, list[list[int]]]]:
    return make_panel(tmp_path / "panel")


@pytest.fixture
def job(people: tuple[Panel, dict[str, list[list[int]]]], tmp_path: Path) -> EngineJob:
    panel, haplotypes = people
    folder = tmp_path / "job"
    folder.mkdir()
    return EngineJob(panel=panel.contigs[CONTIG], target=_target(panel, haplotypes), genetic_map=None, folder=folder, impute=True, seed=7, threads=2)


def _lines(people: tuple[Panel, dict[str, list[list[int]]]], job: EngineJob) -> list[str]:
    panel, haplotypes = people
    return _output_lines(pl.read_parquet(panel.sites), job.target, haplotypes[PERSON], impute=job.impute)


def _refused(engine: Beagle, job: EngineJob, **more: bool) -> EngineError:
    with pytest.raises(EngineError) as caught:
        engine.run(job, **more)
    return caught.value


# --- finding the program ---------------------------------------------------------------------------


def test_a_missing_jar_is_refused_with_how_to_install_it(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B2: nothing is fetched; the message says where the program comes from and where to put it."""
    monkeypatch.setenv("JUST_VCF_IMPUTATION_DIR", "")
    for given in (None, tmp_path / "absent.jar"):
        with pytest.raises(EngineError) as caught:
            Beagle(given)
        assert caught.value.reason is FailureReason.ENGINE_NOT_FOUND
        assert "faculty.washington.edu/browning/beagle" in str(caught.value) and "JUST_VCF_IMPUTATION_DIR" in str(caught.value)


def test_a_missing_java_is_refused_and_named(tmp_path: Path, jar: Path) -> None:
    """B2."""
    with pytest.raises(EngineError) as caught:
        Beagle(jar, str(tmp_path / "no-java"), expected_sha256=FAKE_DIGEST)
    assert caught.value.reason is FailureReason.ENGINE_NOT_FOUND and "Java 8 or later" in str(caught.value)


def test_the_jar_is_found_in_the_imputation_folder(tmp_path: Path, fake_java: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B2: without a path, `$JUST_VCF_IMPUTATION_DIR/bin/beagle.jar`; the version is the program's own first line."""
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin" / "beagle.jar").write_bytes(FAKE_JAR)
    monkeypatch.setenv("JUST_VCF_IMPUTATION_DIR", str(tmp_path))
    found = Beagle(java=str(fake_java), expected_sha256=FAKE_DIGEST)
    assert found.jar == tmp_path / "bin" / "beagle.jar"
    assert found.version == "5.5 (27Feb25.75f)"
    assert isinstance(found, Engine)


def test_a_jar_with_another_digest_is_never_started(tmp_path: Path, jar: Path, fake_java: Path) -> None:
    """docs/TRUST.md: the pinned digest is the default, and the digest is looked at before the program runs."""
    with pytest.raises(EngineError) as caught:
        Beagle(jar, str(fake_java))
    assert caught.value.reason is FailureReason.ENGINE_CHANGED
    assert BEAGLE_SHA256 in str(caught.value) and FAKE_DIGEST in str(caught.value)
    assert not (tmp_path / "started").exists()
    Beagle(jar, str(fake_java), expected_sha256=FAKE_DIGEST)
    assert (tmp_path / "started").exists(), "the control: an accepted jar is started"


def test_a_jar_swapped_after_it_was_accepted_is_refused(engine: Beagle, job: EngineJob, fake_run: FakeRun) -> None:
    """docs/TRUST.md: the digest is looked at again before every run."""
    engine.jar.write_bytes(FAKE_JAR + b", and changed")
    assert _refused(engine, job).reason is FailureReason.ENGINE_CHANGED
    assert not fake_run.argv


def test_a_program_that_is_not_beagle_or_a_java_too_old_is_refused(jar: Path, fake_java: Path) -> None:
    """B2."""
    fake_java.write_text("#!/bin/sh\necho 'something else 1.0'\n")
    with pytest.raises(EngineError) as other:
        Beagle(jar, str(fake_java), expected_sha256=FAKE_DIGEST)
    fake_java.write_text("#!/bin/sh\necho 'java.lang.UnsupportedClassVersionError' >&2\nexit 1\n")
    with pytest.raises(EngineError) as old:
        Beagle(jar, str(fake_java), expected_sha256=FAKE_DIGEST)
    assert (other.value.reason, old.value.reason) == (FailureReason.ENGINE_REJECTED, FailureReason.ENGINE_NOT_FOUND)


# --- the command line ------------------------------------------------------------------------------


def test_imputing_asks_for_every_chance_by_name(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """B7, B8: the chances, the seed and the thread count are arguments, never the engine's defaults."""
    fake_run.lines = _lines(people, job)
    result = engine.run(job)
    assert {"impute=true", "gp=true", "ap=true", "seed=7", "nthreads=2"} <= set(fake_run.argv)
    assert not any(part.startswith(("map=", "window=", "chrom=")) for part in fake_run.argv)
    assert result.settings["seed"] == "7" and result.settings["map"] == "none"


def test_every_path_in_the_arguments_is_inside_the_job_folder(engine: Beagle, job: EngineJob, people: tuple, tmp_path: Path, fake_run: FakeRun) -> None:
    """B6: Java's temporary files and crash report too; the settings name no path at all."""
    genetic_map = tmp_path / "some.map"
    genetic_map.write_text("chr22 . 0.0 20000000\nchr22 . 1.0 21000000\n")
    fake_run.lines = _lines(people, job)
    result = engine.run(job.model_copy(update={"genetic_map": genetic_map}))
    paths = [part.split("=", 1)[-1] for part in fake_run.argv[1:] if "/" in part]
    assert len(paths) == 7  # temporary files, crash report, jar, gt, ref, out, map
    assert all(Path(path).is_relative_to(job.folder) for path in paths)
    assert not any("/" in value for value in result.settings.values())
    assert result.vcf.is_relative_to(job.folder)


def test_phasing_does_not_impute(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """B2, P1: `impute=false`, no chances asked for, and the sent places back with their genotypes."""
    phasing = job.model_copy(update={"impute": False})
    fake_run.lines = _lines(people, phasing)
    result = engine.run(phasing)
    assert "impute=false" in fake_run.argv and not {"gp=true", "ap=true"} & set(fake_run.argv)
    assert result.rows.select(KEY).equals(job.target.select(KEY))
    assert result.rows["phased"].all() and result.rows["gp1"].is_null().all()
    assert (result.rows["hap1"] + result.rows["hap2"]).to_list() == job.target["copies"].to_list()


@pytest.mark.parametrize(("asked", "passed"), [(0.5, 2.2), (2.2, 2.2), (10.0, 10.0)])
def test_a_window_is_never_below_what_the_overlap_allows(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun, asked: float, passed: float) -> None:
    """B3: the retry's window is raised to 1.1 times the overlap, and the settings say what was used."""
    fake_run.lines = _lines(people, job)
    result = engine.run(job.model_copy(update={"window_cm": asked}))
    assert {f"window={passed}", "overlap=2.0"} <= set(fake_run.argv)
    assert result.settings["window"] == str(passed)


def test_the_heap_leaves_room_under_the_users_limit(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """B3: the limit is the whole process's. One that leaves no heap is refused before anything runs."""
    assert _refused(engine, job.model_copy(update={"memory_gb": 1.2})).reason is FailureReason.OUT_OF_MEMORY
    assert not fake_run.argv
    fake_run.lines = _lines(people, job)
    engine.run(job.model_copy(update={"memory_gb": 4.0}))
    heap = next(int(part.removeprefix("-Xmx").removesuffix("m")) for part in fake_run.argv if part.startswith("-Xmx"))
    assert 0 < heap < 4.0 * 1024


def test_a_region_limits_what_is_sent_and_what_must_come_back(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """The records at both ends belong to the region; none outside is sent or missed."""
    positions = job.target["pos"].unique().sort()
    region = (positions[5], positions[20])
    inside = [line for line in _lines(people, job) if region[0] <= int(line.split("\t")[1]) <= region[1]]
    fake_run.lines = inside
    result = engine.run(job.model_copy(update={"region": region}))
    assert f"chrom=chr{CONTIG}:{region[0]}-{region[1]}" in fake_run.argv
    sent = [int(line.split("\t")[1]) for line in fake_run.target_text.splitlines() if not line.startswith("#")]
    assert (min(sent), max(sent)) == region
    assert result.rows.height == len(inside)
    fake_run.lines = inside[1:]
    assert _refused(engine, job.model_copy(update={"region": region})).reason is FailureReason.ENGINE_OUTPUT_INVALID


# --- what is refused before the run ----------------------------------------------------------------


@pytest.mark.parametrize("markers", [0, 1])
def test_too_few_markers_are_refused_before_the_run(engine: Beagle, job: EngineJob, fake_run: FakeRun, markers: int) -> None:
    """Beagle itself stops on a window with one position."""
    assert _refused(engine, job.model_copy(update={"target": job.target.head(markers)})).reason is FailureReason.TOO_FEW_MARKERS
    assert not fake_run.argv


def test_a_marker_the_panel_does_not_hold_is_refused_before_the_run(engine: Beagle, job: EngineJob, fake_run: FakeRun) -> None:
    """A5: Beagle would drop it in silence."""
    moved = job.target.with_columns(pl.when(pl.int_range(pl.len()) == 4).then(pl.col("pos") + 1).otherwise(pl.col("pos")).alias("pos"))
    refused = _refused(engine, job.model_copy(update={"target": moved}))
    assert refused.reason is FailureReason.INPUT_INVALID
    assert refused.source_rows == (moved["source_row"][4],)
    assert not fake_run.argv


def test_a_single_copy_is_written_twice(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """DESIGN section 6: on a one-copy region 1 copy is sent as both alleles, and 2 copies cannot be right."""
    single = job.target.with_columns(pl.col("copies").clip(upper_bound=1))
    assert single["copies"].n_unique() == 2
    panel, haplotypes = people
    one = [max(a, b) for a, b in zip(*haplotypes[PERSON], strict=True)]
    fake_run.lines = _output_lines(pl.read_parquet(panel.sites), single, [one, one], impute=True)
    engine.run(job.model_copy(update={"target": single, "one_copy": True}))
    written = [line.split("\t")[9].split(":")[0].replace("|", "/") for line in fake_run.target_text.splitlines() if not line.startswith("#")]
    assert written == ["1/1" if copies else "0/0" for copies in single["copies"]]
    twos = job.target.filter(pl.col("copies") == 2)["source_row"].to_list()
    refused = _refused(engine, job.model_copy(update={"one_copy": True}))
    assert refused.reason is FailureReason.INPUT_INVALID and list(refused.source_rows) == twos and twos


def test_a_panel_file_beagle_cannot_use_is_refused(engine: Beagle, job: EngineJob, tmp_path: Path, fake_run: FakeRun) -> None:
    """A BCF, and a file that does not hold the records its panel counted."""
    bcf = tmp_path / "panel.bcf"
    pysam.bcftools.view("-Ob", "-o", str(bcf), str(job.panel.path), catch_stdout=False)
    as_bcf = job.panel.model_copy(update={"path": bcf, "sha256": "1" * 64})
    short = job.panel.model_copy(update={"records": job.panel.records + 1, "sha256": "2" * 64})
    for panel in (as_bcf, short):
        assert _refused(engine, job.model_copy(update={"panel": panel})).reason is FailureReason.INPUT_INVALID
    assert not fake_run.argv


# --- what is checked after the run -----------------------------------------------------------------


def test_the_chances_are_kept_as_printed(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """B8, C2: one uncertain record among the sure ones; the decimals are the file's."""
    lines = _lines(people, job)
    at = next(i for i, line in enumerate(lines) if ";IMP" in line)
    lines[at] = "\t".join([*lines[at].split("\t")[:9], "0|1:0.85:0.25:0.6:0.3,0.55,0.15"])
    fake_run.lines = lines
    result = engine.run(job)
    row = result.rows.row(at, named=True)
    assert [round(row[name], 4) for name in ("gp0", "gp1", "gp2", "ap1", "ap2", "dosage")] == [0.3, 0.55, 0.15, 0.25, 0.6, 0.85]
    assert (row["sent"], row["imputed"]) == (False, True)
    assert result.decimals == 2
    assert result.rows["sent"].sum() == job.target.height


@pytest.mark.parametrize("field", ["AP1", "AP2", "GP"])
@pytest.mark.parametrize("records", ["one", "all"])
def test_an_output_without_a_chance_field_fails(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun, field: str, records: str) -> None:
    """T9 (B8, C1): never a best guess in place of the chances, not even for one record."""
    lines = _lines(people, job)
    imputed = [i for i, line in enumerate(lines) if ";IMP" in line]
    for i in imputed if records == "all" else imputed[:1]:
        parts = lines[i].split("\t")
        kept = [(name, value) for name, value in zip(parts[8].split(":"), parts[9].split(":"), strict=True) if name != field]
        lines[i] = "\t".join([*parts[:8], ":".join(name for name, _ in kept), ":".join(value for _, value in kept)])
    fake_run.lines = lines
    assert _refused(engine, job).reason is FailureReason.ENGINE_OUTPUT_INVALID


def test_an_imputed_output_with_a_record_missing_or_wrongly_marked_fails(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """DESIGN sections 4 and 5: every panel record, and nothing filled in without its mark."""
    lines = _lines(people, job)
    imputed = next(i for i, line in enumerate(lines) if ";IMP" in line)
    sent = next(i for i, line in enumerate(lines) if ";IMP" not in line)
    broken = {
        "missing": lines[:imputed] + lines[imputed + 1 :],
        "unmarked": [line.replace(";IMP", "") if i == imputed else line for i, line in enumerate(lines)],
        "sent but marked": [line.replace("AF=0.5000", "AF=0.5000;IMP") if i == sent else line for i, line in enumerate(lines)],
    }
    for what, changed in broken.items():
        fake_run.lines = changed
        assert _refused(engine, job).reason is FailureReason.ENGINE_OUTPUT_INVALID, what
    fake_run.lines = lines
    assert engine.run(job).rows.height == job.panel.records


def test_a_phased_output_holds_the_records_sent_and_no_other(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """Beagle drops a place without a word, so each one sent is looked for."""
    phasing = job.model_copy(update={"impute": False})
    lines = _lines(people, phasing)
    panel, _ = people
    unsent = pl.read_parquet(panel.sites).join(job.target, on=KEY, how="anti").tail(1).row(0, named=True)
    extra = f"chr{CONTIG}\t{unsent['pos']}\t.\t{unsent['ref']}\t{unsent['alt']}\t.\t.\t.\tGT\t0|0"
    for changed in (lines[:-1], lines[:3] + lines[4:], [*lines, extra]):
        fake_run.lines = changed
        assert _refused(engine, phasing).reason is FailureReason.ENGINE_OUTPUT_INVALID
    fake_run.lines = lines
    assert engine.run(phasing).rows.height == job.target.height


def test_an_earlier_runs_output_is_never_read_as_this_ones(engine: Beagle, job: EngineJob, people: tuple, fake_run: FakeRun) -> None:
    """B5: a second run in the same job folder, which writes nothing, fails."""
    fake_run.lines = _lines(people, job)
    engine.run(job)
    fake_run.lines = None
    assert _refused(engine, job).reason is FailureReason.ENGINE_OUTPUT_INVALID


# --- a run that stopped ----------------------------------------------------------------------------

STOPPED = [
    ("Terminating due to java.lang.OutOfMemoryError: Java heap space", FailureReason.OUT_OF_MEMORY),
    ("java.lang.IllegalArgumentException: Window has only one position: CHROM=chr22 POS=20000000", FailureReason.TOO_FEW_MARKERS),
    ("java.lang.IllegalArgumentException: The window ending at chr22:65000025\ncontains no reference markers", FailureReason.TOO_FEW_MARKERS),
    ("The reference and target VCF files contain no markers in common in the window: \nchr22:1-2", FailureReason.TOO_FEW_MARKERS),
    ("something never seen before", FailureReason.ENGINE_REJECTED),
]


@pytest.mark.parametrize("raised", [True, False], ids=["raised", "returned"])
@pytest.mark.parametrize(("words", "reason"), STOPPED)
def test_beagles_own_words_give_the_reason(engine: Beagle, job: EngineJob, fake_run: FakeRun, words: str, reason: FailureReason, raised: bool) -> None:
    """DESIGN section 4: memory, too few markers and any other refusal are told apart. The words are those Beagle printed when made to fail."""
    fake_run.raises = EngineError(FailureReason.ENGINE_REJECTED, words) if raised else None
    fake_run.exit_code, fake_run.stderr = 1, words
    assert _refused(engine, job).reason is reason


def test_a_refused_record_is_named_by_its_row_and_not_quoted(engine: Beagle, job: EngineJob, fake_run: FakeRun) -> None:
    """A5, B6: the engine quotes the record and an allele. The runner takes such a line out of its message and leaves it in the
    job folder; the refusal holds the source row alone."""
    row = job.target.row(6, named=True)
    same_place = job.target.filter(pl.col("pos") == row["pos"])["source_row"].to_list()
    quoted = f'ERROR: Invalid allele [9] at character 35 in record "chr22\t{row["pos"]}\t.\t{row["ref"]}\t{row["alt"]}\t..."'
    message = redact(quoted, job.folder)
    assert str(row["pos"]) not in message
    fake_run.raises = EngineError(FailureReason.ENGINE_REJECTED, message)
    assert _refused(engine, job).source_rows == (), "the control: the runner's message alone names no row"
    (job.folder / "run-1.stderr").write_text(quoted + "\n")
    refused = _refused(engine, job)
    assert refused.reason is FailureReason.ENGINE_REJECTED and list(refused.source_rows) == same_place
    assert "[9]" not in str(refused) and str(row["pos"]) not in str(refused)


def test_a_reason_the_runner_already_knows_is_kept(engine: Beagle, job: EngineJob, fake_run: FakeRun) -> None:
    """B3, B6."""
    for reason in (FailureReason.TIMED_OUT, FailureReason.NO_ISOLATION, FailureReason.OUT_OF_MEMORY):
        fake_run.raises = EngineError(reason, "as the runner said")
        assert _refused(engine, job) is fake_run.raises


# --- the real program ------------------------------------------------------------------------------


def test_the_real_beagle_imputes_and_phases_a_synthetic_person(imputation_dir: Path, people: tuple, tmp_path: Path) -> None:
    """B1, B7, B8 with the user's own jar: one person, all chances back, the same bytes of content for the same seed, and an
    imputed dosage nearer the truth than the panel's frequency is."""
    if not (imputation_dir / "bin" / "beagle.jar").is_file():
        pytest.skip("no bin/beagle.jar in JUST_VCF_IMPUTATION_DIR")
    engine = Beagle(imputation_dir / "bin" / "beagle.jar")
    assert engine.version == "5.5 (27Feb25.75f)"
    panel, haplotypes = people
    sites = pl.read_parquet(panel.sites)
    folder = tmp_path / "job"
    folder.mkdir()
    job = EngineJob(panel=panel.contigs[CONTIG], target=_target(panel, haplotypes), genetic_map=None, folder=folder, impute=True, seed=3, memory_gb=2.0)

    imputed = engine.run(job).rows
    assert imputed.select(KEY).equals(sites.select(KEY))
    assert imputed["imputed"].to_list() == (~imputed["sent"]).to_list() and imputed["sent"].sum() == job.target.height
    assert engine.run(job).rows.equals(imputed)

    truth = pl.Series([a + b for a, b in zip(*haplotypes[PERSON], strict=True)])
    guess = 2 * sites["ac"] / sites["an"]
    unsent = ~imputed["sent"]
    assert (imputed["dosage"] - truth).abs().filter(unsent).mean() < (guess - truth).abs().filter(unsent).mean()

    phased = engine.run(job.model_copy(update={"impute": False})).rows
    assert phased.select(KEY).equals(job.target.select(KEY)) and phased["phased"].all()
    assert (phased["hap1"] + phased["hap2"]).to_list() == job.target["copies"].to_list()

    single = job.target.with_columns(pl.col("copies").clip(upper_bound=1))
    one = engine.run(job.model_copy(update={"target": single, "one_copy": True})).rows.filter("sent")
    assert (one["hap1"] == one["hap2"]).all() and one["hap1"].to_list() == single["copies"].to_list()


def test_a_real_run_that_stops_says_why(imputation_dir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The words of a stopped run reach the adapter through the runner: a heap too small for the panel, and a target file
    with one position where the job had more."""
    if not (imputation_dir / "bin" / "beagle.jar").is_file():
        pytest.skip("no bin/beagle.jar in JUST_VCF_IMPUTATION_DIR")
    engine = Beagle(imputation_dir / "bin" / "beagle.jar")
    panel, haplotypes = make_panel(tmp_path / "panel", people=1500, places=1500)
    target = _target(panel, haplotypes)
    write_target = beagle.write_target
    stops = {
        FailureReason.OUT_OF_MEMORY: ("_heap_mb", lambda memory_gb: 12),
        FailureReason.TOO_FEW_MARKERS: ("write_target", lambda rows, path, **more: write_target(rows.head(1), path, **more)),
    }
    for reason, (name, change) in stops.items():
        folder = tmp_path / reason.value
        folder.mkdir()
        job = EngineJob(panel=panel.contigs[CONTIG], target=target, genetic_map=None, folder=folder, impute=True, seed=3, memory_gb=2.0)
        with monkeypatch.context() as patched:
            patched.setattr(beagle, name, change)
            assert _refused(engine, job).reason is reason
