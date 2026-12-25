"""Beagle 5.5 behind the engine interface: phasing, and imputation with the chance of each genotype (B1, B2, B8).

Beagle is a GPL program the user installs: a jar, started as a separate Java process without network and spoken to
through files and arguments alone (D12, docs/TRUST.md). Nothing here fetches it. Everything said below about how it
behaves was read in its manual and usage text or seen by running it; its source was not read.

What the adapter knows about it: `out=` is a prefix; `ref=` takes a VCF, not a BCF; a place is used only where CHROM,
POS, REF and ALT are the panel's, others being dropped in silence; `impute=true` returns every panel record of the
region, `impute=false` the sent ones with `GT` alone; the genotype and haplotype chances are left out unless asked for;
it stops where a window holds fewer than two positions; and a stopped run can leave a half-written output behind.
"""

import io
import logging
import re
import shutil
import subprocess
from os import environ
from pathlib import Path

import polars as pl

try:
    import pysam
    import pysam.bcftools
except ImportError as error:
    raise ImportError(
        "just_vcf.imputation.beagle needs pysam, which comes with the `imputation` extra: "
        "`uv add 'just-vcf[imputation]'` or `pip install 'just-vcf[imputation]'`"
    ) from error

from just_vcf.imputation.contract import EngineError, EngineJob, EngineResult, FailureReason, PanelContig, ProgramRun
from just_vcf.imputation.engine_io import check_engine_rows, check_target, read_engine_rows, write_target
from just_vcf.imputation.runner import offline_prefix, program_digest, run_program

logger = logging.getLogger(__name__)

BEAGLE_SHA256 = "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70"
"""The jar of release 27Feb25.75f, as first fetched from its author's page, which publishes no digest (docs/TRUST.md)."""

HEAP_MARGIN_GB = 1.0
"""What the Java process may hold beside its heap, taken off the user's limit. Provisional: to be calibrated as the
largest excess of process over heap in the test runs."""

SMALLEST_HEAP_MB = 512

OVERLAP_CM = 2.0
"""Beagle's own default, passed explicitly because the smallest window follows from it."""

SMALLEST_WINDOW_CM = 2.2
"""Beagle refuses a window below 1.1 times its overlap."""

_ALLELE = ["chrom", "pos", "ref", "alt"]
_INSTALL = (
    "download the jar of release 27Feb25.75f from https://faculty.washington.edu/browning/beagle/beagle.html, then pass its "
    "path or put it at $JUST_VCF_IMPUTATION_DIR/bin/beagle.jar"
)
_BANNER = re.compile(r"beagle\.(\w+\.\w+)\.jar \(version (\d+(?:\.\d+)*)\)")
_NAMED_RECORD = re.compile(r'(?:record "\S+\s+|POS=)(\d+)')
_MEMORY_WORDS = (
    "OutOfMemoryError",
    "insufficient memory for the Java Runtime",
    "Could not reserve enough space",
)
_FEW_MARKERS_WORDS = (
    "Window has only one position",
    "contains no reference markers",
    "contain no markers in common",
    "missing VCF data lines",
)


class Beagle:
    """An `Engine` that phases and imputes with Beagle.

    `jar` is the path given, else `$JUST_VCF_IMPUTATION_DIR/bin/beagle.jar`; `java` a program name or path (Java 8 or
    later). The jar must have the pinned digest: `expected_sha256` accepts another release on purpose. It is digested
    before it is first started, and again at every run. Raises `EngineError`: `engine_not_found`, `engine_changed`.
    """

    name = "beagle"
    map_format = "plink"
    gives_haplotype_probabilities = True

    def __init__(self, jar: Path | str | None = None, java: str = "java", *, expected_sha256: str = BEAGLE_SHA256) -> None:
        self.jar = _find_jar(jar)
        self.sha256 = expected_sha256.lower()
        self._check_digest()
        found = shutil.which(java)
        if found is None:
            raise EngineError(FailureReason.ENGINE_NOT_FOUND, "no Java was found; Beagle needs Java 8 or later: install one, or pass its path as `java`")
        self.java = str(Path(found).absolute())
        self.version = _read_version(self.java, self.jar)
        self._sites: tuple[str, pl.DataFrame] | None = None

    def run(self, job: EngineJob, *, one_copy: bool = False) -> EngineResult:
        """Phase the target, or impute every panel record of the region from it. Raises `EngineError`.

        `one_copy`: the region is one the person has a single copy of, so `copies` is 0 or 1 and the allele is written
        twice. The job cannot say so itself, and it is never guessed: 0 and 1 alone also fit a small two-copy target.
        """
        self._check_digest()
        heap_mb = _heap_mb(job.memory_gb)
        sites = _in_region(self._panel_sites(job.panel), job.region)
        target = _in_region(job.target, job.region)
        if target["pos"].n_unique() < 2:
            raise EngineError(FailureReason.TOO_FEW_MARKERS, f"{target.height} marker(s) to send; Beagle needs two positions at least")
        if one_copy:
            target = _written_twice(target)
        check_target(target, sites)

        folder = job.folder.absolute()
        gt = write_target(target, folder / "target.vcf.gz", contig_name=job.panel.contig_name)
        ref = _link(job.panel.path, folder / "panel.vcf.gz")
        genetic_map = None if job.genetic_map is None else _link(job.genetic_map, folder / "genetic.map")
        jar = _link(self.jar, folder / "beagle.jar")
        prefix = folder / "beagle_out"
        vcf = folder / "beagle_out.vcf.gz"
        vcf.unlink(missing_ok=True)

        settings = _settings(job)
        argv = _command(self.java, jar, heap_mb=heap_mb, gt=gt, ref=ref, out=prefix, genetic_map=genetic_map, settings=settings)
        logger.info("Beagle %s: %s %d markers on contig %s", self.version, "imputing from" if job.impute else "phasing", target.height, job.panel.chrom)
        try:
            run = run_program(argv, folder=folder, timeout_s=job.timeout_s)
        except EngineError as error:
            if error.reason is not FailureReason.ENGINE_REJECTED:
                raise
            raise _failure(f"{error}\n{_own_words(folder)}", None, target) from error
        if run.exit_code != 0:
            raise _failure(run.stderr_tail, run.exit_code, target)
        recorded = {**settings, "heap_mb": str(heap_mb), "map": "none" if genetic_map is None else "given", "one_copy": str(one_copy).lower()}
        return _result(vcf, target, sites, chrom=job.panel.chrom, impute=job.impute, run=run, settings=recorded)

    def _check_digest(self) -> None:
        found = program_digest(self.jar)
        if found != self.sha256:
            raise EngineError(
                FailureReason.ENGINE_CHANGED,
                f"the Beagle jar has sha256 {found}, not the expected {self.sha256}; it was not run. Pass `expected_sha256` to accept another release",
            )

    def _panel_sites(self, panel: PanelContig) -> pl.DataFrame:
        """The records of the panel file Beagle will read, kept for the next run on the same file."""
        if self._sites is None or self._sites[0] != panel.sha256:
            self._sites = (panel.sha256, _read_sites(panel))
        return self._sites[1]


def _find_jar(jar: Path | str | None) -> Path:
    if jar is None:
        folder = environ.get("JUST_VCF_IMPUTATION_DIR", "")
        if not folder:
            raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"no path to the Beagle jar was given and JUST_VCF_IMPUTATION_DIR is not set; {_INSTALL}")
        jar = Path(folder) / "bin" / "beagle.jar"
    path = Path(jar).absolute()
    if not path.is_file():
        raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"there is no Beagle jar at {path}; {_INSTALL}")
    return path


def _read_version(java: str, jar: Path) -> str:
    """The release the program names in its first line, started without arguments and without network."""
    argv = [*offline_prefix(), java, "-Xmx64m", "-XX:-UsePerfData", "-jar", str(jar)]
    try:
        ran = subprocess.run(argv, capture_output=True, text=True, errors="replace", timeout=120, stdin=subprocess.DEVNULL, check=False)
    except subprocess.TimeoutExpired as error:
        raise EngineError(FailureReason.TIMED_OUT, "Beagle did not print its version within two minutes") from error
    if "UnsupportedClassVersionError" in ran.stderr:
        raise EngineError(FailureReason.ENGINE_NOT_FOUND, "the Java found is too old; Beagle needs Java 8 or later")
    banner = _BANNER.search(ran.stdout)
    if banner is None:
        raise EngineError(FailureReason.ENGINE_REJECTED, f"the program did not name itself as Beagle (exit {ran.returncode})")
    return f"{banner[2]} ({banner[1]})"


def _heap_mb(memory_gb: float) -> int:
    """The Java heap for a limit on the whole process (B3)."""
    heap = int((memory_gb - HEAP_MARGIN_GB) * 1024)
    if heap < SMALLEST_HEAP_MB:
        least = HEAP_MARGIN_GB + SMALLEST_HEAP_MB / 1024
        raise EngineError(FailureReason.OUT_OF_MEMORY, f"a limit of {memory_gb:g} GB leaves Beagle no working memory; give {least:g} GB or more")
    return heap


def _settings(job: EngineJob) -> dict[str, str]:
    """Beagle's arguments that name no file. The chances are asked for by name: its default leaves them out (B8)."""
    settings = {"impute": "true", "gp": "true", "ap": "true"} if job.impute else {"impute": "false"}
    settings |= {"seed": str(job.seed), "nthreads": str(job.threads), "overlap": str(OVERLAP_CM)}
    if job.window_cm is not None:
        settings["window"] = str(max(job.window_cm, SMALLEST_WINDOW_CM))
    if job.region is not None:
        settings["chrom"] = f"{job.panel.contig_name}:{job.region[0]}-{job.region[1]}"
    return settings


def _command(java: str, jar: Path, *, heap_mb: int, gt: Path, ref: Path, out: Path, genetic_map: Path | None, settings: dict[str, str]) -> list[str]:
    """The command line. Java's own files go to the job folder (B6); a short stack trace keeps the message in the last lines."""
    folder = out.parent
    argv = [
        java, f"-Xmx{heap_mb}m", f"-Djava.io.tmpdir={folder}", f"-XX:ErrorFile={folder / 'java_error.log'}", "-XX:-UsePerfData",
        "-XX:MaxJavaStackTraceDepth=3", "-XX:+ExitOnOutOfMemoryError", "-XX:+DisplayVMOutputToStderr",
        "-jar", str(jar), f"gt={gt}", f"ref={ref}", f"out={out}",
    ]  # fmt: skip
    if genetic_map is not None:
        argv.append(f"map={genetic_map}")
    return argv + [f"{name}={value}" for name, value in settings.items()]


def _own_words(folder: Path) -> str:
    """What Beagle itself printed in the last run, from the file the runner leaves in the job folder (`run-<n>.stderr`). The
    runner's message has every line that names a record taken out, so the row can only be found here. Read, never repeated."""
    printed = sorted(folder.glob("run-*.stderr"), key=lambda path: path.stat().st_mtime_ns)
    return printed[-1].read_text(errors="replace") if printed else ""


def _failure(text: str, exit_code: int | None, target: pl.DataFrame) -> EngineError:
    """Why Beagle stopped, from its own words. They can quote a record and an allele, so none is repeated here."""
    if any(words in text for words in _MEMORY_WORDS):
        return EngineError(FailureReason.OUT_OF_MEMORY, "Beagle ran out of the memory it was given")
    if any(words in text for words in _FEW_MARKERS_WORDS):
        return EngineError(FailureReason.TOO_FEW_MARKERS, "Beagle met a window with fewer than two usable positions")
    named = [int(pos) for pos in _NAMED_RECORD.findall(text)]
    rows = tuple(target.filter(pl.col("pos").is_in(named))["source_row"].drop_nulls().unique().sort().to_list())
    status = "" if exit_code is None else f" with exit status {exit_code}"
    return EngineError(FailureReason.ENGINE_REJECTED, f"Beagle stopped{status} and named {len(rows)} of the rows sent", source_rows=rows)


def _result(
    vcf: Path, target: pl.DataFrame, sites: pl.DataFrame, *, chrom: str, impute: bool, run: ProgramRun, settings: dict[str, str]
) -> EngineResult:
    """Read what a run that ended well wrote, and check it before anyone uses it (B8)."""
    if not vcf.is_file():
        raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, "Beagle ended without error but wrote no output")
    rows, decimals = read_engine_rows(vcf, target, chrom=chrom)
    if impute:
        check_engine_rows(rows, sites, decimals, need_haplotypes=True)
        filled = rows.filter(pl.col("sent") & pl.col("imputed")).height
        if filled:
            raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, f"{filled} records that were sent came back as imputed")
    elif not rows.select(_ALLELE).equals(target.select(_ALLELE)):
        missing = target.join(rows, on=_ALLELE, how="anti").height
        raise EngineError(
            FailureReason.ENGINE_OUTPUT_INVALID,
            f"the phased output does not hold the records sent, each once and in order: {target.height} sent, {rows.height} returned, {missing} missing",
        )
    return EngineResult(rows=rows, vcf=vcf, decimals=decimals, run=run, settings=settings)


def _in_region(frame: pl.DataFrame, region: tuple[int, int] | None) -> pl.DataFrame:
    """The records whose POS is inside the region, both ends included, as Beagle's `chrom=` takes them."""
    return frame if region is None else frame.filter(pl.col("pos").is_between(*region))


def _written_twice(target: pl.DataFrame) -> pl.DataFrame:
    """A one-copy target as Beagle takes it: the single allele on both copies (DESIGN section 6)."""
    wrong = target.filter(pl.col("copies") > 1)
    if wrong.height:
        raise EngineError(
            FailureReason.INPUT_INVALID, f"{wrong.height} rows of a one-copy region state two copies", source_rows=tuple(wrong["source_row"].to_list())
        )
    return target.with_columns(pl.col("copies") * 2)


def _read_sites(panel: PanelContig) -> pl.DataFrame:
    """Every record of the panel file: `chrom` (canonical), `pos`, `ref`, `alt`, in the file's order."""
    try:
        with pysam.VariantFile(str(panel.path)) as file:
            kind = file.format
        if kind != "VCF":
            raise EngineError(FailureReason.INPUT_INVALID, f"the panel's contig {panel.chrom} is a {kind} file; Beagle reads a panel as VCF")
        text = pysam.bcftools.query("-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(panel.path))
    except (OSError, ValueError, pysam.SamtoolsError) as error:
        raise EngineError(FailureReason.INPUT_INVALID, f"the panel's file for contig {panel.chrom} cannot be read") from error
    schema = {"contig": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String}
    sites = pl.read_csv(io.BytesIO(text.encode()), separator="\t", has_header=False, schema=schema, quote_char=None) if text else pl.DataFrame(schema=schema)
    named = sites.filter(pl.col("contig") == panel.contig_name).height
    if not (named == sites.height == panel.records):
        raise EngineError(
            FailureReason.INPUT_INVALID,
            f"the panel's file for contig {panel.chrom} holds {sites.height} records, {named} of them on {panel.contig_name}; {panel.records} were expected",
        )
    return sites.select(pl.lit(panel.chrom).alias("chrom"), "pos", "ref", "alt")


def _link(source: Path, place: Path) -> Path:
    """`source` under a plain name in the job folder, so that no argument names a path outside it."""
    place.unlink(missing_ok=True)
    place.symlink_to(source.absolute())
    return place
