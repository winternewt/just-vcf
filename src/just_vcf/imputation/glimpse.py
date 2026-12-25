"""GLIMPSE2 as an `Engine` that phases (B1, B2, B6, B7): in windows, linked afterwards, each link checked here.

GLIMPSE2 (MIT, https://github.com/odelaneau/GLIMPSE) is a program the user installs; it is never downloaded from here,
and a file whose digest is not the pinned release's is refused (docs/TRUST.md). It prints no per-haplotype
probabilities, so it cannot give what an array needs and refuses `impute=True`.

**Windows.** The program picks its reference people once per run, so a chromosome is phased in overlapping windows
(`windows`). A window's file holds every sent place of its `--input-region`, buffers included (seen on 2.1.0; `--output-region` does
not trim a VCF). `GLIMPSE2_ligate` then turns each window to match the one before it, by majority over the heterozygotes both hold,
and takes the first half of the shared places from the one and the rest from the other.

**A broken link.** With no shared heterozygote, or as many for as against, ligate joins the windows all the same and does not say
so. It also changes over halfway whatever the places there say: on HG002 (chr22, 2026-12-25) two windows sharing 283 heterozygotes agreed on 149 of
them, the change-over fell among the others, and the join made there was given by neither window and wrong by the family-based key. So
every join of the linked file is looked up in the windows' own files (`mark_unlinked`): it stands only if a window that phased both places gave it
that way, both having come back with the genotype sent. A place that came back changed is dropped by whoever reads the rows, so it can link nothing. A join
no window gave is a guess, and the heterozygote after it gets `starts_set` in `EngineResult.rows` (`contract.phase_block`); `phased` stays as the
program wrote it, true on every genotype. `settings["unlinked_windows"]` counts the breaks. The file (`EngineResult.vcf`) is left as written.
"""

import logging
import os
import time
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import NamedTuple

import polars as pl

from just_vcf.imputation.contract import EngineError, EngineJob, EngineResult, FailureReason, ProgramRun, heterozygous, phase_block
from just_vcf.imputation.engine_io import check_engine_rows, check_target, read_engine_rows, write_target
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.runner import program_digest, run_program

logger = logging.getLogger(__name__)

IMPUTATION_DIR = "JUST_VCF_IMPUTATION_DIR"
PHASE_PROGRAM, LIGATE_PROGRAM = "GLIMPSE2_phase_static", "GLIMPSE2_ligate_static"
VERSION = "2.1.0"
DIGESTS = {
    PHASE_PROGRAM: "978d3841ba890d4cb709865dcf8ea1d9445e76476f6eb670d70eba048efe0844",
    LIGATE_PROGRAM: "13bbedf6a79a51e3a6a6222d194b91b8720890977015065e5246b3db65822955",
}
"""The release's own `SHA256SUMS`."""

WINDOW_CM, BUFFER_CM = 4.0, 0.5
"""Each window, and how far it reaches into the next on either side of their border: the size of the publisher's GRCh38 chunks and the default of its `GLIMPSE2_chunk`."""
MIN_WINDOW_PLACES, MIN_SHARED_PLACES = 200, 100
"""Sent places a window holds before its buffers, and sent places two windows share where the map leaves room for them."""

DIPLOID_CONTIGS = frozenset(str(number) for number in range(1, 23))
MAX_SEED = 2**31 - 1

_ALLELE = ("chrom", "pos", "ref", "alt")


class Glimpse2:
    """GLIMPSE2 2.1.0, the static Linux programs. `folder` holds `GLIMPSE2_phase_static` and `GLIMPSE2_ligate_static`; without it they
    are looked for in `$JUST_VCF_IMPUTATION_DIR/bin`. Both are checked against the pinned digests at the start of every run."""

    name = "glimpse2"
    version = VERSION
    sha256 = DIGESTS[PHASE_PROGRAM]
    map_format = "glimpse"
    gives_haplotype_probabilities = False

    def __init__(self, folder: Path | None = None) -> None:
        self.folder = folder

    def programs(self) -> tuple[Path, Path]:
        """The phasing and the linking program, each the pinned release. `ENGINE_NOT_FOUND` or `ENGINE_CHANGED` otherwise."""
        folder = self.folder
        if folder is None:
            root = os.environ.get(IMPUTATION_DIR, "")
            if not root:
                raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"no folder was given and {IMPUTATION_DIR} is unset. {_HOW_TO_INSTALL}")
            folder = Path(root) / "bin"
        for name, pinned in DIGESTS.items():
            path = folder / name
            if not path.is_file():
                raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"{name} is not in {folder}. {_HOW_TO_INSTALL}")
            if not os.access(path, os.X_OK):
                raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"{name} in {folder} may not be executed: `chmod +x` it")
            found = program_digest(path)
            if found != pinned:
                raise EngineError(FailureReason.ENGINE_CHANGED, f"{name} in {folder} has sha256 {found}; GLIMPSE2 {VERSION}'s is {pinned}")
        return (folder / PHASE_PROGRAM).resolve(), (folder / LIGATE_PROGRAM).resolve()

    def run(self, job: EngineJob) -> EngineResult:
        """Phase one autosome's sent places. `rows` holds what the program returned, a genotype it changed included, with
        `starts_set` on a heterozygote that no window joins to the one before it (the module's docstring).

        `job.window_cm` sets the window (4 cM); a smaller one takes less memory, the program having no limit of its own to
        pass `job.memory_gb` to. `job.region` leaves out the places beyond it. `run` in the result sums all the programs' runs: their
        commands one after another with `;` between, the seconds added, the highest memory. `settings["not_returned"]` counts the sent places the
        program left out (it skips a place at which the panel's people do not differ).
        """
        if job.impute:
            raise ValueError("GLIMPSE2 gives no per-haplotype probabilities, which imputing a chip needs; it phases only (impute=False)")
        if not 0 <= job.seed <= MAX_SEED:
            raise ValueError(f"GLIMPSE2 takes a seed from 0 to {MAX_SEED}, not {job.seed}")
        if job.threads < 1:
            raise ValueError(f"threads must be at least 1, not {job.threads}")
        if job.window_cm is not None and not job.window_cm > 0:
            raise ValueError(f"window_cm must be above 0, not {job.window_cm}")
        if job.panel.chrom not in DIPLOID_CONTIGS:
            raise EngineError(
                FailureReason.SEX_CHROMOSOME_COPIES,
                f"GLIMPSE2 {VERSION} is run on chromosomes 1 to 22 only, not {job.panel.chrom}: it has known faults with one-copy samples",
            )
        phase_program, ligate_program = self.programs()

        chrom, target = job.panel.chrom, job.target
        if job.region is not None:
            target = target.filter(pl.col("pos").is_between(*job.region))
        if target.is_empty():
            raise EngineError(FailureReason.INPUT_INVALID, f"no place of chromosome {job.panel.chrom} was given to phase")
        # Without the panel's sites in the job, the target is checked against itself; whether a place is in the panel then shows
        # in the output alone, which holds only the places the program found in both files.
        sites = target.select(_ALLELE)
        check_target(target, sites if job.sites is None else job.sites)
        folder = job.folder.resolve()
        sent = write_target(target, folder / "glimpse_target.vcf.gz", contig_name=job.panel.contig_name, likelihoods=True)

        window_cm = job.window_cm or WINDOW_CM
        ladder = _FLAT_MAP if job.genetic_map is None else read_map(job.genetic_map, chrom)
        plan = windows(target["pos"].to_list(), ladder, region=job.region, window_cm=window_cm)
        budget = _Budget(job.timeout_s)
        runs: list[ProgramRun] = []
        files: list[Path] = []
        for number, window in enumerate(plan):
            out = folder / f"glimpse_window_{number:03d}.vcf.gz"
            argv = phase_command(phase_program, job, sent=sent, window=window, out=out)
            runs.append(run_program(argv, folder=folder, timeout_s=budget.left()))
            files.append(_written(out, PHASE_PROGRAM))

        if len(files) == 1:
            vcf = files[0]
            rows, decimals = read_engine_rows(vcf, target, chrom=chrom)
            unlinked = 0
        else:
            listing, vcf = folder / "glimpse_windows.txt", folder / "glimpse_linked.vcf.gz"
            listing.write_text("".join(f"{path}\n" for path in files))
            runs.append(run_program(ligate_command(ligate_program, job, listing=listing, out=vcf), folder=folder, timeout_s=budget.left()))
            linked, decimals = read_engine_rows(_written(vcf, LIGATE_PROGRAM), target, chrom=chrom)
            rows = mark_unlinked(linked, [read_engine_rows(path, target, chrom=chrom)[0] for path in files], target)
            unlinked = rows.select((heterozygous() & pl.col("starts_set")).sum()).item()
        if rows.is_empty():
            raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, "GLIMPSE2 returned no place")
        check_engine_rows(rows, sites, decimals, need_haplotypes=False)
        missing = target.height - rows.height
        if missing:
            logger.warning("GLIMPSE2 left out %d of %d places sent on chromosome %s", missing, target.height, chrom)
        if unlinked:
            logger.warning("chromosome %s: %d of %d window borders could not be linked; the phase starts anew there", chrom, unlinked, len(plan) - 1)
        return EngineResult(
            rows=rows,
            vcf=vcf,
            decimals=decimals,
            run=_summed(runs),
            settings={
                "seed": str(job.seed), "threads": str(job.threads), "use_gl_indels": "true",
                "window_cm": str(window_cm), "buffer_cm": str(BUFFER_CM), "windows": str(len(plan)), "unlinked_windows": str(unlinked),
                "not_returned": str(missing), "ligate_sha256": DIGESTS[LIGATE_PROGRAM],
            },
        )


_HOW_TO_INSTALL = (
    f"Get {PHASE_PROGRAM} and {LIGATE_PROGRAM} of release v{VERSION} from https://github.com/odelaneau/GLIMPSE/releases, make them executable, "
    f"and pass their folder or put them in ${IMPUTATION_DIR}/bin"
)


# --- commands ---------------------------------------------------------------------------------------


class Window(NamedTuple):
    """One run's part of a contig, 1-based and inclusive. `start` to `stop` is its own; the buffered pair reaches into its neighbours."""

    buffered_start: int
    start: int
    stop: int
    buffered_stop: int


def phase_command(program: Path, job: EngineJob, *, sent: Path, window: Window, out: Path) -> list[str]:
    contig = job.panel.contig_name
    command = [
        str(program), "--input-gl", str(sent), "--use-gl-indels", "--reference", str(job.panel.path.resolve()),
        "--input-region", f"{contig}:{window.buffered_start}-{window.buffered_stop}", "--output-region", f"{contig}:{window.start}-{window.stop}",
        "--seed", str(job.seed), "--threads", str(job.threads), "--output", str(out),
    ]  # fmt: skip
    return command if job.genetic_map is None else [*command, "--map", str(job.genetic_map.resolve())]


def ligate_command(program: Path, job: EngineJob, *, listing: Path, out: Path) -> list[str]:
    return [str(program), "--input", str(listing), "--seed", str(job.seed), "--threads", str(job.threads), "--output", str(out)]


# --- windows ----------------------------------------------------------------------------------------


class Ladder(NamedTuple):
    """A contig's genetic map as rungs, both columns ascending; between two rungs the distance grows evenly, outside them it stands still."""

    pos: tuple[int, ...]
    cm: tuple[float, ...]

    def cm_at(self, pos: int) -> float:
        i = bisect_right(self.pos, pos)
        if i == 0 or i == len(self.pos):
            return self.cm[0 if i == 0 else -1]
        share = (pos - self.pos[i - 1]) / (self.pos[i] - self.pos[i - 1])
        return self.cm[i - 1] + share * (self.cm[i] - self.cm[i - 1])

    def pos_at(self, cm: float) -> int:
        """The first position at which the map has reached `cm`."""
        i = bisect_left(self.cm, cm)
        if i == 0 or i == len(self.cm):
            return self.pos[0 if i == 0 else -1]
        share = (cm - self.cm[i - 1]) / (self.cm[i] - self.cm[i - 1])
        return self.pos[i - 1] + round(share * (self.pos[i] - self.pos[i - 1]))


_FLAT_MAP = Ladder((0, 300_000_000), (0.0, 300.0))
"""1 cM per million bases: what the program itself assumes without a map."""


def read_map(path: Path, chrom: str) -> Ladder:
    """A map in GLIMPSE's format, which must be of `chrom` alone: the program reads past the contig column, and would take any."""
    whole = GeneticMap.from_glimpse(path)
    if whole.chroms != (chrom,):
        raise ValueError(f"{path.name} is a genetic map of {', '.join(whole.chroms)}, not of chromosome {chrom} alone")
    pos, cm = whole.markers[chrom]
    return Ladder(tuple(pos.tolist()), tuple(cm.tolist()))


def windows(
    places: list[int],
    ladder: Ladder,
    *,
    region: tuple[int, int] | None = None,
    window_cm: float = WINDOW_CM,
    buffer_cm: float = BUFFER_CM,
    min_places: int = MIN_WINDOW_PLACES,
    min_shared: int = MIN_SHARED_PLACES,
) -> list[Window]:
    """The windows of a contig whose sent `places` (ascending) are these.

    Every border is a multiple of `window_cm` on the map and every buffer a distance from one, never a sent place, since they become
    program arguments. The places only say which borders to use: one goes where the window before or after it would hold fewer than `min_places`. A buffer is
    doubled until two windows share `min_shared` places, and never passes the middle of the neighbour, so no place is in three windows.
    A border is dropped too where the two windows would still share fewer than `min_shared`, as beside a long empty stretch, or where one's places would
    all lie in the other's, which the linking program refuses.
    """
    first, last = region or (1, max(ladder.pos[-1], -(-places[-1] // 1_000_000) * 1_000_000))
    low, high = ladder.cm_at(first), ladder.cm_at(last)
    steps = range(int(low / window_cm) + 1, int(high / window_cm) + 1)
    candidates = sorted({cut for step in steps if first < (cut := ladder.pos_at(step * window_cm)) <= last})

    cuts: list[int] = []  # a cut is the first base of the window after it
    begun = 0
    for cut in candidates:
        before = bisect_left(places, cut)
        if before - begun >= min_places and len(places) - before >= min_places:
            cuts.append(cut)
            begun = before

    while True:
        plan = _buffered(places, ladder, [first, *cuts], last, buffer_cm, min_shared)
        held = [(bisect_left(places, one.buffered_start), bisect_right(places, one.buffered_stop)) for one in plan]
        for i, ((first_a, end_a), (first_b, end_b)) in enumerate(zip(held, held[1:], strict=False)):
            nested = places[first_a] == places[first_b] or places[end_a - 1] == places[end_b - 1]
            if nested or end_a - first_b < min_shared:
                del cuts[i]
                break
        else:
            return plan


def _buffered(places: list[int], ladder: Ladder, starts: list[int], last: int, buffer_cm: float, min_shared: int) -> list[Window]:
    stops = [start - 1 for start in starts[1:]] + [last]
    middles = [(start + stop) // 2 for start, stop in zip(starts, stops, strict=True)]
    reach = [starts[0]]  # of window i to the left, then of window i to the right
    beyond = []
    for i, cut in enumerate(starts[1:]):
        floor, ceiling, buffer, at = middles[i] + 1, middles[i + 1], buffer_cm, ladder.cm_at(cut)
        while True:
            left = max(floor, min(cut, ladder.pos_at(at - buffer)))
            right = min(ceiling, max(cut, ladder.pos_at(at + buffer)))
            enough = bisect_right(places, right) - bisect_left(places, left) >= min_shared
            if enough or (left == floor and right == ceiling) or buffer > ladder.cm[-1] - ladder.cm[0]:
                break
            buffer *= 2
        reach.append(left)
        beyond.append(right)
    beyond.append(last)
    return [Window(*parts) for parts in zip(reach, starts, stops, beyond, strict=True)]


# --- the links between windows ----------------------------------------------------------------------


def mark_unlinked(linked: pl.DataFrame, parts: list[pl.DataFrame], target: pl.DataFrame) -> pl.DataFrame:
    """`linked` (`ENGINE_ROWS` of the linked file) with `starts_set` on each heterozygote whose join to the one before it no window
    gave. `parts`: the windows' own rows, in order. `target`: what was sent.

    A join is looked at between neighbouring heterozygotes that were sent as such and came back in order. Every other row is passed over as if it were
    not there, since no reader keeps it: two windows that share only a place sent homozygous are not linked by it. A window gives a join if it
    holds both ends as heterozygotes in order, in one phase set of its own, the same way round to each other. Where a window holds both and has them in
    two sets, and no other window joins them, the break is the window's own word: it is marked, and is no border's. The link moves from one window's rows to the next's at a single place, so a border breaks one join at most. More, or
    a record or genotype no window returned, is `ENGINE_OUTPUT_INVALID`: the file is not the windows put together. A turn of a whole window is no
    change: which copy is first says nothing (P6).
    """
    record = ["pos", "ref", "alt"]
    copies = (pl.col("hap1") + pl.col("hap2")).alias("copies")
    returned = pl.concat([part.select(*record, copies) for part in parts]).unique()
    held = linked.select(*record, copies)
    if (
        held.select(pl.struct(record).is_duplicated().any()).item()
        or held.join(returned, on=[*record, "copies"], how="anti", nulls_equal=True).height
        or returned.join(held, on=record, how="anti").height
    ):
        raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, "GLIMPSE2's linked file does not hold the places and genotypes of its windows")

    sent = target.filter(pl.col("copies") == 1).select(record)
    in_order = heterozygous() & pl.col("phased")
    hets = linked.with_row_index("row").with_columns(phase_block()).filter(in_order).join(sent, on=record, how="semi", maintain_order="left")
    hets = hets.select("row", *record, "hap1", "phase_block")
    given = severed = pl.repeat(False, hets.height, dtype=pl.Boolean, eager=True)
    for part in parts:
        own = part.with_columns(phase_block()).filter(in_order).select(*record, pl.col("hap1").alias("own"), pl.col("phase_block").alias("block"))
        held_here = hets.join(own, on=record, how="left", maintain_order="left").select((pl.col("hap1") == pl.col("own")).alias("turn"), "block")
        one_block = pl.col("block") == pl.col("block").shift(1)
        given = given | held_here.select(((pl.col("turn") == pl.col("turn").shift(1)) & one_block).fill_null(False)).to_series()
        severed = severed | held_here.select((~one_block).fill_null(False)).to_series()
    joined = (pl.col("phase_block") == pl.col("phase_block").shift(1)).fill_null(False)
    unbacked = hets.with_columns(given=given, severed=severed, before=pl.col("pos").shift(1)).filter(joined & ~pl.col("given"))
    broken = unbacked.filter(~pl.col("severed"))
    borders = [(after["pos"].min(), before["pos"].max()) for before, after in zip(parts, parts[1:], strict=False)]
    for before, pos in broken.select("before", "pos").iter_rows():
        # a join over a stretch without heterozygotes may span several borders; it uses the first one left
        at = next((i for i, (start, stop) in enumerate(borders) if pos >= start and before <= stop), None)
        if at is None:
            raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, "GLIMPSE2's linked file changes the phase within a window")
        del borders[: at + 1]
    unlinked = pl.int_range(pl.len(), dtype=pl.UInt32).is_in(unbacked["row"].to_list())
    return linked.with_columns((pl.col("starts_set").fill_null(False) | unlinked).alias("starts_set"))


# --- small parts ------------------------------------------------------------------------------------


class _Budget:
    """`job.timeout_s` over all the programs of one job."""

    def __init__(self, seconds: float | None) -> None:
        self.seconds, self.begun = seconds, time.monotonic()

    def left(self) -> float | None:
        if self.seconds is None:
            return None
        left = self.seconds - (time.monotonic() - self.begun)
        if left <= 0:
            raise EngineError(FailureReason.TIMED_OUT, f"the job's {self.seconds:g} s were used up between two windows")
        return left


def _written(path: Path, program: str) -> Path:
    if not path.is_file():
        raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, f"{program} ended without an error and wrote no file")
    return path


def _summed(runs: list[ProgramRun]) -> ProgramRun:
    argv = list(runs[0].argv)
    for run in runs[1:]:
        argv += [";", *run.argv]
    peaks = [run.peak_memory_mb for run in runs if run.peak_memory_mb is not None]
    return ProgramRun(
        argv=tuple(argv), exit_code=max(run.exit_code for run in runs), seconds=sum(run.seconds for run in runs), peak_memory_mb=max(peaks, default=None),
        offline=all(run.offline for run in runs), stderr_tail=runs[-1].stderr_tail,
    )  # fmt: skip
