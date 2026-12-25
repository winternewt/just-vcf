"""Running one external program without network, in a folder of its own that goes when the job ends (B2, B6).

Standard library only. A program gets a private folder as its working and temporary directory, a minimal environment,
no network, and no terminal. What it prints goes to files in that folder; what leaves the folder (`ProgramRun`, an
`EngineError`) has every line taken out that resembles a genotype record. Linux only: on a system without `unshare` or
`bwrap` nothing is run, and `EngineError(NO_ISOLATION)` says so.
"""

import functools
import hashlib
import logging
import os
import re
import shutil
import signal
import socket
import stat
import subprocess
import sys
import tempfile
import time
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path

from just_vcf.imputation.contract import EngineError, FailureReason, ProgramRun

try:
    import resource
except ImportError:  # Windows, where `offline_prefix` finds no isolation, so no program is ever started.
    resource = None

logger = logging.getLogger(__name__)

# --- the job's folder -------------------------------------------------------------------------------


@contextmanager
def job_folder(root: Path | None = None) -> Iterator[Path]:
    """A new folder only this user can open (0700), in `root` or the system's temporary directory. It is removed with
    everything in it when the block ends: on success, on an exception, on KeyboardInterrupt (B6). A folder that cannot
    be removed raises, since genotypes would stay behind. A SIGKILL of this process itself leaves it."""
    if root is not None:
        root.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="just-vcf-job-", dir=root)).resolve()
    try:
        yield folder
    finally:
        _remove(folder)


def _remove(folder: Path) -> None:
    """Delete `folder`, giving back first the permissions a program took from a directory in it."""
    os.chmod(folder, stat.S_IRWXU)
    for directory, _, _ in os.walk(folder):
        # Top down, so a directory opened here is one the walk can then list; a link to one is never followed.
        for entry in os.scandir(directory):
            if entry.is_dir(follow_symlinks=False):
                os.chmod(entry.path, stat.S_IRWXU)
    shutil.rmtree(folder)


# --- no network ---------------------------------------------------------------------------------------

_ISOLATORS: tuple[tuple[str, ...], ...] = (
    ("unshare", "-rn", "--"),
    ("bwrap", "--dev-bind", "/", "/", "--unshare-net", "--die-with-parent", "--"),
)
"""Commands that start a program in a network namespace of its own, tried in this order."""

_CONNECT = """
import socket, sys
try:
    socket.create_connection(("127.0.0.1", int(sys.argv[1])), timeout=5).close()
except OSError:
    sys.exit(41)
sys.exit(42)
"""
"""The probe: 41, it ran and could not connect; 42, it connected. Any other exit is a prefix that did not start it."""
_REFUSED, _CONNECTED = 41, 42
_PROBE_TIMEOUT_S = 20.0


def offline_prefix() -> list[str]:
    """The command prefix that runs a program with no network, checked once per process by a real connection attempt.
    None that works: `EngineError(NO_ISOLATION)`; a program is never run online instead (B6)."""
    return list(_checked_prefix(_ISOLATORS))


@functools.cache
def _checked_prefix(isolators: tuple[tuple[str, ...], ...]) -> tuple[str, ...]:
    tried = []
    for name, *arguments in isolators:
        found = shutil.which(name)
        if found is None:
            tried.append(f"{name} is not installed")
            continue
        prefix = (found, *arguments)
        code = _connects(prefix)
        if code == _REFUSED:
            return prefix
        tried.append(f"{name} leaves the network open" if code == _CONNECTED else f"{name} does not start a program here")
    raise EngineError(FailureReason.NO_ISOLATION, f"no way to run a program without network: {'; '.join(tried)}")


def _connects(prefix: Sequence[str]) -> int | None:
    """The probe's exit code under `prefix`: whether it reaches a socket this process listens on. The attempt never
    leaves the machine, and it tells an isolated program from one on a machine that merely has no connection. None
    where the same probe cannot connect without the prefix either, or nothing could be run: then it proves nothing."""
    with socket.create_server(("127.0.0.1", 0), backlog=4) as server:
        probe = [sys.executable, "-I", "-S", "-c", _CONNECT, str(server.getsockname()[1])]
        try:
            if _exit_code(probe) != _CONNECTED:
                return None
            return _exit_code([*prefix, *probe])
        except (OSError, subprocess.TimeoutExpired):
            return None


def _exit_code(command: list[str]) -> int:
    return subprocess.run(
        command, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=_PROBE_TIMEOUT_S, check=False
    ).returncode


# --- one program ----------------------------------------------------------------------------------------

_OUT_OF_MEMORY = re.compile(rb"java\.lang\.OutOfMemoryError|std::bad_alloc|insufficient memory for the Java Runtime Environment")
_TAIL_BYTES, _TAIL_LINES, _LINE_CHARS = 1 << 16, 20, 300


def run_program(argv: Sequence[str], *, folder: Path, env: Mapping[str, str] | None = None, timeout_s: float | None = None) -> ProgramRun:
    """Run `argv` offline with `folder` as its working and temporary directory, and wait for it.

    The environment is PATH, a C locale, and HOME, TMPDIR and Java's own temporary directory set to `folder`; `env` adds
    to it. The program and all it started are its own process group, killed when it ends, on `timeout_s`, and on an
    interrupt. Its output stays in `folder` as `run-<n>.stdout` and `run-<n>.stderr`, unredacted, `n` counting the runs there.

    `ProgramRun.argv` is as given, but a path inside `folder` is written relative to it and one outside as its file
    name. `peak_memory_mb` (MiB) is sampled from `/proc`, every 20 ms at first and 200 ms later: the larger of the
    process tree's resident memory added up (shared pages count once per process) and any one process's own high-water
    mark. `os.wait4` is not used: it gives the largest single process, never the sum, and counts this Python's own
    memory from before the program was started.

    Raises `EngineError`: ENGINE_NOT_FOUND, NO_ISOLATION, TIMED_OUT, OUT_OF_MEMORY (the program said so, or was killed
    by SIGKILL, which is how the system ends one), ENGINE_REJECTED for any other failure.
    """
    folder, argv = folder.resolve(), [str(argument) for argument in argv]
    environment = _environment(folder) | dict(env or {})
    program = _find(argv[0], folder, environment["PATH"])
    prefix = offline_prefix()
    number = sum(1 for _ in folder.glob("run-*.stderr")) + 1
    out_path, err_path = folder / f"run-{number}.stdout", folder / f"run-{number}.stderr"
    shown = tuple(_shown(argument, folder) for argument in argv)

    started = time.monotonic()
    with out_path.open("wb") as out, err_path.open("wb") as err:
        process = subprocess.Popen(
            [*prefix, program, *argv[1:]], cwd=folder, env=environment, stdin=subprocess.DEVNULL, stdout=out, stderr=err, start_new_session=True
        )
        peak_kb, timed_out = 0, False
        try:
            _no_core_dump(process.pid)
            pause = 0.02
            # WNOWAIT leaves the ended program unreaped, so its group's number cannot be another's when it is killed.
            while os.waitid(os.P_PID, process.pid, os.WEXITED | os.WNOHANG | os.WNOWAIT) is None:
                peak_kb = max(peak_kb, _tree_memory_kb(process.pid))
                if timeout_s is not None and time.monotonic() - started > timeout_s:
                    timed_out = True
                    break
                time.sleep(pause)
                pause = min(pause * 1.2, 0.2)
        finally:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
    run = ProgramRun(
        argv=shown,
        exit_code=process.returncode,
        seconds=time.monotonic() - started,
        peak_memory_mb=peak_kb / 1024 if peak_kb else None,
        offline=True,
        stderr_tail=_tail(err_path, folder),
    )
    logger.debug("%s ended with exit code %d after %.1f s", shown[0], run.exit_code, run.seconds)
    if timed_out:
        raise EngineError(FailureReason.TIMED_OUT, f"{shown[0]} was stopped after {timeout_s:g} s")
    if run.exit_code != 0:
        # bwrap and a shell report a killed child as 128 + the signal, `unshare` leaves the program in its own place.
        killed = run.exit_code in (-signal.SIGKILL, 128 + signal.SIGKILL)
        reason = FailureReason.OUT_OF_MEMORY if killed or _said_out_of_memory(err_path, out_path) else FailureReason.ENGINE_REJECTED
        said = run.stderr_tail or _tail(out_path, folder)
        raise EngineError(reason, f"{shown[0]} ended with exit code {run.exit_code}" + (f": {said}" if said else ""))
    return run


def _environment(folder: Path) -> dict[str, str]:
    home = str(folder)
    # Java ignores TMPDIR, and writes its performance data under /tmp whatever its temporary directory is.
    java = f'"-Djava.io.tmpdir={home}" -XX:-UsePerfData'
    return {"PATH": os.environ.get("PATH", os.defpath), "HOME": home, "TMPDIR": home, "LC_ALL": "C", "TZ": "UTC", "JAVA_TOOL_OPTIONS": java}


def _find(program: str, folder: Path, search: str) -> str:
    """The program's absolute path. Looked for before the run: `unshare` reports a missing one as its own failure."""
    found = shutil.which(str(folder / program) if os.sep in program else program, path=search)
    if found is None:
        raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"{Path(program).name} is not an executable program here")
    return os.path.abspath(found)


def _no_core_dump(pid: int) -> None:
    """A crashed program's memory holds the genotypes, and the system may keep a dump of it outside the folder. A limit
    of 1 rather than 0: Linux still hands a dump to a collecting program at 0, and at 1 makes none."""
    try:
        resource.prlimit(pid, resource.RLIMIT_CORE, (1, 1))
    except ProcessLookupError:
        pass  # Ended already.


def _tree_memory_kb(pid: int) -> int:
    """What `pid` and its descendants hold now, or the most one of them ever held if that is larger; 0 while `pid` is
    still this Python's own image: `Popen` can return just before the program replaces it (seen in 2 of 30 starts)."""
    try:
        if (Path("/proc") / str(pid) / "cmdline").read_bytes() == Path("/proc/self/cmdline").read_bytes():
            return 0
    except OSError:
        return 0
    total, largest, todo = 0, 0, [pid]
    while todo:
        process = Path("/proc") / str(todo.pop())
        try:
            fields = dict(line.split(":", 1) for line in (process / "status").read_text().splitlines())
            todo += [int(child) for task in (process / "task").iterdir() for child in (task / "children").read_text().split()]
        except OSError:
            continue  # It ended while it was read.
        total += _kb(fields.get("VmRSS"))
        largest = max(largest, _kb(fields.get("VmHWM")))
    return max(total, largest)


def _kb(field: str | None) -> int:
    return int(field.split()[0]) if field else 0


def _said_out_of_memory(*paths: Path) -> bool:
    """Whether a line of the program's whole output says so."""
    for path in paths:
        with path.open("rb") as lines:
            if any(_OUT_OF_MEMORY.search(line) for line in lines):
                return True
    return False


# --- what leaves the folder --------------------------------------------------------------------------------

REMOVED_LINE = "[line removed: it may hold a genotype]"

_LOOKS_LIKE_A_RECORD = re.compile(
    r"""
      ^\s*\S+[\t ]+\d+[\t ]+\S+[\t ]+[ACGTN*]+(?!\S)   # a VCF line: contig, position, id, REF
    | \t.*\t                                             # any other table row
    | (?<![\w.])[\d.]\s?[/|]\s?[\d.](?![\w])             # 0/1, 1|0, ./.
    | (?<![\w.])[\d.]\|                                 # one copy and its separator, whatever follows
    | \b[ACGTN]+[/|>][ACGTN]+\b                          # A/G, A|AT, A>G
    | \b\d{4,}\W{1,3}[ACGTN]+\b                          # 25000029:T, 25000029 T
    | (?<![\w.])(?:\d+(?:\.\d+)?,){2}\d+(?:\.\d+)?(?!\w) # 0,255,255 or 0.1,0.9,0
    | (?i:\b(?:GT|PL|GL|GP|DS|AP[12]?|genotypes?|alleles?)\s*[:=]\s*\S)  # a named value
    """,
    re.VERBOSE,
)
"""Written to take out too much: a progress line such as `iteration 1/2` or a number past a million goes too."""

_OUTSIDE_PATH = re.compile(r"(?<![\w/:.])/(?:[^\s/:,;'\"]+/)+(?=[^\s/])")
"""The directories of an absolute path in a message."""


def redact(text: str, folder: Path) -> str:
    """`text` with each line that resembles a genotype record replaced by `REMOVED_LINE`, a run of them by one, and each
    path cut to its place in `folder` or its file name."""
    kept: list[str] = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("Picked up JAVA_TOOL_OPTIONS"):
            continue
        if _LOOKS_LIKE_A_RECORD.search(line):
            if not kept or kept[-1] != REMOVED_LINE:
                kept.append(REMOVED_LINE)
            continue
        line = _OUTSIDE_PATH.sub("", line.replace(f"{folder}/", ""))
        kept.append("".join(c if c.isprintable() else " " for c in line)[:_LINE_CHARS])
    return "\n".join(kept)


def _tail(path: Path, folder: Path) -> str:
    size = path.stat().st_size
    with path.open("rb") as handle:
        handle.seek(max(0, size - _TAIL_BYTES))
        if size > _TAIL_BYTES:
            handle.readline()  # The rest of a line whose beginning, which may be what gives it away, was not read.
        text = handle.read().decode("utf-8", errors="replace")
    return "\n".join(redact(text, folder).splitlines()[-_TAIL_LINES:])


_PATH_START = re.compile(r"^(-{1,2}\w+(?=/)|[^=/]*=)?(.*)$", re.DOTALL)


def _shown(argument: str, folder: Path) -> str:
    """An argument as the record keeps it: `ref=/panels/chr22.vcf.gz` as `ref=chr22.vcf.gz`, a path in `folder` relative to it."""
    before, value = _PATH_START.match(argument).groups()
    path = Path(value)
    if os.sep not in value or not (path.is_absolute() or ".." in path.parts):
        return argument
    full = Path(os.path.normpath(folder / path))
    return (before or "") + (str(full.relative_to(folder)) if full.is_relative_to(folder) else full.name)


# --- which program it is -------------------------------------------------------------------------------------


def program_digest(path: Path) -> str:
    """The program file's sha256, read once per path, size and modification time."""
    try:
        state = path.stat()
    except FileNotFoundError:
        raise EngineError(FailureReason.ENGINE_NOT_FOUND, f"{path.name} does not exist") from None
    return _digest(path.resolve(), state.st_size, state.st_mtime_ns)


@functools.cache
def _digest(path: Path, size: int, mtime_ns: int) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()
