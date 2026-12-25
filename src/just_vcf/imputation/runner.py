"""Starting one external program cut off from the network, in a folder of its own that is deleted with the job (B2, B6).

Standard library only. A program gets a private folder as its working and temporary directory, a minimal environment,
no network, and no terminal. What it prints goes to files in that folder; what leaves the folder (`ProgramRun`, an
`EngineError`) repeats none of it: only known things a program can say, in this module's words, and counts. Linux only: on a system without `unshare` or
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
import threading
import time
from collections import Counter
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path
from types import FrameType
from typing import NamedTuple, NoReturn

from just_vcf.imputation.contract import EngineError, FailureReason, ProgramRun

try:
    import fcntl
    import resource
except ImportError:  # Windows, where `offline_prefix` finds no isolation, so no program is ever started.
    fcntl = resource = None

logger = logging.getLogger(__name__)

# --- the job's folder -------------------------------------------------------------------------------

_FOLDER_PREFIX = "just-vcf-job-"
_FRESH_S = 60.0
"""A folder this young may not be held yet by the process that made it, so the sweep leaves it for the next one."""


@contextmanager
def job_folder(root: Path | None = None) -> Iterator[Path]:
    """A new folder only this user can open (0700), in `root` or the system's temporary directory. However the block ends,
    the folder is deleted with all it holds (B6): normally, by an exception, by an interrupt from the keyboard, or by a
    SIGTERM or SIGHUP. A folder that cannot be deleted raises, since genotypes would stay behind.

    The two signals end the block as `SystemExit` where nothing else handles them and this is the main thread; a handler
    of the calling program is left in charge. A SIGKILL cannot be answered, so each new job first deletes, in the same
    `root`, the folders whose process is gone."""
    if root is not None:
        root.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.gettempdir() if root is None else root).resolve()
    _sweep(root)
    with _ending_by_signal():
        folder = Path(tempfile.mkdtemp(prefix=_FOLDER_PREFIX, dir=root))
        held = None
        try:
            held = _hold(folder)
            yield folder
        finally:
            with _signals_put_off():
                _remove(folder)
                if held is not None:
                    os.close(held)


def _hold(folder: Path) -> int | None:
    """A lock on `folder` for as long as this process lives, which the system lets go however it dies: a process number
    would not do, since numbers are given out again. None where the file system has no locks; the sweep, which could not
    lock either, then leaves such a folder alone."""
    if fcntl is None:
        return None
    held = os.open(folder, os.O_RDONLY)
    try:
        fcntl.flock(held, fcntl.LOCK_SH)
    except OSError:
        os.close(held)
        return None
    return held


def _sweep(root: Path) -> None:
    """Delete the job folders in `root` that no living process holds. One that cannot be deleted is left, with a warning:
    it is not this job's, which can run beside it."""
    if fcntl is None:
        return
    swept = failed = 0
    for folder in root.glob(f"{_FOLDER_PREFIX}*"):
        try:
            state = folder.lstat()
            if not stat.S_ISDIR(state.st_mode) or state.st_uid != os.getuid() or time.time() - state.st_mtime < _FRESH_S:
                continue
            folder.chmod(stat.S_IRWXU)
            held = os.open(folder, os.O_RDONLY | os.O_NOFOLLOW)
        except FileNotFoundError:
            continue  # Its own job, or another's sweep, deleted it meanwhile.
        except OSError:
            failed += 1
            continue
        try:
            fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
            _remove(folder)
            swept += 1
        except (BlockingIOError, FileNotFoundError):
            pass  # Held by a living process, or deleted meanwhile.
        except OSError:
            failed += 1
        finally:
            os.close(held)
    if swept:
        logger.info("%d job folder(s) of ended processes deleted", swept)
    if failed:
        logger.warning("%d job folder(s) of ended processes could not be deleted; they may hold genotypes", failed)


_ENDING_SIGNALS = tuple(getattr(signal, name) for name in ("SIGTERM", "SIGHUP") if hasattr(signal, name))


def _end(number: int, _frame: FrameType | None) -> NoReturn:
    raise SystemExit(128 + number)


@contextmanager
def _ending_by_signal() -> Iterator[None]:
    """Within the block, a signal that would end this process at once raises `SystemExit` in its place, so that the blocks
    around the running code are left in order. Only for a signal nobody handles, and in the main thread, the only one
    that may set a handler."""
    mine: list[int] = []
    if threading.current_thread() is threading.main_thread():
        mine = [number for number in _ENDING_SIGNALS if signal.getsignal(number) is signal.SIG_DFL]
    for number in mine:
        signal.signal(number, _end)
    try:
        yield
    finally:
        for number in mine:
            signal.signal(number, signal.SIG_DFL)


@contextmanager
def _signals_put_off() -> Iterator[None]:
    """Hold back the signals that could stop a deletion half way; each arrives after the block. Done by handler, not by a
    signal mask: a mask covers one thread, and the system hands the signal to any other (polars keeps several)."""
    came: list[int] = []
    before = {}
    if threading.current_thread() is threading.main_thread():
        before = {number: signal.getsignal(number) for number in (*_ENDING_SIGNALS, signal.SIGINT)}
        before = {number: handler for number, handler in before.items() if callable(handler)}
    for number in before:
        signal.signal(number, lambda number, _frame: came.append(number))
    try:
        yield
    finally:
        for number, handler in before.items():
            signal.signal(number, handler)
        for number in dict.fromkeys(came):
            signal.raise_signal(number)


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
    raise EngineError(FailureReason.NO_ISOLATION, f"no way here to keep a program off the network: {'; '.join(tried)}")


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

def run_program(argv: Sequence[str], *, folder: Path, env: Mapping[str, str] | None = None, timeout_s: float | None = None) -> ProgramRun:
    """Run `argv` offline with `folder` as its working and temporary directory, and wait for it.

    The environment is PATH, a C locale, and HOME, TMPDIR and Java's own temporary directory set to `folder`; `env` adds
    to it. The program and all it started are its own process group, killed when it ends, on `timeout_s`, and on an
    interrupt. Its output stays in `folder` as `run-<n>.stdout` and `run-<n>.stderr`, `n` counting the runs there.
    `ProgramRun.stderr_tail` and an error's message say of it only what `_KNOWN` lists, and how many lines there were: an
    adapter that needs the words reads the file, and repeats none.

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
    said, memory = _said(err_path)
    run = ProgramRun(
        argv=shown,
        exit_code=process.returncode,
        seconds=time.monotonic() - started,
        peak_memory_mb=peak_kb / 1024 if peak_kb else None,
        offline=True,
        stderr_tail=said,
    )
    logger.debug("%s ended with exit code %d after %.1f s", shown[0], run.exit_code, run.seconds)
    if timed_out:
        raise EngineError(FailureReason.TIMED_OUT, f"{shown[0]} was stopped after {timeout_s:g} s")
    if run.exit_code != 0:
        # bwrap and a shell report a killed child as 128 + the signal, `unshare` leaves the program in its own place.
        killed = run.exit_code in (-signal.SIGKILL, 128 + signal.SIGKILL)
        printed, printed_memory = _said(out_path)
        reason = FailureReason.OUT_OF_MEMORY if killed or memory or printed_memory else FailureReason.ENGINE_REJECTED
        words = "".join(f"; on {stream}: {what}" for stream, what in (("stderr", said), ("stdout", printed)) if what)
        raise EngineError(reason, f"{shown[0]} ended with exit code {run.exit_code}{words}")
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


# --- what leaves the folder --------------------------------------------------------------------------------


class _Known(NamedTuple):
    """Something a program may say, and what is reported in its place."""

    words: bytes
    report: str
    memory: bool = False
    """It says that the memory ran out."""


_KNOWN: tuple[_Known, ...] = (
    _Known(b"java.lang.OutOfMemoryError", "Java ran out of memory", memory=True),
    _Known(b"insufficient memory for the Java Runtime Environment", "Java could not get its memory", memory=True),
    _Known(b"Could not reserve enough space", "Java could not get its memory", memory=True),
    _Known(b"std::bad_alloc", "an allocation of memory failed", memory=True),
    _Known(b"Cannot allocate memory", "an allocation of memory failed", memory=True),
    _Known(b"No space left on device", "the disk is full"),
    _Known(b"Disk quota exceeded", "the disk quota is used up"),
    _Known(b"No such file or directory", "a file was not found"),
    _Known(b"FileNotFoundException", "a file was not found"),
    _Known(b"Permission denied", "a file may not be opened"),
    _Known(b"Read-only file system", "a file may not be written"),
    _Known(b"Too many open files", "too many files are open"),
    _Known(b"error while loading shared libraries", "a shared library is missing"),
    _Known(b"UnsupportedClassVersionError", "the Java found is too old"),
    _Known(b"Unrecognized VM option", "Java refused an option"),
    _Known(b"Unable to access jarfile", "Java could not open the jar"),
    _Known(b"IllegalArgumentException", "the program refused an argument or a record"),
    _Known(b"NumberFormatException", "the program could not read a number"),
    _Known(b"NullPointerException", "the program failed inside"),
    _Known(b"IndexOutOfBoundsException", "the program failed inside"),
    _Known(b"Segmentation fault", "the program failed inside"),
    _Known(b"Assertion", "the program failed inside"),
)
"""All that is ever repeated of a program's words: the reports, which are written here, never the line they were found in."""


def _said(path: Path) -> tuple[str, bool]:
    """What the program printed to `path`, as the known things it said and counts of lines, and whether one of them is that
    the memory ran out. No text of the file is in it: a filter for what resembles a genotype cannot know every way a
    program may quote one, so the words stay in the folder."""
    reports: Counter[str] = Counter()
    others, memory = 0, False
    with path.open("rb") as lines:
        for line in lines:
            if not line.strip() or line.startswith(b"Picked up JAVA_TOOL_OPTIONS"):
                continue
            known = next((one for one in _KNOWN if one.words in line), None)
            if known is None:
                others += 1
            else:
                reports[known.report] += 1
                memory |= known.memory
    parts = [f"{report} ({count} line(s))" for report, count in reports.items()]
    if others:
        parts.append(f"{others} {'other ' if parts else ''}line(s) not repeated here")
    return "; ".join(parts), memory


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
