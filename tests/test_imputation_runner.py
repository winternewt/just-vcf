"""Running an external program: its folder, its isolation, its limits, and what of its words leaves the folder (B2, B6)."""

import logging
import os
import re
import signal
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from just_vcf.imputation import runner
from just_vcf.imputation.contract import EngineError, FailureReason

CONNECT = "import socket, sys; socket.create_connection(('127.0.0.1', int(sys.argv[1])), timeout=5)"


@pytest.fixture
def offline() -> None:
    try:
        runner.offline_prefix()
    except EngineError as error:
        pytest.skip(str(error))


def alive(pid: int) -> bool:
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0] not in "ZX"
    except (FileNotFoundError, ProcessLookupError):
        return False


def gone_soon(pid: int) -> bool:
    until = time.monotonic() + 10
    while alive(pid) and time.monotonic() < until:
        time.sleep(0.02)
    return not alive(pid)


# --- the folder ---


def test_a_job_folder_is_private_and_goes_when_the_job_ends(tmp_path: Path) -> None:
    """B6."""
    with runner.job_folder(tmp_path) as folder:
        assert folder.parent == tmp_path.resolve() and folder.stat().st_mode & 0o777 == 0o700
        (folder / "inside").mkdir()
        (folder / "inside" / "rows").write_text("x")
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("error", [ValueError, KeyboardInterrupt, SystemExit])
def test_a_job_folder_goes_when_the_job_fails_or_is_interrupted(tmp_path: Path, error: type[BaseException]) -> None:
    """B6."""
    with pytest.raises(error), runner.job_folder(tmp_path) as folder:
        (folder / "rows").write_text("x")
        raise error()
    assert list(tmp_path.iterdir()) == []


def test_a_job_folder_goes_though_a_program_closed_a_directory_in_it_and_a_linked_one_is_left(tmp_path: Path) -> None:
    """B6. A link out of the folder is removed as a link: what it points to keeps its files and its mode."""
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "panel").write_text("kept")
    outside.chmod(0o555)
    root = tmp_path / "jobs"
    with runner.job_folder(root) as folder:
        (folder / "link").symlink_to(outside)
        closed = folder / "closed"
        (closed / "deeper").mkdir(parents=True)
        (closed / "deeper" / "rows").write_text("x")
        (closed / "deeper").chmod(0)
        closed.chmod(0)
    assert list(root.iterdir()) == []
    mode = outside.stat().st_mode & 0o777
    outside.chmod(0o755)  # So that the test's own folder can be deleted.
    assert (outside / "panel").read_text() == "kept" and mode == 0o555


HOLDER = """
import signal, sys, time
from pathlib import Path
from just_vcf.imputation import runner
root, mode = Path(sys.argv[1]), sys.argv[2]
# A suite started with nohup passes "ignore" down, and job_folder leaves a caller's choice alone.
signal.signal(signal.SIGHUP, signal.SIG_DFL)
with runner.job_folder(root / "jobs") as folder:
    (folder / "rows").write_text("x")
    if mode == "running":
        runner.run_program(["sh", "-c", f"echo $$ > '{root}/pid.part'; mv '{root}/pid.part' '{root}/pid'; sleep 300"], folder=folder)
    (root / "ready").touch()
    time.sleep(300)
"""


def started(root: Path, mode: str, ready: str) -> subprocess.Popen[bytes]:
    """Another Python that holds a job folder, once it does."""
    holder = subprocess.Popen([sys.executable, "-c", HOLDER, str(root), mode])
    until = time.monotonic() + 300
    while not (root / ready).exists():
        assert holder.poll() is None and time.monotonic() < until
        time.sleep(0.05)
    return holder


def make_old(folder: Path) -> None:
    os.utime(folder, (time.time() - 2 * runner._FRESH_S,) * 2)


@pytest.mark.parametrize("number", [signal.SIGTERM, signal.SIGHUP])
def test_a_process_told_to_end_deletes_its_job_folder(tmp_path: Path, number: signal.Signals) -> None:
    """B6. The control: the folder was there, with a file in it."""
    holder = started(tmp_path, "waiting", "ready")
    assert len(list((tmp_path / "jobs").glob("*/rows"))) == 1
    holder.send_signal(number)
    assert holder.wait(60) == 128 + number
    assert list((tmp_path / "jobs").iterdir()) == []


def test_a_process_told_to_end_stops_its_program_first(tmp_path: Path, offline: None) -> None:
    """B6."""
    holder = started(tmp_path, "running", "pid")
    holder.terminate()
    assert holder.wait(60) == 128 + signal.SIGTERM
    assert gone_soon(int((tmp_path / "pid").read_text())) and list((tmp_path / "jobs").iterdir()) == []


def test_a_signal_during_the_deletion_waits_for_its_end(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B6."""
    remove = runner._remove

    def told_to_end_meanwhile(folder: Path) -> None:
        signal.raise_signal(signal.SIGTERM)
        remove(folder)

    monkeypatch.setattr(runner, "_remove", told_to_end_meanwhile)
    with pytest.raises(SystemExit) as caught, runner.job_folder(tmp_path):
        pass
    assert caught.value.code == 128 + signal.SIGTERM and list(tmp_path.iterdir()) == []


def test_the_callers_own_signal_handler_stays_in_charge(tmp_path: Path) -> None:
    came: list[int] = []
    before = signal.signal(signal.SIGTERM, lambda number, _frame: came.append(number))
    try:
        with runner.job_folder(tmp_path) as folder:
            signal.raise_signal(signal.SIGTERM)
            assert came == [signal.SIGTERM] and folder.is_dir()
    finally:
        signal.signal(signal.SIGTERM, before)
    with runner.job_folder(tmp_path):
        assert signal.getsignal(signal.SIGTERM) is runner._end
    assert signal.getsignal(signal.SIGTERM) is before


def test_a_job_outside_the_main_thread_has_its_folder_too(tmp_path: Path) -> None:
    """Only the main thread may set a handler; there the job goes without."""
    seen: list[bool] = []

    def job() -> None:
        with runner.job_folder(tmp_path) as folder:
            seen.append(folder.is_dir())

    thread = threading.Thread(target=job)
    thread.start()
    thread.join()
    assert seen == [True] and list(tmp_path.iterdir()) == []


def test_the_folder_of_a_killed_process_goes_with_the_next_job(tmp_path: Path) -> None:
    """B6. While its process lives an old folder stays, and so does one that is no job's."""
    holder = started(tmp_path, "waiting", "ready")
    jobs = tmp_path / "jobs"
    left = next(jobs.iterdir())
    (jobs / "another").mkdir()
    (jobs / "just-vcf-job-link").symlink_to(tmp_path / "ready")
    for folder in (left, jobs / "another"):
        make_old(folder)
    with runner.job_folder(jobs):
        assert (left / "rows").exists(), "its process is alive"
    holder.kill()
    holder.wait()
    left.chmod(0)
    with runner.job_folder(jobs):
        assert not left.exists()
    assert {path.name for path in jobs.iterdir()} == {"another", "just-vcf-job-link"}


def test_a_folder_just_made_is_not_swept(tmp_path: Path) -> None:
    """Between its making and its lock a living job's folder looks like a dead one's."""
    young = tmp_path / "just-vcf-job-young"
    young.mkdir()
    with runner.job_folder(tmp_path):
        assert young.exists()
    make_old(young)
    with runner.job_folder(tmp_path):
        assert not young.exists()


# --- the network ---


def test_a_program_cannot_reach_the_network(tmp_path: Path, offline: None) -> None:
    """B6. The control: the same program, started plainly, does connect."""
    with socket.create_server(("127.0.0.1", 0)) as server:
        command = [sys.executable, "-c", CONNECT, str(server.getsockname()[1])]
        assert subprocess.run(command, check=False).returncode == 0
        with pytest.raises(EngineError) as caught:
            runner.run_program(command, folder=tmp_path)
    assert caught.value.reason is FailureReason.ENGINE_REJECTED
    assert "Error" in (tmp_path / "run-1.stderr").read_text()


@pytest.mark.parametrize("isolator", runner._ISOLATORS, ids=lambda isolator: isolator[0])
def test_each_isolator_that_works_here_is_accepted_by_a_failed_connection(isolator: tuple[str, ...]) -> None:
    """B6. Each is tried alone, so the second is not left untested where the first works."""
    try:
        prefix = runner._checked_prefix((isolator,))
    except EngineError as error:
        assert error.reason is FailureReason.NO_ISOLATION
        pytest.skip(str(error))
    assert Path(prefix[0]).name == isolator[0] and prefix[1:] == isolator[1:]


@pytest.mark.parametrize(
    ("isolator", "why"),
    [(("env",), "leaves the network open"), (("false",), "does not start a program"), (("no-such-isolator",), "is not installed")],
)
def test_without_isolation_nothing_is_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, isolator: tuple[str, ...], why: str) -> None:
    """B6: never a silent run online. `env` starts the program and isolates nothing, which only a real connection shows."""
    monkeypatch.setattr(runner, "_ISOLATORS", (isolator,))
    with pytest.raises(EngineError, match=why) as caught:
        runner.run_program(["sh", "-c", "touch ran"], folder=tmp_path)
    assert caught.value.reason is FailureReason.NO_ISOLATION
    assert list(tmp_path.iterdir()) == []


# --- one run ---


def test_a_program_runs_in_the_folder_with_a_minimal_environment(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, offline: None) -> None:
    """B6."""
    monkeypatch.setenv("JUST_VCF_TEST_SECRET", "not for a program")
    run = runner.run_program(["sh", "-c", "pwd; env; echo said >&2"], folder=tmp_path, env={"ADDED": "yes"})
    printed = (tmp_path / "run-1.stdout").read_text().splitlines()
    variables = dict(line.split("=", 1) for line in printed[1:])
    folder = str(tmp_path.resolve())
    assert printed[0] == variables["TMPDIR"] == variables["HOME"] == folder
    assert f"-Djava.io.tmpdir={folder}" in variables["JAVA_TOOL_OPTIONS"]
    assert variables["ADDED"] == "yes" and "JUST_VCF_TEST_SECRET" not in variables
    assert (run.exit_code, run.offline, run.stderr_tail) == (0, True, "1 line(s) not repeated here")
    runner.run_program(["true"], folder=tmp_path)
    assert (tmp_path / "run-2.stderr").exists() and (tmp_path / "run-1.stderr").read_text() == "said\n"


def test_the_record_of_a_command_names_no_place_outside_the_folder(tmp_path: Path, offline: None) -> None:
    """B6, C8."""
    inside = tmp_path.resolve() / "out" / "phased"
    arguments = ["ref=/home/someone/panel/chr22.vcf.gz", f"out={inside}", "-Djava.io.tmpdir=/var/x", "-M/maps/b.gz", "../../up/map.gz", "chr22:1-20", "seed=1", str(inside)]
    run = runner.run_program(["/bin/sh", "-c", "exit 0", *arguments], folder=tmp_path)
    assert run.argv == (
        "sh", "-c", "exit 0", "ref=chr22.vcf.gz", "out=out/phased", "-Djava.io.tmpdir=x", "-Mb.gz", "map.gz", "chr22:1-20", "seed=1", "out/phased",
    )


def test_memory_is_that_of_the_whole_tree(tmp_path: Path, offline: None) -> None:
    """B3: two children of 80 MiB each count together, which no single process's peak would show."""
    hold = "import time; x = bytearray(80 << 20); time.sleep(3)"
    both = f"import subprocess, sys; [p.wait() for p in [subprocess.Popen([sys.executable, '-c', {hold!r}]) for _ in range(2)]]"
    run = runner.run_program([sys.executable, "-c", both], folder=tmp_path)
    assert run.seconds >= 3
    assert run.peak_memory_mb is not None and 160 <= run.peak_memory_mb < 1000


# --- how it fails ---


def test_a_run_past_its_time_is_stopped_with_all_it_started(tmp_path: Path, offline: None) -> None:
    started = time.monotonic()
    with pytest.raises(EngineError) as caught:
        runner.run_program(["sh", "-c", "sleep 300 & echo $! > child; echo $$ > parent; sleep 300"], folder=tmp_path, timeout_s=6)
    assert caught.value.reason is FailureReason.TIMED_OUT and time.monotonic() - started < 60
    for name in ("child", "parent"):
        assert gone_soon(int((tmp_path / name).read_text()))


def test_an_interrupt_stops_the_program_and_empties_the_folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, offline: None) -> None:
    """B6. The interrupt comes while the program is watched, once it has written its number."""
    pids: list[int] = []

    def interrupted(pid: int) -> int:
        if (tmp_path / "pid").exists() and (tmp_path / "pid").read_text().strip():
            pids.append(int((tmp_path / "pid").read_text()))
            raise KeyboardInterrupt
        return 0

    monkeypatch.setattr(runner, "_tree_memory_kb", interrupted)
    root = tmp_path / "jobs"
    with pytest.raises(KeyboardInterrupt), runner.job_folder(root) as folder:
        runner.run_program(["sh", "-c", f"touch rows; echo $$ > {tmp_path}/pid; sleep 300"], folder=folder)
    assert gone_soon(pids[0]) and list(root.iterdir()) == []


def test_what_a_program_leaves_running_ends_with_it(tmp_path: Path, offline: None) -> None:
    runner.run_program(["sh", "-c", "sleep 300 & echo $! > child"], folder=tmp_path)
    assert gone_soon(int((tmp_path / "child").read_text()))


def test_a_crash_leaves_no_files(tmp_path: Path, offline: None) -> None:
    """B6."""
    with pytest.raises(EngineError) as caught, runner.job_folder(tmp_path) as folder:
        runner.run_program(["sh", "-c", "echo rows > half.vcf; mktemp >&2; kill -SEGV $$"], folder=folder)
    assert caught.value.reason is FailureReason.ENGINE_REJECTED
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    "script",
    [
        "echo 'Exception in thread \"main\" java.lang.OutOfMemoryError: Java heap space' >&2; exit 1",
        "echo \"terminate called after throwing an instance of 'std::bad_alloc'\" >&2; kill -ABRT $$",
        "echo java.lang.OutOfMemoryError; i=0; while [ $i -lt 400 ]; do echo later; i=$((i+1)); done; exit 2",
        "echo 'Error: Could not reserve enough space for object heap' >&2; exit 1",
        "kill -KILL $$",
        "sh -c 'kill -KILL $$'; exit $?",
    ],
)
def test_running_out_of_memory_is_told_from_other_failures(tmp_path: Path, offline: None, script: str) -> None:
    """B3: by the program's own message, or killed by the system, itself or under a shell."""
    with pytest.raises(EngineError) as caught:
        runner.run_program(["sh", "-c", script], folder=tmp_path)
    assert caught.value.reason is FailureReason.OUT_OF_MEMORY


@pytest.mark.parametrize("script", ["exit 1", "kill -TERM $$", "echo 'memory: 8 GB' >&2; exit 1"])
def test_another_failure_is_not_taken_for_memory(tmp_path: Path, offline: None, script: str) -> None:
    with pytest.raises(EngineError) as caught:
        runner.run_program(["sh", "-c", script], folder=tmp_path)
    assert caught.value.reason is FailureReason.ENGINE_REJECTED


def test_a_missing_program_is_named_before_anything_runs(tmp_path: Path) -> None:
    (tmp_path / "not-executable").write_text("x")
    for program in ("no-such-engine", str(tmp_path / "not-executable"), "/opt/someone/engine"):
        with pytest.raises(EngineError) as caught:
            runner.run_program([program], folder=tmp_path)
        assert caught.value.reason is FailureReason.ENGINE_NOT_FOUND
        assert Path(program).name in str(caught.value) and "/" not in str(caught.value)


# --- what its words may carry out ---

QUOTES = (
    "chr22\t25000029\t.\tT\tC\t.\tPASS\t.\tGT\t0/1",
    "Unexpected genotype AG for sample",
    "the person has two copies of T at 25000029",
    "java.lang.IllegalArgumentException: allele GATTACA of NA12878",
    "GATTACA: No such file or directory",
    "x" * 100_000 + "GATTACA",
)
"""Ways a program can quote a genotype. No pattern would know the second and the third for what they are."""


def test_only_known_things_and_counts_are_said_of_a_programs_words(tmp_path: Path) -> None:
    """B6, audit B: a message is never repeated, not even the part of it that would be harmless."""
    path = tmp_path / "said"
    path.write_text("\n".join(QUOTES) + "\n\nPicked up JAVA_TOOL_OPTIONS: x\n" + QUOTES[-2] + "\n")
    assert runner._said(path) == ("the program refused an argument or a record (1 line(s)); a file was not found (2 line(s)); 4 other line(s) not repeated here", False)
    path.write_text("")
    assert runner._said(path) == ("", False)
    path.write_text("\n".join(f"before {one.words.decode()} GATTACA" for one in runner._KNOWN))
    told, memory = runner._said(path)
    assert memory and "GATTACA" not in told and "before" not in told
    assert all(one.report in told for one in runner._KNOWN)


@pytest.mark.parametrize("stream", ["stdout", "stderr"])
@pytest.mark.parametrize("code", [0, 3])
def test_a_genotype_a_program_prints_stays_in_the_folder(tmp_path: Path, caplog: pytest.LogCaptureFixture, offline: None, stream: str, code: int) -> None:
    """B6: not in the run, the error or the log. The control: the program did print it, and what is known of it is told."""
    (tmp_path / "words").write_text("\n".join(QUOTES) + "\n")
    script = f"cat words {'>&2' if stream == 'stderr' else ''}; exit {code}"
    caplog.set_level(logging.DEBUG)
    if code:
        with pytest.raises(EngineError) as caught:
            runner.run_program(["sh", "-c", script], folder=tmp_path)
        told = str(caught.value)
        assert f"on {stream}: the program refused" in told and "a file was not found" in told
    else:
        told = repr(runner.run_program(["sh", "-c", script], folder=tmp_path))
    assert (tmp_path / f"run-1.{stream}").read_text() == (tmp_path / "words").read_text()
    leaks = re.compile(r"25000029|genotype AG|copies|GATTACA|NA12878|xxx|0/1")
    assert not leaks.search(told) and not leaks.search(caplog.text)


# --- which program ---


def test_a_program_is_known_by_its_bytes(tmp_path: Path) -> None:
    program = tmp_path / "engine"
    program.write_bytes(b"one")
    first = runner.program_digest(program)
    assert first == subprocess.run(["sha256sum", str(program)], capture_output=True, text=True, check=True).stdout.split()[0]
    program.write_bytes(b"two")
    os.utime(program, ns=(1, 1))
    assert runner.program_digest(program) != first
    with pytest.raises(EngineError) as caught:
        runner.program_digest(tmp_path / "absent")
    assert caught.value.reason is FailureReason.ENGINE_NOT_FOUND
