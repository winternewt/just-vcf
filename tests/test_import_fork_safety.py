"""`import just_vcf` starts no Polars thread pool, so a process forked after the import can use Polars (S9).

A fork copies only the thread that calls it. A pool the parent started at import is listed in the child as
running, its threads are gone, and the child's first parallel Polars call waits for them forever. A server
that imports its application and then forks its workers meets exactly that. Each case runs in a fresh
interpreter, since this process has used Polars already.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

THREADS = """
import glob
import just_vcf
print("\\n".join(open(name).read().strip() for name in glob.glob("/proc/self/task/*/comm")))
"""

FORKED_LOAD = """
import os, signal, sys
import just_vcf
pid = os.fork()
if pid == 0:
    signal.alarm(60)  # a child that waits for lost threads is ended by the signal, and reported as -14
    calls = just_vcf.load(sys.argv[1]).calls.sort("pos", descending=True).collect()
    os._exit(0 if calls["pos"].to_list() == sorted(calls["pos"].to_list(), reverse=True) and calls.height == 2000 else 1)
print(os.waitstatus_to_exitcode(os.waitpid(pid, 0)[1]))
"""


def fresh(code: str, *args: str) -> str:
    return subprocess.run([sys.executable, "-W", "ignore", "-c", code, *args], capture_output=True, text=True, check=True, timeout=180).stdout


@pytest.mark.skipif(not Path("/proc/self/task").is_dir(), reason="thread names are read from Linux's /proc")
def test_the_import_starts_no_polars_pool() -> None:
    pool = [name for name in fresh(THREADS).splitlines() if name.removeprefix("polars-").isdigit()]
    assert pool == []


@pytest.mark.skipif(not hasattr(os, "fork") or sys.platform == "darwin", reason="a fork is what is tested; macOS forbids one after its frameworks load")
def test_a_process_forked_after_the_import_loads_a_vcf(tmp_path: Path) -> None:
    path = tmp_path / "forked.vcf"
    rows = [f"1\t{100 + 7 * ((i * 997) % 2000)}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1" for i in range(2000)]
    header = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=249250621>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample"
    path.write_text("\n".join([*header, columns, *rows]) + "\n")
    assert fresh(FORKED_LOAD, str(path)).split()[-1] == "0"
