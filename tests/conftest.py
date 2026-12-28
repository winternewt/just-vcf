import os
import sys
from collections.abc import Iterator
from pathlib import Path

import pytest

# scripts/ holds dev tools that import each other by module name (pgp_participants imports pgp_leech).
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

OPT_IN = (
    "JUST_VCF_SAMPLES_DIR",
    "JUST_VCF_ANCESTRY_DIR",
    "JUST_VCF_MANIFESTS_DIR",
    "JUST_VCF_TEST_REFERENCE_DIR",
    "JUST_VCF_TEST_CHAIN_DIR",
    "JUST_VCF_T2T_1KGP_DIR",
    "JUST_VCF_PUBLIC_GENOMES_DIR",
    "JUST_VCF_GIAB_DIR",
    "JUST_VCF_NONHUMAN_DIR",
    "JUST_VCF_LITE_PANELS_DIR",
)
"""The variables that point tests at private genomes and real reference data. Each is empty unless the
shell running pytest sets it: a repo `.env` never opts a run in (the CLI's `load_dotenv` keeps a value
already set, the empty one included). An opt-in run names them on its command line."""

for _name in OPT_IN:
    os.environ.setdefault(_name, "")

# No progress bars: a garbage collection that finalizes one of polars-bio's unclosed bars while another is created
# raises inside tqdm (P26, tqdm #1987, met once in a full run). tqdm reads this when it is first imported, so it is set
# here, before any test module imports polars-bio.
os.environ.setdefault("TQDM_DISABLE", "1")


def _physical_cores() -> int:
    """The physical cores this process may run on: distinct (package, core) pairs in /proc/cpuinfo among the logical CPUs
    of its affinity mask, else the logical CPUs it may use.

    The mask counts because the machine keeps cores apart for the person's desktop (the person, through the sysadmin
    seat, 2026-12-26: the agents run on CPUs 0-5 and 8-13, "Size thread pools to 6 physical cores, not 8").
    """
    allowed = os.sched_getaffinity(0) if hasattr(os, "sched_getaffinity") else set(range(os.cpu_count() or 1))
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        pairs: set[tuple[str, str]] = set()
        processor = -1
        package = core = ""
        for line in cpuinfo.read_text().splitlines():
            key, _, value = line.partition(":")
            key, value = key.strip(), value.strip()
            if key == "processor":
                processor = int(value)
            elif key == "physical id":
                package = value
            elif key == "core id":
                core = value
                if processor in allowed:
                    pairs.add((package, core))
        if pairs:
            return len(pairs)
    return len(allowed) or 1


# Threads per test process: the physical cores shared out among pytest-xdist's workers, never each worker's own pool of
# one thread per logical core (four workers on 16 logical cores made about 50 threads apiece, which slows a run rather
# than speeding it; the person, 2026-12-25: "Scale threads to real cores number. 48 threads is not speadup, it is
# slowdown"), and halved again since many agents' runs stack on this one machine (same day: "stacked pytests still waste
# thread switching context without real benefit ... add yet another one 1/2 multiplier"). Each library reads its variable when it is first imported, so this runs before any test module imports
# polars, polars-bio (DataFusion's tokio runtime), or numpy's BLAS. A value the shell already set stands.
THREAD_VARIABLES = (
    "POLARS_MAX_THREADS",
    "RAYON_NUM_THREADS",
    "TOKIO_WORKER_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
)
STACKED_RUNS = 2
"""The share is divided once more by this: several agents' test runs stack on one machine."""
_SHELL_SET = frozenset(name for name in THREAD_VARIABLES if name in os.environ)


def _share(threads: int) -> str:
    """One pool's share: polars' too, down to one thread on either major since `loading.sink_parquets` stopped polars
    1.44's joint sink from waiting forever on a small pool (RM373; its floor was 4 under 1.x before)."""
    return str(max(1, threads))


for _name in THREAD_VARIABLES:
    os.environ.setdefault(_name, _share(_physical_cores() // STACKED_RUNS))


def pytest_configure(config: pytest.Config) -> None:
    """In the controlling process, share the physical cores among the `-n` workers before they start.

    A worker is a child process that imports this file again; the worker count is not in its environment by then, so
    the share is computed here, where `-n` is known, and the workers inherit it. A variable the shell set is left alone.
    """
    if os.environ.get("PYTEST_XDIST_WORKER"):
        return
    workers = getattr(config.option, "numprocesses", None)
    if isinstance(workers, int) and workers > 1:
        threads = _physical_cores() // workers // STACKED_RUNS
        for name in THREAD_VARIABLES:
            if name not in _SHELL_SET:
                os.environ[name] = _share(threads)


def _opt_in_dir(name: str, value: str | None = None) -> Path:
    """The directory `name` points at, or a skip when it is empty or absent."""
    value = os.environ.get(name, "") if value is None else value
    if not value:
        pytest.skip(f"{name} is not set")
    path = Path(value)
    if not path.is_dir():
        pytest.skip(f"{path} is absent")
    return path


@pytest.fixture(scope="session", autouse=True)
def session_cache(tmp_path_factory: pytest.TempPathFactory) -> Iterator[Path]:
    """The cache a module- or session-scoped fixture writes to. Those are set up before `isolated_cache`
    runs, so without this they loaded into the user's real cache, shared with every other process, where a
    spill went missing under them (met 2026-12-19, `test_reference_support.genomes`)."""
    path = tmp_path_factory.mktemp("session-cache")
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("JUST_VCF_CACHE_DIR", str(path))
        yield path


@pytest.fixture(autouse=True)
def isolated_cache(tmp_path_factory: pytest.TempPathFactory, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Loader cache under a temporary directory, never the user's real cache."""
    path = tmp_path_factory.mktemp("cache")
    monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(path))
    # No configured reference store: a test that wants one passes it or sets the variable itself.
    monkeypatch.setenv("JUST_VCF_REFERENCE_DIR", "")
    # No configured chip manifests either (RM281): a test that reads the real ones asks for `manifests_dir`.
    monkeypatch.setenv("JUST_VCF_MANIFESTS_DIR", "")
    # The default grace period (7 days): the sweep tests age their entries past it.
    monkeypatch.setenv("JUST_VCF_CACHE_GRACE_DAYS", "")
    return path


@pytest.fixture(scope="session")
def samples_dir() -> Path:
    """`JUST_VCF_SAMPLES_DIR` as the shell set it; empty (never the repo `.env`'s value) skips.

    Read when asked, so a test that neutralises the variable with `setenv(…, "")` still skips.
    """
    return _opt_in_dir("JUST_VCF_SAMPLES_DIR")


@pytest.fixture(scope="session")
def ancestry_dir() -> Path:
    """`JUST_VCF_ANCESTRY_DIR`, the directory of reference panels, read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_ANCESTRY_DIR")


_MANIFESTS_DIR = os.environ["JUST_VCF_MANIFESTS_DIR"]
"""`JUST_VCF_MANIFESTS_DIR` as the session started, before `isolated_cache` empties it for every test."""


@pytest.fixture(scope="session")
def manifests_dir() -> Path:
    """`JUST_VCF_MANIFESTS_DIR`, Illumina's manifests, zips or bare CSVs (docs/PROVENANCE.md), read like `samples_dir`.

    The library reads the variable too (RM281), so every test sees it empty; a test that reads the real
    manifests asks for this fixture and sets it itself.
    """
    return _opt_in_dir("JUST_VCF_MANIFESTS_DIR", _MANIFESTS_DIR)


@pytest.fixture(scope="session")
def test_reference_dir() -> Path:
    """`JUST_VCF_TEST_REFERENCE_DIR`, a real reference store (GRCh37 and GRCh38), read like `samples_dir`.

    Apart from `JUST_VCF_REFERENCE_DIR`, which every test sees empty: a test that reads a real assembly
    asks for this fixture, and only reads the store.
    """
    return _opt_in_dir("JUST_VCF_TEST_REFERENCE_DIR")


@pytest.fixture(scope="session")
def test_chain_dir() -> Path:
    """`JUST_VCF_TEST_CHAIN_DIR`, a directory of public UCSC chain files, read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_TEST_CHAIN_DIR")


@pytest.fixture(scope="session")
def t2t_1kgp_dir() -> Path:
    """`JUST_VCF_T2T_1KGP_DIR`, the per-sample cuts of the 1000 Genomes T2T-CHM13 callset that
    `scripts/t2t_1kgp_karyotype.py` writes (RM286), read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_T2T_1KGP_DIR")


@pytest.fixture(scope="session")
def public_genomes_dir() -> Path:
    """`JUST_VCF_PUBLIC_GENOMES_DIR`, the consented-public whole genomes the sibling suites use (Zenodo
    18370498 and 19487816, as just-prs caches them), read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_PUBLIC_GENOMES_DIR")


@pytest.fixture(scope="session")
def lite_panels_dir() -> Path:
    """`JUST_VCF_LITE_PANELS_DIR`, a directory holding just-dna-lite's own derived ancestry panel files
    (`gnomad_aims.parquet`, `ancient_panel.parquet`, `neanderthal_panel.parquet`), for the opt-in comparison of our
    estimators with its published results (RM394, RM395). Their
    licences are unreviewed, so nothing from there is ever copied into this repository. Read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_LITE_PANELS_DIR")


@pytest.fixture(scope="session")
def giab_dir() -> Path:
    """`JUST_VCF_GIAB_DIR`, GIAB's public HG002 benchmark VCFs (v4.2.1, or a cut of one), read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_GIAB_DIR")


@pytest.fixture(scope="session")
def nonhuman_dir() -> Path:
    """`JUST_VCF_NONHUMAN_DIR`, the cut of a public non-human VCF that `scripts/nonhuman_vcfs.py` writes (RM357),
    read like `samples_dir`."""
    return _opt_in_dir("JUST_VCF_NONHUMAN_DIR")


@pytest.fixture(scope="session")
def pgp_root(samples_dir: Path) -> Path:
    """The PGP-HMS download tree under the samples directory (docs/PGP_HMS.md)."""
    root = samples_dir / "pgp-hms"
    if not root.is_dir():
        pytest.skip(f"{root} is absent")
    return root


@pytest.fixture(scope="session")
def pgp_participants(pgp_root: Path) -> Path:
    """`pgp-hms/participants/<hu>/<source>-<id>/<file>`, as written by scripts/pgp_participants.py."""
    root = pgp_root / "participants"
    if not root.is_dir():
        pytest.skip(f"{root} is absent")
    return root
