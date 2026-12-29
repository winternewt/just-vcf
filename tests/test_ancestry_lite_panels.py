"""The ancient mixture and the f4 ratio against just-dna-lite's published results, on its own panels (RM395), opt-in.

It checks the port, and is not the goal (docs/DECISIONS.md D24). `JUST_VCF_LITE_PANELS_DIR` holds just-dna-lite's
`ancient_panel.parquet` and `neanderthal_panel.parquet`, at its top level or one directory down, and
`JUST_VCF_PUBLIC_GENOMES_DIR` the two public genomes (Zenodo 18370498 and 19487816). Each case skips without its files.
The panels' sources' terms are unreviewed, so neither file is in the repository; each is converted into a temporary
directory. The published numbers are just-dna-lite's at 2eb7ab90, `docs/ancestry/ancient_mixture.md` and
`docs/ancestry/neanderthal_share.md`. The conversion itself is tested always, on made-up files of the same columns.
"""

import hashlib
from collections.abc import Callable
from pathlib import Path

import numpy as np
import polars as pl
import pytest

pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import counts_panel  # noqa: E402

from just_vcf import Loaded, load  # noqa: E402
from just_vcf.ancestry import AncestryPanel, ancient_mixture, f4_ratio  # noqa: E402

GENOMES = ("antonkulaga.vcf", "SIMHIFQTILQ.hard-filtered.vcf.gz")
SOURCES = ("whg", "farmer", "steppe")
ROLES = {"source": "vindija", "sister": "altai", "outgroup": "chimp", "baseline": "africa"}
SHA256 = {
    "ancient_panel.parquet": "fd1c98bb4c7a09aea88b8d184e57309ebd491232aa6442e2b2d07392d3feb77f",
    "neanderthal_panel.parquet": "e82418c728ff91aad9d13e9b4ce1d8992a91e487cd4346430d1cb5d45c655684",
}
ANCIENT = {GENOMES[0]: ((0.159, 0.400, 0.441), 0.021), GENOMES[1]: ((0.084, 0.499, 0.418), 0.012)}
"""Published shares in the order of `SOURCES`, and the distance."""
NEANDERTHAL = {GENOMES[0]: 0.018, GENOMES[1]: 0.021}


def convert_ancient(table: pl.DataFrame, panel_dir: Path) -> AncestryPanel:
    """`x_<source>`, `n_<source>` as our counts."""
    return counts_panel(panel_dir, table.select("chrom", "pos", "ref", "alt"), {s: (table[f"x_{s}"].to_numpy(), table[f"n_{s}"].to_numpy()) for s in SOURCES})


def convert_neanderthal(table: pl.DataFrame, panel_dir: Path) -> AncestryPanel:
    """Three genomes' copies of `alt` as counts of two alleles, and the African counts."""
    two = np.full(table.height, 2)
    counts = {name: (table[name].to_numpy(), two) for name in ("altai", "vindija", "chimp")}
    return counts_panel(panel_dir, table.select("chrom", "pos", "ref", "alt"), counts | {"africa": (table["x_africa"].to_numpy(), table["n_africa"].to_numpy())})


def _lite(lite_panels_dir: Path, name: str) -> pl.DataFrame:
    found = [path for path in (lite_panels_dir / name, *sorted(lite_panels_dir.glob(f"*/{name}"))) if path.is_file()]
    if not found:
        pytest.skip(f"no {name} under JUST_VCF_LITE_PANELS_DIR")
    assert hashlib.sha256(found[0].read_bytes()).hexdigest() == SHA256[name], "not the file the published numbers rest on"
    return pl.read_parquet(found[0])


@pytest.fixture(scope="module")
def panel_of(lite_panels_dir: Path, tmp_path_factory: pytest.TempPathFactory) -> Callable[[str], AncestryPanel]:
    convert = {"ancient_panel.parquet": convert_ancient, "neanderthal_panel.parquet": convert_neanderthal}
    return lambda name: convert[name](_lite(lite_panels_dir, name), tmp_path_factory.mktemp("lite"))


@pytest.fixture(scope="module", params=GENOMES)
def genome(request: pytest.FixtureRequest, lite_panels_dir: Path, public_genomes_dir: Path) -> tuple[str, Loaded]:
    """One genome at a time. Loaded only where a panel is there to read it at."""
    if not any(list(lite_panels_dir.glob(name)) + list(lite_panels_dir.glob(f"*/{name}")) for name in SHA256):
        pytest.skip("neither of just-dna-lite's panels is under JUST_VCF_LITE_PANELS_DIR")
    path = public_genomes_dir / request.param
    if not path.is_file():
        pytest.skip(f"{request.param} is absent")
    return request.param, load(path)


def test_the_ancient_shares_are_the_published_ones(genome: tuple[str, Loaded], panel_of: Callable[[str], AncestryPanel]) -> None:
    name, loaded = genome
    answer = ancient_mixture(loaded, panel_of("ancient_panel.parquet"))
    shares, distance = ANCIENT[name]
    assert answer, (answer.reason, answer.detail)
    assert tuple(answer.shares[s] for s in SOURCES) == pytest.approx(shares, abs=0.02)
    assert answer.distance == pytest.approx(distance, abs=0.01) and answer.fit == "inside"


def test_the_neanderthal_share_is_the_published_one(genome: tuple[str, Loaded], panel_of: Callable[[str], AncestryPanel]) -> None:
    name, loaded = genome
    answer = f4_ratio(loaded, panel_of("neanderthal_panel.parquet"), **ROLES)
    assert answer, (answer.reason, answer.detail)
    assert answer.share == pytest.approx(NEANDERTHAL[name], abs=0.004)


def test_the_conversion_keeps_every_count(tmp_path: Path) -> None:
    key = {"chrom": ["1", "2", "10"], "pos": pl.Series([10, 20, 30], dtype=pl.UInt32), "ref": ["A", "C", "G"], "alt": ["C", "A", "T"]}
    ancient = pl.DataFrame(key | {f"{kind}_{s}": pl.Series([i + k, i, 30 * k + i], dtype=pl.UInt16) for i, s in enumerate(SOURCES) for k, kind in enumerate(("x", "n"))})
    ancient = ancient.with_columns((pl.col(f"n_{s}") + 30).alias(f"n_{s}") for s in SOURCES)
    made = convert_ancient(ancient, tmp_path / "ancient")
    assert made.groups == SOURCES
    assert made.table.select(f"ac_{s}" for s in SOURCES).rows() == ancient.select(f"x_{s}" for s in SOURCES).rows()
    assert made.table.select(f"an_{s}" for s in SOURCES).rows() == ancient.select(f"n_{s}" for s in SOURCES).rows()
    archaic = pl.DataFrame(key | {"altai": [2, 2, 0], "vindija": [1, 2, 0], "chimp": [0, 0, 2], "x_africa": [3, 50, 100], "n_africa": [100, 200, 250]})
    made = convert_neanderthal(archaic, tmp_path / "archaic")
    assert made.frequencies()[:, [made.groups.index(g) for g in ("altai", "vindija", "chimp")]].tolist() == [[1.0, 0.5, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    assert made.table.select("ac_africa", "an_africa").rows() == [(3, 100), (50, 200), (100, 250)]
