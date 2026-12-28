"""Our group mixture against just-dna-lite's published shares, on the two public genomes (RM394, opt-in).

This checks the port, not the method: D24 says matching just-dna-lite is not the goal, and where our rule answers
otherwise ours stands and the difference is written in docs/ANCESTRY_PANELS.md.

It needs two directories and skips without either, downloading nothing:

- `JUST_VCF_PUBLIC_GENOMES_DIR`: the consented-public whole genomes, `antonkulaga.vcf` (Zenodo 18370498) and
  `SIMHIFQTILQ.hard-filtered.vcf.gz` (Zenodo 19487816);
- `JUST_VCF_LITE_PANELS_DIR`: a directory holding just-dna-lite's own `gnomad_aims.parquet`, its gnomAD v4.1 marker
  table (250,292 markers, GRCh38, one frequency per group and no allele counts). **That file is not ours**: its
  licence is unreviewed, so it is never copied into the repository and never published. It is converted into a
  panel of our layout under `tmp_path` for the run, and the conversion goes no further.

just-dna-lite's published shares are read from its `docs/ancestry/gnomad_admixture.md` ("The two public genomes",
measured 2026-12-23 with absent markers restored by its own rules).
"""

from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from just_vcf import load  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    AncestryPanel,
    GroupData,
    PanelGroup,
    PanelSource,
    group_mixture,
    write_panel,
)

GROUPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")
"""just-dna-lite's `mixture.DEFAULT_GROUPS`: gnomAD's `remaining` is no population and `ami` is a founder group
inside European ancestry."""

BROAD = {"afr": "AFR", "amr": "AMR", "asj": "EUR", "eas": "EAS", "fin": "EUR", "mid": None, "nfe": "EUR", "sas": "SAS"}
"""gnomAD's groups folded onto the five continental ones. Middle Eastern folds onto none, and is left so rather
than pushed into a group it does not belong to."""

PUBLISHED = {
    "antonkulaga.vcf": {"nfe": 0.783, "fin": 0.168, "sas": 0.020, "asj": 0.019, "mid": 0.010, "eas": 0.0, "amr": 0.0, "afr": 0.0},
    "SIMHIFQTILQ.hard-filtered.vcf.gz": {"nfe": 0.620, "asj": 0.242, "mid": 0.087, "fin": 0.050, "sas": 0.0, "eas": 0.0, "amr": 0.0, "afr": 0.0},
}
"""just-dna-lite's `restore` shares for the two genomes, from its docs/ancestry/gnomad_admixture.md."""

TOLERANCE = 0.03
"""How far a share may differ from just-dna-lite's. Measured 2026-12-28 (docs/ANCESTRY_PANELS.md, "Against
just-dna-lite's published shares"): the largest difference over both genomes and all eight groups is 0.017, from
the two libraries reading absent sites differently. For scale, just-dna-lite's own two readings of one genome
(`restore` and `truncated`) differ by up to 0.10 for a group. A difference above this floor is a finding for
docs/ANCESTRY_PANELS.md, not a failure of the fixture."""


@pytest.fixture(scope="module")
def lite_panel(lite_panels_dir: Path, tmp_path_factory: pytest.TempPathFactory) -> AncestryPanel:
    """just-dna-lite's gnomAD marker table as a frequency-only panel of our layout, in a temporary directory."""
    source_file = lite_panels_dir / "gnomad_aims.parquet"
    if not source_file.is_file():
        pytest.skip(f"no {source_file.name} in JUST_VCF_LITE_PANELS_DIR")
    table = (
        pl.read_parquet(source_file, columns=["chrom", "pos", "ref", "alt", *(f"AF_{g}" for g in GROUPS)])
        .with_columns(pl.col("chrom").cast(pl.String), pl.col("pos").cast(pl.Int64))
        .unique(["chrom", "pos"], keep="first", maintain_order=True)
        .rename({f"AF_{g}": f"af_{g}" for g in GROUPS})
        .with_columns(pl.col(f"af_{g}").cast(pl.Float64) for g in GROUPS)
    )
    return write_panel(
        tmp_path_factory.mktemp("lite_panel"),
        table,
        panel="gnomad_aims",
        version="just-dna-lite's own file, converted here",
        assembly="GRCh38",
        method="converted from just-dna-lite's gnomad_aims.parquet",
        method_version="1",
        parameters={"groups": list(GROUPS)},
        sources=[
            PanelSource(
                name="gnomAD v4.1 allele frequencies, through just-dna-lite's gnomad_aims.parquet",
                version=None, url=None, sha256=None, licence=None, licence_reviewed=False,
            )
        ],
        group_data=GroupData.FREQUENCIES,
        groups=[
            PanelGroup(population_index=i + 1, population=g, source_label=g, ancestry=BROAD[g], n_people=None)
            for i, g in enumerate(GROUPS)
        ],
    )


@pytest.mark.parametrize("genome", sorted(PUBLISHED))
def test_the_mixture_reproduces_just_dna_lites_shares(lite_panel: AncestryPanel, public_genomes_dir: Path, genome: str) -> None:
    """Each group's share is within `TOLERANCE` of just-dna-lite's published one, and the leading group is the
    same. Only counts and shares are read here; no row of either genome is printed."""
    path = public_genomes_dir / genome
    if not path.is_file():
        pytest.skip(f"no {genome} in JUST_VCF_PUBLIC_GENOMES_DIR")
    answer = group_mixture(load(path), lite_panel)
    assert answer and answer.reason is None, answer.detail
    published = PUBLISHED[genome]
    assert answer.estimate == max(published, key=published.get)
    differences = {group: answer.proportions[group] - published[group] for group in GROUPS}
    assert max(abs(d) for d in differences.values()) <= TOLERANCE, (
        f"{genome}: ours {answer.proportions}, just-dna-lite's {published}, differences {differences}; "
        f"{answer.n_sites_used} of {answer.n_sites_panel} sites read "
        f"({answer.n_sites_observed} observed, {answer.n_sites_absent_as_reference} absent read as reference)"
    )
    assert answer.broad_shares["EUR"] > 0.8, "both genomes are European by every reading of them"
