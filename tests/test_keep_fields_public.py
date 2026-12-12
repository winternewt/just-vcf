"""`keep_fields` round trip on a public whole genome (RM313): `load(keep_fields)` → `write_vcf` →
`load(keep_fields)` gives back the same `extra` values and declarations, where RM312's tests are
synthetic inline VCFs only.

Opt-in: `JUST_VCF_PUBLIC_GENOMES_DIR` names a directory holding Livia Zaharia's DRAGEN genome
(Zenodo record 19487816, CC-BY-4.0, `SIMHIFQTILQ.hard-filtered.vcf.gz`), as just-prs caches it. It
skips when the variable is unset or the file is absent. Every assertion is a frame or set equality:
no row is printed."""

from pathlib import Path

import polars as pl
import pytest

from just_vcf import load, write_vcf
from just_vcf.schema import EXTRA

DRAGEN = "SIMHIFQTILQ.hard-filtered.vcf.gz"
KEEP = [
    "format.AF",  # Number=A, Float
    "format.F1R2",  # Number=R, Integer
    "format.JDP",  # Number=1, Integer
    "format.JPL",  # Number=., Integer
    "format.MB",  # Number=4, Integer
    "format.PRI",  # Number=G, Float
    "info.ALLELE_ID",  # Number=R, String
    "info.DP",  # Number=1, Integer
    "info.EVENT",  # Number=A, String
    "info.FS",  # Number=1, Float
    "info.HML",  # Flag
    "info.RU",  # Number=1, String
]
"""Keys the DRAGEN header declares and the frames do not carry as columns, one of each Number and Type."""


@pytest.fixture(scope="module")
def dragen(public_genomes_dir: Path) -> Path:
    path = public_genomes_dir / DRAGEN
    if not path.is_file():
        pytest.skip(f"{path} is absent")
    return path


def test_kept_fields_read_back_from_a_written_public_genome(dragen: Path, tmp_path: Path) -> None:
    first = load(dragen, keep_fields=KEEP)
    assert [d.name for d in first.extra_declarations] == KEEP
    # Every kept key holds a value somewhere, so the comparison below compares something for each.
    held = first.calls.select([pl.col(EXTRA).struct.field(name).is_not_null().any().alias(name) for name in KEEP]).collect().row(0, named=True)
    assert held == dict.fromkeys(KEEP, True)

    out = tmp_path / "round_trip.vcf.gz"
    written = write_vcf(first, out)
    assert not any("not written" in warning for warning in written.warnings), written.warnings
    again = load(out, keep_fields=KEEP)

    assert again.extra_declarations == first.extra_declarations
    assert again.calls.collect_schema()[EXTRA] == first.calls.collect_schema()[EXTRA]
    columns = ["chrom", "pos", "alts", EXTRA]
    assert again.calls.select(columns).collect().equals(first.calls.select(columns).collect())
