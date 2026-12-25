"""A public cow VCF keeps its contigs past 22 as named, and its load says it is no human genome (RM357, S13).

Opt-in: `JUST_VCF_NONHUMAN_DIR` holds the cut `scripts/nonhuman_vcfs.py` writes (the European Variation
Archive's VGAP001, PRJEB113781: its header whole and the first records of contigs 21 to 29 and X). Skips
without it. Every expected value is read from the cut itself.
"""

from pathlib import Path

import polars as pl
import pytest
from nonhuman_vcfs import CUT

from just_vcf import load
from just_vcf.karyotype import sex_chromosome_evidence
from just_vcf.schema import numbered_past_autosomes


@pytest.fixture(scope="module")
def cow(nonhuman_dir: Path) -> Path:
    path = nonhuman_dir / CUT
    if not path.is_file():
        pytest.skip(f"{path} is absent: run scripts/nonhuman_vcfs.py fetch")
    return path


def _file_contigs(path: Path) -> tuple[list[str], set[str]]:
    """The `##contig` IDs the header declares, and the contigs the records are on, as written."""
    declared, used = [], set()
    with path.open() as handle:
        for line in handle:
            if line.startswith("##contig=<ID="):
                declared.append(line[len("##contig=<ID=") :].split(",")[0].rstrip(">\n"))
            elif not line.startswith("#"):
                used.add(line.split("\t", 1)[0])
    return declared, used


def test_the_cow_keeps_its_contigs_past_22(cow: Path) -> None:
    declared, used = _file_contigs(cow)
    past = numbered_past_autosomes(declared)
    assert set(past) & used, "the cut has records on contigs past 22, or it tests nothing"
    loaded = load(cow)
    calls = loaded.calls.collect()
    # Each record on the contig it names: 23's never on X, X's still on X.
    written = pl.read_csv(cow, separator="\t", comment_prefix="##", columns=["#CHROM", "POS"], schema_overrides={"#CHROM": pl.String})
    assert sorted(zip(calls["chrom"], calls["pos"])) == sorted(zip(written["#CHROM"], written["POS"]))
    facet = loaded.facets.collect().row(0, named=True)
    assert facet["contig_map"] == [{"source": name, "chrom": name} for name in sorted(used)]
    warnings = [w for w in loaded.warnings if "numbered past 22" in w]
    assert len(warnings) == 1, loaded.warnings
    assert warnings[0].startswith(f"{len(past)} contig(s) numbered past 22 ({', '.join(past[:8])}")
    # No length on its ##contig lines, so no build; without one, no karyotype. No callset type is inferred by the human
    # rules (the code before typed this cut `panel`), so absence is unknown.
    assert facet["assembly_label"] is None
    assert (facet["callset_type"], facet["absence_means"]) == (None, "unknown")
    (evidence,) = sex_chromosome_evidence(loaded)
    assert evidence.reason == "no_build"
