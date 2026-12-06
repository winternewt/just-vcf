"""The karyotype lines on 1000 Genomes samples joint-called on T2T-CHM13v2.0 (RM286). Opt-in:
`JUST_VCF_T2T_1KGP_DIR` names the directory `scripts/t2t_1kgp_karyotype.py` filled (`samples.tsv`, the
two sample sheets, and one VCF per sample under `samples/`); the tests skip without it.

The callset is public and consented. Its pipeline is sex-aware by the reported sex: a reported man's
non-PAR X is called haploid, and chrY is called for reported men only. So these genomes show what the
T2T thresholds could and could not be calibrated on: the X depth ratio in both groups, the het share
in the two-X group only, the X-degenerate Y depth in the one-X group only. Every expectation is a
relation between the groups the sheets name, computed from the files at run time.
"""

import csv
from pathlib import Path

import pytest

from just_vcf import load, sex_chromosome_evidence
from just_vcf.karyotype import ESTIMATE_BUILDS, SexChromosomeEvidence, estimate, measure
from just_vcf.schema import CallsetType

PER_GROUP = 2
"""Samples taken per reported sex and superpopulation."""


@pytest.fixture(scope="module")
def measured(t2t_1kgp_dir: Path, tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[dict[str, str], SexChromosomeEvidence, SexChromosomeEvidence]]:
    """Per sample: its sheet row, `sex_chromosome_evidence` on its file, and the estimate the same
    measurement gets with the callset type the source callset has (a whole genome)."""
    with (t2t_1kgp_dir / "samples.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    # The first two of each reported sex and superpopulation in the file's order, and the samples the
    # sheets disagree on, so a run takes minutes; the script measures them all.
    taken: dict[tuple[str, str], int] = {}
    chosen = []
    for row in rows:
        group = (row["sex"], row["superpopulation"])
        if row["sex"] != row["sex_2013_sheet"] or taken.get(group, 0) < PER_GROUP:
            chosen.append(row)
            taken[group] = taken.get(group, 0) + (row["sex"] == row["sex_2013_sheet"])
    out = {}
    for row in chosen:
        path = t2t_1kgp_dir / "samples" / f"{row['sample']}.vcf.gz"
        if not path.exists():
            pytest.skip(f"{path} is absent")
        loaded = load(path)
        (evidence,) = sex_chromosome_evidence(loaded)
        as_genome = estimate(measure(loaded.calls, evidence.assembly_label), evidence.facet_id, evidence.assembly_label, CallsetType.WGS)
        out[row["sample"]] = (row, evidence, as_genome)
    return out


def groups(measured: dict) -> tuple[list, list]:
    """Reported men and women, where both sheets agree on the sex."""
    agreed = [(row, evidence) for row, evidence, _ in measured.values() if row["sex"] == row["sex_2013_sheet"]]
    return [e for r, e in agreed if r["sex"] == "1"], [e for r, e in agreed if r["sex"] == "2"]


def test_the_cut_is_labelled_t2t_and_set_aside_as_no_whole_genome(measured: dict) -> None:
    for _row, evidence, _ in measured.values():
        assert evidence.assembly_label == "T2T-CHM13"
        # Three chromosomes' windows are not a genome (RM4), so the facet's own answer is not_wgs.
        assert evidence.callset_type is not CallsetType.WGS
        assert evidence.reason == "not_wgs"


def test_t2t_stays_uncalibrated_and_the_measurements_are_reported(measured: dict) -> None:
    assert "T2T-CHM13" not in ESTIMATE_BUILDS
    for _row, evidence, as_genome in measured.values():
        assert as_genome.reason == "uncalibrated_build"
        assert as_genome.x_copies is None
        assert as_genome.depth == evidence.depth
        assert f"X depth ratio {evidence.depth.x_ratio:.3f}" in as_genome.detail


def test_the_x_depth_ratio_separates_the_reported_sexes(measured: dict) -> None:
    men, women = groups(measured)
    assert men and women
    male_x = [e.depth.x_ratio for e in men]
    female_x = [e.depth.x_ratio for e in women]
    assert None not in male_x and None not in female_x
    assert max(male_x) < min(female_x)


def test_men_are_written_haploid_and_women_diploid_on_x(measured: dict) -> None:
    men, women = groups(measured)
    for evidence in men:
        assert evidence.x_heterozygosity.haploid_alt_sites > evidence.x_heterozygosity.diploid_alt_sites
    for evidence in women:
        assert evidence.x_heterozygosity.diploid_alt_sites > evidence.x_heterozygosity.haploid_alt_sites
        assert evidence.x_heterozygosity.het_share is not None


def test_women_have_no_y_rows_so_the_y_line_has_no_two_x_side(measured: dict) -> None:
    men, women = groups(measured)
    for evidence in women:
        assert evidence.ploidy["y_nonpar"].one + evidence.ploidy["y_nonpar"].two + evidence.ploidy["y_nonpar"].more == 0
        assert evidence.depth.y_ratio is None
    assert all(evidence.depth.y_sites > 0 for evidence in men)


def test_a_sample_the_sheets_disagree_on_is_read_by_its_depth_not_the_callers_ploidy(measured: dict) -> None:
    """HG02300: the 2013 sheet says male, the high-coverage sheet female, and the pipeline called it as a
    man (haploid X, a chrY column). Its X depth is the line that does not come from that decision."""
    men, women = groups(measured)
    disputed = [evidence for row, evidence, _ in measured.values() if row["sex"] != row["sex_2013_sheet"]]
    if not disputed:
        pytest.skip("no sample the two sheets disagree on")
    for evidence in disputed:
        assert evidence.x_heterozygosity.diploid_alt_sites == 0  # written as one X, by the caller
        assert evidence.depth.x_ratio > max(e.depth.x_ratio for e in men)
        assert evidence.depth.x_ratio >= min(e.depth.x_ratio for e in women)
        # Its chrY column holds fewer X-degenerate Y calls with depth, at a lower depth, than any man's.
        assert evidence.depth.y_sites < min(e.depth.y_sites for e in men)
        assert evidence.depth.y_median_dp < min(e.depth.y_median_dp for e in men)
