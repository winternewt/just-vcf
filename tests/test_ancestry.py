"""Population inference (RM5) on synthetic panels built here with a fixed seed.

Three populations share base allele frequencies and each redraws a third of the sites, so they are
well separated. Every person is drawn from one population's frequencies, written as a real VCF or
23andMe file and read through `load`, so the expected answer is known from the fixture itself.
"""

import gzip
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")

from threadpoolctl import threadpool_info, threadpool_limits  # noqa: E402

from just_vcf import FACETS, Loaded, load, load_rows  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    ANCESTRY_REASONS,
    CANONICAL_SUPERPOPS,
    DEFAULT_COVERAGE_FLOOR,
    ERROR_METHODS,
    JACKKNIFE_REASONS,
    MIN_JACKKNIFE_BLOCKS,
    AncestryEstimate,
    build_pca_panel,
    consensus,
    continental_of,
    to_continental,
    infer_ancestry,
    build_prive_reference,
    load_pca_panel,
    panel_assemblies,
    prive_proportions,
)
import just_vcf.ancestry.pca as pca_module  # noqa: E402
from just_vcf.ancestry._projection import (  # noqa: E402
    DEFAULT_MISSING,
    RESIDUAL_TOLERANCE,
    build_reference_pca,
    project_samples,
    ref_aug_procrustes,
    standardize,
    svd_eigcov,
    svd_online,
    svd_online_from_projection,
)
from just_vcf.ancestry.pca import PANEL_META_KEYS, jackknife_blocks, panel_paths, project_restricted, restricted_sums  # noqa: E402
from just_vcf.ancestry.sites import facet_of, panel_sites, site_dosages  # noqa: E402
from just_vcf.assembly import ASSEMBLY_LENGTHS  # noqa: E402
from just_vcf.jackknife import weighted_block_jackknife  # noqa: E402
from just_vcf.reference import resolve_ref  # noqa: E402
from just_vcf.schema import BLOCKS, conform  # noqa: E402
from test_unstated_ref import SITE_RECORDS, site_panel, store, with_facet  # noqa: E402, F401 (store is a fixture)
from test_unstated_ref import vcf as unstated_vcf  # noqa: E402
from test_site_genotypes import HOM_REF_INSERTION, INDELS, PANEL  # noqa: E402
from test_site_genotypes import vcf as site_vcf  # noqa: E402

SEED = 20261022
POPULATIONS = {"AFR": "Yoruba", "EAS": "Han", "EUR": "French"}
N_PER_POPULATION = 150
SITES_PER_CONTIG = 500
CONTIGS = ("1", "2", "3")
ALLELE_PAIRS = (("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"), ("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"))
GT_TEXT = {0: "0/0", 1: "0/1", 2: "1/1"}


def _length(assembly: str, contig: str) -> int:
    return next(iter(ASSEMBLY_LENGTHS[assembly][contig]))


def synthetic_panel(
    seed: int, layout: dict[str, int] | None = None, n_per_population: int = N_PER_POPULATION
) -> tuple[pl.DataFrame, dict[str, np.ndarray], np.ndarray, pl.DataFrame]:
    """Sites, per-population ALT frequencies, the reference genotype matrix and its labels.

    `layout` is the number of sites per contig, by default `SITES_PER_CONTIG` on each of `CONTIGS`."""
    layout = layout or dict.fromkeys(CONTIGS, SITES_PER_CONTIG)
    rng = np.random.default_rng(seed)
    n = sum(layout.values())
    pairs = [ALLELE_PAIRS[i] for i in rng.integers(0, len(ALLELE_PAIRS), n)]
    sites = pl.DataFrame(
        {
            "chrom": [c for c, count in layout.items() for _ in range(count)],
            "pos": [10_000 + 1_000 * i for count in layout.values() for i in range(count)],
            "ref": [r for r, _ in pairs],
            "alt": [a for _, a in pairs],
        }
    )
    base = rng.uniform(0.05, 0.5, n)
    freqs = {}
    for group in POPULATIONS:
        freq = base.copy()
        redrawn = rng.choice(n, n // 3, replace=False)
        freq[redrawn] = rng.uniform(0.05, 0.95, redrawn.size)
        freqs[group] = freq
    genotypes = np.hstack(
        [rng.binomial(2, freqs[group][:, None] * np.ones((1, n_per_population))) for group in POPULATIONS]
    ).astype(np.int8)
    labels = pl.DataFrame(
        {
            "iid": [f"{group}{i}" for group in POPULATIONS for i in range(n_per_population)],
            "superpop": [group for group in POPULATIONS for _ in range(n_per_population)],
            "population": [POPULATIONS[group] for group in POPULATIONS for _ in range(n_per_population)],
        }
    )
    return sites, freqs, genotypes, labels


@pytest.fixture(scope="module")
def panel(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray], float]:
    """Panel `synth` on GRCh37: its directory, sites, frequencies and leave-one-out accuracy."""
    panel_dir = tmp_path_factory.mktemp("panels")
    sites, freqs, genotypes, labels = synthetic_panel(SEED)
    built = build_pca_panel(genotypes, sites, labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir)
    return panel_dir, sites, freqs, built.loo_accuracy


def person(freqs: dict[str, np.ndarray], group: str, seed: int) -> np.ndarray:
    return np.random.default_rng(seed).binomial(2, freqs[group]).astype(np.int8)


def write_vcf(
    path: Path,
    sites: pl.DataFrame,
    dosage: np.ndarray,
    *,
    contigs: bool = True,
    variant_only: bool = False,
    header_contigs: tuple[str, ...] = CONTIGS,
) -> Path:
    meta = ["##fileformat=VCFv4.2"]
    if contigs:
        meta += [f"##contig=<ID={c},length={_length('GRCh37', c)}>" for c in header_contigs]
    meta.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    lines = [*meta, "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])]
    for (chrom, pos, ref, alt), d in zip(sites.iter_rows(), dosage.tolist(), strict=True):
        if variant_only and d == 0:
            continue
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{GT_TEXT[d]}")
    path.write_text("\n".join(lines) + "\n")
    return path


def with_absence(loaded: Loaded, absence: str, blocks: pl.LazyFrame | None = None) -> Loaded:
    """The same facet with another `absence_means` (the loader gives a 1,500-site VCF `unknown`)."""
    facets = loaded.facets.with_columns(pl.lit(absence).cast(FACETS["absence_means"]).alias("absence_means"))
    return Loaded(facets=facets, calls=loaded.calls, blocks=loaded.blocks if blocks is None else blocks)


def test_build_separates_the_three_populations(panel) -> None:
    panel_dir, sites, _, loo = panel
    assert loo >= 0.95
    assert panel_assemblies(panel_dir, "synth") == ["GRCh37"]


@pytest.mark.parametrize(
    ("extra_meta", "match"),
    [({"n_variants": 1}, "would replace"), ({"source": {"files": {"a", "b"}}}, "JSON")],
    ids=["clash", "not_json"],
)
def test_a_refused_rebuild_leaves_the_previous_panel_whole(tmp_path: Path, extra_meta: dict, match: str) -> None:
    """`extra_meta` is checked before any file is written: a rebuild it refuses, from other data,
    leaves the three files of the panel already there as they were, and no temporary file beside them."""
    sites, _, genotypes, labels = synthetic_panel(SEED)
    panel_dir = tmp_path / "panels"
    build_pca_panel(genotypes, sites, labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir)
    before = {path.name: path.read_bytes() for path in sorted(panel_dir.iterdir())}
    half = sites.height // 2
    with pytest.raises(ValueError, match=match):
        build_pca_panel(genotypes[:half], sites.head(half), labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir, extra_meta=extra_meta)
    assert {path.name: path.read_bytes() for path in sorted(panel_dir.iterdir())} == before
    assert load_pca_panel(panel_dir, "synth", "GRCh37").sites.height == sites.height
    written = json.loads(panel_paths(panel_dir, "synth", "GRCh37")["meta"].read_text())
    assert set(written) == PANEL_META_KEYS, "the keys extra_meta is checked against are the keys written"


@pytest.mark.parametrize("group", sorted(POPULATIONS))
def test_each_population_is_placed_from_a_full_vcf(panel, tmp_path: Path, group: str) -> None:
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, group, seed=1)
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, dosage))
    result = infer_ancestry(loaded, panel_dir, "synth")
    assert result and result.reason is None
    assert result.estimate == group
    assert result.probabilities[group] >= 0.9 and result.margin >= 0.8
    assert max(result.proportions, key=result.proportions.get) == group
    assert sum(result.proportions.values()) == pytest.approx(1.0, abs=0.01)
    assert result.proportion_method == "pca_nnls"
    assert (result.n_sites_panel, result.n_sites_observed, result.n_sites_used) == (sites.height, sites.height, sites.height)
    assert result.n_sites_absent_as_reference == 0 and result.n_sites_unusable == 0 and result.n_sites_ref_unstated == 0
    assert result.n_sites_class_not_carried == 0
    assert result.coverage == 1.0 and result.panel_assembly == result.facet_assembly == "GRCh37"
    assert result.group_to_continental == {g: g for g in POPULATIONS}
    # Three contigs are fewer blocks than a jackknife is reported on: withheld with a reason, never 0.
    assert result.n_jackknife_blocks == len(CONTIGS) < MIN_JACKKNIFE_BLOCKS
    assert result.jackknife_reason == "too_few_blocks" and result.pc_errors is None and result.proportion_errors is None
    assert infer_ancestry(loaded, panel_dir, "synth") == result


def test_population_resolution(panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs, _ = panel
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, person(freqs, "EAS", seed=2)))
    result = infer_ancestry(loaded, panel_dir, "synth", resolution="population")
    assert result.estimate == "Han"
    assert result.group_to_continental == {"French": "EUR", "Han": "EAS", "Yoruba": "AFR"}
    with pytest.raises(ValueError, match="resolution"):
        infer_ancestry(loaded, panel_dir, "synth", resolution="country")


def test_variant_only_vcf_depends_on_what_absence_means(panel, tmp_path: Path) -> None:
    """Hom-ref sites left out: read as reference only when the facet says absence means that."""
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, "AFR", seed=3)
    n_carrier = int((dosage > 0).sum())
    loaded = load(write_vcf(tmp_path / "v.vcf", sites, dosage, variant_only=True))
    assert facet_of(loaded).absence_means == "unknown"

    as_loaded = infer_ancestry(loaded, panel_dir, "synth")
    assert (as_loaded.n_sites_observed, as_loaded.n_sites_absent_as_reference) == (n_carrier, 0)
    assert as_loaded.coverage == pytest.approx(n_carrier / sites.height)

    genome = infer_ancestry(with_absence(loaded, "weak_reference"), panel_dir, "synth")
    assert genome.estimate == "AFR"
    assert (genome.n_sites_observed, genome.n_sites_absent_as_reference) == (n_carrier, sites.height - n_carrier)
    assert genome.coverage == 1.0
    full = infer_ancestry(load(write_vcf(tmp_path / "f.vcf", sites, dosage)), panel_dir, "synth")
    assert genome.pc_coords == pytest.approx(full.pc_coords)


def test_too_few_sites_is_unknown_not_a_guess(panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs, _ = panel
    keep = 200
    loaded = load(write_vcf(tmp_path / "few.vcf", sites.head(keep), person(freqs, "EUR", seed=4)[:keep]))
    result = infer_ancestry(loaded, panel_dir, "synth")
    assert not result and result.estimate is None and result.reason == "too_few_sites"
    assert result.n_sites_used == keep and result.coverage == pytest.approx(keep / sites.height)
    assert result.probabilities == {} and result.proportions is None
    assert infer_ancestry(loaded, panel_dir, "synth", coverage_floor=0.1)


def test_array_export_is_read_from_its_letters(panel, tmp_path: Path) -> None:
    """A 23andMe file writes no REF; its letters are matched against the panel's two alleles."""
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, "EUR", seed=5)
    no_call = set(range(0, sites.height, 50))
    lines = [
        "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018",
        "# We are using reference human assembly build 37 (also known as Annotation Release 104).",
        "# rsid\tchromosome\tposition\tgenotype",
    ]
    for i, ((chrom, pos, ref, alt), d) in enumerate(zip(sites.iter_rows(), dosage.tolist(), strict=True)):
        letters = "--" if i in no_call else "".join(sorted(ref * (2 - d) + alt * d))
        lines.append(f"rs{i + 1}\t{chrom}\t{pos}\t{letters}")
    path = tmp_path / "genome.txt"
    path.write_text("\n".join(lines) + "\n")
    loaded = load(path)
    assert facet_of(loaded).absence_means == "unknown"
    result = infer_ancestry(loaded, panel_dir, "synth")
    assert result.estimate == "EUR"
    assert result.n_sites_observed == sites.height - len(no_call)
    assert result.n_sites_unusable == len(no_call) and result.n_sites_absent_as_reference == 0


@pytest.mark.parametrize("absence", ["unknown", "weak_reference"])
@pytest.mark.parametrize("group", sorted(POPULATIONS))
def test_a_caller_s_own_rows_are_placed_as_the_file_they_came_from(panel, prive, tmp_path: Path, group: str, absence: str) -> None:
    """RM317: a variant-only VCF's rows handed to `load_rows`, the caller stating what the file does,
    give the same estimate on both methods, whichever way the absences read; only the facet's id differs."""
    panel_dir, sites, freqs, _ = panel
    loaded = with_absence(load(write_vcf(tmp_path / "v.vcf", sites, person(freqs, group, seed=21), variant_only=True)), absence)
    rows = loaded.calls.select("chrom", "pos", "source_ref", "alts", "gt_alleles")
    own = load_rows(rows, assembly="GRCh37", absence_means=absence, variant_classes=["snv", "indel"])
    for estimate in (lambda x: infer_ancestry(x, panel_dir, "synth"), lambda x: prive_proportions(x, prive[0], n_bootstrap=20)):
        of_file, of_rows = estimate(loaded), estimate(own)
        assert of_rows.model_dump(exclude={"facet_ids"}) == of_file.model_dump(exclude={"facet_ids"})
        assert (of_rows.n_sites_absent_as_reference > 0) == (absence == "weak_reference")
    assert infer_ancestry(own, panel_dir, "synth", coverage_floor=0.1).estimate == group or absence == "unknown"


def test_a_caller_s_rows_without_an_assembly_are_unknown(panel, prive, tmp_path: Path) -> None:
    panel_dir, sites, freqs, _ = panel
    loaded = load(write_vcf(tmp_path / "v.vcf", sites, person(freqs, "AFR", seed=22)))
    rows = loaded.calls.select("chrom", "pos", "source_ref", "alts", "gt_alleles")
    for label, reason in ((None, "assembly_unknown"), ("GRCh38", "assembly_mismatch")):
        own = load_rows(rows, assembly=label)
        assert [infer_ancestry(own, panel_dir, "synth").reason, prive_proportions(own, prive[0]).reason] == [reason] * 2


def test_array_letters_from_a_caller_are_placed_whichever_comes_first(panel) -> None:
    """Observed letters, in either order and with no REF, are read against the panel's two alleles."""
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, "EUR", seed=23).tolist()
    letters = [[ref] * (2 - d) + [alt] * d for (_, _, ref, alt), d in zip(sites.iter_rows(), dosage, strict=True)]
    estimates = [
        infer_ancestry(load_rows(sites.select("chrom", "pos", gt_alleles=pl.Series(given)), assembly="GRCh37", callset_type="array"), panel_dir, "synth")
        for given in (letters, [pair[::-1] for pair in letters])
    ]
    assert estimates[0].estimate == estimates[1].estimate == "EUR" and estimates[0].pc_coords == estimates[1].pc_coords
    assert estimates[0].n_sites_observed == sites.height


def _rules_vcf(path: Path) -> Path:
    meta = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=1,length={_length('GRCh37', '1')}>",
        f"##contig=<ID=2,length={_length('GRCh37', '2')}>",
        f"##contig=<ID=X,length={_length('GRCh37', 'X')}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"]),
    ]
    records = [
        "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1",
        "1\t200\t.\tA\tC,G\t.\t.\t.\tGT\t0/2",
        "1\t300\t.\tA\tC,G\t.\t.\t.\tGT\t1/2",
        "1\t400\t.\tA\tG\t.\t.\t.\tGT\t0/.",
        "1\t500\t.\tA\tG\t.\t.\t.\tGT\t./.",
        "1\t600\t.\tA\tG\t.\t.\t.\tGT\t1",
        "1\t700\t.\tA\tG\t.\t.\t.\tGT\t0/1",
        "1\t700\t.\tAT\tA\t.\t.\t.\tGT\t0/1",
        "1\t900\t.\tA\tG\t.\t.\t.\tGT\t1/0",
        "1\t900\t.\tA\tT\t.\t.\t.\tGT\t0/1",
        "1\t1000\t.\tA\tG\t.\t.\t.\tGT\t1/1",
        "1\t1200\t.\tA\t.\t.\t.\t.\tGT\t0/0",
        "1\t1300\t.\tA\tG\t.\t.\t.\tGT\t0/1/.",
    ]
    path.write_text("\n".join([*meta, *records]) + "\n")
    return path


RULE_SITES = pl.DataFrame(
    {
        "chrom": ["1"] * 9 + ["X", "1", "1", "2", "1"],
        "pos": [100, 200, 300, 400, 500, 600, 700, 800, 900, 100, 1000, 1200, 100, 1300],
        "ref_allele": ["A"] * 14,
        "effect_allele": ["G"] * 14,
    }
)
M = DEFAULT_MISSING
# Per site: 0/1; 0/2 over C,G is A/G; 1/2 is C/G (another allele); half-call; no-call; haploid;
# an SNV beside an indel at one position; absent; a split pair (slot pattern); 1/1; absent on X;
# a monomorphic hom-ref record; absent on chromosome 2; triploid.
RULE_DOSAGE = [1, 1, M, M, M, M, 1, M, M, M, 2, 0, M, M]


def test_site_rules_unknown_absence(tmp_path: Path) -> None:
    loaded = load(_rules_vcf(tmp_path / "rules.vcf"))
    facet = facet_of(loaded)
    got = site_dosages(loaded, facet, panel_sites(RULE_SITES))
    assert got.dosage.tolist() == RULE_DOSAGE
    assert (got.n_observed, got.n_absent_as_reference, got.n_unusable) == (5, 0, 6)


def test_site_rules_weak_reference_reads_autosomal_absence_as_reference(tmp_path: Path) -> None:
    loaded = with_absence(load(_rules_vcf(tmp_path / "rules.vcf")), "weak_reference")
    got = site_dosages(loaded, facet_of(loaded), panel_sites(RULE_SITES))
    expected = list(RULE_DOSAGE)
    expected[7] = 0.0  # 1:800, absent
    expected[12] = 0.0  # 2:100, absent; X:100 stays missing (not an autosome)
    assert got.dosage.tolist() == expected
    assert (got.n_observed, got.n_absent_as_reference, got.n_unusable) == (5, 2, 6)


def test_site_dosages_leave_out_the_sites_of_a_region_file(tmp_path: Path) -> None:
    """RM392: `exclude_regions` leaves out 1:100 (observed, 0/1) and 1:800 (absent, read as reference
    on a whole genome). They are counted as `n_excluded_region`, and enter neither `n_observed`,
    `n_absent_as_reference` nor `n_used`; every other site reads as without the file, which is the
    default and leaves `n_excluded_region` at 0."""
    loaded = with_absence(load(_rules_vcf(tmp_path / "rules.vcf")), "weak_reference")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t99\t100\n1\t799\t800\n")
    before = site_dosages(loaded, facet_of(loaded), panel_sites(RULE_SITES))
    got = site_dosages(loaded, facet_of(loaded), panel_sites(RULE_SITES), exclude_regions=bed)
    expected = before.dosage.tolist()
    expected[0] = expected[7] = M
    assert got.dosage.tolist() == expected
    assert before.n_excluded_region == 0 and got.n_excluded_region == 2
    assert (got.n_observed, got.n_absent_as_reference, got.n_used) == (before.n_observed - 1, before.n_absent_as_reference - 1, before.n_used - 2)
    assert (got.n_unusable, got.n_ref_unstated, got.n_class_not_carried) == (before.n_unusable, before.n_ref_unstated, before.n_class_not_carried)


REGION_BED = "chr1\t9999\t60000\n2\t100000\t200500\n"
"""Two regions of the synthetic panel's sites, one in each spelling of a contig."""


def _in_region_bed(sites: pl.DataFrame) -> pl.Series:
    """The sites `REGION_BED` holds, by its 0-based half-open rule: `start < pos <= end`."""
    inside = pl.any_horizontal(
        (pl.col("chrom") == chrom.removeprefix("chr")) & (pl.col("pos") > int(start)) & (pl.col("pos") <= int(end))
        for chrom, start, end in (line.split("\t") for line in REGION_BED.splitlines())
    )
    return sites.select(inside=inside)["inside"]


@pytest.mark.parametrize("method", ["pca_knn", "prive_qp"])
def test_an_estimate_leaves_out_and_counts_the_sites_of_a_region_file(panel, prive, tmp_path: Path, method: str) -> None:
    """RM398: `exclude_regions` reaches both estimators. The count is the panel's sites the file covers, on a facet
    whose silence reads as reference as on one whose silence is unknown, and the placement is the one of a person
    whose rows there were never written. A file that names no region changes nothing."""
    panel_dir, sites, freqs, _ = panel

    def estimate(loaded: Loaded, **options) -> AncestryEstimate:
        return infer_ancestry(loaded, panel_dir, "synth", **options) if method == "pca_knn" else prive_proportions(loaded, prive[0], min_sites=1, **options)

    inside = _in_region_bed(sites)
    assert 0 < inside.sum() < sites.height // 2
    bed, comments = tmp_path / "regions.bed", tmp_path / "none.bed"
    bed.write_text(REGION_BED)
    comments.write_text("# no region\n")
    dosage = person(freqs, "EUR", seed=31)
    whole = with_absence(load(write_vcf(tmp_path / "v.vcf", sites, dosage, variant_only=True)), "weak_reference")
    before, got = estimate(whole), estimate(whole, exclude_regions=bed)
    assert before.n_sites_excluded_region == 0 and estimate(whole, exclude_regions=comments) == before
    assert got and got.n_sites_excluded_region == inside.sum()
    assert got.n_sites_panel == sites.height and got.n_sites_used == sites.height - inside.sum()
    assert got.n_sites_observed == int(((dosage > 0) & ~inside.to_numpy()).sum())

    listed = load(write_vcf(tmp_path / "l.vcf", sites, dosage))
    never_written = load(write_vcf(tmp_path / "n.vcf", sites.filter(~inside), dosage[~inside.to_numpy()]))
    counts = {"facet_ids", "n_sites_excluded_region"}
    assert estimate(listed, exclude_regions=bed).model_dump(exclude=counts) == estimate(never_written).model_dump(exclude=counts)


def test_a_region_file_over_every_site_leaves_the_estimate_unknown(panel, prive, tmp_path: Path) -> None:
    """RM398: too few sites, said so with the count, on both estimators, even with the floors lowered to nothing."""
    panel_dir, sites, freqs, _ = panel
    loaded = with_absence(load(write_vcf(tmp_path / "v.vcf", sites, person(freqs, "AFR", seed=32), variant_only=True)), "weak_reference")
    bed = tmp_path / "all.bed"
    bed.write_text("".join(f"{contig}\t0\t{_length('GRCh37', contig)}\n" for contig in CONTIGS))
    for result in (
        infer_ancestry(loaded, panel_dir, "synth", exclude_regions=bed),
        infer_ancestry(loaded, panel_dir, "synth", coverage_floor=0.0, exclude_regions=bed),
        prive_proportions(loaded, prive[0], min_sites=0, exclude_regions=bed),
    ):
        assert not result and (result.estimate, result.reason) == (None, "too_few_sites")
        assert (result.n_sites_excluded_region, result.n_sites_used) == (sites.height, 0)
        assert f"{sites.height} more lie in regions left out" in result.detail
    with pytest.raises(FileNotFoundError):
        infer_ancestry(loaded, panel_dir, "synth", exclude_regions=tmp_path / "absent.bed")


def with_filter(loaded: Loaded, kept: str | None, absence: str = "weak_reference", blocks: pl.LazyFrame | None = None) -> Loaded:
    """The same facet as a genome cut to one class, as the loader labels one (`None`: not cut)."""
    filtered = with_absence(loaded, absence, blocks)
    facets = filtered.facets.with_columns(content_filter=pl.lit(kept).cast(FACETS["content_filter"]))
    return Loaded(facets=facets, calls=filtered.calls, blocks=filtered.blocks)


def test_an_estimate_names_the_snv_only_facet_whose_silence_it_read(panel, prive, tmp_path: Path) -> None:
    """RM400: a genome cut to its SNVs has its silence read as reference as an uncut one has, the same estimate to
    the last number, and says so: the facet is named, on an answer and on `too_few_sites`, and by a consensus."""
    panel_dir, sites, freqs, _ = panel
    loaded = load(write_vcf(tmp_path / "v.vcf", sites, person(freqs, "EUR", seed=33), variant_only=True))
    facet_id = facet_of(loaded).facet_id
    cut, uncut = with_filter(loaded, "snv_only"), with_filter(loaded, None)
    caveat = {"filtered_absence_facets"}

    def estimates(facet: Loaded) -> list[AncestryEstimate]:
        found = [infer_ancestry(facet, panel_dir, "synth"), prive_proportions(facet, prive[0])]
        few = [infer_ancestry(facet, panel_dir, "synth", coverage_floor=1.1), prive_proportions(facet, prive[0], min_sites=sites.height + 1)]
        assert all(found) and [estimate.reason for estimate in few] == ["too_few_sites"] * 2
        return [*found, *few, consensus(found), consensus(few), consensus([found[0], few[1]])]

    for of_cut, of_uncut in zip(estimates(cut), estimates(uncut), strict=True):
        assert (of_cut.filtered_absence_facets, of_uncut.filtered_absence_facets) == ((facet_id,), ()), of_cut.method
        assert of_cut.model_dump(exclude=caveat) == of_uncut.model_dump(exclude=caveat)


def test_an_snv_only_facet_whose_silence_was_not_read_gets_no_caveat(panel, tmp_path: Path) -> None:
    """RM400's other side: nothing is said of a cut genome that lists every site, of one whose silence is unknown, or
    of a gVCF cut to its SNVs, whose reference blocks state what an absent row is; nor of one cut to its indels."""
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, "AFR", seed=34)
    listed = with_filter(load(write_vcf(tmp_path / "l.vcf", sites, dosage)), "snv_only")
    variants = load(write_vcf(tmp_path / "v.vcf", sites, dosage, variant_only=True))
    blocks = conform(
        pl.LazyFrame(
            {"facet_id": [facet_of(variants).facet_id] * 3, "chrom": list(CONTIGS), "pos": [1] * 3, "end_pos": [_length("GRCh37", c) for c in CONTIGS], "kind": ["ref"] * 3},
            schema_overrides={"pos": pl.UInt32, "end_pos": pl.UInt32},
        ),
        BLOCKS,
    )
    absent = int((dosage == 0).sum())
    for loaded, silent in (
        (listed, 0),
        (with_filter(variants, "snv_only", "unknown"), 0),
        (with_filter(variants, "snv_only", "blocks", blocks), absent),
        (with_filter(variants, "indel_only"), 0),
    ):
        result = infer_ancestry(loaded, panel_dir, "synth", jackknife=False, check_range=False)
        assert (result.n_sites_absent_as_reference, result.filtered_absence_facets) == (silent, ())


def test_site_dosages_count_rows_spelled_against_an_unstated_ref_apart(tmp_path: Path, store) -> None:  # noqa: F811
    """A row whose source REF is only `N` reads no dosage at a site where its ALT is a sequence allele
    (`tests/test_unstated_ref.py` has the reading): those sites are counted as `n_ref_unstated`, apart
    from `n_unusable`, and enter neither `n_used` nor, on a whole-genome facet, the absence count."""
    loaded = with_facet(resolve_ref(load(unstated_vcf(tmp_path, SITE_RECORDS, "sites.vcf")), store), absence_means="weak_reference")
    got = site_dosages(loaded, facet_of(loaded), site_panel())
    # 300, 400, 500 unstated; 600 stated 1/1; 700 a <DEL>, no panel allele; 800 the stated row beside an unstated one; 900 absent.
    assert got.dosage.tolist() == [M, M, M, 2, M, 1, 0]
    assert (got.n_observed, got.n_absent_as_reference, got.n_unusable, got.n_ref_unstated) == (2, 1, 1, 3)
    assert got.n_class_not_carried == 0


def test_site_dosages_count_rows_of_a_facet_that_carries_no_snv_apart(tmp_path: Path) -> None:
    """RM302 (`tests/test_site_genotypes.py` has the reading): an indel-only whole genome's hom-ref
    insertion row at a panel SNV reads no dosage, counted as `n_class_not_carried`, apart from
    `n_unusable`; its silence at the other site says nothing of SNVs, so neither enters `n_used`."""
    loaded = with_absence(site_vcf(tmp_path / "indels.vcf", [HOM_REF_INSERTION, *INDELS]), "weak_reference")
    got = site_dosages(loaded, facet_of(loaded), PANEL)
    assert got.dosage.tolist() == [M, M]
    assert (got.n_observed, got.n_absent_as_reference, got.n_unusable, got.n_ref_unstated, got.n_class_not_carried, got.n_used) == (0, 0, 0, 0, 1, 0)


def test_site_rules_blocks_read_absence_inside_reference_blocks_only(tmp_path: Path) -> None:
    loaded = load(_rules_vcf(tmp_path / "rules.vcf"))
    facet_id = facet_of(loaded).facet_id
    blocks = conform(
        pl.LazyFrame(
            {
                "facet_id": [facet_id] * 4,
                "chrom": ["1", "1", "2", "X"],
                "pos": [750, 1500, 1, 50],
                "end_pos": [850, 1600, 99, 150],
                "kind": ["ref", "ref", "ref", "no_call"],
            },
            schema_overrides={"pos": pl.UInt32, "end_pos": pl.UInt32},
        ),
        BLOCKS,
    )
    gvcf = with_absence(loaded, "blocks", blocks)
    got = site_dosages(gvcf, facet_of(gvcf), panel_sites(RULE_SITES))
    expected = list(RULE_DOSAGE)
    expected[7] = 0.0  # 1:800 inside 1:750-850; 2:100 is past 2:1-99, X:100 is in a no-call block
    assert got.dosage.tolist() == expected
    assert got.n_absent_as_reference == 1


def test_site_rules_reference_reads_absence_outside_any_block_as_reference(tmp_path: Path) -> None:
    """`reference` (CGI's VCF): an omitted autosomal site was called reference; a site a no-call block
    covers was not omitted. 1:800 lies in a long block that a shorter one starts inside."""
    loaded = load(_rules_vcf(tmp_path / "rules.vcf"))
    facet_id = facet_of(loaded).facet_id
    blocks = conform(
        pl.LazyFrame(
            {
                "facet_id": [facet_id] * 3,
                "chrom": ["1", "1", "X"],
                "pos": [700, 750, 50],
                "end_pos": [900, 760, 150],
                "kind": ["no_call", "no_call", "no_call"],
            },
            schema_overrides={"pos": pl.UInt32, "end_pos": pl.UInt32},
        ),
        BLOCKS,
    )
    cgi = with_absence(loaded, "reference", blocks)
    got = site_dosages(cgi, facet_of(cgi), panel_sites(RULE_SITES))
    expected = list(RULE_DOSAGE)
    expected[12] = 0.0  # 2:100, omitted; 1:800 is no-called; X:100 is not an autosome
    assert got.dosage.tolist() == expected
    assert got.n_absent_as_reference == 1


def test_assembly_and_panel_gates(panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs, _ = panel
    dosage = person(freqs, "EAS", seed=6)

    unlabelled = load(write_vcf(tmp_path / "u.vcf", sites, dosage, contigs=False))
    assert facet_of(unlabelled).assembly_label is None
    result = infer_ancestry(unlabelled, panel_dir, "synth")
    assert not result and result.reason == "assembly_unknown" and result.n_sites_used is None

    grch38_dir = tmp_path / "grch38"
    small_sites, _, genotypes, labels = synthetic_panel(SEED + 1)
    build_pca_panel(genotypes, small_sites, labels, panel="synth", assembly="GRCh38", panel_dir=grch38_dir)
    labelled = load(write_vcf(tmp_path / "l.vcf", sites, dosage))
    mismatch = infer_ancestry(labelled, grch38_dir, "synth")
    assert not mismatch and mismatch.reason == "assembly_mismatch" and "GRCh38" in mismatch.detail

    for missing_dir, name in ((tmp_path / "empty", "synth"), (panel_dir, "other")):
        missing = infer_ancestry(labelled, missing_dir, name)
        assert not missing and missing.reason == "panel_missing"


def test_estimate_holds_an_answer_or_a_reason() -> None:
    with pytest.raises(ValueError, match="exactly one"):
        AncestryEstimate(method="pca_knn", panel="p")
    with pytest.raises(ValueError, match="exactly one"):
        AncestryEstimate(method="pca_knn", panel="p", estimate="EUR", reason="too_few_sites")
    with pytest.raises(ValueError, match="unknown ancestry reason"):
        AncestryEstimate(method="pca_knn", panel="p", reason="no_idea")
    assert "too_few_sites" in ANCESTRY_REASONS


def test_a_jackknife_reason_stands_only_where_no_jackknife_does() -> None:
    answered = {"method": "pca_knn", "panel": "p", "estimate": "EUR"}
    with pytest.raises(ValueError, match="cannot sit beside"):
        AncestryEstimate(**answered, jackknife_reason="too_few_blocks", pc_errors=(0.1,))
    with pytest.raises(ValueError, match="cannot sit beside"):
        AncestryEstimate(**answered, jackknife_reason="too_few_blocks", vote_stability=1.0)
    with pytest.raises(ValueError, match="cannot sit beside"):
        AncestryEstimate(method="pca_knn", panel="p", reason="too_few_sites", jackknife_reason="not_requested")
    with pytest.raises(ValueError, match="unknown jackknife reason"):
        AncestryEstimate(**answered, jackknife_reason="tired")
    with pytest.raises(ValueError, match="unknown error method"):
        AncestryEstimate(**answered, error_method="guess")
    assert AncestryEstimate(**answered, jackknife_reason="not_requested").pc_errors is None
    assert {"not_requested", "too_few_blocks"} <= JACKKNIFE_REASONS
    assert {"block_bootstrap", "chromosome_jackknife"} <= ERROR_METHODS


AUTOSOME_LAYOUT = {str(c): 30 + 4 * (23 - c) for c in range(1, 23)}
"""Every autosome, fewer sites on the higher numbers (118 on chromosome 1 down to 34 on 22), as on a
real panel: blocks of unequal size, so the jackknife's weights matter."""
AUTOSOME_CONTIGS = tuple(AUTOSOME_LAYOUT)
JACKKNIFE_FIELDS = {"pc_errors", "vote_stability", "proportion_errors", "error_method", "n_jackknife_blocks", "jackknife_reason"}


@pytest.fixture(scope="module")
def autosome_panel(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray]]:
    """Panel `synth22` on GRCh37 over all 22 autosomes, 100 reference samples per population."""
    panel_dir = tmp_path_factory.mktemp("panels22")
    sites, freqs, genotypes, labels = synthetic_panel(SEED + 22, AUTOSOME_LAYOUT, n_per_population=100)
    build_pca_panel(genotypes, sites, labels, panel="synth22", assembly="GRCh37", panel_dir=panel_dir)
    return panel_dir, sites, freqs


def _autosome_vcf(path: Path, sites: pl.DataFrame, dosage: np.ndarray, chroms: tuple[str, ...] = AUTOSOME_CONTIGS) -> Loaded:
    """A VCF of `dosage` at the panel's sites on `chroms` only, its header naming all 22 autosomes."""
    keep = sites["chrom"].is_in(list(chroms)).to_numpy()
    return load(write_vcf(path, sites.filter(pl.Series(keep)), dosage[keep], header_contigs=AUTOSOME_CONTIGS))


def _standardised(model, dosage: np.ndarray) -> np.ndarray:
    w = dosage.astype(np.float64).reshape((-1, 1))
    standardize(w, model.pca.mean, model.pca.std)
    return w


def test_a_genome_on_every_autosome_carries_its_jackknife(autosome_panel, tmp_path: Path) -> None:
    """One block per autosome; a standard error per PC coordinate and per proportion, none 0; a vote no
    chromosome decides; the same answer twice. `jackknife=False` changes nothing but those fields."""
    panel_dir, sites, freqs = autosome_panel
    loaded = _autosome_vcf(tmp_path / "p.vcf", sites, person(freqs, "EUR", seed=22))
    result = infer_ancestry(loaded, panel_dir, "synth22")
    assert result.estimate == "EUR" and result.n_jackknife_blocks == len(AUTOSOME_LAYOUT)
    assert result.error_method == "chromosome_jackknife" and result.jackknife_reason is None
    assert len(result.pc_errors) == len(result.pc_coords)
    assert all(math.isfinite(e) and e > 0 for e in result.pc_errors)
    assert result.vote_stability == 1.0
    assert set(result.proportion_errors) == set(result.proportions)
    assert all(math.isfinite(e) and e >= 0 for e in result.proportion_errors.values())
    assert infer_ancestry(loaded, panel_dir, "synth22") == result

    plain = infer_ancestry(loaded, panel_dir, "synth22", jackknife=False)
    assert plain.jackknife_reason == "not_requested"
    assert all(getattr(plain, field) is None for field in JACKKNIFE_FIELDS - {"jackknife_reason"})
    assert plain.model_dump(exclude=JACKKNIFE_FIELDS) == result.model_dump(exclude=JACKKNIFE_FIELDS)


@pytest.mark.parametrize("n_chroms", [MIN_JACKKNIFE_BLOCKS - 1, MIN_JACKKNIFE_BLOCKS])
def test_the_jackknife_needs_its_minimum_of_autosomes(autosome_panel, tmp_path: Path, n_chroms: int) -> None:
    """Below `MIN_JACKKNIFE_BLOCKS` autosomes with a site read the uncertainty is withheld with a reason,
    and the blocks found are still counted; at the minimum it runs."""
    panel_dir, sites, freqs = autosome_panel
    loaded = _autosome_vcf(tmp_path / "p.vcf", sites, person(freqs, "AFR", seed=21), AUTOSOME_CONTIGS[:n_chroms])
    result = infer_ancestry(loaded, panel_dir, "synth22")
    assert result and result.n_jackknife_blocks == n_chroms
    if n_chroms < MIN_JACKKNIFE_BLOCKS:
        assert result.jackknife_reason == "too_few_blocks"
        assert all(getattr(result, field) is None for field in JACKKNIFE_FIELDS - {"jackknife_reason", "n_jackknife_blocks"})
    else:
        assert result.jackknife_reason is None and result.error_method == "chromosome_jackknife"
        assert len(result.pc_errors) == len(result.pc_coords) and result.vote_stability is not None


def _blas_threads() -> list[int]:
    """The thread count of every BLAS library loaded in the process, as threadpoolctl reads it."""
    return [pool["num_threads"] for pool in threadpool_info() if pool["user_api"] == "blas"]


def test_the_replicates_run_at_one_blas_thread_and_the_callers_setting_comes_back(
    autosome_panel, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """RM307: every replicate runs at one BLAS thread, and the caller's own setting, neither one nor the
    default here, is what it was before the call and after it. The replicates' BLAS threads are read
    inside each one, through the real `project_restricted`; its first call is the placement itself
    (RM346), outside the cap, at the caller's setting."""
    if not _blas_threads():
        pytest.skip("no BLAS library loaded for threadpoolctl to read")
    panel_dir, sites, freqs = autosome_panel
    loaded = _autosome_vcf(tmp_path / "p.vcf", sites, person(freqs, "EUR", seed=25))
    real = pca_module.project_restricted
    inside: list[list[int]] = []

    def observed(*args, **kwargs):
        inside.append(_blas_threads())
        return real(*args, **kwargs)

    monkeypatch.setattr(pca_module, "project_restricted", observed)
    outside = _blas_threads()
    with threadpool_limits(limits=2, user_api="blas"):
        assert set(_blas_threads()) == {2}
        result = infer_ancestry(loaded, panel_dir, "synth22", check_range=False)
        assert set(_blas_threads()) == {2}
    assert _blas_threads() == outside
    assert result.n_jackknife_blocks == len(AUTOSOME_LAYOUT) and result.pc_errors is not None
    assert len(inside) == len(AUTOSOME_LAYOUT) + 1 and set(inside[0]) == {2}
    assert all(set(threads) == {1} for threads in inside[1:]), inside


def test_a_replicate_that_keeps_every_site_is_the_full_projection(autosome_panel) -> None:
    """The kept sites' SVD recomputed from the panel's factors, with nothing left out, is the panel's own:
    the replicate machinery adds no shift of its own."""
    panel_dir, _, freqs = autosome_panel
    model = load_pca_panel(panel_dir, "synth22", "GRCh37")
    dosage = person(freqs, "EAS", seed=23).astype(np.float64)
    full = project_samples(model.pca, dosage.reshape((-1, 1)).copy())[0]
    kept = project_restricted(model.pca, _standardised(model, dosage), np.ones(dosage.size, dtype=bool))
    assert kept == pytest.approx(full, rel=1e-4, abs=1e-4)


def test_replicates_are_not_shrunk_toward_the_origin(autosome_panel) -> None:
    """Leaving a chromosome out must not by itself pull the projection toward the panel's centre. Handed
    the kept sites' loadings beside the full sites' singular values, OADP would place every replicate
    inside the full projection (the loadings lose norm with the sites, the singular values do not), and
    the jackknife would read that shrinkage as a bias the size of the coordinate itself."""
    panel_dir, _, freqs = autosome_panel
    model = load_pca_panel(panel_dir, "synth22", "GRCh37")
    dosage = person(freqs, "AFR", seed=24).astype(np.float64)
    full = project_samples(model.pca, dosage.reshape((-1, 1)).copy())[0]
    w = _standardised(model, dosage)
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    blocks = jackknife_blocks(chroms, np.ones(dosage.size, dtype=bool))
    assert blocks == list(AUTOSOME_LAYOUT.items())
    sizes = [size for _, size in blocks]
    replicates = np.stack([project_restricted(model.pca, w, chroms != chrom) for chrom, _ in blocks])
    # The two structure PCs of three symmetric populations are near-degenerate, so either can sit near 0
    # for one person; shrinkage scales every coordinate, so the larger of the two is enough to see it.
    largest = int(np.argmax(np.abs(full[:2])))
    inside = int((np.abs(replicates[:, largest]) < abs(full[largest])).sum())
    assert 0 < inside < len(blocks), (largest, inside)
    for pc in (0, 1):
        estimate, se = weighted_block_jackknife(float(full[pc]), replicates[:, pc].tolist(), sizes)
        assert abs(estimate - full[pc]) <= 3 * se, (pc, estimate, float(full[pc]), se)


def _direct_replicate(pca, w: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """The oracle: a replicate with the kept sites' loadings formed, `U[keep]` and its rotation
    `L = U[keep] diag(s) Q / s'`, then `svd_online`'s full-matrix residual over every kept site, as
    `project_restricted` computed it before RM306."""
    loadings = pca.U[keep]
    s = np.asarray(pca.s, dtype=np.float64).reshape(-1)
    s_kept, rotation = svd_eigcov((s[:, None] * (loadings.T @ loadings)) * s[None, :])
    s_safe = np.where(s_kept == 0, 1.0, s_kept)
    loadings_kept = loadings @ (s[:, None] * rotation / s_safe[None, :])
    s_aug, V_aug = svd_online(loadings_kept, s_kept, pca.V @ rotation, w[keep].reshape((-1, 1)))
    pcs_aug = V_aug[:, : pca.dim_stu] * s_aug[: pca.dim_stu]
    return ref_aug_procrustes(pca.pcs_ref, pcs_aug)[: pca.dim_ref]


REPLICATE_TOLERANCE = 1e-9
"""Both relative and absolute, on PC coordinates of order 10. The two replicates differ only by
float64 rounding taken in another order (a sum less a share against a sum over the kept sites), which
is at most 8e-14 here; 1e-9 leaves room for the Procrustes fit's iterations to amplify it, and is still
far below any digit a coordinate is read to."""


@pytest.mark.parametrize("left_out", ["1", "11", "22"])
def test_a_replicate_from_the_panels_sums_is_the_direct_computation(autosome_panel, left_out: str) -> None:
    """RM306: a replicate from the panel's sums less one chromosome's share equals the one that forms the
    kept sites' loadings, for the largest block, a middle one and the smallest, one set of sums shared."""
    panel_dir, _, freqs = autosome_panel
    model = load_pca_panel(panel_dir, "synth22", "GRCh37")
    w = _standardised(model, person(freqs, "EUR", seed=25).astype(np.float64))
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    sums = restricted_sums(model.pca, w)
    keep = chroms != left_out
    assert np.count_nonzero(keep) > model.pca.dim_online
    replicate = project_restricted(model.pca, w, keep, sums)
    direct = _direct_replicate(model.pca, w, keep)
    assert np.allclose(replicate, direct, rtol=REPLICATE_TOLERANCE, atol=REPLICATE_TOLERANCE), np.abs(replicate - direct).max()
    assert not np.allclose(replicate, project_restricted(model.pca, w, np.ones(keep.size, dtype=bool), sums))


@pytest.mark.parametrize("kept_share", [0.1, 0.49, 0.51, 0.9, 1.0])
def test_restricted_sums_read_either_side_of_the_split_alike(autosome_panel, kept_share: float) -> None:
    """RM348 item 3: `restricted_sums` reads the sites kept when they are fewer than half (its smaller-side
    branch), and otherwise the panel's sums less the sites left out. Either way the sums are the ones over
    the kept sites formed directly, `U[keep]^T U[keep]`, `U[keep]^T w[keep]` and `|w[keep]|^2`. Kept sites
    drawn at random, so the kept set is no run of the panel's order. The control: the sums over every
    site differ from them wherever a site is left out, so a function that ignored `keep` would fail."""
    panel_dir, _, freqs = autosome_panel
    model = load_pca_panel(panel_dir, "synth22", "GRCh37")
    pca = model.pca
    w = _standardised(model, person(freqs, "EAS", seed=348).astype(np.float64))
    n = w.shape[0]
    keep = np.zeros(n, dtype=bool)
    keep[np.random.default_rng(SEED + 348).choice(n, round(kept_share * n), replace=False)] = True
    smaller_side = n - int(keep.sum()) > n // 2
    assert smaller_side == (kept_share < 0.5)
    sums = restricted_sums(pca, w, keep)
    loadings, target = pca.U[keep], w[keep, 0]
    scale = float(np.abs(pca.U.T @ pca.U).max())
    np.testing.assert_allclose(sums.gram, loadings.T @ loadings, rtol=0, atol=1e-12 * scale)
    np.testing.assert_allclose(sums.cross, loadings.T @ target, rtol=0, atol=1e-12 * float(np.abs(pca.U.T @ w).max()) + 1e-12)
    assert sums.norm_sq == pytest.approx(float(target @ target), rel=1e-12)
    assert np.array_equal(sums.summed, keep) and sums.summed is not keep
    full = restricted_sums(pca, w)
    assert full.summed.all() and full.norm_sq == pytest.approx(float(w[:, 0] @ w[:, 0]), rel=1e-12)
    if not keep.all():
        assert not np.allclose(full.gram, sums.gram) and full.norm_sq > sums.norm_sq
    # A projection from either side's sums is the one from sums over the kept sites themselves.
    np.testing.assert_allclose(project_restricted(pca, w, keep, sums), _direct_replicate(pca, w, keep), rtol=REPLICATE_TOLERANCE, atol=REPLICATE_TOLERANCE)


@pytest.mark.parametrize("relative_residual", [0.0, 0.1, 10.0, 1e3])
def test_a_replicate_with_a_residual_near_the_tolerance(autosome_panel, relative_residual: float) -> None:
    """A target built to lie in the kept sites' loadings' span but for a residual of `relative_residual`
    x `RESIDUAL_TOLERANCE` of its norm: zero, below the tolerance, above it, and well above. The sums'
    residual `|b|^2 - |c|^2` is uncertain by about `RESIDUAL_TOLERANCE |b|` there, which moves the small
    matrix whose SVD is taken by that share of `|b|`; the replicate agrees with the direct one to the
    same share of the reference PCs' scale."""
    panel_dir, _, _ = autosome_panel
    model = load_pca_panel(panel_dir, "synth22", "GRCh37")
    pca = model.pca
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    keep = chroms != "1"
    loadings = pca.U[keep]
    s = np.asarray(pca.s, dtype=np.float64)
    s_kept, rotation = svd_eigcov((s[:, None] * (loadings.T @ loadings)) * s[None, :])
    orthonormal = loadings @ (s[:, None] * rotation / s_kept[None, :])
    rng = np.random.default_rng(SEED + 306)
    in_span = orthonormal @ rng.normal(size=pca.dim_online)
    off = rng.normal(size=in_span.size)
    off -= orthonormal @ (orthonormal.T @ off)
    off -= orthonormal @ (orthonormal.T @ off)
    kept = in_span + relative_residual * RESIDUAL_TOLERANCE * np.linalg.norm(in_span) * off / np.linalg.norm(off)
    w = rng.normal(size=(keep.size, 1))
    w[keep, 0] = kept
    replicate = project_restricted(pca, w, keep)
    direct = _direct_replicate(pca, w, keep)
    scale = float(np.abs(pca.pcs_ref).max())
    assert np.abs(replicate - direct).max() <= 10 * RESIDUAL_TOLERANCE * scale, np.abs(replicate - direct).max()


@pytest.mark.parametrize("relative_residual", [0.0, 0.1, 10.0, 1.0 / RESIDUAL_TOLERANCE])
def test_online_svd_from_the_projection_is_the_full_update(relative_residual: float) -> None:
    """`svd_online_from_projection` given `U1^T b` and `|b|^2` is `svd_online` given U1 and `b`: the same
    augmented scores (compared through their Gram matrix, which no sign choice of the SVD changes), for a
    residual of zero, below the tolerance, above it, and as large as the target's in-span part. Near the
    tolerance the two may read the residual differently by about `RESIDUAL_TOLERANCE |b|`."""
    rng = np.random.default_rng(SEED + 7)
    p, k, n = 400, 8, 30
    U1 = np.linalg.qr(rng.normal(size=(p, k)))[0]
    d1 = np.sort(rng.uniform(5.0, 50.0, k))[::-1]
    V1 = np.linalg.qr(rng.normal(size=(n, k)))[0]
    in_span = U1 @ rng.normal(size=k)
    off = rng.normal(size=p)
    off -= U1 @ (U1.T @ off)
    off -= U1 @ (U1.T @ off)
    b = in_span + relative_residual * RESIDUAL_TOLERANCE * np.linalg.norm(in_span) * off / np.linalg.norm(off)
    full_d2, full_V2 = svd_online(U1, d1, V1, b)
    d2, V2 = svd_online_from_projection(d1, V1, U1.T @ b, float(b @ b))
    scale = max(float(d1.max()), float(np.linalg.norm(b)))
    share = 1e-9 if relative_residual * RESIDUAL_TOLERANCE >= 1.0 else 10 * RESIDUAL_TOLERANCE
    scores, full_scores = V2 * d2[:k], full_V2 * full_d2[:k]
    gram, full_gram = scores @ scores.T, full_scores @ full_scores.T
    assert np.abs(d2 - full_d2).max() <= share * scale
    assert np.abs(gram - full_gram).max() <= share * scale**2


def test_jackknife_blocks_are_the_autosomes_read_in_canonical_order() -> None:
    """Contig rank, not string order (`10` after `2`); a chromosome with no site read, and anything off
    the autosomes, is no block."""
    chroms = np.array(["10", "2", "X", "1", "2", "10", "MT", "3"], dtype=object)
    used = np.array([True, True, True, True, True, False, True, False])
    assert jackknife_blocks(chroms, used) == [("1", 1), ("2", 2), ("10", 1)]


DIM_ONLINE = 40
"""The panels below are built with the defaults (`dim_ref` 10, so FRAPOSA's `dim_online` 4 x 10) from
45 reference samples, more than 40, so `dim_online` stays 40 (asserted from the panel read back)."""
SMALL_LAYOUTS = {
    "below": {"1": 30, **{str(c): 1 for c in range(2, 23)}},
    "at": {"1": 10, "2": 1, "3": 1, **{str(c): 2 for c in range(4, 23)}},
    "above": {"1": 10, "2": 1, **{str(c): 2 for c in range(3, 23)}},
}
"""Thirty or ten sites on chromosome 1 and one or two on each other autosome: leaving chromosome 1 out keeps 21
sites (the audit's case), exactly `DIM_ONLINE`, or one more. Every panel has more than `DIM_ONLINE` sites in all
(51, 50, 51), so a facet reading all of them is placed (RM348: one reading no more than that is withheld)."""


def _finite_floats(value: object) -> list[float]:
    """Every float inside a dumped estimate, so a NaN anywhere is seen."""
    if isinstance(value, float):
        return [value]
    if isinstance(value, dict):
        return [x for v in value.values() for x in _finite_floats(v)]
    if isinstance(value, list | tuple):
        return [x for v in value for x in _finite_floats(v)]
    return []


@pytest.mark.parametrize("layout", sorted(SMALL_LAYOUTS))
def test_a_replicate_with_no_more_sites_than_the_online_loadings_withholds_the_jackknife(tmp_path: Path, layout: str) -> None:
    """Audit 16: a replicate keeping p <= `dim_online` panel sites has loadings spanning all of R^p, so
    OADP's residual is zero and its normalisation 0 / 0. The jackknife is decided from the per-block
    site counts before any replicate is projected: withheld as `too_few_sites_per_block` at or below the
    bound, the blocks still counted, and run one site above it. No NaN anywhere in the estimate."""
    sites, freqs, genotypes, labels = synthetic_panel(SEED + 31, SMALL_LAYOUTS[layout], n_per_population=15)
    panel_dir = tmp_path / "panels"
    build_pca_panel(genotypes, sites, labels, panel="small", assembly="GRCh37", panel_dir=panel_dir)
    model = load_pca_panel(panel_dir, "small", "GRCh37")
    assert model.pca.dim_online == DIM_ONLINE
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    fewest = min(int(np.count_nonzero(chroms != chrom)) for chrom in SMALL_LAYOUTS[layout])
    assert fewest - DIM_ONLINE == {"below": 21 - DIM_ONLINE, "at": 0, "above": 1}[layout]
    loaded = _autosome_vcf(tmp_path / "p.vcf", sites, person(freqs, "EUR", seed=31))
    result = infer_ancestry(loaded, panel_dir, "small")
    assert result and result.n_sites_used == sites.height and result.n_jackknife_blocks == len(AUTOSOME_CONTIGS)
    floats = _finite_floats(result.model_dump())
    assert floats and all(math.isfinite(x) for x in floats), result
    if layout == "above":
        assert result.jackknife_reason is None and result.error_method == "chromosome_jackknife"
        assert len(result.pc_errors) == len(result.pc_coords)
    else:
        assert result.jackknife_reason == "too_few_sites_per_block"
        assert all(getattr(result, field) is None for field in JACKKNIFE_FIELDS - {"jackknife_reason", "n_jackknife_blocks"})


def _small_panel(tmp_path: Path, layout: dict[str, int], seed: int) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray]]:
    """Panel `small` on GRCh37 of `layout`, 15 reference samples a population (45, so `dim_online` stays 40)."""
    sites, freqs, genotypes, labels = synthetic_panel(seed, layout, n_per_population=15)
    panel_dir = tmp_path / "panels"
    build_pca_panel(genotypes, sites, labels, panel="small", assembly="GRCh37", panel_dir=panel_dir)
    assert load_pca_panel(panel_dir, "small", "GRCh37").pca.dim_online == DIM_ONLINE
    return panel_dir, sites, freqs


@pytest.mark.parametrize("over", [-1, 0, 1])
def test_a_facet_reading_no_more_sites_than_the_online_loadings_is_withheld(panel, tmp_path: Path, over: int) -> None:
    """RM348 item 2: a facet reading `dim_online` + `over` sites of the 1,500-site panel, the coverage floor lowered
    out of the way. At or below the bound the kept sites' loadings span every one of them, OADP's residual is zero by
    construction and its eigendecomposition rank-deficient (`spans_kept_sites`), so the estimate is withheld as
    `too_few_sites`, its detail naming the bound, whatever the floor; one site above it the facet is placed, by the
    same projection `project_dosage` makes of those sites. The control: the answered case (`over` = 1)."""
    panel_dir, sites, freqs, _ = panel
    model = load_pca_panel(panel_dir, "synth", "GRCh37")
    assert model.pca.dim_online == DIM_ONLINE
    keep = DIM_ONLINE + over
    rng = np.random.default_rng(SEED + 348)
    read = np.zeros(sites.height, dtype=bool)
    read[rng.choice(sites.height, keep, replace=False)] = True
    dosage = person(freqs, "EUR", seed=348)
    loaded = load(write_vcf(tmp_path / "few.vcf", sites.filter(pl.Series(read)), dosage[read]))
    result = infer_ancestry(loaded, panel_dir, "synth", coverage_floor=0.0)
    assert result.n_sites_used == keep and result.n_sites_panel == sites.height
    if over <= 0:
        assert not result and result.estimate is None and result.reason == "too_few_sites"
        assert f"no more than the panel's {DIM_ONLINE} online loadings" in result.detail
        assert result.probabilities == {} and result.pc_coords is None
    else:
        assert result and result.reason is None
        direct = pca_module.project_dosage(model.pca, np.where(read, dosage, DEFAULT_MISSING).astype(np.float64))
        assert result.pc_coords == pytest.approx(tuple(direct), abs=1e-9)


@pytest.mark.parametrize("read_sites", [DIM_ONLINE, DIM_ONLINE + 1])
def test_a_panel_of_under_200_sites_reaches_the_bound_above_the_floor(tmp_path: Path, read_sites: int) -> None:
    """The case the default floor lets through: on a panel of 198 sites (nine an autosome) a fifth is 39.6, so a facet
    reading 40 passes the floor (0.202) and meets the online bound, withheld; 41 are placed, the jackknife withheld
    for its own replicates (each keeps at most 41 - 1 sites read)."""
    panel_dir, sites, freqs = _small_panel(tmp_path, {str(c): 9 for c in range(1, 23)}, SEED + 198)
    assert sites.height == 198 and read_sites / sites.height >= DEFAULT_COVERAGE_FLOOR
    read = np.zeros(sites.height, dtype=bool)
    read[np.random.default_rng(SEED + 199).choice(sites.height, read_sites, replace=False)] = True
    dosage = person(freqs, "AFR", seed=198)
    loaded = load(write_vcf(tmp_path / "p.vcf", sites.filter(pl.Series(read)), dosage[read], header_contigs=AUTOSOME_CONTIGS))
    result = infer_ancestry(loaded, panel_dir, "small")
    assert result.n_sites_used == read_sites
    if read_sites == DIM_ONLINE:
        assert not result and result.reason == "too_few_sites" and "online loadings" in result.detail
    else:
        assert result and result.jackknife_reason in {"too_few_sites_per_block", "too_few_blocks"}
        floats = _finite_floats(result.model_dump())
        assert floats and all(math.isfinite(x) for x in floats), result


def test_the_jackknife_counts_the_sites_read_a_replicate_keeps(tmp_path: Path) -> None:
    """RM346: a replicate keeps the sites read off its chromosome, so the bound is on those. The `above`
    panel's replicates keep 41 panel sites at the fewest (chromosome 1 left out), one more than
    `DIM_ONLINE`, and a facet reading every site gets its jackknife (the test above). With one site on
    chromosome 3 unread, still 22 blocks, leaving chromosome 1 out keeps 40 sites read: withheld."""
    sites, freqs, genotypes, labels = synthetic_panel(SEED + 31, SMALL_LAYOUTS["above"], n_per_population=15)
    panel_dir = tmp_path / "panels"
    build_pca_panel(genotypes, sites, labels, panel="small", assembly="GRCh37", panel_dir=panel_dir)
    read = np.ones(sites.height, dtype=bool)
    read[int(np.flatnonzero(sites["chrom"].to_numpy() == "3")[0])] = False
    dosage = person(freqs, "EUR", seed=31)
    loaded = load(write_vcf(tmp_path / "p.vcf", sites.filter(pl.Series(read)), dosage[read], header_contigs=AUTOSOME_CONTIGS))
    result = infer_ancestry(loaded, panel_dir, "small")
    assert result and result.n_sites_used == sites.height - 1 and result.n_jackknife_blocks == len(AUTOSOME_CONTIGS)
    assert result.n_sites_used - SMALL_LAYOUTS["above"]["1"] == DIM_ONLINE
    assert result.jackknife_reason == "too_few_sites_per_block"
    assert all(getattr(result, field) is None for field in JACKKNIFE_FIELDS - {"jackknife_reason", "n_jackknife_blocks"})


@pytest.mark.parametrize("target", ["in_span", "zero"])
def test_online_svd_of_a_target_in_the_loadings_span_is_finite(target: str) -> None:
    """`svd_online` with `b` in U1's span (here U1 = I, spanning all of R^p, so the residual is exactly
    zero) or `b` = 0: no 0 / 0. The update then adds no direction, and the augmented scores are the
    exact SVD's: their Gram matrix is that of `[diag(d1) V1^T | U1^T b]`, the augmented data in U1's
    coordinates, and the target's own row has the norm of its plain projection `U1^T b`."""
    rng = np.random.default_rng(SEED + 5)
    k, n = 6, 9
    U1 = np.eye(k)
    d1 = np.sort(rng.uniform(1.0, 5.0, k))[::-1]
    V1 = np.linalg.qr(rng.normal(size=(n, k)))[0]
    b = rng.normal(size=(k, 1)) if target == "in_span" else np.zeros((k, 1))
    with np.errstate(divide="raise", invalid="raise"):
        d2, V2 = svd_online(U1, d1, V1, b)
    assert np.isfinite(d2).all() and np.isfinite(V2).all()
    scores = V2 * d2[:k]
    augmented = np.hstack([np.diag(d1) @ V1.T, U1.T @ b])
    assert scores @ scores.T == pytest.approx(augmented.T @ augmented, abs=1e-9)
    assert np.linalg.norm(scores[-1]) == pytest.approx(np.linalg.norm(U1.T @ b), abs=1e-9)


CLINE_LAYOUT = {str(c): 120 + 8 * (23 - c) for c in range(1, 23)}
"""4,664 sites over the 22 autosomes, fewer on the higher numbers, so the jackknife runs on every one."""
CLINE_SOURCES = ("North", "East", "West")
CLINE_DRIFT = 0.1
"""Each source's Balding-Nichols drift from the shared base frequencies (an F_ST of 0.1)."""
CLINE_INNER = 0.6
"""Where an inner population sits on the line from the base frequencies to its source's."""
CLINE_PEOPLE = 6
"""People drawn per population, none of them in the panel."""
CLINE_LEVELS = (0.2, 0.3, 0.4)
"""Shares of the panel's sites left unread. Mean-fill shrinks a person toward the centre by about the share
missed, so a source's people reach their inner population, 0.6 of the way out, between 0.3 and 0.4."""


def cline_panel(seed: int) -> tuple[pl.DataFrame, dict[str, np.ndarray], np.ndarray, pl.DataFrame]:
    """Sites, ALT frequencies, the reference genotypes and labels of six populations along three clines.

    Three sources drift apart from shared base frequencies, and each has an inner population 0.6 of the
    way from the base to it, so on the panel's PCs it lies between the panel's centre and its source,
    as an admixed group lies between its parents. Anything that pulls a person toward the centre moves
    a source's people onto its inner population. 40 reference samples a population. Checked on three
    other seeds (2026-12-24): every person drawn is placed in their own population, and with the sites
    read alone none moves at 20, 30 or 40 % unread; mean-filled, 0 to 1 of 36 move at 20 %, 9 to 13 at
    30 % and 18 (every source's person) at 40 %. The fixture's seed: none read alone, and 1, 7 and 18
    mean-filled."""
    rng = np.random.default_rng(seed)
    n = sum(CLINE_LAYOUT.values())
    pairs = [ALLELE_PAIRS[i] for i in rng.integers(0, len(ALLELE_PAIRS), n)]
    sites = pl.DataFrame(
        {
            "chrom": [c for c, count in CLINE_LAYOUT.items() for _ in range(count)],
            "pos": [10_000 + 1_000 * i for count in CLINE_LAYOUT.values() for i in range(count)],
            "ref": [r for r, _ in pairs],
            "alt": [a for _, a in pairs],
        }
    )
    base = rng.uniform(0.05, 0.5, n)
    scale = (1 - CLINE_DRIFT) / CLINE_DRIFT
    freqs: dict[str, np.ndarray] = {}
    for source in CLINE_SOURCES:
        freqs[source] = rng.beta(base * scale, (1 - base) * scale)
        freqs[f"{source}_inner"] = base + CLINE_INNER * (freqs[source] - base)
    groups = list(freqs)
    genotypes = np.hstack([rng.binomial(2, freqs[group][:, None] * np.ones((1, 40))) for group in groups]).astype(np.int8)
    labels = pl.DataFrame(
        {
            "iid": [f"{group}{i}" for group in groups for i in range(40)],
            "superpop": [group for group in groups for _ in range(40)],
            "population": [group for group in groups for _ in range(40)],
        }
    )
    return sites, freqs, genotypes, labels


@pytest.fixture(scope="module")
def clines(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray]]:
    """Panel `clines` on GRCh37 (`cline_panel`), four PCs."""
    panel_dir = tmp_path_factory.mktemp("clines")
    sites, freqs, genotypes, labels = cline_panel(SEED + 346)
    build_pca_panel(genotypes, sites, labels, panel="clines", assembly="GRCh37", panel_dir=panel_dir, dim_ref=4)
    return panel_dir, sites, freqs


def _array_rows(sites: pl.DataFrame, dosage: np.ndarray, read: np.ndarray) -> Loaded:
    """An array facet holding the letters of `dosage` at the sites `read`, and no row elsewhere."""
    letters = [[ref] * (2 - int(d)) + [alt] * int(d) for (_, _, ref, alt), d in zip(sites.iter_rows(), dosage.tolist(), strict=True)]
    rows = sites.select("chrom", "pos").with_columns(gt_alleles=pl.Series(letters)).filter(pl.Series(read))
    return load_rows(rows, assembly="GRCh37", callset_type="array")


def test_people_missing_sites_are_placed_as_with_every_site(clines) -> None:
    """RM346 (S11): the same people, held out of the panel, with 20, 30 and 40 % of its sites unread
    (each person's draw nested: a site unread at 20 % is unread at 40 %), are placed by `infer_ancestry`
    where they are placed reading every site, all but at most one in twenty. The control that must
    fail: those people projected with an unread site set to the panel's mean (`project_samples`, what
    `infer_ancestry` did until RM346) are pulled toward the centre, a source's people onto its inner
    population: a third of them or more move at 40 % (at 30 % some do, at 20 % one or none)."""
    panel_dir, sites, freqs = clines
    model = load_pca_panel(panel_dir, "clines", "GRCh37")
    rng = np.random.default_rng(SEED + 3461)
    people = [(group, rng.binomial(2, freqs[group]), rng.random(sites.height)) for group in freqs for _ in range(CLINE_PEOPLE)]
    everything = np.ones(sites.height, dtype=bool)
    full = [infer_ancestry(_array_rows(sites, dosage, everything), panel_dir, "clines", jackknife=False).estimate for _, dosage, _ in people]
    assert sum(placed == group for placed, (group, _, _) in zip(full, people, strict=True)) >= 0.9 * len(people)
    moved, mean_filled_moved = {}, {}
    for level in CLINE_LEVELS:
        moved[level] = mean_filled_moved[level] = 0
        for (_, dosage, draw), placed in zip(people, full, strict=True):
            read = draw >= level
            result = infer_ancestry(_array_rows(sites, dosage, read), panel_dir, "clines", jackknife=False)
            assert result.n_sites_used == int(read.sum())
            moved[level] += result.estimate != placed
            mean_filled = project_samples(model.pca, np.where(read, dosage, DEFAULT_MISSING).reshape((-1, 1)).astype(np.float64))[0]
            mean_filled_moved[level] += pca_module.knn_vote(model.pca.pcs_ref, model.superpops, mean_filled, model.knn_k)[0] != placed
    assert all(count <= len(people) // 20 for count in moved.values()), (moved, mean_filled_moved)
    assert mean_filled_moved[0.4] >= len(people) / 3, mean_filled_moved


def test_a_replicate_is_the_facet_placed_as_though_it_never_read_that_chromosome(clines, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM346: with 40 % of the panel's sites unread, each jackknife replicate is the facet's projection
    with that chromosome's sites unread too, and the full placement is its projection on the sites read.
    The control: a replicate keeping every site off its chromosome, read or not (the mask until RM346),
    is not that projection, and the jackknife then reads the gap as a bias of its own."""
    panel_dir, sites, freqs = clines
    model = load_pca_panel(panel_dir, "clines", "GRCh37")
    rng = np.random.default_rng(SEED + 3462)
    dosage = rng.binomial(2, freqs["North"])
    read = rng.random(sites.height) >= 0.4
    calls = []
    real = pca_module.project_restricted

    def recorded(pca, w, keep, sums=None):
        calls.append(real(pca, w, keep, sums))
        return calls[-1]

    monkeypatch.setattr(pca_module, "project_restricted", recorded)
    result = infer_ancestry(_array_rows(sites, dosage, read), panel_dir, "clines", check_range=False)
    monkeypatch.undo()
    target = np.where(read, dosage, DEFAULT_MISSING).astype(np.float64)
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    blocks = jackknife_blocks(chroms, read)
    assert result.n_jackknife_blocks == len(blocks) == len(CLINE_LAYOUT) and len(calls) == len(blocks) + 1
    np.testing.assert_allclose(calls[0], pca_module.project_dosage(model.pca, target), rtol=REPLICATE_TOLERANCE, atol=REPLICATE_TOLERANCE)
    np.testing.assert_allclose(result.pc_coords, calls[0])
    w = _standardised(model, target)
    sizes = [size for _, size in blocks]
    old = []
    for (chrom, _), replicate in zip(blocks, calls[1:], strict=True):
        unread = np.where(chroms == chrom, DEFAULT_MISSING, target)
        np.testing.assert_allclose(replicate, pca_module.project_dosage(model.pca, unread), rtol=1e-7, atol=1e-7)
        old.append(project_restricted(model.pca, w, chroms != chrom))
        assert not np.allclose(old[-1], replicate, rtol=1e-3, atol=1e-3), chrom
    biased = 0
    for pc in range(model.pca.dim_ref):
        estimate, se = weighted_block_jackknife(float(calls[0][pc]), [float(r[pc]) for r in calls[1:]], sizes)
        assert abs(estimate - calls[0][pc]) <= 3 * se, (pc, estimate, float(calls[0][pc]), se)
        estimate, se = weighted_block_jackknife(float(calls[0][pc]), [float(r[pc]) for r in old], sizes)
        biased += abs(estimate - calls[0][pc]) > 3 * se
    assert biased > 0


def _readings(*estimates: AncestryEstimate) -> list[dict[str, float]]:
    """Each estimate's vote and proportions, folded onto the five continental groups."""
    return [
        to_continental(distribution, estimate.group_to_continental)
        for estimate in estimates
        for distribution in (estimate.probabilities, estimate.proportions)
        if distribution
    ]


def _knn(panel: str, dist: dict[str, float]) -> AncestryEstimate:
    return AncestryEstimate(method="pca_knn", panel=panel, estimate=max(dist, key=dist.get), probabilities=dist)


def _mixed_person(sites: pl.DataFrame, freqs: dict[str, np.ndarray], path: Path) -> Loaded:
    """Each allele drawn from an even mix of EUR's and EAS's frequencies (seed 1): no method is sure."""
    mixed = 0.5 * freqs["EUR"] + 0.5 * freqs["EAS"]
    return load(write_vcf(path, sites, np.random.default_rng(1).binomial(2, mixed).astype(np.int8)))


def test_consensus_of_two_panels(panel, tmp_path: Path) -> None:
    """`synth2` is drawn from another seed, so its reference samples are not `synth`'s. Declared so, the
    two are two witnesses and multiplied; undeclared, they are one and averaged."""
    panel_dir, sites, freqs, _ = panel
    _, _, genotypes, labels = synthetic_panel(SEED + 2)
    # `synth`'s sites, so the two panels spell the same REF where they name the same position: a panel that
    # named another REF there would be read as `panel_ref_mismatch` since RM405, and the second witness would
    # lose its sites. What makes the two witnesses disjoint is their reference samples, not their alleles.
    build_pca_panel(genotypes, sites, labels, panel="synth2", assembly="GRCh37", panel_dir=panel_dir)
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, person(freqs, "EAS", seed=7)))
    # The witness rules, without RM363's range check: on `synth2`, whose populations are not `synth`'s, the person is
    # beyond the panel's range, and the consensus would set that placement aside (tests/test_ancestry_range.py).
    first = infer_ancestry(loaded, panel_dir, "synth", check_range=False)
    second = infer_ancestry(loaded, panel_dir, "synth2", check_range=False)
    unknown = infer_ancestry(loaded, tmp_path / "empty", "synth")

    fused = consensus([first, second, unknown], disjoint_panels=[("synth", "synth2")])
    assert fused.estimate == "EAS" and fused.method == "consensus" and fused.combination == "product_of_means"
    assert fused.panel == "synth+synth2" and fused.facet_ids == first.facet_ids
    assert [witness.panels for witness in fused.witnesses] == [("synth",), ("synth2",)]
    assert set(fused.probabilities) == set(CANONICAL_SUPERPOPS)
    assert sum(fused.probabilities.values()) == pytest.approx(1.0, abs=1e-3)
    assert fused == consensus([first, second], disjoint_panels=[("synth2", "synth")])
    # Two witnesses are independent factors: the product of their smoothed means, renormalised.
    product = {g: np.prod([w.mean[g] + 1e-3 for w in fused.witnesses]) for g in CANONICAL_SUPERPOPS}
    assert fused.probabilities == pytest.approx({g: v / sum(product.values()) for g, v in product.items()}, abs=2e-4)

    pooled = consensus([first, second, unknown])
    assert pooled.combination == "mean" and [witness.panels for witness in pooled.witnesses] == [("synth", "synth2")]
    readings = _readings(first, second)
    expected = {g: sum(r[g] for r in readings) / len(readings) for g in CANONICAL_SUPERPOPS}
    assert pooled.probabilities == pytest.approx(expected, abs=1e-4)
    assert pooled.estimate == "EAS" and pooled.probabilities["EAS"] < fused.probabilities["EAS"]

    nothing = consensus([unknown])
    assert not nothing and nothing.reason == "no_estimates" and "panel_missing" in nothing.detail
    assert nothing.combination is None and nothing.witnesses == ()


def test_one_panels_methods_are_one_witness(panel, tmp_path: Path) -> None:
    """Two resolutions of one panel, each with a vote and proportions, see the same reference samples at
    the same sites: four readings of one witness. Their agreement is not independent evidence, so the
    consensus may give its leader no more than the most any one of them gave it. The product it replaced
    counted them as four and gave this person 0.7089 for EAS where no reading gave more than 0.6."""
    panel_dir, sites, freqs, _ = panel
    loaded = _mixed_person(sites, freqs, tmp_path / "m.vcf")
    estimates = (infer_ancestry(loaded, panel_dir, "synth"), infer_ancestry(loaded, panel_dir, "synth", resolution="population"))
    readings = _readings(*estimates)
    assert len(readings) == 4
    # The fixture's premise: no reading is sure, so a sharpened answer would show.
    assert max(max(reading.values()) for reading in readings) < 0.95

    fused = consensus(estimates)
    leader = fused.estimate
    assert fused.probabilities[leader] <= max(reading[leader] for reading in readings) + 1e-4
    assert fused.combination == "mean" and fused.panel == "synth"
    (witness,) = fused.witnesses
    assert witness.panels == ("synth",) and len(witness.readings) == 4 and witness.left_out == ()
    assert sorted(r.reading for r in witness.readings) == ["probabilities"] * 2 + ["proportions"] * 2
    assert {r.method for r in witness.readings} == {"pca_knn"}
    for group in CANONICAL_SUPERPOPS:
        values = [reading[group] for reading in readings]
        assert witness.mean[group] == pytest.approx(sum(values) / len(values), abs=1e-4)
        assert witness.spread[group] == pytest.approx(max(values) - min(values), abs=1e-4)
    assert fused.probabilities == witness.mean
    # The vote and the proportions disagree here, and the spread says so rather than averaging it away.
    assert max(witness.spread.values()) > 0.05

    # Agreement does not sharpen: the same readings again, in any order, give the same answer.
    assert consensus([*estimates, *estimates]).probabilities == fused.probabilities
    assert consensus(estimates[::-1]) == fused


def test_prive_on_the_same_samples_is_the_same_witness(panel, prive, tmp_path: Path) -> None:
    """The `prive` fixture is built from `synth`'s own genotype matrix: another method and another panel
    name over the same reference samples and sites. Nothing tells the two names apart as disjoint, so
    they are one witness unless the caller says otherwise."""
    panel_dir, sites, freqs, _ = panel
    reference, _, _ = prive
    loaded = _mixed_person(sites, freqs, tmp_path / "m.vcf")
    estimates = (infer_ancestry(loaded, panel_dir, "synth"), prive_proportions(loaded, reference, n_bootstrap=0))
    readings = _readings(*estimates)
    assert len(readings) == 3

    fused = consensus(estimates)
    assert fused.combination == "mean" and [w.panels for w in fused.witnesses] == [("prive", "synth")]
    assert {(r.panel, r.method, r.reading) for r in fused.witnesses[0].readings} == {
        ("prive", "prive_qp", "proportions"),
        ("synth", "pca_knn", "probabilities"),
        ("synth", "pca_knn", "proportions"),
    }
    leader = fused.estimate
    assert fused.probabilities[leader] <= max(reading[leader] for reading in readings) + 1e-4
    declared = consensus(estimates, disjoint_panels=[("prive", "synth")])
    assert declared.combination == "product_of_means" and len(declared.witnesses) == 2


def test_agreement_sharpens_only_across_disjoint_panels() -> None:
    agreeing = [{"EUR": 0.9, "AMR": 0.1}, {"EUR": 0.85, "SAS": 0.15}, {"EUR": 1.0}]
    one = consensus([_knn("p", dist) for dist in agreeing])
    assert one.estimate == "EUR" and one.combination == "mean"
    assert one.probabilities["EUR"] == pytest.approx((0.9 + 0.85 + 1.0) / 3, abs=1e-4)
    assert one.probabilities["EUR"] <= max(dist["EUR"] for dist in agreeing)
    assert one.witnesses[0].spread["EUR"] == pytest.approx(0.15, abs=1e-4)

    panels = ("p1", "p2", "p3")
    pairs = [(a, b) for i, a in enumerate(panels) for b in panels[i + 1 :]]
    three = consensus([_knn(name, dist) for name, dist in zip(panels, agreeing, strict=True)], disjoint_panels=pairs)
    assert three.combination == "product_of_means" and len(three.witnesses) == 3
    assert three.probabilities["EUR"] > 0.99 > one.probabilities["EUR"]

    split = consensus([_knn("p", {"EUR": 0.9, "EAS": 0.1}), _knn("p", {"EAS": 0.9, "EUR": 0.1})])
    assert split.probabilities["EUR"] == pytest.approx(0.5, abs=1e-4) and split.margin < one.margin
    assert split.witnesses[0].spread == pytest.approx({"AFR": 0.0, "AMR": 0.0, "EAS": 0.8, "EUR": 0.8, "SAS": 0.0}, abs=1e-4)


@pytest.mark.parametrize(
    ("declared", "witnesses"),
    [
        ([], [("a", "b", "c")]),
        ([("a", "b")], [("a", "b", "c")]),
        ([("a", "b"), ("a", "c")], [("a",), ("b", "c")]),
        ([("a", "b"), ("a", "c"), ("b", "c")], [("a",), ("b",), ("c",)]),
    ],
    ids=["none", "one_pair_leaves_c_joining_both", "a_apart", "all_apart"],
)
def test_witnesses_are_the_panels_not_declared_disjoint(declared: list, witnesses: list) -> None:
    """Panel c, declared disjoint from neither a nor b, may share samples with both, so one declared pair
    alone splits nothing."""
    fused = consensus([_knn(name, {"EUR": 0.7, "AFR": 0.3}) for name in "abc"], disjoint_panels=declared)
    assert [witness.panels for witness in fused.witnesses] == witnesses
    assert fused.combination == ("mean" if len(witnesses) == 1 else "product_of_means")


def test_consensus_refusals_and_left_out_readings() -> None:
    eur = _knn("p", {"EUR": 1.0})
    with pytest.raises(ValueError, match="not combined again"):
        consensus([eur, consensus([eur])])
    with pytest.raises(ValueError, match="no estimate is on"):
        consensus([eur], disjoint_panels=[("p", "q")])
    with pytest.raises(ValueError, match="disjoint from itself"):
        consensus([eur], disjoint_panels=[("p", "p")])
    with pytest.raises(ValueError, match="above 0"):
        consensus([eur], prior={"EUR": 0.5, "AFR": 0.5})
    with pytest.raises(ValueError, match="above 0"):
        consensus([eur], prior={**dict.fromkeys(CANONICAL_SUPERPOPS, 0.2), "SAS": 0.0})

    # A prior is one more factor, so even one witness is then a product.
    prior = {**dict.fromkeys(CANONICAL_SUPERPOPS, 0.1), "EAS": 0.6}
    weighed = consensus([_knn("p", {"EUR": 0.5, "EAS": 0.5})], prior=prior)
    assert weighed.combination == "product_of_means" and weighed.estimate == "EAS"

    # A reading none of whose groups is continental (an `aadr_ho` region such as Siberia) is listed, not read.
    siberia = AncestryEstimate(
        method="pca_knn", panel="aadr_ho", estimate="Siberia", probabilities={"Siberia": 1.0},
        group_to_continental={"Siberia": None},
    )
    nothing = consensus([siberia])
    assert not nothing and nothing.reason == "no_continental_groups"
    assert nothing.witnesses[0].readings == () and len(nothing.witnesses[0].left_out) == 1
    beside = consensus([siberia, _knn("aadr_ho", {"EUR": 1.0})])
    (witness,) = beside.witnesses
    assert beside.estimate == "EUR" and len(witness.readings) == 1 and witness.left_out[0].distribution == {}
    assert beside.probabilities["EUR"] == 1.0


def test_continental_rollup() -> None:
    prive_groups = {
        "AFR": ("Africa (West)", "Africa (South)", "Africa (East)", "Africa (North)"),
        "EUR": (
            "Ashkenazi", "Italy", "Europe (South East)", "Europe (North East)", "Finland", "Scandinavia",
            "United Kingdom", "Ireland", "Europe (South West)",
        ),
        "SAS": ("Sri Lanka", "Pakistan", "Bangladesh"),
        "EAS": ("Asia (East)", "Japan", "Philippines"),
        "AMR": ("South America",),
    }
    for continental, groups in prive_groups.items():
        assert {continental_of(group) for group in groups} == {continental}
    assert continental_of("Middle East") is None and continental_of("MID") is None
    assert continental_of("CSA") == "SAS" and continental_of("x") is None


def test_core_imports_without_numpy() -> None:
    """`just_vcf` loads with numpy unavailable; `just_vcf.ancestry` says which extra it needs."""
    script = (
        "import sys\n"
        "sys.modules['numpy'] = None\n"  # what an environment without numpy looks like to an import
        "import just_vcf\n"
        "try:\n"
        "    import just_vcf.ancestry\n"
        "except ImportError as error:\n"
        "    print(error)\n"
    )
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True, env=os.environ.copy())
    assert "ancestry" in done.stdout and "just-vcf[ancestry]" in done.stdout


PRIVE_NAMES = {"AFR": "Africa (West)", "EAS": "Asia (East)", "EUR": "Europe (North East)"}


@pytest.fixture(scope="module")
def prive(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray]]:
    """A Privé-shaped reference from the synthetic panel: group frequencies and 16 PCA loadings.

    The loadings file is gzip-compressed and the frequency file is not, as both kinds occur.
    """
    root = tmp_path_factory.mktemp("prive")
    sites, freqs, genotypes, _ = synthetic_panel(SEED)
    loadings = build_reference_pca(genotypes, dim_ref=8).U[:, :16]
    key = sites.select(
        pl.col("chrom").cast(pl.Int64).alias("chr"), "pos", pl.col("ref").alias("a0"), pl.col("alt").alias("a1"),
        rsid=pl.format("rs{}", pl.int_range(1, sites.height + 1)),
    )
    key.with_columns(**{PRIVE_NAMES[g]: pl.Series(freqs[g]) for g in POPULATIONS}).write_csv(root / "ref_freqs.csv")
    projection = key.with_columns(**{f"PC{i + 1}": pl.Series(loadings[:, i]) for i in range(16)})
    with gzip.open(root / "projection.csv.gz", "wt") as handle:
        handle.write(projection.write_csv())
    built = build_prive_reference(root / "ref_freqs.csv", root / "projection.csv.gz", root / "reference")
    assert built.n_sites == sites.height and built.groups == tuple(PRIVE_NAMES[g] for g in POPULATIONS)
    return root / "reference", sites, freqs


@pytest.mark.parametrize("group", sorted(POPULATIONS))
def test_prive_proportions_of_each_group(prive, tmp_path: Path, group: str) -> None:
    reference, sites, freqs = prive
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, person(freqs, group, seed=11)))
    result = prive_proportions(loaded, reference)
    assert result and result.method == "prive_qp" and result.proportion_method == "prive_qp"
    assert result.estimate == PRIVE_NAMES[group]
    assert result.proportions[PRIVE_NAMES[group]] >= 0.9
    assert sum(result.proportions.values()) == pytest.approx(1.0, abs=0.01)
    assert set(result.proportion_errors) == set(PRIVE_NAMES.values())
    assert all(0 < e < 0.1 for e in result.proportion_errors.values())
    assert result.error_method == "block_bootstrap"
    assert result.n_sites_used == result.n_sites_observed == sites.height
    assert result.group_to_continental == {name: g for g, name in PRIVE_NAMES.items()}
    assert prive_proportions(loaded, reference) == result


def test_a_built_reference_keeps_the_frequency_files_order(tmp_path: Path) -> None:
    """The bootstrap's blocks are runs of the reference's rows, so the rows must come in one order on
    every build: the frequency file's. An order the join chose made `proportion_errors` move between
    builds of the same files, and EUR's error for a group it holds none of sat near 0 (the flaky
    `test_prive_proportions_of_each_group[EUR]`, most likely). Built several times, since one build can fall in
    order by chance."""
    sites, freqs, genotypes, _ = synthetic_panel(SEED)
    loadings = build_reference_pca(genotypes, dim_ref=8).U[:, :16]
    key = sites.select(pl.col("chrom").cast(pl.Int64).alias("chr"), "pos", pl.col("ref").alias("a0"), pl.col("alt").alias("a1"))
    key.with_columns(**{PRIVE_NAMES[g]: pl.Series(freqs[g]) for g in POPULATIONS}).write_csv(tmp_path / "ref_freqs.csv")
    # The loading file in another order than the frequency file, as two files from two sources can be.
    key.with_columns(**{f"PC{i + 1}": pl.Series(loadings[:, i]) for i in range(16)}).reverse().write_csv(tmp_path / "projection.csv")
    expected = key.select(pl.col("chr").cast(pl.String), pl.col("pos").cast(pl.UInt32))
    for build in range(5):
        built = build_prive_reference(tmp_path / "ref_freqs.csv", tmp_path / "projection.csv", tmp_path / f"reference{build}")
        assert pl.read_parquet(built.reference_path, columns=["chr", "pos"]).equals(expected), build


def test_prive_proportions_recover_a_two_way_mixture(prive, tmp_path: Path) -> None:
    """Each allele drawn from an even mix of two groups' frequencies: about half each, within the errors."""
    reference, sites, freqs = prive
    mixed = 0.5 * freqs["AFR"] + 0.5 * freqs["EUR"]
    dosage = np.random.default_rng(12).binomial(2, mixed).astype(np.int8)
    result = prive_proportions(load(write_vcf(tmp_path / "m.vcf", sites, dosage)), reference)
    for g in ("AFR", "EUR"):
        name = PRIVE_NAMES[g]
        assert abs(result.proportions[name] - 0.5) <= max(0.1, 3 * result.proportion_errors[name])
    assert result.proportions[PRIVE_NAMES["EAS"]] <= 0.1
    assert result.margin < 0.3


def test_prive_gates_and_floor(prive, tmp_path: Path) -> None:
    reference, sites, freqs = prive
    dosage = person(freqs, "EAS", seed=13)
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, dosage))
    assert prive_proportions(loaded, tmp_path / "nothing").reason == "panel_missing"
    unlabelled = load(write_vcf(tmp_path / "u.vcf", sites, dosage, contigs=False))
    assert prive_proportions(unlabelled, reference).reason == "assembly_unknown"
    few = prive_proportions(loaded, reference, min_sites=sites.height + 1)
    assert not few and few.reason == "too_few_sites" and few.n_sites_used == sites.height
    plain = prive_proportions(loaded, reference, n_bootstrap=0)
    assert plain.proportion_errors is None and plain.error_method is None
    assert plain.proportions == prive_proportions(loaded, reference).proportions


def test_consensus_reads_prive_groups_through_their_continents(panel, prive, tmp_path: Path) -> None:
    panel_dir, sites, freqs, _ = panel
    reference, _, _ = prive
    loaded = load(write_vcf(tmp_path / "p.vcf", sites, person(freqs, "EUR", seed=14)))
    fused = consensus([infer_ancestry(loaded, panel_dir, "synth"), prive_proportions(loaded, reference)])
    assert fused.estimate == "EUR" and fused.panel == "prive+synth"
