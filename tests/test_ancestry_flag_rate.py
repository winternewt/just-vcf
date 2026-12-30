"""`scripts/ancestry_flag_rate.py` (RM401): the parts its shares of false flags rest on.

The dosages it takes from the many-people reader must be the ones the library's own reading gives, on every kind of row
a `.pvar` can hold at a panel site; the folds must not move with the roster; the interval must be the exact one.
"""

from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

import ancestry_flag_rate as flag_rate  # noqa: E402
from just_vcf.ancestry.sites import facet_of, panel_sites, site_dosages  # noqa: E402
from just_vcf.loaders.pgen_records import read_alt_copies, read_index  # noqa: E402
from just_vcf.loading import load  # noqa: E402
from pgen_files import GRCH37_CONTIGS, Variant, write_fileset  # noqa: E402

SAMPLES = [f"IND{n:02d}" for n in range(12)]
SEED = 401


def test_copies_at_a_panels_sites_are_the_librarys_own_dosages(tmp_path: Path) -> None:
    """Against `load` and `site_dosages`, person by person: a plain row, the panel's alleles the other way round, a row
    of another ALT, two rows at one position, an indel, a row spelled against another REF, a REF of `N`
    (no base, so not the panel's), and no row at all."""
    rng = np.random.default_rng(SEED)
    codes = lambda: rng.choice(4, size=len(SAMPLES), p=(0.4, 0.3, 0.2, 0.1)).tolist()  # noqa: E731
    rows = [(1, "A", "G"), (2, "C", "T"), (3, "G", "T"), (4, "T", "C"), (4, "T", "G"), (5, "A", "AT"), (6, "AT", "A"), (7, "C", "A"), (8, "N", "A")]
    variants = [Variant("1", 100_000 + 1_000 * at, f"v{n}", ref, alt, codes()) for n, (at, ref, alt) in enumerate(rows)]
    path = write_fileset(tmp_path, "sites", variants, SAMPLES, meta=GRCH37_CONTIGS, variable=True)
    wanted = [(1, "A", "G"), (2, "T", "C"), (3, "G", "A"), (4, "T", "C"), (5, "A", "AT"), (6, "A", "AT"), (7, "C", "A"), (8, "G", "A"), (9, "G", "A")]
    sites = panel_sites(
        pl.DataFrame({"chrom": ["1"] * len(wanted), "pos": [100_000 + 1_000 * at for at, _, _ in wanted],
                      "ref_allele": [ref for _, ref, _ in wanted], "effect_allele": [alt for _, _, alt in wanted]})
    )
    table = pl.DataFrame({"variant": range(len(rows)), "chrom": ["1"] * len(rows), "pos": [v.pos for v in variants], "ref": [v.ref for v in variants], "alt": [v.alt for v in variants]})
    ours = flag_rate.site_copies(table, read_alt_copies(read_index(path), np.arange(len(rows))), sites)
    for column, sample in enumerate(SAMPLES):
        loaded = load(path, sample=sample)
        assert ours[:, column].tolist() == site_dosages(loaded, facet_of(loaded), sites).dosage.tolist(), sample
    known = (ours != flag_rate.UNREAD).any(axis=1)
    assert known[:2].all() and not known[-1], "the comparison would hold trivially over sites nobody reads"


def test_a_fold_is_each_persons_own_and_every_population_is_spread() -> None:
    populations = np.array(["P"] * 23 + ["Q"] * 9)
    iids = np.array([f"p{n:02d}" for n in range(32)])
    fold = flag_rate.assign_folds(populations, iids, 5, SEED)
    order = np.random.default_rng(0).permutation(32)
    assert (flag_rate.assign_folds(populations[order], iids[order], 5, SEED) == fold[order]).all()
    for population in ("P", "Q"):
        sizes = np.bincount(fold[populations == population], minlength=5)
        assert sizes.max() - sizes.min() <= 1
    assert (flag_rate.assign_folds(populations, iids, 5, SEED + 1) != fold).any()


def test_the_interval_is_the_exact_binomial_one() -> None:
    """None of n has the closed form 1 - (a/2)^(1/n); hits and misses mirror; each end leaves 2.5 % beyond it."""
    low, high = flag_rate.clopper_pearson(0, 12)
    assert low == 0.0 and high == pytest.approx(1 - 0.025 ** (1 / 12), abs=1e-9)
    low, high = flag_rate.clopper_pearson(13, 95)
    other = flag_rate.clopper_pearson(82, 95)
    assert (low, high) == pytest.approx((1 - other[1], 1 - other[0]), abs=1e-9)
    draws = np.random.default_rng(SEED).binomial(95, [low, high], size=(200_000, 2))
    assert (draws[:, 0] >= 13).mean() == pytest.approx(0.025, abs=0.003)
    assert (draws[:, 1] <= 13).mean() == pytest.approx(0.025, abs=0.003)


def test_leaving_one_out_finds_the_person_nobody_is_like() -> None:
    rng = np.random.default_rng(SEED)
    pcs = np.vstack([rng.normal(size=(60, 4)), rng.normal(size=(60, 4)) + 50.0])
    pcs[7] += 8.0
    ratios = flag_rate.leave_one_out_ratios(pcs, np.array(["a"] * 60 + ["b"] * 60), 20)
    assert int(np.argmax(ratios)) == 7 and ratios[7] > 2.0
    assert np.median(ratios) == pytest.approx(1.0, abs=0.15)


def test_the_closest_kinship_finds_the_child_and_the_copy() -> None:
    rng = np.random.default_rng(SEED)
    frequency = rng.uniform(0.2, 0.8, size=20_000)
    haplotypes = (rng.random((20_000, 12)) < frequency[:, None]).astype(np.int8)
    strangers = haplotypes[:, 0::2] + haplotypes[:, 1::2]
    child = haplotypes[:, 0] + haplotypes[:, 2]
    child[:50] = flag_rate.UNREAD
    asked = np.column_stack([child, strangers[:, 0]])
    assert flag_rate.kinships(asked, strangers, block=4).max(axis=1).tolist() == pytest.approx([0.25, 0.5], abs=0.02)
    assert flag_rate.kinships(asked, strangers[:, 2:]).max() < 0.04
