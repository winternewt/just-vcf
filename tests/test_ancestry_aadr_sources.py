"""The AADR counts panels (RM402, `just_vcf.ancestry.aadr_sources`), on a synthetic release.

The release is written here: a `.snp`, a `.ind`, a TGENO `.geno` and an `.anno` whose columns are v66.p1's,
with people of each ancient source, the three archaic genomes, a Yoruba baseline, and people every rule must
leave out. What the panels must hold is worked out from the same genotypes, not read off a build.
"""

import math
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from just_vcf.ancestry.aadr_sources import (
    ANCIENT_PANEL,
    DISTANCE_LIMIT,
    ARCHAIC_GENOMES,
    ARCHAIC_PANEL,
    BASELINE,
    MIN_SNPS,
    SOURCE_DEFINITIONS,
    build_ancient_panel,
    build_archaic_panel,
    choose_sources,
    observed_ploidy,
    read_people,
    transversion,
)
from just_vcf.ancestry.panels import PanelSource
from just_vcf.reference import ReferenceStore

SEED = 402
CONTIG_LENGTH = 20_000
SITES_PER_CONTIG = 120
BASES = "ACGT"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

ANNO_HEADER = [
    "Genetic ID (suffices: made up for a test)",
    "Persistent Genetic ID",
    "Individual ID",
    '"Date mean in BP in years before 1950 CE [made up]"',
    "Group ID",
    "Political Entity",
    "Latitude",
    "Longitude",
    "Data type",
    "ASSESSMENT",
    "SNPs hit on autosomal targets (Computed using easystats on 1240k snpset) ",
]

SOURCE_PEOPLE: tuple[tuple[str, str, int], ...] = (
    ("Germany_Mesolithic", "whg", 8000),
    ("France_GrandEst_Mesolithic", "whg", 7000),
    ("Austria_N_LBK", "farmer", 7000),
    ("Turkey_Marmara_Barcin_N", "farmer", 8000),
    ("Russia_Samara_EBA_Yamnaya", "steppe", 4500),
    ("Ukraine_Ozera_EBA_Yamnaya", "steppe", 4400),
)
"""Group label, the source it must fall in, and a date in BP inside that source's window."""

LEFT_OUT: tuple[tuple[str, str, int, str, float, str], ...] = (
    ("Germany_Mesolithic", "Fail1.AG", 8000, "Questionable", 500_000.0, "assessment does not pass"),
    ("Germany_Mesolithic", "Few1.AG", 8000, "Pass", 1_000.0, "too few sites read"),
    ("Germany_Mesolithic-o", "Flag1.AG", 8000, "Pass", 500_000.0, "group label flagged"),
    ("Germany_Mesolithic", "Late1.AG", 3000, "Pass", 500_000.0, "outside the source's years"),
    ("Spain_C", "Other1.AG", 5000, "Pass", 500_000.0, "no source's pattern matches the label"),
)


class Release:
    """One synthetic AADR release, written to disk, with what a build of it must give."""

    def __init__(self, root: Path) -> None:
        rng = np.random.default_rng(SEED)
        self.root = root
        self.seqs = {chrom: "".join(rng.choice(list(BASES), CONTIG_LENGTH)) for chrom in ("1", "2")}
        sites = []
        for chrom in ("1", "2"):
            for k in range(SITES_PER_CONTIG):
                pos = 100 + 20 * k
                ref = self.seqs[chrom][pos - 1]
                alt = next(base for base in BASES[int(rng.integers(0, 4)) :] + BASES if base not in (ref, COMPLEMENT[ref]))
                swapped = k % 5 == 2
                sites.append((f"s{chrom}_{k}", chrom, pos, alt if swapped else ref, ref if swapped else alt, ref, alt, swapped))
        self.sites = sites

        people: list[tuple[str, str, str, int, str, float, bool]] = []
        for index, (group, _source, date) in enumerate(SOURCE_PEOPLE):
            for k in range(4):
                people.append((f"{group}_{index}_{k}.AG", f"I{index}_{k}", group, date, "Pass", 500_000.0, True))
        for group, gid, date, assessment, snps, _why in LEFT_OUT:
            people.append((gid, gid.replace(".AG", ""), group, date, assessment, snps, True))
        for name, gid in ARCHAIC_GENOMES.items():
            people.append((gid, gid, {"vindija": "VindijaCave_Neanderthal", "altai": "Altai_Neanderthal", "chimp": "Chimp"}[name], 50_000, "Pass", 900_000.0, name == "chimp"))
        for group in ("Yoruba", "YRI"):
            for k in range(8):
                people.append((f"{group}{k}.DG", f"I{group}{k}", group, 0, "Pass", 900_000.0, False))
        people.append(("YRIflag.DG", "IYRIflag", "YRI-o", 0, "Pass", 900_000.0, False))
        self.people = people

        n_sites, n_people = len(sites), len(people)
        alt = np.zeros((n_sites, n_people), dtype=np.int8)
        for column, (_gid, _iid, _group, _date, _assess, _snps, haploid) in enumerate(people):
            draw = rng.binomial(2, rng.uniform(0.2, 0.8, n_sites))
            alt[:, column] = np.where(draw == 1, 2 * rng.integers(0, 2, n_sites), draw) if haploid else draw
        self.missing = rng.random((n_sites, n_people)) < 0.02
        alt[self.missing] = -9
        self.alt = alt

        counted = np.where(alt < 0, -9, np.where(np.array([s[7] for s in sites])[:, None], alt, 2 - alt)).astype(np.int8)
        counted[alt < 0] = -9
        self.counted = counted

        self.prefix = root / "synthetic_1240K.aadr.patch.PUB"
        self.anno = root / "synthetic_1240K.aadr.PUB.anno"
        Path(f"{self.prefix}.ind").write_text("".join(f"{gid:>26} U {group}\n" for gid, _iid, group, *_ in people))
        Path(f"{self.prefix}.snp").write_text(
            "".join(f"{sid:>20} {chrom:>5} {0.0:15.6f} {pos:15d} {a1} {a2}\n" for sid, chrom, pos, a1, a2, _ref, _alt, _sw in sites)
        )
        lines = ["\t".join(ANNO_HEADER)]
        for gid, iid, group, date, assessment, snps, _haploid in people:
            lines.append("\t".join([gid, gid, iid, str(date), group, "France", "46.0", "2.0", "1240k", assessment, str(int(snps))]))
        self.anno.write_text("\n".join(lines) + "\n")
        self._write_geno()
        fasta = root / "grch37.fa"
        fasta.write_text("".join(f">{name}\n" + "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)) + "\n" for name, seq in self.seqs.items()))
        self.fasta = fasta

    def _write_geno(self) -> None:
        n_snp, n_ind = self.counted.shape
        codes = np.where(self.counted == -9, 3, self.counted).astype(np.uint8)
        header = f"TGENO {n_ind:7d} {n_snp:7d} {0:x} {0:x}".encode().ljust(48, b"\0")
        records = np.zeros((n_ind, math.ceil(n_snp / 4)), dtype=np.uint8)
        for site in range(n_snp):
            records[:, site // 4] |= codes[site] << (6 - 2 * (site % 4))
        Path(f"{self.prefix}.geno").write_bytes(header + records.tobytes())

    def store(self, root: Path) -> ReferenceStore:
        store = ReferenceStore.open(root / "store")
        store.add_fasta(self.fasta, assembly_label="GRCh37")
        return store

    def column_of(self, genetic_id: str) -> int:
        return next(index for index, person in enumerate(self.people) if person[0] == genetic_id)


SOURCE = PanelSource(name="a synthetic AADR release", version="test", url=None, sha256=None, licence=None, licence_reviewed=False)


@pytest.fixture(scope="module")
def release(tmp_path_factory: pytest.TempPathFactory) -> Release:
    return Release(tmp_path_factory.mktemp("aadr-sources"))


@pytest.fixture(scope="module")
def store(release: Release, tmp_path_factory: pytest.TempPathFactory) -> ReferenceStore:
    return release.store(tmp_path_factory.mktemp("store"))


@pytest.fixture(scope="module")
def panels(release: Release, store: ReferenceStore, tmp_path_factory: pytest.TempPathFactory) -> dict:
    directory = tmp_path_factory.mktemp("panels")
    return {
        "ancient": build_ancient_panel(release.prefix, release.anno, directory, source=SOURCE, version="0.0.1", reference=store, min_alleles=4),
        "archaic": build_archaic_panel(release.prefix, release.anno, directory, source=SOURCE, version="0.0.1", reference=store, held_out_baseline=2, min_baseline_alleles=4),
        "dir": directory,
    }


def test_transversion_is_everything_but_a_c_to_t_or_g_to_a_change() -> None:
    pairs = pl.DataFrame({"ref": ["A", "G", "C", "T", "A", "C"], "alt": ["G", "A", "T", "C", "C", "A"]})
    answers = pairs.select(transversion(pl.col("ref"), pl.col("alt")))["ref"].to_list()
    assert answers == [False, False, False, False, True, True]


def test_pseudo_haploid_people_are_the_ones_with_no_heterozygous_site(release: Release) -> None:
    copies = np.where(release.alt < 0, -1, release.alt)
    ploidy = observed_ploidy(copies)
    for column, person in enumerate(release.people):
        assert (ploidy[column] == 1) == person[6], person[0]


def test_each_rule_leaves_out_the_person_it_names(release: Release) -> None:
    people = read_people(Path(f"{release.prefix}.ind"), release.anno)
    chosen, counts = choose_sources(people)
    assert counts["individuals"] == len(release.people)
    expected = {f"{group}_{index}_{k}.AG" for index, (group, _source, _date) in enumerate(SOURCE_PEOPLE) for k in range(4)}
    assert set(chosen["genetic_id"].to_list()) == expected
    for _group, gid, _date, _assessment, _snps, why in LEFT_OUT:
        assert gid not in chosen["genetic_id"].to_list(), why
    assert dict(zip(*np.unique(chosen["group_name"].to_numpy(), return_counts=True))) == {"farmer": 8, "steppe": 8, "whg": 8}


def test_one_record_a_person_is_kept_where_a_release_holds_two(release: Release, tmp_path: Path) -> None:
    """lite keeps the record reading most sites; an individual under two Genetic IDs is one person."""
    people = read_people(Path(f"{release.prefix}.ind"), release.anno)
    twin = people.filter(pl.col("group") == "Austria_N_LBK").head(1).with_columns(
        genetic_id=pl.lit("Austria_N_LBK_twin.AG"), snps=pl.col("snps") + 1.0
    )
    chosen, _ = choose_sources(pl.concat([people, twin]))
    farmers = chosen.filter(pl.col("group_name") == "farmer")
    assert farmers.height == 8
    assert "Austria_N_LBK_twin.AG" in farmers["genetic_id"].to_list()
    assert farmers["individual_id"].n_unique() == farmers.height


def test_the_ancient_panel_holds_the_three_sources_and_transversions_alone(release: Release, panels: dict) -> None:
    built = panels["ancient"].panel
    assert sorted(built.groups) == sorted(SOURCE_DEFINITIONS)
    assert {group.source_label: group.n_people for group in built.metadata.groups} == dict.fromkeys(SOURCE_DEFINITIONS, 8)
    pairs = built.table.select(transversion(pl.col("ref"), pl.col("alt")).alias("tv"))
    assert pairs["tv"].all()
    assert built.metadata.assembly == "GRCh37" and built.metadata.panel == ANCIENT_PANEL
    assert built.metadata.sources[0].licence_reviewed is False


def test_the_ancient_counts_are_the_release_genotypes(release: Release, panels: dict) -> None:
    built = panels["ancient"].panel
    chosen = panels["ancient"].people
    at = {(site[1], site[2]): index for index, site in enumerate(release.sites)}
    rows = built.table.head(25)
    for row in rows.iter_rows(named=True):
        site = at[(row["chrom"], row["pos"])]
        for source in SOURCE_DEFINITIONS:
            members = chosen.filter(pl.col("group_name") == source)
            copies = np.array([release.alt[site, release.column_of(gid)] for gid in members["genetic_id"].to_list()])
            haploid = members["pseudo_haploid"].to_numpy()
            read = copies >= 0
            assert row[f"an_{source}"] == int((read * np.where(haploid, 1, 2)).sum())
            assert row[f"ac_{source}"] == int(np.where(read, np.where(haploid, copies // 2, copies), 0).sum())


def test_the_archaic_panel_keeps_only_sites_altai_and_chimp_differ_at(panels: dict) -> None:
    built = panels["archaic"].panel
    assert sorted(built.groups) == sorted([*ARCHAIC_GENOMES, BASELINE])
    assert built.metadata.panel == ARCHAIC_PANEL
    sites = built.table
    altai = sites["ac_altai"].to_numpy() * sites["an_chimp"].to_numpy()
    chimp = sites["ac_chimp"].to_numpy() * sites["an_altai"].to_numpy()
    assert (altai != chimp).all()
    assert (sites["an_vindija"].to_numpy() > 0).all()
    assert (sites[f"an_{BASELINE}"].to_numpy() >= 4).all()


def test_the_baseline_held_out_people_are_not_counted(panels: dict) -> None:
    held = panels["archaic"].held_out
    assert held.height == 2
    counted = set(panels["archaic"].people.filter(pl.col("group_name") == BASELINE)["genetic_id"].to_list())
    assert counted & set(held["genetic_id"].to_list()) == set()
    assert {group.n_people for group in panels["archaic"].panel.metadata.groups if group.population == BASELINE} == {16 - 2}


def test_a_flagged_group_label_is_no_baseline_person(panels: dict) -> None:
    everyone = panels["archaic"].people["genetic_id"].to_list() + panels["archaic"].held_out["genetic_id"].to_list()
    assert "YRIflag.DG" not in everyone


def test_the_panels_load_back_and_their_hashes_hold(panels: dict) -> None:
    from just_vcf.ancestry.panels import load_panel

    for name, panel in (("ancient", ANCIENT_PANEL), ("archaic", ARCHAIC_PANEL)):
        read = load_panel(panels["dir"], panel, "GRCh37")
        assert read.metadata.content_sha256 == panels[name].panel.metadata.content_sha256
        assert read.carries_counts()


def test_a_release_whose_anno_repeats_a_genetic_id_is_refused(release: Release, tmp_path: Path) -> None:
    lines = release.anno.read_text().splitlines()
    doubled = tmp_path / "doubled.anno"
    doubled.write_text("\n".join([*lines, lines[1]]) + "\n")
    with pytest.raises(ValueError, match="repeat a Genetic ID"):
        read_people(Path(f"{release.prefix}.ind"), doubled)


def test_min_snps_is_the_rule_the_release_states() -> None:
    assert MIN_SNPS == 100_000


def test_each_panel_states_its_methods_numbers_as_single_finite_values(panels: dict) -> None:
    """A fitted number belongs to a panel and a method together, and a method reads it in place of its default."""
    import math

    wanted = {"ancient": ("ancient_mixture", {"distance_limit", "min_sites", "min_alleles"}), "archaic": ("f4_ratio", {"min_sites", "min_baseline_alleles"})}
    for name, (method, keys) in wanted.items():
        built = panels[name].panel
        fitted = built.fitted_for(method)
        assert fitted is not None and set(fitted.parameters) == keys, name
        assert fitted.basis
        for key, value in fitted.parameters.items():
            assert isinstance(value, (int, float)) and not isinstance(value, bool), (name, key)
            assert math.isfinite(value), (name, key)
        assert built.fitted_for("something_else") is None


def test_the_fit_limit_is_the_one_measured_on_this_release(panels: dict) -> None:
    assert panels["ancient"].panel.fitted_for("ancient_mixture").parameters["distance_limit"] == DISTANCE_LIMIT
