"""Chip detection for array facets (RM4): stated by a header, or inferred from a 23andMe probe set."""

import hashlib
import importlib.util
import json
from functools import cache
from importlib import resources
from pathlib import Path

import polars as pl
import pytest

from just_vcf import load
from just_vcf.chip import (
    CHIP_VERSIONS,
    CHIPS,
    LOW_ID_FLOOR,
    MARKER_CHROMS,
    MARKER_FAMILIES,
    MARKER_MODULUS,
    MIN_CARRIED_SHARE,
    MIN_COVERAGE,
    MIN_MARGIN,
    MIN_RECALL,
    MIN_SAMPLED_MARKERS,
    OVERLAP_FORMATS,
    ROW_BANDS_23ANDME,
    ChipOutcome,
    carried_chroms,
    chip_marker_chroms,
    chip_markers,
    chip_version_families,
    detect_chip,
    family_overlap,
    id_profile,
    inferred_chip,
    is_chip,
    is_chip_version,
    marker_overlap,
    overlap_chip,
    sampled_rsids,
    stated_chip,
)
from just_vcf.formats import get_spec


def _facet(path: Path) -> dict:
    return load(path).facets.collect().row(0, named=True)


def _write(tmp_path: Path, text: str, name: str = "genome.txt") -> Path:
    path = tmp_path / name
    path.write_text(text)
    return path


@pytest.mark.parametrize(("version", "chip"), [("V1.0", "ancestrydna_v1"), ("V2.0", "ancestrydna_v2")])
def test_ancestrydna_states_its_array_version(tmp_path: Path, version: str, chip: str) -> None:
    example = get_spec("ancestrydna").example.replace("array version: V1.0", f"array version: {version}")
    loaded = load(_write(tmp_path, example))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["chip"], facet["chip_basis"]) == (chip, "stated")
    assert not any(w.startswith("chip ") for w in loaded.warnings)


def test_a_stated_version_with_no_entry_leaves_the_chip_unknown_and_quotes_it(tmp_path: Path) -> None:
    example = get_spec("ancestrydna").example.replace("array version: V1.0", "array version: V3.0")
    loaded = load(_write(tmp_path, example))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["chip"], facet["chip_basis"]) == (None, None)
    assert any(w.startswith("chip unknown: the header's AncestryDNA array version 'V3.0' names no known chip") for w in loaded.warnings)


def test_a_final_report_names_its_manifest(tmp_path: Path) -> None:
    facet = _facet(_write(tmp_path, get_spec("illumina_final_report").example))
    assert (facet["chip"], facet["chip_basis"]) == ("illumina:GSA-24v2-0_A1", "stated")


def test_a_final_report_content_line_after_data_is_not_a_statement() -> None:
    assert stated_chip("illumina_final_report", ["[Header]", "[Data]", "Content\tGSA-24v2-0_A1.bpm"]) is None


def test_living_dna_states_its_chip(tmp_path: Path) -> None:
    facet = _facet(_write(tmp_path, get_spec("living_dna").example))
    assert (facet["chip"], facet["chip_basis"]) == ("living_dna_sirius", "stated")


def test_a_statement_counts_only_for_its_own_format() -> None:
    line = "#Data was collected using AncestryDNA array version: V2.0"
    assert stated_chip("23andme", [line]) is None
    assert stated_chip("ancestrydna", [line]).chip == "ancestrydna_v2"


def test_the_vocabulary_validator() -> None:
    assert all(is_chip(chip) for chip in CHIPS)
    assert is_chip("illumina:HumanOmni2.5-8v1_A")
    assert not is_chip("illumina:")
    assert not is_chip("illumina:GSA 24")
    assert not is_chip("23andme_v6")


# 23andMe: the probe set. Synthetic frames shaped like each generation's export.


def _rows(total: int, internal: int, low: int) -> pl.DataFrame:
    """`total` rows whose first ids are `internal` internal ids (`low` of them numbered below
    `LOW_ID_FLOOR`) and rsids for the rest."""
    ids = [f"i{700_001 + n}" for n in range(low)]
    ids += [f"i{LOW_ID_FLOOR + 1 + n}" for n in range(internal - low)]
    ids += [f"rs{n + 1}" for n in range(total - internal)]
    return pl.DataFrame({"ids": [[i] for i in ids]})


GENERATIONS = {
    # chip: (rows, internal ids, of them below the floor), each inside the bands measured on PGP-HMS.
    "23andme_v1_v2": (576_516, 2_521, 0),
    "23andme_v3": (960_613, 10_709, 0),
    "23andme_v4": (602_352, 49_289, 0),
    "23andme_v5": (638_468, 17_829, 17_000),
}


@pytest.mark.parametrize("chip", sorted(GENERATIONS))
def test_a_23andme_generation_is_named_when_rows_and_ids_agree(chip: str) -> None:
    rows, internal, low = GENERATIONS[chip]
    found = inferred_chip("23andme", _rows(rows, internal, low))
    assert (found.chip, found.outcome, found.basis.value) == (chip, ChipOutcome.INFERRED, "inferred")
    assert f"{rows} rows, {internal} internal ids" in found.reason


def test_the_id_profile_is_counted_from_the_rows() -> None:
    profile = id_profile(_rows(1_000, 40, 30))
    assert profile == {"rows": 1_000, "internal": 40, "internal_share": 0.04, "low_share": 0.75}


def test_a_row_is_internal_when_any_of_its_ids_is() -> None:
    """RM341: a table joining several ids of one site with `;` gives a row of several `ids` (RM333). A row
    counts as internal when any of its ids is a 23andMe internal id, wherever it stands in the row, and once
    however many it holds; its lowest internal id says whether it is numbered below `LOW_ID_FLOOR`."""
    single = _rows(1_000, 40, 30)
    ids = single["ids"].to_list()
    joined = []
    for n, row in enumerate(ids):
        (first,) = row
        if first.startswith("i"):
            # an rsid before it, after it, or a second internal id above the floor beside it
            joined.append([[f"rs{900_000 + n}", first], [first, f"rs{900_000 + n}"], [f"i{LOW_ID_FLOOR + 900_000 + n}", first]][n % 3])
        else:
            joined.append([first, f"rs{900_000 + n}"] if n % 2 else row)
    assert id_profile(pl.DataFrame({"ids": joined})) == id_profile(single) == {"rows": 1_000, "internal": 40, "internal_share": 0.04, "low_share": 0.75}


def test_rows_of_one_generation_with_another_generations_ids_stay_unknown() -> None:
    """A v5-sized export whose internal ids look like v4's: the two features disagree."""
    found = inferred_chip("23andme", _rows(638_468, 52_000, 0))
    assert not found and found.outcome is ChipOutcome.DISAGREE
    assert "the row count points at 23andme_v5, the internal ids at 23andme_v4" in found.reason


def test_a_count_no_generation_has_stays_unknown() -> None:
    """Shaped like PGP-HMS's 1.4-million-row 23andMe exports, whose ids look like v5's: no band holds them."""
    found = inferred_chip("23andme", _rows(1_415_194, 27_582, 25_000))
    assert not found and found.outcome is ChipOutcome.NO_BAND


def test_the_bands_leave_no_overlap() -> None:
    bands = sorted(ROW_BANDS_23ANDME.values())
    assert all(high < next_low for (_, high), (next_low, _) in zip(bands, bands[1:]))


def test_other_formats_are_not_inferred() -> None:
    rows, internal, low = GENERATIONS["23andme_v5"]
    found = inferred_chip("decodeme", _rows(rows, internal, low))
    assert not found and found.outcome is ChipOutcome.NO_RULE


def test_a_resaved_23andme_table_is_read_by_its_internal_ids() -> None:
    """A preamble-less rsid table with 23andMe's `i…` ids is a re-saved 23andMe export; without them it
    could be any vendor's (an AncestryDNA export re-saved has none)."""
    rows, internal, low = GENERATIONS["23andme_v3"]
    assert inferred_chip("rsid_table_headerless", _rows(rows, internal, low)).chip == "23andme_v3"
    assert inferred_chip("rsid_table", _rows(701_478, 0, 0)).outcome is ChipOutcome.NO_RULE


def test_a_v1_v2_export_near_the_id_boundary_is_still_v1_v2() -> None:
    """The highest v1/v2 internal-id share on PGP-HMS (3,342 of 594,930 rows, 0.56%)."""
    assert inferred_chip("23andme", _rows(594_930, 3_342, 0)).chip == "23andme_v1_v2"


def test_a_loaded_23andme_export_gets_its_inferred_chip(tmp_path: Path) -> None:
    rows, internal, low = GENERATIONS["23andme_v5"]
    frame = _rows(rows, internal, low).with_row_index("n")
    body = "".join(f"{row[1][0]}\t1\t{row[0] + 1}\tAA\n" for row in frame.iter_rows())
    preamble = "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018\n# rsid\tchromosome\tposition\tgenotype\n"
    loaded = load(_write(tmp_path, preamble + body))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["chip"], facet["chip_basis"]) == ("23andme_v5", "inferred")
    assert any(w.startswith("chip inferred from the rows as 23andme_v5: 638468 rows") for w in loaded.warnings)


def test_a_small_23andme_export_says_its_chip_is_unknown(tmp_path: Path) -> None:
    loaded = load(_write(tmp_path, get_spec("23andme").example))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["chip"], facet["chip_basis"]) == (None, None)
    assert [w for w in loaded.warnings if w.startswith("chip ")] == [
        "chip unknown: 4 rows, 1 internal ids (25.00% of rows, 100% of them below i1000000): the row count is in no generation's band"
    ]


def test_a_vcf_has_no_chip(tmp_path: Path) -> None:
    text = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
    facet = _facet(_write(tmp_path, text, "calls.vcf"))
    assert (facet["chip"], facet["chip_basis"], facet["strand_check"]) == (None, None, None)


# Marker overlap with the Illumina manifests (FTDNA, MyHeritage, Final Reports that state no chip).
# Exports are built from the packaged marker sample itself, so the expected shares follow from it.


FIRST_VERSIONS = {"illumina_gsa": "GSA-24v3-0_A1", "illumina_omniexpress": "InfiniumOmniExpress-24v1-2_A1"}
"""The manifest each family was first compared with, alone (RM4, 2026-10-22). A test that names a family
builds its export from this manifest's markers, so it reads as it did then."""


def _version(chip: str) -> str:
    """A family's first manifest (`FIRST_VERSIONS`), or the manifest named."""
    return FIRST_VERSIONS.get(chip, chip)


def _markers(chip: str) -> list[int]:
    """The sampled markers of a manifest, or of a family's first manifest."""
    return chip_markers()[_version(chip)].to_list()


def _family(export: pl.DataFrame, family: str) -> tuple[float, float | None]:
    """The family's coverage and recall, those of its best manifest (`family_overlap`)."""
    _, coverage, recall = family_overlap(export)[family]
    return coverage, recall


def _only(chip: str) -> list[int]:
    """Sampled rsids in this family's first manifest and in no manifest of another family."""
    others = set().union(*(set(chip_markers()[v].to_list()) for v, f in chip_version_families().items() if f != chip))
    return [n for n in _markers(chip) if n not in others]


def _off_manifest(count: int) -> list[int]:
    """Sampled rsid numbers that no manifest holds: multiples of the modulus missing from every sample."""
    held = set().union(*(set(markers.to_list()) for markers in chip_markers().values()))
    found, n = [], 0
    while len(found) < count:
        n += MARKER_MODULUS
        if n not in held:
            found.append(n)
    return found


@cache
def _placed() -> dict[int, str]:
    """Each sampled marker's chromosome, from the first manifest that places it."""
    found: dict[int, str] = {}
    for chip, markers in chip_markers().items():
        for number, chrom in zip(markers.to_list(), chip_marker_chroms()[chip].to_list()):
            if chrom is not None:
                found.setdefault(number, chrom)
    return found


def _on(chip: str, chrom: str) -> list[int]:
    """The sampled markers on one chromosome of a manifest, or of a family's first manifest."""
    return [n for n, c in zip(_markers(chip), chip_marker_chroms()[_version(chip)].to_list()) if c == chrom]


def _export(sampled: list[int], filler: int = 0, prefix: str = "rs", on: str | None = None) -> pl.DataFrame:
    """An export's `ids` and `chrom`: the given sampled rsids, plus `filler` rsids outside the sample (never
    compared). Each sampled rsid sits on its manifest's chromosome; one no manifest places, and the filler,
    are spread over the autosomes. With `on`, every row is on that chromosome (an X-only export)."""
    unsampled = [n * MARKER_MODULUS + 1 for n in range(filler)]
    spread = [str(1 + index % 22) for index in range(len(sampled) + filler)]
    chroms = [on] * len(spread) if on else [_placed().get(n, spread[i]) for i, n in enumerate(sampled)] + spread[len(sampled) :]
    return pl.DataFrame({"ids": [[f"{prefix}{n}"] for n in sampled + unsampled], "chrom": chroms})


def test_the_packaged_sample_holds_only_sampled_rsids() -> None:
    markers = chip_markers()
    chroms = chip_marker_chroms()
    families = chip_version_families()
    assert set(markers) == set(chroms) == set(families) == CHIP_VERSIONS
    assert set(families.values()) == MARKER_FAMILIES and MARKER_FAMILIES <= CHIPS
    assert not CHIP_VERSIONS & CHIPS, "a manifest is compared with, never named as the chip"
    for version, sample in markers.items():
        assert sample.len() > 5 * MIN_SAMPLED_MARKERS and (sample % MARKER_MODULUS == 0).all()
        assert sample.is_sorted() and sample.n_unique() == sample.len()
        assert chroms[version].len() == sample.len(), "sample_chrom is parallel to sample"
        assert set(chroms[version].drop_nulls()) <= MARKER_CHROMS
        assert {str(n) for n in range(1, 23)} | {"X"} <= set(chroms[version].drop_nulls()), version


def test_the_version_vocabulary_validator() -> None:
    assert all(is_chip_version(version) for version in CHIP_VERSIONS)
    assert not is_chip_version("illumina_gsa")
    assert not is_chip_version("illumina:GSA-24v3-0_A1")
    assert not is_chip_version("GSA-24v3-0_A2"), "the GRCh38 manifest of a version already compared with"


@pytest.mark.parametrize("version", sorted(CHIP_VERSIONS))
def test_each_manifests_markers_are_recognised_as_its_family(version: str) -> None:
    """An export of one manifest's sampled markers reads as its family, and the reason names that manifest
    as the family's best (or one with the same sample)."""
    family = chip_version_families()[version]
    export = _export(_markers(version), filler=20_000)
    shares = marker_overlap(export)
    assert shares[version] == (1.0, 1.0)
    found = overlap_chip(export)
    assert (found.chip, found.basis, found.outcome) == (family, "inferred", ChipOutcome.INFERRED)
    best, coverage, recall = family_overlap(export)[family]
    assert coverage == 1.0 and recall == 1.0
    assert set(_markers(version)) == set(_markers(best)), "the best manifest is this one, or one with the same sample"
    assert f"{family} ({best}) holds 100.0% of them" in found.reason


@pytest.mark.parametrize("family", sorted(MARKER_FAMILIES))
def test_the_margin_is_between_families_not_versions(family: str) -> None:
    """A family's first manifest's export: a sibling manifest stands within the margin of it, so a margin
    taken between manifests would refuse it, and the family is named because the margin is between families."""
    export = _export(_markers(family), filler=20_000)
    shares = marker_overlap(export)
    siblings = [v for v, f in chip_version_families().items() if f == family and v != _version(family)]
    assert any(1.0 - shares[v][0] < MIN_MARGIN for v in siblings)
    others = max(c for v, (c, _) in shares.items() if chip_version_families()[v] != family)
    assert 1.0 - others >= MIN_MARGIN
    assert overlap_chip(export).chip == family


@pytest.mark.parametrize("version", sorted(CHIP_VERSIONS - set(FIRST_VERSIONS.values())))
def test_an_export_at_the_floor_of_a_later_version_is_its_family(version: str) -> None:
    """A version's markers with off-manifest rsids up to the coverage floor: its own manifest holds the
    export at the floor, the family's first manifest alone below it (it lacks some of the version's
    markers), so the export is named only because every version is compared with."""
    family = chip_version_families()[version]
    held = _markers(version)
    export = _export(held + _off_manifest(int(len(held) * (1 - MIN_COVERAGE) / MIN_COVERAGE)), filler=20_000)
    shares = marker_overlap(export)
    assert shares[version][0] >= MIN_COVERAGE and shares[version][1] == 1.0
    assert shares[_version(family)][0] < MIN_COVERAGE, "the family's first manifest alone would refuse it"
    found = overlap_chip(export)
    assert (found.chip, found.outcome) == (family, ChipOutcome.INFERRED)


def test_a_familys_best_manifest_is_chosen_by_coverage_then_recall() -> None:
    """Every GSA manifest holds every sampled rsid of the export, so coverage ties at 1.0: the highest
    recall wins, then the first descriptor."""
    gsa = [v for v, f in chip_version_families().items() if f == "illumina_gsa"]
    shared = sorted(set.intersection(*(set(_markers(v)) for v in gsa)))
    assert len(shared) >= MIN_SAMPLED_MARKERS
    shares = marker_overlap(_export(shared))
    assert {shares[v][0] for v in gsa} == {1.0}
    best, coverage, recall = family_overlap(_export(shared))["illumina_gsa"]
    assert (coverage, recall) == (1.0, max(shares[v][1] for v in gsa))
    assert best == min(v for v in gsa if shares[v][1] == recall)


def test_the_carried_chromosomes() -> None:
    """A chromosome is carried from `MIN_CARRIED_SHARE` of the rows up; an `XY` row counts for X."""
    rows = 2_000
    at_share = round(rows * MIN_CARRIED_SHARE)
    frame = pl.DataFrame({"chrom": ["X"] * (rows - at_share - 3) + ["1"] * at_share + ["XY", "2", None]})
    assert carried_chroms(frame) == {"X", "1"}
    fewer = pl.DataFrame({"chrom": ["XY"] * (rows - at_share + 1) + ["1"] * (at_share - 1)})
    assert carried_chroms(fewer) == {"X"}
    assert carried_chroms(pl.DataFrame({"chrom": ["0"] * rows})) == frozenset()


@pytest.mark.parametrize("chip", ["illumina_gsa", "illumina_omniexpress"])
def test_an_export_of_one_manifests_markers_is_that_family(chip: str) -> None:
    export = _export(_markers(chip), filler=20_000)
    found = overlap_chip(export)
    assert (found.chip, found.basis, found.outcome) == (chip, "inferred", ChipOutcome.INFERRED)
    coverage, recall = _family(export, chip)
    assert (coverage, recall) == (1.0, 1.0), "filler outside the sample is never compared"
    for fmt in sorted(OVERLAP_FORMATS):
        assert detect_chip(fmt, [], export).chip == chip


def test_gsa_names_in_a_final_report_count_as_their_rsids() -> None:
    assert overlap_chip(_export(_markers("illumina_gsa"), prefix="GSA-rs")).chip == "illumina_gsa"


def test_a_final_report_that_states_its_manifest_is_not_inferred() -> None:
    header = ["[Header]", "Content\tGSA-24v2-0_A1.bpm", "[Data]"]
    found = detect_chip("illumina_final_report", header, _export(_markers("illumina_omniexpress")))
    assert (found.chip, found.basis) == ("illumina:GSA-24v2-0_A1", "stated")


def test_the_coverage_floor() -> None:
    """Coverage is the winning manifest's share of the export's sampled rsids; at the floor it names a chip."""
    held = _only("illumina_omniexpress")[:9_000]
    outside = round(len(held) * (1 - MIN_COVERAGE) / MIN_COVERAGE)
    at_floor = overlap_chip(_export(held + _off_manifest(outside)))
    assert _family(_export(held + _off_manifest(outside)), "illumina_omniexpress")[0] >= MIN_COVERAGE
    assert at_floor.chip == "illumina_omniexpress"
    below = overlap_chip(_export(held + _off_manifest(outside + 50)))
    assert (below.chip, below.outcome) == (None, ChipOutcome.NO_CLEAR_OVERLAP)


def test_two_families_mixed_name_neither() -> None:
    """Half of each family's own markers: each manifest holds about half, and neither leads by the margin."""
    gsa, omni = _only("illumina_gsa"), _only("illumina_omniexpress")
    export = _export(gsa[: len(gsa) // 2] + omni[: len(gsa) // 2])
    assert abs(_family(export, "illumina_gsa")[0] - _family(export, "illumina_omniexpress")[0]) < MIN_MARGIN
    assert overlap_chip(export).outcome is ChipOutcome.NO_CLEAR_OVERLAP


def test_an_extract_of_a_chip_is_not_the_chip() -> None:
    markers = _markers("illumina_omniexpress")
    extract = markers[: int(len(markers) * (MIN_RECALL - 0.05))]
    assert len(extract) >= MIN_SAMPLED_MARKERS
    coverage, recall = _family(_export(extract), "illumina_omniexpress")
    assert coverage == 1.0 and recall < MIN_RECALL
    assert overlap_chip(_export(extract)).outcome is ChipOutcome.NO_CLEAR_OVERLAP


# An export of one chromosome (FTDNA writes the X chromosome to a file of its own): recall is measured over
# the chromosomes the export carries, so a whole X of a chip reads as that chip.

X_FILLER = 16_000
"""Unsampled rows beside an X export's sampled ones, so it has the 15,789-18,091 rows FTDNA's X files have."""


@pytest.mark.parametrize("chip", ["illumina_gsa", "illumina_omniexpress"])
def test_an_x_only_export_of_a_chip_is_that_family(chip: str) -> None:
    export = _export(_on(chip, "X"), filler=X_FILLER, on="X")
    found = overlap_chip(export)
    assert (found.chip, found.basis, found.outcome) == (chip, "inferred", ChipOutcome.INFERRED)
    assert "recall over X, the chromosomes the export carries" in found.reason
    assert _family(export, chip) == (1.0, 1.0)


def test_an_x_only_export_mostly_in_no_manifest_stays_unknown() -> None:
    held = _on("illumina_omniexpress", "X")[:100]
    export = _export(held + _off_manifest(2 * len(held)), filler=X_FILLER, on="X")
    assert max(coverage for coverage, _ in marker_overlap(export).values()) < MIN_COVERAGE
    found = overlap_chip(export)
    assert (found.chip, found.outcome) == (None, ChipOutcome.NO_CLEAR_OVERLAP)


def test_an_extract_of_the_carried_chromosomes_is_not_the_chip() -> None:
    """Under `MIN_RECALL` of a manifest's markers on the one chromosome the export carries.

    No manifest has enough sampled X markers for an X extract under the recall floor to reach the
    comparison (it stops at `MIN_SAMPLED_MARKERS`), so the recall gate is shown on chromosome 1, by the
    same rule."""
    for chip in chip_markers():
        x = _on(chip, "X")
        assert int(len(x) * MIN_RECALL) < MIN_SAMPLED_MARKERS
        found = overlap_chip(_export(x[: int(len(x) * (MIN_RECALL - 0.05))], filler=X_FILLER, on="X"))
        assert (found.chip, found.outcome) == (None, ChipOutcome.TOO_FEW_MARKERS)
    chr1 = _on("illumina_omniexpress", "1")
    extract = chr1[: int(len(chr1) * (MIN_RECALL - 0.05))]
    assert len(extract) >= MIN_SAMPLED_MARKERS
    export = _export(extract, filler=X_FILLER, on="1")
    coverage, recall = _family(export, "illumina_omniexpress")
    assert coverage == 1.0 and recall < MIN_RECALL
    found = overlap_chip(export)
    assert (found.chip, found.outcome) == (None, ChipOutcome.NO_CLEAR_OVERLAP)
    assert "recall over 1, the chromosomes the export carries" in found.reason


def test_a_stray_autosomal_row_does_not_make_its_chromosome_carried() -> None:
    chip = "illumina_omniexpress"
    stray = _export(_on(chip, "1")[:1])
    export = pl.concat([_export(_on(chip, "X"), filler=X_FILLER, on="X"), stray])
    assert stray["chrom"].to_list() == ["1"] and carried_chroms(export) == {"X"}
    found = overlap_chip(export)
    assert (found.chip, found.basis) == (chip, "inferred")
    assert _family(export, chip) == (1.0, 1.0)


def test_a_curated_list_across_every_autosome_is_not_the_chip() -> None:
    """A twentieth of each autosome's markers: every rsid is the chip's (coverage 1.0), but the list holds
    a small share of the chip on the chromosomes it carries."""
    chip = "illumina_omniexpress"
    curated = [n for chrom in range(1, 23) for n in _on(chip, str(chrom))[::20]]
    export = _export(curated)
    assert carried_chroms(export) >= {str(n) for n in range(1, 23)}
    coverage, recall = _family(export, chip)
    assert coverage == 1.0 and recall < MIN_RECALL
    found = overlap_chip(export)
    assert (found.chip, found.outcome) == (None, ChipOutcome.NO_CLEAR_OVERLAP)
    assert "recall over" not in found.reason, "every autosome is carried, so the reason names none"


def test_an_export_on_no_carried_chromosome_has_no_recall() -> None:
    """Rows on no chromosome a manifest names (an unplaced `0`): recall is not measured, never 0."""
    export = _export(_markers("illumina_omniexpress"), on="0")
    assert {recall for _, recall in marker_overlap(export).values()} == {None}
    found = overlap_chip(export)
    assert (found.chip, found.outcome) == (None, ChipOutcome.NO_CLEAR_OVERLAP)
    assert "so recall is not measured" in found.reason


def test_too_few_sampled_rsids_are_not_compared() -> None:
    found = overlap_chip(_export(_markers("illumina_omniexpress")[: MIN_SAMPLED_MARKERS - 1], filler=50_000))
    assert (found.chip, found.outcome) == (None, ChipOutcome.TOO_FEW_MARKERS)
    assert overlap_chip(_export(_markers("illumina_omniexpress")[:MIN_SAMPLED_MARKERS])).outcome is not ChipOutcome.TOO_FEW_MARKERS


def test_23andme_keeps_its_own_rule_over_the_overlap() -> None:
    """A 23andMe v5 export is a custom GSA; its chip is the vendor's generation, never the overlap's family."""
    assert "23andme" not in OVERLAP_FORMATS
    found = inferred_chip("23andme", _export(_markers("illumina_gsa")))
    assert found.chip != "illumina_gsa"


def _ftdna_body(markers: list[int]) -> str:
    """FTDNA rows for the placed markers, each on its manifest's chromosome (an unplaced one is left out,
    as the loader drops chromosome `0` rows)."""
    placed = [(n, _placed()[n]) for n in markers if n in _placed()]
    return "RSID,CHROMOSOME,POSITION,RESULT\n" + "".join(f'"rs{n}","{chrom}","{1000 + i}","AG"\n' for i, (n, chrom) in enumerate(placed))


def test_a_loaded_ftdna_export_gets_its_family_by_overlap(tmp_path: Path) -> None:
    loaded = load(_write(tmp_path, _ftdna_body(_markers("illumina_omniexpress")), "ftdna.csv"))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["format_id"], facet["chip"], facet["chip_basis"]) == ("ftdna", "illumina_omniexpress", "inferred")
    assert any(w.startswith("chip inferred from the rows as illumina_omniexpress: ") for w in loaded.warnings)


def test_a_loaded_ftdna_x_export_gets_its_family_by_overlap(tmp_path: Path) -> None:
    """Through `load`: the loader's calls carry the canonical `chrom` the carried chromosomes are read from."""
    loaded = load(_write(tmp_path, _ftdna_body(_on("illumina_omniexpress", "X")), "ftdna_x.csv"))
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["format_id"], facet["chip"], facet["chip_basis"]) == ("ftdna", "illumina_omniexpress", "inferred")
    assert any(
        w.startswith("chip inferred from the rows as illumina_omniexpress: ") and "recall over X, the chromosomes the export carries" in w
        for w in loaded.warnings
    )


def test_every_id_of_a_row_is_compared_with_the_manifests(tmp_path: Path) -> None:
    """RM341: a table that joins several ids of one site with `;` gives a row of several `ids` (RM333), and
    each of them is a marker of the export, not the first alone, and a marker written twice is one marker.
    OmniExpress's placed markers written two to a row, or beside an id outside the sample, with each
    chromosome's first marker written again twice in a row of its own, read as the same markers written
    once each, one to a row. No row matches FTDNA's own row shape (one rsid per field), so the file is read
    as the vendor-neutral `RSID,CHROMOSOME,POSITION,RESULT` table, whose chip is inferred the same way."""
    markers = [n for n in _markers("illumina_omniexpress") if n in _placed()]
    by_chrom: dict[str, list[int]] = {}
    for number in markers:
        by_chrom.setdefault(_placed()[number], []).append(number)
    fields: list[tuple[str, str]] = []
    for chrom, numbers in by_chrom.items():
        for at in range(0, len(numbers), 3):
            first, *rest = numbers[at : at + 3]
            fields.append((f"rs{first * MARKER_MODULUS + 1};rs{first}", chrom))  # the marker after an unsampled rsid
            if len(rest) == 2:
                fields.append((";".join(f"rs{n}" for n in rest), chrom))  # two markers in one row
            elif rest:
                fields.append((f"rs{rest[0]};rs{rest[0] * MARKER_MODULUS + 1}", chrom))  # the marker first
        fields.append((f"rs{numbers[0]};rs{numbers[0]}", chrom))  # a marker already written, twice more
    body = "RSID,CHROMOSOME,POSITION,RESULT\n" + "".join(f'"{ids}","{chrom}","{1000 + i}","AG"\n' for i, (ids, chrom) in enumerate(fields))
    paired = load(_write(tmp_path, body, "ftdna_paired.csv"))
    single = load(_write(tmp_path, _ftdna_body(markers), "ftdna.csv"))
    calls, alone = paired.calls.collect(), single.calls.collect()
    assert calls.height == len(fields) < alone.height == len(markers)
    assert set(calls["ids"].list.len()) == {2}, "every row carries two ids"
    assert sampled_rsids(calls).to_list() == sorted(markers) == sampled_rsids(alone).to_list()
    assert carried_chroms(calls) == carried_chroms(alone)
    assert marker_overlap(calls) == marker_overlap(alone)
    facet = paired.facets.collect().row(0, named=True)
    assert facet["format_id"] in OVERLAP_FORMATS, "read as a table whose chip is inferred by overlap"
    assert (facet["chip"], facet["chip_basis"]) == ("illumina_omniexpress", "inferred")
    assert any(w.startswith(f"chip inferred from the rows as illumina_omniexpress: {len(markers)} sampled rsids") for w in paired.warnings)


def test_a_small_ftdna_export_says_why_its_chip_is_unknown(tmp_path: Path) -> None:
    loaded = load(_write(tmp_path, "RSID,CHROMOSOME,POSITION,RESULT\n" + '"rs3094315","1","752566","AG"\n', "ftdna.csv"))
    assert loaded.facets.collect()["chip"].to_list() == [None]
    assert any(w.startswith("chip unknown: 0 of the export's rsids are in the marker sample") for w in loaded.warnings)


def test_the_packaged_sample_is_derived_from_the_manifests(manifests_dir: Path) -> None:
    """Opt-in: `JUST_VCF_MANIFESTS_DIR` holds Illumina's manifests, zips or CSVs (docs/PROVENANCE.md names them)."""
    root = manifests_dir
    script = Path(__file__).resolve().parent.parent / "scripts" / "chip_markers.py"
    spec = importlib.util.spec_from_file_location("chip_markers_script", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    packaged = json.loads(resources.files("just_vcf").joinpath("chip_markers.json").read_text())["manifests"]
    for chip, entry in packaged.items():
        found = sorted(Path(root).rglob(entry["file"]))
        if not found:
            pytest.skip(f"{entry['file']} is not under JUST_VCF_MANIFESTS_DIR")
        assert hashlib.sha256(found[0].read_bytes()).hexdigest() == entry["sha256"]
        descriptor, numbers, chroms = module.manifest_rsids(found[0])
        assert descriptor == entry["manifest"] and len(numbers) == entry["rsids"]
        assert [n for n in numbers if n % MARKER_MODULUS == 0] == entry["sample"], chip
        assert [chroms[n] for n in entry["sample"]] == entry["sample_chrom"], chip
