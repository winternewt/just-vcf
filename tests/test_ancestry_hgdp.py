"""The HGDP+1kGP panel rules (RM402, `just_vcf.ancestry.hgdp`), on a synthetic PLINK 2 fileset.

The fileset is written here (`tests/pgen_files.py`), with a `.psam` shaped like the release's and a site of
every kind a rule must drop. What the panel must hold is worked out from the genotypes that were written.
"""

from pathlib import Path

import numpy as np
import polars as pl
import pytest

from just_vcf.ancestry.hgdp import (
    HGDP_ASSEMBLY,
    MASK,
    MIN_AF,
    MIN_PANEL_MAF,
    choose_sites,
    hold_out,
    read_genotypes,
    read_people,
    usable_sites,
)
from just_vcf.ancestry.panels import PanelSource, build_counts_panel
from just_vcf.loaders.pgen_records import read_index

from pgen_files import HET, HOM_ALT, HOM_REF, Variant, difflist_record, ld_record, write_fileset

MISSING_CODE = 3
PEOPLE = 24
REGIONS = ("AFR", "EUR", "EAS")
SOURCE = PanelSource(name="a synthetic PLINK 2 fileset", version="test", url=None, sha256=None, licence=None, licence_reviewed=False)


def _psam() -> str:
    lines = ["#IID\tSEX\tSuperPop\tPopulation\tProject"]
    for index in range(PEOPLE):
        region = REGIONS[index % len(REGIONS)]
        lines.append(f"IND{index:02d}\t{1 + index % 2}\t{region}\t{region}pop\tsynthetic")
    return "\n".join(lines) + "\n"


def _codes(seed: int, frequency: float) -> list[int]:
    rng = np.random.default_rng(seed)
    return [int(value) for value in rng.binomial(2, frequency, PEOPLE)]


def _variants() -> list[Variant]:
    """Common SNVs 20 kb apart, then one site for each rule that drops it."""
    out: list[Variant] = []
    for index in range(12):
        codes = _codes(index, 0.4 + 0.02 * index)
        out.append(Variant("1", 1_000_000 + 20_000 * index, f"keep{index}", "A", "G", codes, info=f"AC=1;AF={_frequency(codes):.4f}"))
    rare = [1] + [HOM_REF] * (PEOPLE - 1)  # one copy in 48: far under the frequency floor
    out += [
        Variant("1", 2_000_000, "palindrome", "A", "T", _codes(101, 0.4), info="AF=0.4"),
        Variant("1", 2_020_000, "indel", "A", "AG", _codes(102, 0.4), info="AF=0.4"),
        Variant("1", 2_040_000, "rare", "C", "T", rare, info=f"AF={_frequency(rare):.4f}"),
        Variant("1", 2_060_000, "no_af", "C", "A", _codes(103, 0.4), info="AC=3"),
        Variant(MASK[0][0], MASK[0][1] + 1_000, "masked", "G", "T", _codes(104, 0.4), info="AF=0.4"),
        Variant("23", 3_000_000, "not_autosomal", "G", "C", _codes(105, 0.4), info="AF=0.4"),
        Variant("1", 2_080_000, "twice_a", "G", "A", _codes(106, 0.4), info="AF=0.4"),
        Variant("1", 2_080_000, "twice_b", "G", "T", _codes(107, 0.4), info="AF=0.4"),
    ]
    neighbour = _codes(108, 0.4)
    close = list(neighbour)
    close[1] = HOM_ALT
    out += [
        # Two in one 10 kb stretch: the commoner one is chosen.
        Variant("1", 2_100_000, "stretch_rarer", "T", "C", _codes(109, 0.10), info="AF=0.1000"),
        Variant("1", 2_105_000, "stretch_commoner", "T", "G", _codes(110, 0.45), info="AF=0.4500"),
        # An LD-compressed record: a candidate by every other rule, but not one this reader can decode.
        Variant("1", 2_200_000, "ld_base", "A", "C", neighbour, info="AF=0.4000", written=difflist_record(neighbour, HOM_REF)),
        Variant("1", 2_200_010, "ld", "A", "G", close, info="AF=0.4000", written=ld_record(close, neighbour)),
    ]
    return out


def _frequency(codes: list[int]) -> float:
    read = [code for code in codes if code != MISSING_CODE]
    return sum(read) / (2 * len(read))


@pytest.fixture(scope="module")
def fileset(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, list[Variant], Path]:
    root = tmp_path_factory.mktemp("hgdp")
    variants = _variants()
    path = write_fileset(
        root,
        "synthetic",
        variants,
        [f"IND{index:02d}" for index in range(PEOPLE)],
        psam=_psam(),
        pvar_columns=("CHROM", "POS", "ID", "REF", "ALT", "FILTER", "INFO"),
        variable=True,
    )
    cutoff = root / "king.cutoff.out.id"
    cutoff.write_text("#IID\n" + "".join(f"IND{index:02d}\n" for index in (0, 1, 2)))
    return path, variants, cutoff


def test_the_people_are_read_with_the_releases_own_relatedness_cut(fileset) -> None:
    path, _variants, cutoff = fileset
    people = read_people(path.with_suffix(".psam"), cutoff)
    assert people.height == PEOPLE
    assert people.columns == ["iid", "sex", "region", "population", "project", "related"]
    assert people.filter("related")["iid"].to_list() == ["IND00", "IND01", "IND02"]


def test_a_cut_list_of_another_fileset_is_refused(fileset, tmp_path: Path) -> None:
    path, _variants, _cutoff = fileset
    other = tmp_path / "other.id"
    other.write_text("#IID\nSOMEONE_ELSE\n")
    with pytest.raises(ValueError, match="the .psam does not hold"):
        read_people(path.with_suffix(".psam"), other)


def test_the_people_held_out_are_unrelated_and_the_same_every_time(fileset) -> None:
    path, _variants, cutoff = fileset
    people = read_people(path.with_suffix(".psam"), cutoff)
    held = hold_out(people, "region")
    again = hold_out(people, "region")
    assert held["held_out"].to_list() == again["held_out"].to_list()
    assert held.filter(pl.col("held_out") & pl.col("related")).height == 0
    for region in REGIONS:
        unrelated = held.filter(~pl.col("related") & (pl.col("region") == region))
        assert held.filter(pl.col("held_out") & (pl.col("region") == region)).height == int(unrelated.height * 0.1)
    # A share of 0 holds nobody out, and 0.5 holds half of each group out.
    assert hold_out(people, "region", share=0.0)["held_out"].sum() == 0
    assert hold_out(people, "region", share=0.5)["held_out"].sum() == sum(
        people.filter(~pl.col("related") & (pl.col("region") == region)).height // 2 for region in REGIONS
    )


def test_each_rule_drops_the_site_it_names(fileset) -> None:
    path, variants, _cutoff = fileset
    chosen, counts = choose_sites(path.with_suffix(".pvar"), read_index(path))
    names = {variant.pos: variant.id for variant in variants}
    taken = {names[pos] for pos in chosen["pos"].to_list()}
    for dropped in ("palindrome", "indel", "rare", "no_af", "masked", "not_autosomal", "ld", "stretch_rarer"):
        assert dropped not in taken, dropped
    assert "twice_a" not in taken and "twice_b" not in taken
    assert "stretch_commoner" in taken and "ld_base" in taken
    assert {name for name in taken if name.startswith("keep")} == {f"keep{index}" for index in range(12)}
    assert counts["one_a_stretch"] == chosen.height
    assert chosen["chrom"].to_list() == ["1"] * chosen.height
    assert chosen["pos"].to_list() == sorted(chosen["pos"].to_list())
    assert chosen["af"].min() >= MIN_AF


def test_the_candidates_are_read_back_instead_of_the_pvar(fileset, tmp_path: Path) -> None:
    path, _variants, _cutoff = fileset
    index = read_index(path)
    cache = tmp_path / "candidates.parquet"
    first, _ = choose_sites(path.with_suffix(".pvar"), index, candidates=cache)
    assert cache.is_file()
    missing = tmp_path / "gone.pvar"
    again, counts = choose_sites(missing, index, candidates=cache)
    assert first.equals(again) and counts["candidates_read_back"] > 0
    # Another spacing takes both sites of the stretch the first run cut to one.
    wider = choose_sites(missing, index, spacing=1_000, candidates=cache)[0]
    assert wider.height > first.height


def test_the_genotypes_are_the_ones_the_fileset_was_written_with(fileset) -> None:
    path, variants, cutoff = fileset
    index = read_index(path)
    people = read_people(path.with_suffix(".psam"), cutoff).with_row_index("row")
    chosen, _ = choose_sites(path.with_suffix(".pvar"), index)
    frame = read_genotypes(index, chosen, people)
    written = {variant.pos: variant.codes for variant in variants}
    for row, position in enumerate(chosen["pos"].to_list()):
        for column, iid in enumerate(people["iid"].to_list()):
            code = written[position][column]
            assert frame[iid][row] == (None if code == MISSING_CODE else code), (position, iid)


def test_a_site_too_few_people_read_or_nearly_monomorphic_is_not_usable() -> None:
    sites = pl.DataFrame({"chrom": ["1"] * 3, "pos": [1, 2, 3], "ref": ["A"] * 3, "alt": ["G"] * 3})
    common = [1] * 20
    rare = [0] * 19 + [1]
    unread = [None] * 10 + [1] * 10
    frame = sites.with_columns(
        [pl.Series(f"P{index}", [common[index], rare[index], unread[index]], dtype=pl.Int8) for index in range(20)]
    )
    assert usable_sites(frame, [f"P{index}" for index in range(20)]).tolist() == [True, False, False]
    assert MIN_PANEL_MAF == 0.05


def test_a_counts_panel_of_the_fileset_holds_what_was_written(fileset, tmp_path: Path) -> None:
    path, variants, cutoff = fileset
    index = read_index(path)
    people = hold_out(read_people(path.with_suffix(".psam"), cutoff).with_row_index("row"), "region")
    counted = people.filter(~pl.col("related") & ~pl.col("held_out"))
    chosen, _ = choose_sites(path.with_suffix(".pvar"), index)
    frame = read_genotypes(index, chosen, counted)
    regions = sorted(set(counted["region"].to_list()))
    groups = pl.DataFrame(
        {"population": [region.lower() for region in regions], "source_label": regions, "ancestry": regions},
        schema={"population": pl.String, "source_label": pl.String, "ancestry": pl.String},
    )
    members = counted.select("iid", population=pl.col("region").str.to_lowercase(), pseudo_haploid=pl.lit(False))
    panel = build_counts_panel(
        frame, members, groups, panel="synthetic_world", version="0.0.1", assembly=HGDP_ASSEMBLY, panel_dir=tmp_path, sources=[SOURCE]
    )
    assert panel.table.height == chosen.height
    written = {variant.pos: variant.codes for variant in variants}
    order = {iid: row for row, iid in enumerate(people["iid"].to_list())}
    for row in panel.table.iter_rows(named=True):
        for region in regions:
            ids = counted.filter(pl.col("region") == region)["iid"].to_list()
            codes = [written[row["pos"]][order[iid]] for iid in ids]
            read = [code for code in codes if code != MISSING_CODE]
            assert row[f"an_{region.lower()}"] == 2 * len(read)
            assert row[f"ac_{region.lower()}"] == sum(read)
    assert panel.metadata.ref_collection is None  # no store was given, so nobody checked the bases


def test_candidates_cut_at_another_frequency_are_refused(fileset, tmp_path: Path) -> None:
    path, _variants, _cutoff = fileset
    index = read_index(path)
    cache = tmp_path / "candidates.parquet"
    choose_sites(path.with_suffix(".pvar"), index, candidates=cache)
    with pytest.raises(ValueError, match="min_af"):
        choose_sites(path.with_suffix(".pvar"), index, min_af=0.3, candidates=cache)
    pl.read_parquet(cache).write_parquet(cache)
    with pytest.raises(ValueError, match="not recorded"):
        choose_sites(path.with_suffix(".pvar"), index, candidates=cache)
