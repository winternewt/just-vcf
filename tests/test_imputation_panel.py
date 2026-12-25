"""The reference panel: what is kept and counted, who is left out, the scrambled control, reopening, fetching (R1, R2, TP2).

Counts are checked against a second reading of the written file with pysam, which shares no code with the module.
"""

import gzip
import hashlib
import json
import random
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import polars as pl
import pytest

pytest.importorskip("numpy")
pysam = pytest.importorskip("pysam")

from imputation_fixtures import make_panel  # noqa: E402
from just_vcf.imputation import panel as panel_module  # noqa: E402
from just_vcf.imputation.contract import PANEL_PEOPLE, PANEL_SITES, SUPER_POPULATIONS, Panel  # noqa: E402
from just_vcf.imputation.panel import (  # noqa: E402
    MANIFEST, PANEL_FILE, build_panel, families, fetch_contig, open_panel, panel_manifest, pedigree_of, people_disagreements, read_people, relatives_of,
    scramble_panel, subset_panel, upgrade_panel,
)

LENGTHS = {"21": 46_709_983, "22": 50_818_468, "X": 156_040_895}
NON_PAR, PAR1 = 50_000_000, 1_000_000
Key = tuple[int, str, str]


def people_table(sexes: list[int | None], families: dict[int, tuple[int | None, int | None]] | None = None) -> pl.DataFrame:
    """Q00, Q01, ... in turn from each super-population; `families`: child -> (father, mother), by number."""
    families = families or {}
    rows = []
    for i, sex in enumerate(sexes):
        father, mother = families.get(i, (None, None))
        rows.append(
            {
                "sample": f"Q{i:02d}", "population": f"POP{i % 5}", "super_population": SUPER_POPULATIONS[i % 5], "family": f"F{i:02d}",
                "father": None if father is None else f"Q{father:02d}", "mother": None if mother is None else f"Q{mother:02d}", "sex": sex,
            }
        )
    return pl.DataFrame(rows, schema=PANEL_PEOPLE)


def record(pos: int, ref: str, alt: str, genotypes: list[str], *, verdict: str = "PASS", form: str = "GT", chrom: str = "22") -> str:
    # The source's own AC is wrong on purpose: nothing may be read from it.
    return "\t".join([f"chr{chrom}", str(pos), f"id{pos}", ref, alt, ".", verdict, "AC=999;AN=2", form, *genotypes])


def write_source(path: Path, people: pl.DataFrame, records: list[str], *, chrom: str = "22", length: int | None = None) -> Path:
    head = ["##fileformat=VCFv4.2", f"##contig=<ID=chr{chrom},length={length or LENGTHS[chrom]}>",
            "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *people["sample"].to_list()])]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(head + records) + "\n")
    return path


def dealt(draw: random.Random, people: int, share: float = 0.4) -> list[str]:
    return [f"{int(draw.random() < share)}|{int(draw.random() < share)}" for _ in range(people)]


def recount(panel: Panel, chrom: str = "22") -> dict[Key, dict[str, int]]:
    """AC and AN of the written file, in all and by super-population, read person by person with pysam."""
    people = pl.read_parquet(panel.people)
    groups = dict(people.select("sample", "super_population").iter_rows())
    out: dict[Key, dict[str, int]] = {}
    with pysam.VariantFile(str(panel.contigs[chrom].path)) as file:
        assert list(file.header.samples) == people["sample"].to_list()
        for rec in file:
            row = {f"{count}{group}": 0 for group in ("", *(f"_{name}" for name in SUPER_POPULATIONS)) for count in ("ac", "an")}
            for name, sample in rec.samples.items():
                alleles = sample["GT"]
                assert sample.phased and None not in alleles and len(alleles) == 2
                for suffix in ("", f"_{groups[name]}"):
                    row[f"ac{suffix}"] += sum(alleles)
                    row[f"an{suffix}"] += len(alleles)
            key = (rec.pos, rec.ref, rec.alts[0])
            assert key not in out and len(rec.alts) == 1
            out[key] = row
    return out


def site_counts(panel: Panel, chrom: str = "22") -> dict[Key, dict[str, int]]:
    sites = pl.read_parquet(panel.sites)
    assert sites.schema == PANEL_SITES
    return {(row["pos"], row["ref"], row["alt"]): {name: row[name] for name in row if name[:2] in ("ac", "an")} for row in sites.filter(pl.col("chrom") == chrom).iter_rows(named=True)}


def carried(panel: Panel, chrom: str = "22") -> dict[Key, list[tuple[int, int]]]:
    with pysam.VariantFile(str(panel.contigs[chrom].path)) as file:
        return {(rec.pos, rec.ref, rec.alts[0]): [sample["GT"] for sample in rec.samples.values()] for rec in file}


def build(folder: Path, people: pl.DataFrame, records: list[str], **options: object) -> Panel:
    source = write_source(folder / "source.vcf", people, records)
    return build_panel({"22": source}, people, folder / "panel", name="synthetic", release="1", **options)


# --- building ---------------------------------------------------------------------------------------


def test_each_record_left_out_is_counted_under_its_own_reason(tmp_path: Path) -> None:
    """R1. The control: the same record without its fault is kept, so the fault alone sends it out."""
    people = people_table([1, 2] * 5)
    good = ["0|1", "1|0", "1|1", *["0|0"] * 7]
    faulty = {
        "filter_not_passed": ("A", "C", good, {"verdict": "LOWQUAL"}),
        "symbolic_allele": ("A", "<DEL>", good, {}),
        "no_sequence_allele": ("A", "*", good, {}),
        "alleles_not_shortest": ("CAG", "CAT", good, {}),
        "neither_base_change_nor_indel": ("AC", "GT", good, {}),
        "indel_too_long": ("A", "A" + "C" * 50, good, {}),
        "genotype_missing": ("A", "C", [".|.", *good[1:]], {}),
        "genotype_not_phased": ("A", "C", ["0/1", *good[1:]], {}),
        "one_copy_unexpected": ("A", "C", ["1", *good[1:]], {}),
        "more_than_two_copies": ("A", "C", ["0|1|0", *good[1:]], {}),
        "rarer_allele_too_few": ("A", "C", ["0|1", *["0|0"] * 9], {}),
    }
    records, kept = [], []
    for i, (ref, alt, genotypes, options) in enumerate(faulty.values()):
        records += [record(1000 + 10 * i, ref, alt, genotypes, **options), record(1005 + 10 * i, "A", "C", good)]
        kept.append((1005 + 10 * i, "A", "C"))
    records += [record(5000, "A", "C", good), record(5000, "A", "C", good), record(5001, "A", "C", ["1|1"] * 9 + ["0|1"])]
    kept.append((5000, "A", "C"))
    made = build(tmp_path, people, records)
    expected = {name: 1 for name in faulty} | {"same_position_and_alleles": 1}
    expected["rarer_allele_too_few"] += 1  # the reference allele is the rare one at 5001
    assert made.contigs["22"].dropped == expected
    assert list(site_counts(made)) == kept
    assert made.contigs["22"].records + sum(expected.values()) == len(records)


def test_indels_just_below_the_bound_stay_and_a_shared_right_end_is_cut_off(tmp_path: Path) -> None:
    """R1: short insertions and deletions, shortest alleles; the position does not move."""
    people = people_table([1, 2] * 5)
    good = ["0|1", "1|1", *["0|0"] * 8]
    made = build(tmp_path, people, [record(100, "A" + "C" * 49, "A", good), record(200, "GTT", "GTTT", good), record(300, "ACC", "GCC", good)])
    assert list(site_counts(made)) == [(100, "A" + "C" * 49, "A"), (200, "G", "GT"), (300, "A", "G")]
    assert pl.read_parquet(made.sites)["kind"].to_list() == ["indel", "indel", "snv"]


def test_the_site_table_equals_a_recount_and_a_recount_of_other_genotypes_does_not(tmp_path: Path) -> None:
    """R1's check: counts recomputed from the genotypes, never read from the source's INFO."""
    draw, people = random.Random(3), people_table([1, 2, 2] * 7)
    records = [record(1000 + i, "A", "CGT"[i % 3], dealt(draw, 21, 0.05 + i / 100)) for i in range(80)]
    made = build(tmp_path, people, records)
    assert site_counts(made) == recount(made)
    assert made.contigs["22"].records == len(site_counts(made))
    scrambled = scramble_panel(made, tmp_path / "scrambled", seed=1)
    assert site_counts(made) != recount(scrambled)


def test_the_files_own_counts_are_those_of_its_genotypes(tmp_path: Path) -> None:
    draw, people = random.Random(4), people_table([1, 2] * 5)
    made = build(tmp_path, people, [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)])
    with pysam.VariantFile(str(made.contigs["22"].path)) as file:
        assert set(file.header.info) == {"AC", "AN"}
        for rec in file:
            assert rec.id is None and set(rec.info) == {"AC", "AN"}
            assert (rec.info["AC"][0], rec.info["AN"]) == (sum(sum(sample["GT"]) for sample in rec.samples.values()), 20)


def test_a_record_with_two_alternates_becomes_two_and_the_other_alternate_is_not_this_one(tmp_path: Path) -> None:
    """R1: one record per alternate."""
    people = people_table([1, 2] * 3)
    genotypes = ["1|2", "2|0", "0|1", "2|2", "0|0", "1|1"]
    made = carried(build(tmp_path, people, [record(100, "A", "C,G", genotypes)]))
    for index, alt in enumerate("CG", start=1):
        assert made[(100, "A", alt)] == [tuple(int(int(side) == index) for side in genotype.split("|")) for genotype in genotypes]


def test_genotypes_beside_other_fields_read_as_they_do_alone(tmp_path: Path) -> None:
    """The block reading and the field-by-field one agree."""
    draw, people = random.Random(5), people_table([1, 2] * 5)
    plain = [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(30)]
    beside = ["\t".join([*line.split("\t")[:8], "GT:DP", *(f"{text}:{i}" for i, text in enumerate(line.split("\t")[9:]))]) for line in plain]
    one, other = build(tmp_path / "a", people, plain), build(tmp_path / "b", people, beside)
    assert one.contigs["22"].path.read_bytes() == other.contigs["22"].path.read_bytes()


def test_plain_text_gzip_and_bgzf_give_the_same_panel_and_a_cut_file_none(tmp_path: Path) -> None:
    draw, people = random.Random(6), people_table([1, 2] * 5)
    # Letters that do not compress keep the file above one BGZF block, so the cut falls inside one.
    source = write_source(tmp_path / "source.vcf", people, [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(4000)])
    zipped, blocked = tmp_path / "zipped.vcf.gz", tmp_path / "blocked.vcf.gz"
    zipped.write_bytes(gzip.compress(source.read_bytes()))
    pysam.tabix_compress(str(source), str(blocked))
    made = [
        build_panel({"chr22": path}, people, tmp_path / name, name="n", release="1", threads=threads).contigs["22"]
        for name, path, threads in (("a", source, 1), ("b", zipped, 1), ("c", blocked, 1), ("d", blocked, 3))
    ]
    assert len({contig.sha256 for contig in made}) == 1 and made[0].records > 0
    whole = blocked.read_bytes()
    for name, size in (("inside_a_block", len(whole) - 100), ("without_its_end", len(whole) - 28)):
        blocked.write_bytes(whole[:size])
        with pytest.raises(ValueError, match="cut short"):
            build_panel({"22": blocked}, people, tmp_path / name, name="n", release="1")
        assert not (tmp_path / name).exists()


def test_the_index_finds_exactly_the_records_of_a_region(tmp_path: Path) -> None:
    draw, people = random.Random(7), people_table([1, 2] * 20)
    made = build(tmp_path, people, [record(100 + 997 * i, "A", "C", dealt(draw, 40)) for i in range(3000)])
    keys = list(site_counts(made))
    assert keys == sorted(keys)
    start, end = keys[700][0], keys[1500][0]
    with pysam.VariantFile(str(made.contigs["22"].path)) as file:
        assert [rec.pos for rec in file.fetch("chr22", start - 1, end)] == [pos for pos, _, _ in keys if start <= pos <= end]
        for pos, _, _ in keys:  # one by one, so that a record at the start of an index window is asked for too
            assert [rec.pos for rec in file.fetch("chr22", pos - 1, pos)] == [pos]


REFUSALS = {
    "out_of_order": "not in order", "another_assembly": "another length", "unknown_person": "no known super-population",
    "wrong_width": "9 genotypes for 10 people", "not_a_chromosome": "1 to 22 and X", "folder_in_use": "not empty",
}


@pytest.mark.parametrize("fault", list(REFUSALS))
def test_a_source_that_cannot_be_trusted_is_refused_and_leaves_nothing(fault: str, tmp_path: Path) -> None:
    people = people_table([1, 2] * 5)
    good = ["0|1", "1|1", *["0|0"] * 8]
    records = [record(200, "A", "C", good), record(300, "A", "C", good)]
    if fault == "out_of_order":
        records.reverse()
    if fault == "wrong_width":
        records.append(record(400, "A", "C", good[:-1]))
    source = write_source(tmp_path / "source.vcf", people, records, length=51_304_566 if fault == "another_assembly" else None)
    out = tmp_path / "out" / "panel"
    if fault == "folder_in_use":
        out.mkdir(parents=True)
        (out / "note").write_text("mine")
    known = people.head(9) if fault == "unknown_person" else people
    with pytest.raises((ValueError, FileExistsError), match=REFUSALS[fault]):
        build_panel({"MT" if fault == "not_a_chromosome" else "22": source}, known, out, name="n", release="1")
    left = [path.name for path in out.parent.rglob("*")] if out.parent.exists() else []
    assert left == (["panel", "note"] if fault == "folder_in_use" else [])


@pytest.mark.parametrize("key", ["PS", "PSL", "HP", "PID"])
def test_a_source_phased_only_within_sets_is_refused(key: str, tmp_path: Path) -> None:
    """R1, P3: `|` holds within a set alone, so two sets written as one contig would state an order nobody established.
    A set nobody names (`.`) is the whole contig, by VCF's own rule, and a person who is left out may name one."""
    people = people_table([1, 2] * 3)
    genotypes = ["0|1", "1|0", "1|1", "0|0", "0|1", "0|0"]

    def tagged(sets: list[str]) -> list[str]:
        return [
            record(100 + i, "A", "C", [f"{genotype}:7:{name if person == 0 else '.'}" for person, genotype in enumerate(genotypes)], form=f"GT:DP:{key}")
            for i, name in enumerate(sets)
        ]

    with pytest.raises(ValueError, match=f"phase sets .{key}."):
        build(tmp_path / "sets", people, tagged(["10", "20"]))
    assert not (tmp_path / "sets" / "panel").exists()
    for name, sets, options in (("unnamed", [".", "."], {}), ("elsewhere", ["10", "20"], {"exclude": ["Q00"]})):
        assert build(tmp_path / name, people, tagged(sets), **options).contigs["22"].records == 2


def test_the_file_says_of_its_filter_what_the_source_said(tmp_path: Path) -> None:
    """R1: a record nobody judged is kept, and is not called PASS; a subset and a scramble say the same."""
    draw, people = random.Random(15), people_table([1, 2] * 5)
    verdicts = {100 + i: "PASS" if i % 3 else "." for i in range(12)}
    made = build(tmp_path, people, [record(pos, "A", "C", dealt(draw, 10), verdict=verdict) for pos, verdict in verdicts.items()], min_ac=0)
    cut = subset_panel(made, tmp_path / "cut", exclude=["Q00"])
    for panel in (made, cut, scramble_panel(cut, tmp_path / "scrambled", seed=1)):
        with pysam.VariantFile(str(panel.contigs["22"].path)) as file:
            assert {rec.pos: ".".join(rec.filter) or "." for rec in file} == verdicts
        assert panel_manifest(panel.folder).contigs["22"].filter == {".": 4, "PASS": 8}


def test_the_manifest_says_how_alleles_were_taken_and_counts_indels_that_could_lie_further_left(tmp_path: Path) -> None:
    """R1: no reference is read, so a record is never moved. An indel whose two alleles end alike fits one base further left."""
    people = people_table([1, 2] * 3)
    good = ["0|1", "1|0", *["0|0"] * 4]
    spelled = {(100, "CA", "C"): False, (200, "AA", "A"): True, (300, "A", "ATA"): True, (400, "A", "AT"): False, (500, "A", "C"): False}
    made = build(tmp_path, people, [record(*key, good) for key in spelled])
    manifest = panel_manifest(made.folder)
    assert manifest.contigs["22"].not_leftmost == sum(spelled.values()) and list(site_counts(made)) == list(spelled)
    assert manifest.reference is None and "as the source spells them" in manifest.alleles


# --- X ------------------------------------------------------------------------------------------------


def x_panel(folder: Path, *, doubled: bool = False) -> Panel:
    """Ten people, men at even numbers; one place in PAR1 and thirty outside it, a man's one copy written once, or twice."""
    draw, people = random.Random(8), people_table([1, 2] * 5)
    records = [record(PAR1, "A", "C", ["0|1", "1|0", *["0|0"] * 8], chrom="X")]
    for i in range(30):
        genotypes = dealt(draw, 10)
        genotypes[::2] = [f"{text[0]}|{text[0]}" if doubled else text[0] for text in genotypes[::2]]
        records.append(record(NON_PAR + i, "A", "C", genotypes, chrom="X"))
    source = write_source(folder / "x.vcf", people, records, chrom="X")
    return build_panel({"X": source}, people, folder / "panel", name="n", release="1", min_ac=1)


def test_a_mans_one_copy_of_x_is_written_twice_and_counted_once(tmp_path: Path) -> None:
    """R1 on X: five men and five women have 15 copies outside the PAR and 20 inside it."""
    once, twice = x_panel(tmp_path / "once"), x_panel(tmp_path / "twice", doubled=True)
    assert once.contigs["X"].sha256 == twice.contigs["X"].sha256
    counts, inside = site_counts(once, "X"), (PAR1, "A", "C")
    assert counts[inside]["an"] == 20 and {row["an"] for key, row in counts.items() if key != inside} == {15}
    # By hand: outside the PAR each man (even places) gives one side, and both his sides are the same.
    expected = {}
    for key, pairs in carried(once, "X").items():
        assert key == inside or all(pair[0] == pair[1] for pair in pairs[::2])
        expected[key] = sum(sum(pair) if key == inside or i % 2 else pair[0] for i, pair in enumerate(pairs))
    assert {key: row["ac"] for key, row in counts.items()} == expected
    assert all(sum(row[f"{count}_{group}"] for group in SUPER_POPULATIONS) == row[count] for row in counts.values() for count in ("ac", "an"))


def test_on_x_a_man_with_two_alleles_and_a_woman_with_one_are_left_out(tmp_path: Path) -> None:
    people = people_table([1, 2] * 3)
    good = ["1", "0|1", "0", "1|0", "0", "0|0"]
    records = [
        record(NON_PAR, "A", "C", good, chrom="X"),
        record(NON_PAR + 1, "A", "C", ["0|1", *good[1:]], chrom="X"),
        record(NON_PAR + 2, "A", "C", [good[0], "1", *good[2:]], chrom="X"),
    ]
    source = write_source(tmp_path / "x.vcf", people, records, chrom="X")
    made = build_panel({"X": source}, people, tmp_path / "panel", name="n", release="1")
    assert made.contigs["X"].records == 1
    assert made.contigs["X"].dropped == {"two_alleles_on_one_copy": 1, "one_copy_unexpected": 1}
    # Counted under the woman's reason, and the man is in the way as well.
    both = write_source(tmp_path / "both.vcf", people, [records[0], record(NON_PAR + 1, "A", "C", ["0|1", "1", *good[2:]], chrom="X")], chrom="X")
    whole = build_panel({"X": both}, people, tmp_path / "whole", name="n", release="1", min_ac=0)
    assert whole.contigs["X"].dropped == {"one_copy_unexpected": 1}
    assert panel_manifest(subset_panel(whole, tmp_path / "man", exclude=["Q01"]).folder).contigs["X"].lost == 0
    with pytest.raises(ValueError, match="1 records"):
        subset_panel(whole, tmp_path / "neither", exclude=["Q00", "Q01"])
    with pytest.raises(ValueError, match="no stated sex"):
        build_panel({"X": source}, people.with_columns(pl.lit(None, dtype=pl.UInt8).alias("sex")), tmp_path / "other", name="n", release="1")


# --- people -------------------------------------------------------------------------------------------


def two_tables(folder: Path, population: list[str], pedigree: list[str]) -> tuple[Path, Path]:
    one, other = folder / "population.txt", folder / "pedigree.txt"
    one.write_text("\n".join(["FamilyID SampleID FatherID MotherID Sex Population Superpopulation", *population]) + "\n")
    other.write_text("\n".join(["sampleID fatherID motherID sex", *pedigree]) + "\n")
    return one, other


def test_a_parent_either_table_names_counts_and_the_disagreements_are_counted(tmp_path: Path) -> None:
    """R2: relatives by either table."""
    files = two_tables(
        tmp_path,
        ["F1 A 0 0 1 GBR EUR", "F2 B A 0 2 GBR EUR", "F3 C 0 0 1 GBR EUR", "F4 D 0 0 2 GBR EUR", "F5 E C 0 1 GBR EUR", "F6 G 0 0 2 GBR EUR"],
        ["A 0 0 1", "B 0 0 2", "C 0 0 1", "D 0 B 1", "E G 0 1", "G 0 0 2"],
    )
    people = read_people(*files)
    assert people.schema == PANEL_PEOPLE
    assert people_disagreements(*files) == {
        "in_one_file_only": 0, "father_differs": 1, "father_in_one_file_only": 1, "mother_differs": 0, "mother_in_one_file_only": 1, "sex_differs": 1,
        "sex_in_one_file_only": 0,
    }
    assert relatives_of(people, ["A"]) == {"A", "B", "D"}  # B's father in one table, D's mother in the other
    assert relatives_of(people, ["C"]) == relatives_of(people, ["G"]) == {"C", "E", "G"}  # each named as E's father
    assert dict(people.select("sample", "sex").iter_rows())["D"] == 1


def test_a_father_only_one_table_names_and_neither_lists_still_joins_his_children(tmp_path: Path) -> None:
    files = two_tables(
        tmp_path, ["F1 A X 0 1 GBR EUR", "F2 B 0 0 2 GBR EUR", "F3 C 0 0 1 GBR EUR"], ["A Y 0 1", "B 0 0 2", "C Y 0 1"],
    )
    people = read_people(*files)
    assert people["sample"].to_list()[:3] == ["A", "B", "C"]
    for person in ("X", "Y", "A"):
        assert relatives_of(people, [person]) >= {"A", "C"} and "B" not in relatives_of(people, [person])


def test_relatives_are_found_over_any_number_of_steps_and_through_absent_parents() -> None:
    """R2: parents, children, siblings and family ids; the person is among their own relatives, a stranger is not."""
    people = people_table([1] * 8, {1: (0, None), 2: (1, None)}).with_columns(
        pl.when(pl.col("sample").is_in(["Q03", "Q04"])).then(pl.lit("not in the table")).otherwise("father").alias("father"),
        pl.when(pl.col("sample").is_in(["Q04", "Q05"])).then(pl.lit("one family")).otherwise("family").alias("family"),
    )
    assert relatives_of(people, ["Q00"]) == relatives_of(people, ["Q02"]) == {"Q00", "Q01", "Q02"}
    assert relatives_of(people, ["Q03"]) == {"Q03", "Q04", "Q05"}
    assert relatives_of(people, ["Q06"]) == {"Q06"}
    assert relatives_of(people, []) == frozenset()
    with pytest.raises(ValueError, match="not in the pedigree"):
        relatives_of(people, ["Q00", "nobody"])


def test_a_family_named_like_a_person_joins_nobody_to_that_person() -> None:
    people = people_table([1, 1]).with_columns(family=pl.Series(["own", "Q00"]))
    assert relatives_of(people, ["Q00"]) == {"Q00"}


# --- subsets -----------------------------------------------------------------------------------------


def test_a_built_panel_holds_nobody_related_to_those_left_out(tmp_path: Path) -> None:
    draw, people = random.Random(9), people_table([1, 2] * 5, {9: (0, 1)})
    records = [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)]
    made = build(tmp_path, people, records, exclude=["Q09"])
    assert made.excluded == ("Q00", "Q01", "Q09")
    assert pl.read_parquet(made.people)["sample"].to_list() == [f"Q{i:02d}" for i in range(2, 9)]
    assert site_counts(made) == recount(made)


def test_a_subset_equals_a_panel_built_without_those_people(tmp_path: Path) -> None:
    """R2: which places qualify is decided again, and every count is made again."""
    draw, people = random.Random(10), people_table([1, 2] * 10, {19: (0, 1)})
    records = [record(100 + i, "A", "C", dealt(draw, 20, 0.08)) for i in range(200)]
    whole = build(tmp_path / "whole", people, records)
    direct = build(tmp_path / "direct", people, records, exclude=["Q19"])
    cut = subset_panel(whole, tmp_path / "cut", exclude=["Q19"], threads=2)
    assert cut.contigs["22"].sha256 == direct.contigs["22"].sha256
    assert pl.read_parquet(cut.sites).equals(pl.read_parquet(direct.sites)) and cut.excluded == direct.excluded
    assert 0 < cut.contigs["22"].records < whole.contigs["22"].records
    assert cut.contigs["22"].dropped == {"rarer_allele_too_few": whole.contigs["22"].records - cut.contigs["22"].records}


def test_a_subset_keeps_exactly_the_people_asked_for(tmp_path: Path) -> None:
    source, haplotypes = make_panel(tmp_path / "panel")
    names = list(haplotypes)
    with_relatives = subset_panel(source, tmp_path / "a", exclude=[names[-1]])
    alone = subset_panel(source, tmp_path / "b", exclude=[names[-1]], relatives=False)
    kept = subset_panel(source, tmp_path / "c", keep=reversed(names[:20]))
    assert set(with_relatives.excluded) == {names[0], names[1], names[-1]} and alone.excluded == (names[-1],)
    assert pl.read_parquet(kept.people)["sample"].to_list() == names[:20]
    assert set(kept.excluded) == set(names[20:])
    again = subset_panel(kept, tmp_path / "d", exclude=[names[5]])
    assert set(again.excluded) == {names[5], *names[20:]}
    for made in (with_relatives, alone, kept, again):
        assert site_counts(made) == recount(made)


def test_everybody_left_in_keeps_their_own_genotypes(tmp_path: Path) -> None:
    """Against the source's own text: a file that mixed people up would still agree with its site table."""
    draw, people = random.Random(14), people_table([1, 2] * 5)
    for chrom, start in (("22", 100), ("X", NON_PAR)):
        given = {}
        for i in range(40):
            genotypes = dealt(draw, 10)
            if chrom == "X":
                genotypes[::2] = [text[0] for text in genotypes[::2]]
            given[(start + i, "A", "C")] = genotypes
        source = write_source(tmp_path / f"{chrom}.vcf", people, [record(*key, genotypes, chrom=chrom) for key, genotypes in given.items()], chrom=chrom)
        made = build_panel({chrom: source}, people, tmp_path / chrom, name="n", release="1", exclude=["Q00", "Q01"], min_ac=0)  # a man and a woman: the rest have the same pattern of widths
        stay = range(2, 10)
        assert pl.read_parquet(made.people)["sample"].to_list() == [f"Q{i:02d}" for i in stay]
        assert carried(made, chrom) == {key: [(int(genotypes[i][0]), int(genotypes[i][-1])) for i in stay] for key, genotypes in given.items()}


def test_a_subset_that_names_nobody_or_a_stranger_is_refused(tmp_path: Path) -> None:
    source, haplotypes = make_panel(tmp_path / "panel")
    assert pedigree_of(source).equals(pl.read_parquet(source.people))
    for options in ({}, {"exclude": ["P000"], "keep": ["P001"]}, {"exclude": ["stranger"]}, {"exclude": []}, {"keep": list(haplotypes)}, {"keep": []}):
        with pytest.raises(ValueError):
            subset_panel(source, tmp_path / "out", **options)
    assert not (tmp_path / "out").exists()


def test_someone_held_out_who_is_only_named_as_a_parent_takes_the_children_along(tmp_path: Path) -> None:
    """R2, C2: the panel does not hold Q00 or `elsewhere`, but it holds their children."""
    draw, people = random.Random(16), people_table([1, 2] * 5, {6: (0, None), 7: (0, None)})
    people = people.with_columns(pl.when(pl.col("sample").is_in(["Q02", "Q03"])).then(pl.lit("elsewhere")).otherwise("mother").alias("mother"))
    made = build(tmp_path, people, [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)])
    without = subset_panel(made, tmp_path / "without", exclude=["Q00"], relatives=False)
    assert "Q00" not in pl.read_parquet(without.people)["sample"].to_list() and pedigree_of(without).equals(people)
    for name, source, person, gone in (("a", without, "Q00", {"Q00", "Q06", "Q07"}), ("b", made, "elsewhere", {"Q02", "Q03"})):
        cut = subset_panel(source, tmp_path / name, exclude=[person])
        assert set(cut.excluded) == gone and not gone & set(pl.read_parquet(cut.people)["sample"])
    with pytest.raises(ValueError, match="not in the panel's pedigree"):
        subset_panel(made, tmp_path / "c", exclude=["nobody"])


def test_families_join_people_through_someone_the_panel_does_not_hold(tmp_path: Path) -> None:
    """R2: what halves are drawn by. Q01's parent and child are held, Q01 is not: a table of those held alone parts them."""
    draw, people = random.Random(17), people_table([1, 2] * 5, {1: (0, None), 2: (1, None), 3: (8, None)})
    made = build(tmp_path, people, [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)])
    without = subset_panel(made, tmp_path / "without", exclude=["Q01"], relatives=False)
    held = pl.read_parquet(without.people)
    groups = families(pedigree_of(without), held["sample"])
    assert groups["sample"].to_list() == held["sample"].to_list()
    by_name = dict(groups.iter_rows())
    assert by_name["Q00"] == by_name["Q02"] and by_name["Q03"] == by_name["Q08"]
    assert len(set(by_name.values())) == held.height - 2
    apart = dict(families(held, held["sample"]).iter_rows())
    assert apart["Q00"] != apart["Q02"]
    assert families(people.reverse()).equals(families(people))
    with pytest.raises(ValueError, match="not in the pedigree"):
        families(people, ["nobody"])


def test_a_subset_that_would_need_a_record_the_build_left_out_is_refused_or_says_so(tmp_path: Path) -> None:
    """R2: 200 and 300 were left out over Q00's genotype alone, 400 over Q00's and Q02's, 500 over everybody's."""
    people = people_table([1, 2] * 5)
    good = ["0|1", "1|0", "1|1", *["0|1"] * 7]
    records = [
        record(100, "A", "C", good), record(200, "A", "C", [".|.", *good[1:]]), record(300, "A", "C", ["0/1", *good[1:]]),
        record(400, "A", "C", ["0/1", "1|0", ".|.", *good[3:]]), record(500, "A", "C", [".|."] * 10),
    ]
    made = build(tmp_path, people, records)
    lost = lambda panel: panel_manifest(panel.folder).contigs["22"].lost  # noqa: E731
    assert lost(made) == 0
    for i, person in enumerate(("Q01", "Q02")):  # without Q02, Q00 still stands in the way at 400
        assert lost(subset_panel(made, tmp_path / f"other{i}", exclude=[person])) == 0
    with pytest.raises(ValueError, match="2 records"):
        subset_panel(made, tmp_path / "refused", exclude=["Q00"])
    assert not (tmp_path / "refused").exists()
    first = subset_panel(made, tmp_path / "first", exclude=["Q00"], allow_lost=True)
    assert lost(first) == 2
    assert lost(subset_panel(first, tmp_path / "again", exclude=["Q01"])) == 2  # nothing new is lost
    with pytest.raises(ValueError, match="1 records"):
        subset_panel(first, tmp_path / "more", exclude=["Q02"])
    # What a build from the source itself holds beyond the subset is exactly what was said to be lost.
    direct = build(tmp_path / "direct", people, records, exclude=["Q00"])
    assert len(site_counts(direct).keys() - site_counts(first).keys()) == lost(first)


def test_a_record_left_out_over_many_people_is_lost_only_to_a_subset_without_that_many(tmp_path: Path) -> None:
    people = people_table([1, 2] * 100)
    records = [record(100, "A", "C", ["0|1"] * 200), record(200, "A", "C", [".|."] * 150 + ["0|1"] * 50)]
    made = build(tmp_path, people, records)
    names = people["sample"].to_list()
    assert panel_manifest(subset_panel(made, tmp_path / "fits", keep=names[100:]).folder).contigs["22"].lost == 0
    with pytest.raises(ValueError, match="1 records"):
        subset_panel(made, tmp_path / "refused", keep=names[150:])


@pytest.mark.parametrize("way", ["subset", "scramble"])
def test_only_the_contigs_asked_for_are_written_and_they_are_the_same(way: str, tmp_path: Path) -> None:
    draw, people = random.Random(18), people_table([1, 2] * 5)
    sources = {
        chrom: write_source(tmp_path / f"{chrom}.vcf", people, [record(1000 + i, "A", "C", dealt(draw, 10), chrom=chrom) for i in range(20)], chrom=chrom)
        for chrom in ("21", "22")
    }
    made = build_panel(sources, people, tmp_path / "panel", name="n", release="1")

    def make(name: str, **options: object) -> Panel:
        if way == "subset":
            return subset_panel(made, tmp_path / name, exclude=["Q00"], **options)
        return scramble_panel(made, tmp_path / name, seed=1, **options)

    whole, one = make("whole"), make("one", contigs=["chr22"])
    assert list(whole.contigs) == ["21", "22"] and list(one.contigs) == ["22"]
    assert one.contigs["22"].sha256 == whole.contigs["22"].sha256
    assert pl.read_parquet(one.sites).equals(pl.read_parquet(whole.sites).filter(pl.col("chrom") == "22"))
    for wrong in (["20"], []):
        with pytest.raises(ValueError, match="contigs"):
            make("wrong", contigs=wrong)


# --- the control ---------------------------------------------------------------------------------------


def neighbours_alike(panel: Panel) -> float:
    """Mean squared correlation of the haplotypes' alleles between each place and the next at another position."""
    rows = [(key[0], [side for pair in genotypes for side in pair]) for key, genotypes in carried(panel).items()]
    found = []
    for (pos, one), (following, other) in zip(rows, rows[1:]):
        if pos != following:
            n, a, b = len(one), sum(one), sum(other)
            both = sum(x * y for x, y in zip(one, other, strict=True))
            found.append((n * both - a * b) ** 2 / (a * (n - a) * b * (n - b)))
    return sum(found) / len(found)


def test_a_scrambled_panel_keeps_every_count_and_loses_what_travels_together(tmp_path: Path) -> None:
    """TP2's control panel. In the panel it is made from, neighbours do travel together."""
    built, _ = make_panel(tmp_path / "panel", people=60)
    source = subset_panel(built, tmp_path / "source", exclude=["P005"])
    made = scramble_panel(source, tmp_path / "scrambled", seed=1)
    before, after = site_counts(source), site_counts(made)
    assert [(key, row["ac"], row["an"]) for key, row in before.items()] == [(key, row["ac"], row["an"]) for key, row in after.items()]
    assert after == recount(made) and made.contigs["22"].dropped == {}
    copies = 2 * 59
    assert neighbours_alike(source) > 10 / copies and neighbours_alike(made) < 3 / copies
    held = carried(made)
    for (pos, ref, alt), genotypes in held.items():
        for (other_pos, _, other), others in held.items():
            if other_pos == pos and other != alt:
                assert not any(x and y for one, two in zip(genotypes, others, strict=True) for x, y in zip(one, two, strict=True))


def test_the_same_seed_scrambles_alike_and_another_does_not(tmp_path: Path) -> None:
    source, _ = make_panel(tmp_path / "panel")
    one, same, other = (scramble_panel(source, tmp_path / name, seed=seed, threads=threads).contigs["22"].sha256 for name, seed, threads in (("a", 1, 1), ("b", 1, 2), ("c", 2, 1)))
    assert one == same != other


def test_scrambling_x_leaves_a_man_one_copy(tmp_path: Path) -> None:
    source = x_panel(tmp_path)
    made = scramble_panel(source, tmp_path / "scrambled", seed=3)
    before, after = site_counts(source, "X"), site_counts(made, "X")
    assert {key: (row["ac"], row["an"]) for key, row in before.items()} == {key: (row["ac"], row["an"]) for key, row in after.items()}
    genotypes = carried(made, "X")
    assert genotypes != carried(source, "X")
    assert all(pair[0] == pair[1] for key, pairs in genotypes.items() if key[0] >= NON_PAR for pair in pairs[::2])


# --- reopening -----------------------------------------------------------------------------------------


def test_a_panel_reopens_where_it_was_moved_and_a_changed_file_is_refused(tmp_path: Path) -> None:
    draw, people = random.Random(11), people_table([1, 2] * 5)
    made = build(tmp_path, people, [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)])
    assert open_panel(made.folder) == made
    moved = tmp_path / "moved"
    made.folder.rename(moved)
    assert open_panel(moved).digest == made.digest and open_panel(moved).contigs["22"].path.parent == moved
    assert {path.name for path in moved.iterdir()} >= {"pedigree.parquet", "withheld.parquet"}
    for path in sorted(moved.iterdir()):
        content = path.read_bytes()
        path.write_bytes(content.replace(b'"release": "1"', b'"release": "2"') if path.suffix == ".json" else content[:-1] + bytes([content[-1] ^ 1]))
        assert path.read_bytes() != content
        with pytest.raises(ValueError):
            open_panel(moved)
        path.unlink()
        with pytest.raises(FileNotFoundError):
            open_panel(moved)
        path.write_bytes(content)
    assert open_panel(moved).digest == made.digest


def test_a_subset_applies_the_rule_its_panel_was_built_with(tmp_path: Path) -> None:
    """The rule outlives a scramble, which itself drops nothing."""
    draw, people = random.Random(12), people_table([1, 2] * 10)
    made = build(tmp_path, people, [record(100 + i, "A", "C", dealt(draw, 20, 0.2)) for i in range(100)], min_ac=8)
    scrambled = scramble_panel(made, tmp_path / "scrambled", seed=1)
    for name, source in (("a", made), ("b", scrambled)):
        cut = subset_panel(source, tmp_path / name, exclude=["Q00"])
        rarer = pl.read_parquet(cut.sites).select(pl.min_horizontal("ac", pl.col("an") - pl.col("ac"))).to_series()
        assert rarer.min() == 8 and cut.contigs["22"].dropped.keys() == {"rarer_allele_too_few"}


def test_a_panel_whose_file_changed_is_not_cut(tmp_path: Path) -> None:
    source, _ = make_panel(tmp_path / "panel")
    source.contigs["22"].path.write_bytes(source.contigs["22"].path.read_bytes() + b"\0")
    with pytest.raises(ValueError, match="not the one it was built with"):
        subset_panel(source, tmp_path / "cut", exclude=["P000"])


def as_layout_1(panel: Panel, folder: Path) -> Path:
    """The panel as the first version wrote it: PASS in every record, no pedigree, no list of what was withheld."""
    folder.mkdir()
    plain = folder / "chr22.vcf"
    plain.write_text(gzip.decompress(panel.contigs["22"].path.read_bytes()).decode().replace("\t.\t.\tAC=", "\t.\tPASS\tAC="))
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    for name in ("sites.parquet", "people.parquet"):
        (folder / name).write_bytes((panel.folder / name).read_bytes())
    now = json.loads((panel.folder / PANEL_FILE).read_text())
    old = {name: now[name] for name in ("name", "release", "assembly_label", "min_ac", "excluded", "made")} | {
        "layout": 1,
        "contigs": {chrom: {name: one[name] for name in ("contig_name", "records", "dropped")} for chrom, one in now["contigs"].items()},
        "files": {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(folder.iterdir())},
    }
    old["digest"] = hashlib.sha256(json.dumps(old, sort_keys=True).encode()).hexdigest()
    (folder / PANEL_FILE).write_text(json.dumps(old))
    return folder


def test_a_panel_of_the_first_layout_is_upgraded_without_a_rebuild(tmp_path: Path) -> None:
    draw, people = random.Random(19), people_table([1, 2] * 5, {9: (0, None)})
    records = [record(100 + i, "A", "C", dealt(draw, 10), verdict=".") for i in range(20)]
    made = build(tmp_path, people, records, exclude=["Q01"], min_ac=0)
    old, source = as_layout_1(made, tmp_path / "old"), tmp_path / "source.vcf"
    before = {path.name: path.read_bytes() for path in old.iterdir()}
    with pytest.raises(ValueError, match="upgrade"):
        open_panel(old)
    new = upgrade_panel(old, tmp_path / "new", {"22": source}, people)
    assert open_panel(new.folder) == new and {path.name: path.read_bytes() for path in old.iterdir()} == before
    assert new.contigs["22"].path.read_bytes() == before["chr22.vcf.gz"]
    assert carried(new) == carried(made) and site_counts(new) == site_counts(made)
    assert panel_manifest(new.folder).contigs["22"].filter == {"not_recorded": 20}
    assert set(subset_panel(new, tmp_path / "cut", exclude=["Q00"]).excluded) == {"Q00", "Q01", "Q09"}
    tagged = write_source(tmp_path / "tagged.vcf", people, records)
    tagged.write_text(tagged.read_text().replace("#CHROM", '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n#CHROM', 1))
    with pytest.raises(ValueError, match="phase sets"):
        upgrade_panel(old, tmp_path / "x", {"22": tagged}, people)
    with pytest.raises(ValueError, match="people table"):
        upgrade_panel(old, tmp_path / "x", {"22": source}, people.with_columns(pl.lit("F").alias("family")))
    (old / "sites.parquet").write_bytes(before["sites.parquet"][:-1])
    with pytest.raises(ValueError, match="not the file"):
        upgrade_panel(old, tmp_path / "x", {"22": source}, people)
    assert not (tmp_path / "x").exists()


def test_a_panel_of_the_first_layout_that_left_records_out_over_a_person_is_built_again(tmp_path: Path) -> None:
    draw, people = random.Random(20), people_table([1, 2] * 5)
    records = [record(100 + i, "A", "C", dealt(draw, 10)) for i in range(20)] + [record(500, "A", "C", [".|.", *["0|1"] * 9])]
    old = as_layout_1(build(tmp_path, people, records), tmp_path / "old")
    with pytest.raises(ValueError, match="build it again"):
        upgrade_panel(old, tmp_path / "new", {"22": tmp_path / "source.vcf"}, people)


# --- fetching ------------------------------------------------------------------------------------------


@contextmanager
def publisher(files: dict[str, bytes], *, ranges: bool = True, stop_after: int | None = None) -> Iterator[tuple[str, list[tuple[str, str | None]]]]:
    """A server on this machine. `stop_after`: the first answer for each file ends after that many bytes."""
    asked: list[tuple[str, str | None]] = []

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            name, wanted = self.path.lstrip("/"), self.headers.get("Range")
            first = name not in [one for one, _ in asked]
            asked.append((name, wanted))
            if name not in files:
                self.send_error(404)
                return
            start = int(wanted.removeprefix("bytes=").rstrip("-")) if wanted and ranges else 0
            body = files[name][start:]
            if wanted and ranges and not body:
                self.send_error(416)
                return
            self.send_response(206 if wanted and ranges else 200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body[:stop_after] if stop_after is not None and first else body)

        def log_message(self, *_: object) -> None:
            pass

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}", asked
    finally:
        server.shutdown()
        server.server_close()
        thread.join()


def publishers_files() -> tuple[dict[str, bytes], str, str]:
    """Made-up content under names of the publisher's form; its list, and the list's sha256."""
    draw = random.Random(13)
    files = {}
    for chrom, version in (("2", ""), ("22", ""), ("X", ".v2")):
        for suffix in ("", ".tbi"):
            files[f"panel.chr{chrom}.filtered{version}.vcf.gz{suffix}"] = draw.randbytes(5000)
    listing = "".join(f"{name} {hashlib.md5(content).hexdigest()}\n" for name, content in files.items()).encode()
    files[MANIFEST] = listing
    return files, hashlib.sha256(listing).hexdigest(), "panel.chr22.filtered.vcf.gz"


@pytest.mark.parametrize("ranges", [True, False])
def test_an_interrupted_fetch_goes_on_and_the_file_is_the_publishers(ranges: bool, tmp_path: Path) -> None:
    files, listed, name = publishers_files()
    (tmp_path / f"{name}.part").write_bytes(files[name][:1234])
    with publisher(files, ranges=ranges, stop_after=700) as (url, asked):
        path = fetch_contig("chr22", tmp_path, base_url=url, manifest_sha256=listed)
        assert [wanted for one, wanted in asked if one == name][0] == "bytes=1234-"
        assert {one for one, _ in asked} == {MANIFEST, name, f"{name}.tbi"}
        before = len(asked)
        assert fetch_contig("22", tmp_path, base_url=url, manifest_sha256=listed) == path and len(asked) == before
        assert fetch_contig("X", tmp_path, base_url=url, manifest_sha256=listed).name == "panel.chrX.filtered.v2.vcf.gz"
    assert path.read_bytes() == files[name] and Path(f"{path}.tbi").read_bytes() == files[f"{name}.tbi"]
    assert not list(tmp_path.glob("*.part"))


def test_a_file_that_is_not_the_publishers_is_never_handed_over(tmp_path: Path) -> None:
    files, listed, name = publishers_files()
    changed = files | {name: files[name][:-1] + b"!"}
    with publisher(changed) as (url, _):
        with pytest.raises(ValueError, match="does not have the md5"):
            fetch_contig("22", tmp_path / "a", base_url=url, manifest_sha256=listed)
        assert [path.name for path in (tmp_path / "a").iterdir()] == [MANIFEST]
        with pytest.raises(ValueError, match="does not have the sha256"):
            fetch_contig("22", tmp_path / "b", base_url=url)  # the real list's digest
    with publisher(files) as (url, _):
        fetch_contig("22", tmp_path / "a", base_url=url, manifest_sha256=listed)
        (tmp_path / "a" / name).write_bytes(b"changed since")
        with pytest.raises(ValueError, match="move it away"):
            fetch_contig("22", tmp_path / "a", base_url=url, manifest_sha256=listed)


def test_a_part_that_is_already_whole_is_taken_and_a_silent_server_is_given_up_on(tmp_path: Path) -> None:
    files, listed, name = publishers_files()
    (tmp_path / f"{name}.part").write_bytes(files[name])
    with publisher(files) as (url, _):
        assert fetch_contig("22", tmp_path, base_url=url, manifest_sha256=listed).read_bytes() == files[name]
    with pytest.raises(ConnectionError):
        fetch_contig("22", tmp_path / "other", base_url=url, manifest_sha256=listed)
    assert panel_module.PANEL_URL.startswith("https://")
