"""The N-way reading (RM323): synthetic multi-facet sets on a small refget store.

Every facet is written as a one-sample VCF over the same sequence, REF read and VRS ids minted. The
expected states come from the genotypes and blocks the fixture writes. The agreement test runs
`concordance` on every pair of a set and compares its per-allele classes with the two facets' N-way rows;
its control meets alleles by spelling, as `consensus` does, and must fail there.
"""

import itertools
import math
import random
import sys
from pathlib import Path

import polars as pl
import pytest
from test_spill_streams import fallback_nodes

from just_vcf import ReferenceStore, clear_cache, load, mint_vrs_ids, normalize, resolve_ref
from just_vcf.concordance import concordance
from just_vcf.consensus import _consensus, consensus
from just_vcf.evidence import BlockGrade
from just_vcf.loading import Loaded
from just_vcf.readings import (
    READING_FACETS,
    READING_PAIRS,
    READING_PATTERNS,
    READINGS,
    SUMMARY_BY,
    ReadingState,
    _pattern_plan,
    _read_all,
    reading_groups,
    readings,
    summarize_readings,
)

RNG = random.Random(323)
REPEAT_AT = 501
"""1-based start of a `CACACACACA` run on contig 1, where one deletion can be written at several positions."""


def _contig_one() -> str:
    def rnd(n: int) -> str:
        return "".join(RNG.choice("ACGT") for _ in range(n))

    head = rnd(REPEAT_AT - 1)
    return head[:-1] + "G" + "CACACACACA" + "T" + rnd(1488)


SEQ = {"1": _contig_one(), "2": "".join(RNG.choice("ACGT") for _ in range(600))}


def base(chrom: str, pos: int, length: int = 1) -> str:
    return SEQ[chrom][pos - 1 : pos - 1 + length]


def other(b: str, skip: str = "") -> str:
    return next(x for x in "ACGT" if x != b and x not in skip)


Record = tuple[str, int, str, str, str, str, dict[str, str]]
"""`(chrom, pos, ref, alt, gt, filter, extra FORMAT fields)`; INFO `END` goes in extra as `END`."""


def write_vcf(path: Path, records: list[Record]) -> Path:
    keys = sorted({key for *_, extra in records for key in extra if key != "END"})
    meta = ["##fileformat=VCFv4.3", f"##test_facet={path.stem}", *(f"##contig=<ID={c},length={len(s)}>" for c, s in SEQ.items())]
    meta += [
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
    ]
    body = []
    for chrom, pos, ref, alt, gt, filt, extra in sorted(records, key=lambda r: (r[0], r[1])):
        info = f"END={extra['END']}" if "END" in extra else "."
        values = [gt, *(extra.get(key, ".") for key in keys)]
        body.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\t{':'.join(['GT', *keys])}\t{':'.join(values)}")
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
    path.write_text("\n".join([*meta, header, *body]) + "\n")
    return path


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in SEQ.items()))
    s = ReferenceStore.open(tmp_path / "store")
    s.add_fasta(fasta)
    return s


def facet(tmp_path: Path, name: str, records: list[Record], store: ReferenceStore, *, mint: bool = True, **columns: object) -> Loaded:
    """A facet with REF read (and VRS ids minted), labelled GRCh38, any other `facets` column as given."""
    loaded = resolve_ref(load(write_vcf(tmp_path / f"{name}.vcf", records)), store)
    loaded = mint_vrs_ids(loaded, store) if mint else loaded
    schema = loaded.facets.collect_schema()
    values = {"assembly_label": "GRCh38", **columns}
    return Loaded(
        facets=loaded.facets.with_columns(*[pl.lit(value, dtype=schema[key]).alias(key) for key, value in values.items()]),
        calls=loaded.calls,
        blocks=loaded.blocks,
        links=loaded.links,
    )


def snv(chrom: str, pos: int, gt: str, filt: str = "PASS", alt: str | None = None, **extra: str) -> Record:
    ref = base(chrom, pos)
    return (chrom, pos, ref, alt or other(ref), gt, filt, extra)


def block(start: int, end: int, gt: str = "0/0", **extra: str) -> Record:
    return ("1", start, base("1", start), "<*>", gt, ".", {"END": str(end), **extra})


def deletion(pos: int, length: int, gt: str = "0/1") -> Record:
    ref = base("1", pos, length + 1)
    return ("1", pos, ref, ref[0], gt, "PASS", {})


def fid(loaded: Loaded) -> str:
    return loaded.facets.collect()["facet_id"][0]


LEFT, RIGHT = REPEAT_AT - 1, REPEAT_AT + 7
"""One CA unit deleted from the repeat, written left-aligned and at the repeat's right end."""
COMPLEX_AT = 1200
WGS = {"absence_means": "weak_reference", "variant_classes": [{"variant_class": "snv", "alleles": 1}, {"variant_class": "indel", "alleles": 1}]}


def grid(tmp_path: Path, store: ReferenceStore, *, mint: bool = True) -> dict[str, Loaded]:
    """Four facets whose readings cover every state and kind:

    - `a`, a whole-genome VCF (silence reads as reference for SNVs and indels);
    - `b`, a VCF whose silence says nothing, spelling the repeat deletion at its right end and writing one
      haplotype caller's complex row;
    - `c`, a gVCF with `ref` and `no_call` blocks, one of GQ 0, and a deletion that covers `a`'s SNV;
    - `d`, an SNV-only facet whose row at an insertion's anchor says nothing of it.
    """
    seq_complex = base("1", COMPLEX_AT, 3)
    y = other(seq_complex[0])
    z = other(seq_complex[0], skip=y)
    a = [
        snv("1", 100, "0/1"),  # b carries, c ref block, d carries
        snv("1", 200, "1/1"),  # b 0/1: copies differ; c carries 1/1
        snv("1", 300, "0/1", filt="LowQual"),  # filtered here
        deletion(LEFT, 2),  # b spells it at the right end; one allele by VRS id
        snv("1", 400, "0/1"),  # b ./.: stated, no-call
        snv("1", 450, "0/1"),  # b states another ALT there: other
        snv("1", 600, "0/1"),  # b 0/0 row with no ALT: site, reference
        snv("1", 700, "0/1"),  # c no-call block
        snv("1", 802, "0/1"),  # inside c's deletion at 800: covered
        snv("1", 980, "0/1"),  # c ref block of GQ 0
        ("1", 1100, base("1", 1100), base("1", 1100) + "GT", "0/1", "PASS", {}),  # d's 0/0 row at the anchor: class_not_carried
        snv("1", COMPLEX_AT, "0/1", alt=y),  # b's complex row holds another allele over its span: unreadable
        snv("2", 50, "0/1"),  # b, d: unknown
        snv("2", 120, "1/."),  # b 0/0: concordance's mismatch, from a partial call
        snv("2", 180, "1"),  # b 1/1: a haploid call against the homozygote, concordance's match (F22)
    ]
    b = [
        snv("1", 100, "0/1"),
        snv("1", 200, "0/1"),
        snv("1", 300, "0/1"),
        deletion(RIGHT, 2),
        snv("1", 400, "./."),
        snv("1", 450, "0/1", alt=other(base("1", 450), skip=other(base("1", 450)))),
        ("1", 600, base("1", 600), ".", "0/0", "PASS", {}),
        ("1", COMPLEX_AT, seq_complex, f"{y}{seq_complex[1:]},{z}", "0/2", "PASS", {}),
        snv("1", 900, "0/1"),  # a: absence reads reference; c: ref block; d: nothing
        ("2", 120, base("2", 120), ".", "0/0", "PASS", {}),
        snv("2", 180, "1/1"),
    ]
    c = [
        block(90, 120, GQ="40"),
        snv("1", 200, "1/1"),
        block(290, 310, GQ="40"),
        block(480, 520, GQ="50"),  # both spellings of the repeat deletion, every base
        block(690, 710, "./."),
        deletion(800, 4),  # 800..804: covers a's SNV at 802
        block(880, 920, GQ="30"),
        block(970, 990, GQ="0"),
        block(1090, 1110, GQ="20"),
        block(1190, 1210, GQ="20"),
    ]
    d = [snv("1", 100, "0/1"), ("1", 1100, base("1", 1100), ".", "0/0", "PASS", {})]
    return {
        "a": facet(tmp_path, "a", a, store, mint=mint, **WGS),
        "b": facet(tmp_path, "b", b, store, mint=mint),
        "c": facet(tmp_path, "c", c, store, mint=mint),
        "d": facet(tmp_path, "d", d, store, mint=mint, variant_classes=[{"variant_class": "snv", "alleles": 2}]),
    }


def by_allele(result, facets: dict[str, Loaded]) -> dict[tuple[int, str], dict[str, dict]]:
    """`{(pos, facet name): row}` of an N-way reading, read from its spill."""
    names = {fid(loaded): name for name, loaded in facets.items()}
    rows = result.rows.collect()
    return {(row["chrom"], row["pos"], row["alt"], names[row["facet_id"]]): row for row in rows.iter_rows(named=True)}


def at(rows: dict, chrom: str, pos: int, name: str, alt: str | None = None) -> dict:
    """The row of facet `name` at the allele at `pos` (of `alt` where several alleles start there)."""
    found = [row for (c, p, a, n), row in rows.items() if (c, p, n) == (chrom, pos, name) and alt in (None, a)]
    assert len(found) == 1, (chrom, pos, name, len(found))
    return found[0]


def test_each_state_is_read_with_its_inputs_beside_it(tmp_path: Path, store: ReferenceStore) -> None:
    facets = grid(tmp_path, store)
    result = readings(list(facets.values()))
    frame = result.rows.collect()
    assert frame.schema == READINGS
    # One row per allele and facet: every allele any facet states, each read in all four.
    alleles = frame.select("chrom", "pos", "ref", "alt").unique()
    assert frame.height == alleles.height * len(facets)
    assert frame.group_by("chrom", "pos", "ref", "alt").len()["len"].to_list() == [len(facets)] * alleles.height
    rows = by_allele(result, facets)

    def state(pos: int, name: str, chrom: str = "1") -> tuple[str, str]:
        row = at(rows, chrom, pos, name, other(base(chrom, pos)) if pos == 450 else None)
        return row["state"], row["reading"]

    assert state(100, "a") == ("carries", "stated") and state(100, "c") == ("reference", "ref_block")
    assert state(200, "a") == ("carries", "stated") and at(rows, "1", 200, "a")["copies"] == 2 and at(rows, "1", 200, "b")["copies"] == 1
    # Filtered: the state says so, and the genotype, copies and filters are all there.
    filtered = at(rows, "1", 300, "a")
    assert (filtered["state"], filtered["reading"], filtered["copies"], filtered["filters"]) == ("filtered", "stated", 1, ["LowQual"])
    assert state(300, "b") == ("carries", "stated")
    # One deletion spelled two ways is one allele, read at the left spelling; each facet's own is kept.
    left = at(rows, "1", LEFT, "b")
    assert (left["state"], left["reading"], left["facet_pos"]) == ("carries", "stated", RIGHT)
    assert at(rows, "1", LEFT, "a")["facet_pos"] == LEFT and left["vrs_allele_id"] is not None
    assert not [key for key in rows if key[1] == RIGHT]
    assert state(LEFT, "c") == ("reference", "ref_block")
    assert state(400, "b") == ("no_call", "stated") and at(rows, "1", 400, "b")["copies"] is None
    assert state(450, "b") == ("other", "site")
    assert state(600, "b") == ("reference", "site")
    assert state(700, "c") == ("no_call", "no_call_block")
    assert state(802, "c") == ("other", "covered")
    gq0 = at(rows, "1", 980, "c")
    assert (gq0["state"], gq0["reading"], gq0["block_gq"]) == ("reference", "ref_block", 0)
    assert at(rows, "1", 100, "c")["block_gq"] == 40
    assert state(1100, "d") == ("not_looked", "class_not_carried")
    unreadable = at(rows, "1", COMPLEX_AT, "b", other(base("1", COMPLEX_AT)))
    assert (unreadable["state"], unreadable["reading"], unreadable["copies"]) == ("unreadable", "stated", None)
    assert unreadable["facet_ref"] == base("1", COMPLEX_AT, 3)
    assert state(50, "b", "2") == ("not_looked", "unknown") and state(50, "c", "2") == ("not_looked", "unknown")
    assert state(900, "a") == ("reference", "absence") and state(900, "d") == ("not_looked", "unknown")
    partial = at(rows, "2", 120, "a")
    assert (partial["state"], partial["copies"], partial["gt_alleles"][1]) == ("carries", None, None)
    assert state(120, "b", "2") == ("reference", "site")
    haploid = at(rows, "2", 180, "a")
    assert (haploid["copies"], haploid["ploidy"], at(rows, "2", 180, "b")["copies"], at(rows, "2", 180, "b")["ploidy"]) == (1, 1, 2, 2)
    assert at(rows, "1", 900, "a")["grade_basis"] == "absent_reference" and at(rows, "1", 900, "a")["confidence"] is None
    # Every state of the vocabulary was met, so none is a dead name.
    assert set(frame["state"].to_list()) == {state.value for state in ReadingState}
    # A GQ-0 block's reading is counted in a warning, by facet id.
    assert any(line.startswith(f"facet {fid(facets['c'])}: 1 allele(s) read as reference from a ref block of GQ 0") for line in result.warnings)


def test_block_gq_is_the_least_gq_over_a_tiled_span(tmp_path: Path, store: ReferenceStore) -> None:
    """RM322's case: a deletion whose REF span two `ref` blocks tile, the later one of GQ 0 (DRAGEN's block
    over deleted bases). The reading is `reference` (`ref_block`) and `block_gq` is 0, the least GQ over the
    span, whichever block grades it: without likelihoods both rank alike and the first base's block (GQ 40)
    grades it; with them, the GQ-40 block's are the weaker, and it still grades it."""
    x = facet(tmp_path, "x", [deletion(300, 4), deletion(400, 4)], store)
    tiled = [
        block(290, 301, GQ="40"), block(302, 320, GQ="0"),
        block(390, 401, GQ="40", PL="0,3,30"), block(402, 420, GQ="0", PL="0,30,300"),
    ]  # fmt: skip
    y = facet(tmp_path, "y", tiled, store)
    result = readings([x, y])
    read = {row["pos"]: row for row in result.rows.filter(pl.col("facet_id") == fid(y)).collect().iter_rows(named=True)}
    assert {pos: (row["state"], row["reading"], row["block_gq"]) for pos, row in read.items()} == {300: ("reference", "ref_block", 0), 400: ("reference", "ref_block", 0)}
    # The grade is the block rule's (the weakest block's likelihoods, a phred of hom-ref), not the GQ.
    assert read[300]["grade_basis"] == "block" and read[300]["confidence"] is None
    assert read[400]["grade_basis"] == "gl" and read[400]["confidence"] == pytest.approx(-10 * math.log10(1 - 1 / (1 + 10**-0.3 + 10**-3)), rel=1e-6)  # gl is Float32
    assert any(line.startswith(f"facet {fid(y)}: 2 allele(s) read as reference from a ref block of GQ 0") for line in result.warnings)


def test_the_frame_is_spilled_in_canonical_order_and_deterministic(tmp_path: Path, store: ReferenceStore, isolated_cache: Path) -> None:
    facets = grid(tmp_path, store)
    first = readings(list(facets.values()))
    again = readings(list(reversed(facets.values())))
    assert first.rows.collect().equals(again.rows.collect())
    assert first.summary.equals(again.summary) and first.pairs.equals(again.pairs)
    frame = first.rows.collect()
    ordered = frame.with_row_index("_i").sort("chrom", "pos", "ref", "alt", "facet_id")["_i"].to_list()
    assert ordered == list(range(frame.height))
    # The spill: one entry under readings/, its manifest naming every parent's source; reused generation.
    entries = [path for path in (isolated_cache / "readings").iterdir() if path.is_dir()]
    assert len(entries) == 1 and len([g for g in entries[0].iterdir() if g.is_dir()]) == 1
    manifest = (isolated_cache / "readings" / f"{entries[0].name}.json").read_text()
    assert '"kind": "readings_spill"' in manifest
    assert all(str((tmp_path / f"{name}.vcf").resolve()) in manifest for name in facets)
    # A genome's derived spills go with it: clearing any one parent's source removes the reading.
    report = clear_cache(source=tmp_path / "b.vcf")
    assert any(info.kind == "readings_spill" for info in report.removed)
    assert not any(path.is_dir() for path in (isolated_cache / "readings").iterdir())


def concordance_mismatches(result, facets: dict[str, Loaded]) -> list[tuple]:
    """Every disagreement between `concordance` on each pair and the pair's two N-way rows, as tuples
    naming the pair, the allele and what differed. The rows are matched by VRS id (every facet minted),
    so a spelling difference between the two sides never decides a match."""
    rows = result.rows.collect()
    ids = {name: fid(loaded) for name, loaded in facets.items()}
    # How each reason a facet is silent shows in `concordance` (its `absence`). `covered` is `consensus`'s
    # own: `concordance` reads the blocks or the absence rule of a facet at a position inside one of its
    # records, here a gVCF's, whose silence there says nothing.
    absence_of = {
        "ref_block": "ref_block", "no_call_block": "no_call_block", "absence": "reference", "unknown": "unknown",
        "class_not_carried": "class_not_carried", "several_rows": "other_alleles", "other_span": "other_alleles",
        "ref_unstated": "other_alleles", "covered": "unknown",
    }  # fmt: skip
    found = []
    for (na, a), (nb, b) in itertools.combinations(facets.items(), 2):
        sites = concordance(a, b).sites.collect()
        assert sites["vrs_allele_id"].null_count() == 0
        pair = rows.filter(pl.col("facet_id").is_in([ids[na], ids[nb]]))
        read: dict[tuple[str, str], list[dict]] = {}
        for row in pair.iter_rows(named=True):
            read.setdefault((row["vrs_allele_id"], row["facet_id"]), []).append(row)
        split = sorted({vid for (vid, _f), found_rows in read.items() if len(found_rows) > 1})
        found += [(na, nb, vid, "one allele read as several") for vid in split]
        read_one = {key: found_rows[0] for key, found_rows in read.items() if len(found_rows) == 1}
        stated_by_either = {vid for (vid, _f), row in read_one.items() if row["reading"] == "stated"}
        seen = set()
        for site in sites.iter_rows(named=True):
            vid = site["vrs_allele_id"]
            seen.add(vid)
            if vid in split:
                continue
            ra, rb = read_one.get((vid, ids[na])), read_one.get((vid, ids[nb]))
            if ra is None or rb is None:
                found.append((na, nb, vid, "not in the N-way frame"))
                continue
            agreement = site["agreement"]
            if agreement in ("only_a", "only_b"):
                lone, silent = (ra, rb) if agreement == "only_a" else (rb, ra)
                if lone["reading"] != "stated" or absence_of.get(silent["reading"]) != site["absence"]:
                    found.append((na, nb, vid, agreement, site["absence"], lone["reading"], silent["reading"]))
                continue
            expect = ("stated", "stated") if site["key"] in ("vrs", "position") else ("stated", "site") if ra["reading"] == "stated" else ("site", "stated")
            if (ra["reading"], rb["reading"]) != expect or (ra["copies"], rb["copies"]) != (site["a_copies"], site["b_copies"]):
                found.append((na, nb, vid, site["key"], agreement, ra["reading"], rb["reading"], ra["copies"], rb["copies"], site["a_copies"], site["b_copies"]))
                continue
            # Where both copies are known on one ploidy the agreement is their equality; elsewhere (a partial
            # call, a haploid call against a diploid one, F22) it rests on more than copies, which were
            # compared above, and the states say what each genotype held.
            if None not in (ra["copies"], rb["copies"]) and ra["ploidy"] == rb["ploidy"]:
                derived = "match" if ra["copies"] == rb["copies"] else "mismatch"
                if derived != agreement:
                    found.append((na, nb, vid, "agreement", agreement, derived))
            elif agreement == "unreadable" and "unreadable" not in (ra["state"], rb["state"]):
                found.append((na, nb, vid, "agreement", agreement, ra["state"], rb["state"]))
        # Both directions: an allele either facet states is a concordance site, and nothing else is.
        found += [(na, nb, vid, "not a concordance site") for vid in stated_by_either - seen]
    return found


def test_the_n_way_rows_agree_with_concordance_on_every_pair(tmp_path: Path, store: ReferenceStore) -> None:
    facets = grid(tmp_path, store)
    result = readings(list(facets.values()))
    assert concordance_mismatches(result, facets) == []
    # Every kind the table maps was met on some pair, so no row of it is untried.
    met = set(result.rows.collect()["reading"].to_list())
    assert {"stated", "site", "ref_block", "absence", "no_call_block", "covered", "class_not_carried", "unknown"} <= met


def test_the_control_meeting_alleles_by_spelling_disagrees_with_concordance(tmp_path: Path, store: ReferenceStore) -> None:
    """The check above, run on the reading as `consensus` meets alleles (by spelling): the deletion two
    facets spell differently is two alleles, each one-sided, where `concordance` met it by VRS id."""
    facets = grid(tmp_path, store)
    spelled = _read_all(list(facets.values()), meet="spelling", gq_on_reference=False, block_grade=BlockGrade.LIKELIHOODS, force=False, reference=None)
    positions = set(spelled.rows.collect()["pos"].to_list())
    assert {LEFT, RIGHT} <= positions
    wrong = concordance_mismatches(spelled, facets)
    # The alleles two facets spell differently, read off the rule's own rows: the repeat deletion, and
    # the SNV that b writes inside its complex row. Exactly those break, and nothing else.
    by_id = readings(list(facets.values())).rows.filter(pl.col("reading") == "stated").collect()
    spelt_twice = set(by_id.group_by("vrs_allele_id").agg(pl.struct("facet_pos", "facet_ref", "facet_alt").n_unique().alias("n")).filter(pl.col("n") > 1)["vrs_allele_id"].to_list())
    assert len(spelt_twice) == 2
    assert wrong and {entry[2] for entry in wrong} == spelt_twice
    # Unminted facets meet by spelling under the rule too, with a warning that says so.
    (tmp_path / "plain").mkdir()
    plain = grid(tmp_path / "plain", store, mint=False)
    unminted = readings(list(plain.values()))
    assert {LEFT, RIGHT} <= set(unminted.rows.collect()["pos"].to_list())
    assert any(line.startswith("no facet carries VRS ids") for line in unminted.warnings)


def test_a_minted_facet_beside_an_unminted_one_stating_indels_is_refused(tmp_path: Path, store: ReferenceStore) -> None:
    """RM361 item 4: minted facets meet by VRS id and an unminted one by spelling, so an indel it spells
    otherwise would be two alleles, each read where the facet did not write it (a `ref` block there reads
    `reference` beside its own call). `readings` and `consensus` refuse such a set before reading a contig,
    naming the unminted facets and `mint_vrs_ids`. An unminted facet that states SNVs alone is read: a single
    base has one spelling, which meets the minted rows' ids. Ids withheld for some alleles of a minted facet
    (charter 4) are a warning, never a refusal, and so is a facet whose every id was withheld."""
    x = facet(tmp_path, "x", [deletion(LEFT, 2), snv("1", 100, "0/1")], store)
    y = facet(tmp_path, "y", [deletion(RIGHT, 2), snv("1", 100, "0/1")], store, mint=False)
    for run in (lambda: readings([x, y]), lambda: consensus([x, y], atlas=None, default_rate=0.01)):
        with pytest.raises(ValueError, match="carry no VRS ids and state an indel or MNV") as refused:
            run()
        assert fid(y) in str(refused.value) and fid(x) not in str(refused.value) and "mint_vrs_ids" in str(refused.value)
    # A facet mint_vrs_ids ran on whose every id was withheld says so in vrs_errors: minting again changes
    # nothing, so it is read as minted, its alleles meeting by spelling.
    withheld = Loaded(facets=y.facets, calls=y.calls.with_columns(pl.lit(["refused", "refused"], dtype=pl.List(pl.String)).alias("vrs_errors")), blocks=y.blocks, links=y.links)
    assert {LEFT, RIGHT} <= set(readings([x, withheld]).rows.collect()["pos"].to_list())
    snvs = facet(tmp_path, "z", [snv("1", 100, "0/1"), snv("1", 200, "1/1")], store, mint=False)
    frame = readings([x, snvs]).rows.collect()
    assert frame.filter(pl.col("pos") == 100)["state"].to_list() == ["carries", "carries"]
    assert frame.filter(pl.col("pos") == 100)["vrs_allele_id"].null_count() == 0
    assert consensus([x, snvs], atlas=None, default_rate=0.01).support.filter(pl.col("pos") == 100).collect()["silent"].to_list() == [0]


def test_a_pair_that_states_the_same_alleles_alike_is_flagged(tmp_path: Path, store: ReferenceStore) -> None:
    """RM322's control: a DeepTrio gVCF and its own VCF state the same alleles with the same genotypes, and
    neither states a library, so nothing told them apart. The pairs table does, from the rows."""
    rows = [snv("1", 100, "0/1"), snv("1", 200, "1/1"), deletion(LEFT, 2), snv("1", 300, "0/1", filt="LowQual")]
    gvcf = facet(tmp_path, "run_g", [*rows, block(90, 99, GQ="30"), block(101, 199, GQ="30")], store)
    vcf = facet(tmp_path, "run_v", rows, store)
    third = facet(tmp_path, "third", [snv("1", 100, "1/1"), snv("1", 250, "0/1")], store)
    result = readings([gvcf, vcf, third])
    assert result.pairs.schema == READING_PAIRS and result.facets.schema == READING_FACETS
    pairs = {(row["a_facet_id"], row["b_facet_id"]): row for row in result.pairs.iter_rows(named=True)}
    alike = pairs[tuple(sorted([fid(gvcf), fid(vcf)]))]
    assert (alike["both_state"], alike["only_a"], alike["only_b"], alike["copies_differ"]) == (4, 0, 0, 0)
    facets = {row["facet_id"]: row["reads_alike"] for row in result.facets.iter_rows(named=True)}
    assert facets[fid(gvcf)] == [fid(vcf)] and facets[fid(vcf)] == [fid(gvcf)] and facets[fid(third)] == []
    assert any("state the same 4 allele(s) with the same copies" in line and fid(gvcf) in line and fid(vcf) in line for line in result.warnings)
    assert any(line.startswith("none of the 3 facets states a library") for line in result.warnings)
    # The third disagrees with both: no flag on its pairs.
    differ = pairs[tuple(sorted([fid(gvcf), fid(third)]))]
    assert (differ["both_state"], differ["copies_differ"]) == (1, 1)


def test_the_summary_counts_patterns_by_library_route_and_caller(tmp_path: Path, store: ReferenceStore) -> None:
    lib = {"stated_library": "L1", "stated_route": "linear", "caller": "DeepVariant"}
    one = facet(tmp_path, "one", [snv("1", 100, "0/1"), snv("1", 200, "0/1")], store, **lib)
    two = facet(tmp_path, "two", [snv("1", 100, "0/1")], store, **lib)
    three = facet(tmp_path, "three", [snv("1", 100, "1/1"), snv("1", 200, "0/1")], store, caller="DRAGEN")
    result = readings([one, two, three])
    assert result.summary.schema == READING_PATTERNS
    groups = result.groups
    assert groups["facet_ids"].to_list() == [sorted([fid(one), fid(two)]), [fid(three)]]
    assert set(groups.columns) == {"group", *SUMMARY_BY, "facet_ids"}
    patterns = {tuple(row["pattern"]): row["alleles"] for row in result.summary.iter_rows(named=True)}
    # 100: all three carry; 200: one of the library's two carries, the other says nothing there.
    assert patterns == {("carries=2", "carries=1"): 1, ("carries=1,not_looked=1", "carries=1"): 1}
    assert result.summary.equals(summarize_readings(result))
    exact = summarize_readings(result, by=("facet_id",))
    assert int(exact["alleles"].sum()) == 2 and all(len(p) == 3 for p in exact["pattern"].to_list())
    # A library is stated: the facets that state none are counted, never named by their label.
    assert any("1 of 3 facet(s) state no library" in line for line in result.warnings)
    assert not any("L1" in line for line in result.warnings)
    with pytest.raises(ValueError, match="by names one or more"):
        reading_groups(result, ("subject",))


def test_the_summary_streams_from_the_spill(tmp_path: Path, store: ReferenceStore) -> None:
    facets = grid(tmp_path, store)
    result = readings(list(facets.values()))
    assert fallback_nodes(_pattern_plan(result.rows, result.groups)) == []
    assert fallback_nodes(_pattern_plan(result.rows, reading_groups(result, ("facet_id",)))) == []
    assert fallback_nodes(result.rows.filter(pl.col("state") == "carries").select("chrom", "pos", "facet_id")) == []


def test_facets_made_from_one_another_are_read_with_a_warning(tmp_path: Path, store: ReferenceStore) -> None:
    x = facet(tmp_path, "x", [snv("1", 100, "0/1"), deletion(RIGHT, 2)], store)
    child = mint_vrs_ids(normalize(x, store), store)
    result = readings([x, child])
    assert any("was made from facet(s)" in line and "not refused" in line for line in result.warnings)
    frame = result.rows.collect()
    assert set(frame["state"].to_list()) == {"carries"}
    with pytest.raises(ValueError, match="two facets or more"):
        readings([x])


def test_a_row_derived_from_a_reference_call_is_marked_where_it_is_read(tmp_path: Path, store: ReferenceStore) -> None:
    """RM355: a lifted facet's row derived from a reference call is read as `consensus` reads it, stating the
    allele (`stated`) or as the one row at the position (`site`), and `derived` says so; a facet's own record is
    False, a block or no row null. The control is the same facets unmarked, all False."""
    alt100 = other(base("1", 100))
    a_rows = [snv("1", 100, "1/1", alt=alt100), snv("1", 200, "0/1"), snv("1", 300, "0/0", alt=other(base("1", 300)))]
    b_rows = [snv("1", 100, "1/1", alt=alt100), snv("1", 200, "0/1"), snv("1", 300, "0/1", alt=other(base("1", 300), skip=other(base("1", 300))))]
    a, b = facet(tmp_path, "a", a_rows, store, mint=False), facet(tmp_path, "b", b_rows, store, mint=False)
    basis = a.calls.collect_schema()["evidence_basis"]
    marked = pl.when(pl.col("pos").is_in([100, 300])).then(pl.lit("ref_block")).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(basis)
    lifted = Loaded(facets=a.facets, calls=a.calls.with_columns(marked.alias("evidence_basis")), blocks=a.blocks, links=a.links)
    plain = readings([a, b]).rows.collect()
    assert plain["derived"].drop_nulls().to_list() and not plain["derived"].drop_nulls().any()
    rows = by_allele(readings([lifted, b]), {"a": lifted, "b": b})
    assert (at(rows, "1", 100, "a")["reading"], at(rows, "1", 100, "a")["derived"]) == ("stated", True)
    assert (at(rows, "1", 100, "b")["derived"], at(rows, "1", 200, "a")["derived"]) == (False, False)
    site = at(rows, "1", 300, "a", alt=b_rows[2][3])
    assert (site["reading"], site["derived"]) == ("site", True)


def test_a_covered_allele_is_read_by_what_covers_it(tmp_path: Path, store: ReferenceStore) -> None:
    """RM361 item 2: an allele inside another record of a facet (`covered`) is in the state of that record:
    `other` where it calls an allele (a deletion held), `reference` where it is a passing call of REF over
    its whole span (`0/0`), `no_call` where a haplotype is uncalled (`./.`), `filtered` where it failed a
    filter (DeepVariant's `RefCall`), whatever its genotype. The record read is given: its position,
    genotype and filters. Where several records cover the allele, a passing one before a filtered one, and
    among passing ones an allele held (`1/.` included), then a call of REF, then a no-call."""
    x = facet(tmp_path, "x", [snv("1", p, "0/1") for p in (102, 202, 302, 402, 502, 602, 702)], store)
    y = facet(
        tmp_path, "y",
        [
            deletion(100, 4, "0/1"),  # 100..104 over 102: a called deletion
            deletion(200, 4, "0/0"),  # over 202: REF called over the span
            deletion(300, 4, "./."),  # over 302: uncalled
            (*deletion(400, 4, "0/0")[:5], "LowQual", {}),  # over 402: a filtered candidate (RefCall)
            (*deletion(499, 6, "0/0")[:5], "LowQual", {}), deletion(501, 3, "0/1"),  # over 502: filtered outer, called inner
            (*deletion(599, 6, "0/1")[:5], "LowQual", {}), deletion(600, 4, "0/0"),  # over 602: filtered call, passing REF call
            deletion(700, 4, "1/."), deletion(701, 3, "./."),  # over 702: a deletion held on one haplotype, a no-call
        ],
        store,
    )  # fmt: skip
    read = {row["pos"]: row for row in readings([x, y]).rows.filter(pl.col("facet_id") == fid(y)).collect().iter_rows(named=True)}
    got = {pos: (row["state"], row["reading"], row["facet_pos"], row["filters"]) for pos, row in read.items() if pos % 100 == 2}
    assert got == {
        102: ("other", "covered", 100, ["PASS"]),
        202: ("reference", "covered", 200, ["PASS"]),
        302: ("no_call", "covered", 300, ["PASS"]),
        402: ("filtered", "covered", 400, ["LowQual"]),
        502: ("other", "covered", 501, ["PASS"]),
        602: ("reference", "covered", 600, ["PASS"]),
        702: ("other", "covered", 700, ["PASS"]),
    }
    assert read[302]["gt_alleles"] == [None, None] and read[102]["copies"] is None


def _silent_reading(facets: list[Loaded], silent: Loaded, pos_range: range) -> dict:
    """`silent`'s reading of each allele starting in `pos_range`, keyed by VRS id: state, reading, and the
    allele's own spelling."""
    rows = readings(facets).rows.filter((pl.col("facet_id") == fid(silent)) & pl.col("pos").is_between(pos_range.start, pos_range.stop)).collect()
    return {row["vrs_allele_id"]: (row["state"], row["reading"], row["pos"], row["ref"], row["alt"], row["variant_class"]) for row in rows.iter_rows(named=True)}


def test_a_silent_facets_reading_does_not_move_when_a_facet_spells_the_allele_with_padding(tmp_path: Path, store: ReferenceStore) -> None:
    """RM361 item 1: a facet silent at an allele is read at the allele's own spelling, the least of the
    minimal spellings (a common suffix, then a common prefix, trimmed; an indel keeps its anchor base) of the
    rows stating it. Adding a facet that spells it with a base of padding, after it (DRAGEN's `GA`→`GTA`) or
    before it (`CG`→`CGT` a base earlier), or a padded SNV (`CA`→`TA`), moves neither the allele's spelling
    nor the silent facet's reading. Before, the least spelling as written decided it: `c`'s REF row there read
    `other_span` beside the padded spelling and `site` beside the plain one."""
    ins, left, sub = 300, 400, 500
    plain = [
        ("1", ins, base("1", ins), base("1", ins) + "T", "0/1", "PASS", {}),
        ("1", left, base("1", left), base("1", left) + "T", "0/1", "PASS", {}),
        snv("1", sub, "0/1"),
    ]
    alt_sub = plain[2][3]
    padded = [
        ("1", ins, base("1", ins, 2), base("1", ins) + "T" + base("1", ins + 1), "0/1", "PASS", {}),
        ("1", left - 1, base("1", left - 1, 2), base("1", left - 1, 2) + "T", "0/1", "PASS", {}),
        ("1", sub, base("1", sub, 2), alt_sub + base("1", sub + 1), "0/1", "PASS", {}),
    ]
    homref = [("1", p, base("1", p), ".", "0/0", "PASS", {}) for p in (ins, left, sub)]
    a = facet(tmp_path, "a", plain, store)
    d = facet(tmp_path, "d", padded, store)
    c = facet(tmp_path, "c", homref, store)
    alone = _silent_reading([a, c], c, range(250, 550))
    beside = _silent_reading([a, c, d], c, range(250, 550))
    padded_only = _silent_reading([d, c], c, range(250, 550))
    assert len(alone) == 3 and all(value[:2] == ("reference", "site") for value in alone.values())
    assert beside == alone
    assert padded_only == alone
    assert {value[5] for value in padded_only.values()} == {"indel", "snv"}


def test_a_repeat_shift_still_moves_a_silent_facets_reading(tmp_path: Path, store: ReferenceStore) -> None:
    """RM361 item 1's remainder, pinned: trimming does not left-align (that needs the contig's sequence), so
    an allele written only at the right end of a repeat is read there, and a facet that adds the left-aligned
    spelling moves it. `c`'s `ref` block covers the right spelling's span and a `no_call` block the left's."""
    a = facet(tmp_path, "a", [deletion(RIGHT, 2)], store)
    d = facet(tmp_path, "d", [deletion(LEFT, 2)], store)
    c = facet(tmp_path, "c", [block(480, LEFT + 2, "./."), block(LEFT + 3, 520, GQ="40")], store)
    alone = _silent_reading([a, c], c, range(480, 520))
    beside = _silent_reading([a, c, d], c, range(480, 520))
    (vid,) = alone
    assert alone[vid][:3] == ("reference", "ref_block", RIGHT) and beside[vid][:3] == ("no_call", "no_call_block", LEFT)


SPEAKING = {"stated", "site", "ref_block", "absence"}
"""The readings `consensus` counts as a vote; every other kind is silent there."""


def consensus_mismatches(result, support: pl.DataFrame) -> list[tuple]:
    """Where `consensus` and the N-way reading read the same facets otherwise: an allele one has and the
    other has not, or one whose speaking and silent facets they count differently."""
    rows = result.rows.collect()
    n = rows["facet_id"].n_unique()
    speaking = rows.group_by("chrom", "pos", "ref", "alt").agg(
        pl.col("reading").cast(pl.String).is_in(sorted(SPEAKING)).sum().alias("speaking"), (pl.len() // n).alias("alleles")
    )
    read = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r["speaking"] for r in speaking.iter_rows(named=True)}
    voted = {(r["chrom"], r["pos"], r["ref"], r["alt"]): (r["facets"], r["silent"]) for r in support.iter_rows(named=True)}
    # Two alleles at one spelling (the control's two spellings of one indel, each trimmed) are one disagreement.
    found = [("several alleles in readings", (r["chrom"], r["pos"], r["ref"], r["alt"])) for r in speaking.filter(pl.col("alleles") > 1).iter_rows(named=True)]
    doubled = support.group_by("chrom", "pos", "ref", "alt").len().filter(pl.col("len") > 1)
    found += [("several alleles in consensus", (r["chrom"], r["pos"], r["ref"], r["alt"])) for r in doubled.iter_rows(named=True)]
    found += [("only in readings", key) for key in sorted(set(read) - set(voted))] + [("only in consensus", key) for key in sorted(set(voted) - set(read))]
    for key in sorted(set(read) & set(voted)):
        facets, silent = voted[key]
        if facets != n or facets - silent != read[key]:
            found.append(("counts", key, read[key], facets - silent))
    return found


def test_readings_and_consensus_meet_indels_alike(tmp_path: Path, store: ReferenceStore) -> None:
    """RM361 item 3: `consensus` meets alleles by VRS id as `readings` does, so on facets whose every stated row
    it reads (all passing, all called) the two have the same alleles, at the same spelling, and the same facets
    speak at each. An indel is spelled two ways here: left-aligned, at the right end of a repeat, and padded. The
    control meets alleles by spelling, as `consensus` did before, and must disagree on exactly those."""
    ins = 1300
    a = facet(tmp_path, "a", [snv("1", 100, "0/1"), deletion(LEFT, 2), ("1", ins, base("1", ins), base("1", ins) + "T", "0/1", "PASS", {}), snv("1", 900, "1/1")], store, **WGS)
    b = facet(tmp_path, "b", [snv("1", 100, "1/1"), deletion(RIGHT, 2), ("1", ins, base("1", ins, 2), base("1", ins) + "T" + base("1", ins + 1), "1/1", "PASS", {})], store)
    c = facet(tmp_path, "c", [block(90, 120, GQ="40"), block(480, 520, GQ="50"), block(1290, 1310, GQ="30"), snv("1", 700, "0/1")], store)
    facets = [a, b, c]
    nway = readings(facets)
    support = consensus(facets, atlas=None, default_rate=0.01).support.collect()
    assert consensus_mismatches(nway, support) == []
    # The two spellings of the deletion and of the insertion are one consensus row each, at the least minimal spelling.
    assert support.filter(pl.col("variant_class") == "indel").select("pos", "ref", "alt").rows() == [(LEFT, base("1", LEFT, 3), base("1", LEFT)), (ins, base("1", ins), base("1", ins) + "T")]
    # The control: alleles met by spelling (consensus before RM361) break exactly the two indels: the deletion's
    # two spellings are two alleles (and the left one loses b's vote), the insertion's two are counted twice.
    spelled = _read_all(facets, meet="spelling", gq_on_reference=False, block_grade=BlockGrade.LIKELIHOODS, force=False, reference=None)
    wrong = consensus_mismatches(spelled, support)
    assert wrong and {entry[1][1] for entry in wrong} == {LEFT, RIGHT, ins}
    by_spelling = _consensus(
        facets, atlas=None, regions=None, prior="flat", default_rate=0.01, scope=None, pass_only=True, gp_as="call", gq_on_reference=False,
        block_grade="likelihoods", force=False, reference=None, meet="spelling",
    ).support.collect()  # fmt: skip
    assert {entry[1][1] for entry in consensus_mismatches(nway, by_spelling)} == {LEFT, RIGHT, ins}
    # Unminted, the padded insertion still meets the plain one by its minimal spelling, one allele in both; the
    # repeat deletion's two spellings, which trimming does not bring together, stay two.
    (tmp_path / "plain").mkdir()
    plain = [facet(tmp_path / "plain", name, records, store, mint=False, **extra) for name, records, extra in (
        ("a", [deletion(LEFT, 2), ("1", ins, base("1", ins), base("1", ins) + "T", "0/1", "PASS", {})], WGS),
        ("b", [deletion(RIGHT, 2), ("1", ins, base("1", ins, 2), base("1", ins) + "T" + base("1", ins + 1), "1/1", "PASS", {})], {}),
    )]  # fmt: skip
    unminted = readings(plain)
    assert consensus_mismatches(unminted, consensus(plain, atlas=None, default_rate=0.01).support.collect()) == []
    assert unminted.rows.filter(pl.col("facet_id") == fid(plain[1])).select("pos", "reading").sort("pos").collect().rows() == [(LEFT, "unknown"), (RIGHT, "stated"), (ins, "stated")]


# --------------------------------------------------------------------------------------------------
# A contig read in windows (RM385, F46)

R = sys.modules["just_vcf.readings"]
"""The module, which the package's function of the same name hides as an attribute."""
W = sys.modules["just_vcf.contig_windows"]
"""Where the windows are cut (RM386): `readings` and `consensus` both read a contig through it."""
WHOLE = 10**9
"""A `_WINDOW_READINGS` past any test contig: one window per contig, the contig read whole as before RM385."""
SOLO = 1400
"""A record of `e` alone at its position that states no allele: at a window of one position, a window with no allele."""


def windowed_grid(tmp_path: Path, store: ReferenceStore) -> list[Loaded]:
    """`grid`'s facets and two more, so a cut is tried at every edge a window has: `c`'s deletion at 800 over
    `a`'s SNV at 802 (a record across a cut), the repeat deletion at LEFT and RIGHT (one VRS id at two disjoint
    spans), `c`'s blocks from 480 and 1190 across the cuts at LEFT and COMPLEX_AT, `b`'s two-ALT row at
    COMPLEX_AT and its other ALT at 450 (multi-allelic sites); `e` states one SNV twice (a duplicate), holds
    a `0/0` row alone at `SOLO` (a window with no allele) and a deletion over two blocks of `f` that tile it."""
    facets = grid(tmp_path, store)
    e = [snv("1", 1300, "0/1"), snv("1", 1300, "1/1"), ("1", SOLO, base("1", SOLO), ".", "0/0", "PASS", {}), deletion(1500, 4)]
    f = [block(1495, 1501, GQ="40"), block(1502, 1520, GQ="0")]
    return [*facets.values(), facet(tmp_path, "e", e, store), facet(tmp_path, "f", f, store)]


def read_with(facets: list[Loaded], monkeypatch: pytest.MonkeyPatch, window: int, **patches: object) -> tuple:
    """`readings` at `_WINDOW_READINGS = window`, the module's names in `patches` replaced; with the windows
    `_contig` cut and how many gave no frame."""
    cut: list[list[tuple[int, int | None]]] = []
    empty = []
    windows, window_frame = patches.pop("_windows", W._windows), R._window

    def spy_windows(*args: object) -> list:
        cut.append(windows(*args))
        return cut[-1]

    def spy_window(*args: object, **kwargs: object) -> pl.DataFrame | None:
        frame = window_frame(*args, **kwargs)
        empty.append(frame is None)
        return frame

    with monkeypatch.context() as patch:
        patch.setattr(W, "_WINDOW_READINGS", window)
        patch.setattr(W, "_windows", spy_windows)
        patch.setattr(R, "_window", spy_window)
        for name, value in patches.items():
            patch.setattr(W if hasattr(W, name) else R, name, value)
        result = readings(facets)
    return result, result.rows.collect(), cut, sum(empty)


def same_reading(a, b) -> bool:
    return a[1].equals(b[1]) and a[0].summary.equals(b[0].summary) and a[0].pairs.equals(b[0].pairs) and a[0].warnings == b[0].warnings


def test_a_contig_read_in_windows_gives_the_whole_contigs_frame(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """Every window size, from one record position a window (a cut at every clean cut) to the whole contig, gives
    the same rows in the same order, the same summary, pairs and warnings. The whole-contig run is the reading
    before RM385; at one position a window, the contig is cut at every place the rule allows, so a cut lands
    beside each edge `windowed_grid` sets."""
    facets = windowed_grid(tmp_path, store)
    whole = read_with(facets, monkeypatch, WHOLE)
    assert [len(windows) for windows in whole[2]] == [1, 1] and whole[3] == 0
    finest = read_with(facets, monkeypatch, 1)
    starts = {start for windows in finest[2] for start, _ in windows}
    # The cuts the rule refuses: a's SNV inside c's deletion (800..804), and the repeat deletion's right spelling, which
    # meets the left one by VRS id. Elsewhere every record position is a cut: the empty window at SOLO, e's deletion
    # across f's two blocks, the multi-allelic COMPLEX_AT, e's twice-stated SNV.
    assert {802, RIGHT, 1300, 1500, SOLO, COMPLEX_AT} & starts == {1300, 1500, SOLO, COMPLEX_AT}
    assert finest[3] >= 1 and same_reading(finest, whole)
    # Each run also warns of e's allele stated twice, counted once whatever the windows.
    assert any(line.startswith(f"facet {fid(facets[4])}: 1 allele(s) stated by several rows") for line in finest[0].warnings)
    for window in (2 * len(facets), 3 * len(facets), 5 * len(facets), 12 * len(facets)):
        assert same_reading(read_with(facets, monkeypatch, window), whole), window


def test_each_cut_rule_is_needed(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """The control: each rule of `_windows` and `_contig` broken alone gives another frame than the whole
    contig's, at the edge it guards. Cutting at every record position splits the repeat deletion into two alleles,
    and without the hand-off (RM386) also reads `a`'s SNV at 802 without `c`'s deletion over it: a record a cut
    falls inside is carried into the next window, so since RM386 the hand-off answers for `covered` wherever a cut
    falls, and the rule keeps short records from needing it. Cutting by records alone, VRS ids aside, splits the
    repeat deletion; a window reading only the blocks starting in it loses `c`'s block from 1190 at COMPLEX_AT."""
    facets = windowed_grid(tmp_path, store)
    c = fid(facets[2])
    whole = read_with(facets, monkeypatch, WHOLE)
    rule = W._windows

    def every_record(evidence: list[Path], _facets: int) -> list[tuple[int, int | None]]:
        starts = sorted(set(pl.concat([pl.scan_parquet(path).select(pl.col("pos").cast(pl.Int64)) for path in evidence]).collect()["pos"].to_list()))
        starts[0] = 0
        return [(a, b - 1) for a, b in zip(starts, starts[1:])] + [(starts[-1], None)]

    def records_alone(evidence: list[Path], facets_n: int) -> list[tuple[int, int | None]]:
        bare = []
        for path in evidence:
            copy = path.with_name(f"bare-{path.name}")
            pl.read_parquet(path).with_columns(pl.col("vrs_allele_ids").list.head(1)).write_parquet(copy)
            bare.append(copy)
        return rule(bare, facets_n)

    def started_in(start: int, end: int | None) -> pl.Expr:
        return pl.col("pos") >= start if end is None else pl.col("pos").is_between(start, end)

    def reading(result: tuple, pos: int, facet_id: str) -> list[tuple]:
        return result[1].filter((pl.col("pos") == pos) & (pl.col("facet_id") == facet_id)).select("state", "reading").rows()

    assert reading(whole, 802, c) == [("other", "covered")]
    broken = read_with(facets, monkeypatch, 1, _windows=every_record)
    assert not same_reading(broken, whole) and whole[1].filter(pl.col("pos") == RIGHT).height == 0 < broken[1].filter(pl.col("pos") == RIGHT).height
    assert reading(broken, 802, c) == [("other", "covered")]
    unhanded = read_with(facets, monkeypatch, 1, _windows=every_record, _hand_off=lambda frame, _carried, _start: frame)
    assert reading(unhanded, 802, c) != [("other", "covered")]
    split = read_with(facets, monkeypatch, 1, _windows=records_alone)
    assert not same_reading(split, whole) and not whole[1].filter(pl.col("pos") == RIGHT).height and split[1].filter(pl.col("pos") == RIGHT).height
    assert reading(whole, COMPLEX_AT, c) and all(row == ("reference", "ref_block") for row in reading(whole, COMPLEX_AT, c))
    lost = read_with(facets, monkeypatch, 1, _blocks_in=started_in)
    assert not same_reading(lost, whole) and ("reference", "ref_block") not in reading(lost, COMPLEX_AT, c)


C = sys.modules["just_vcf.consensus"]
"""`consensus`'s module, which reads a contig in the same windows since RM386."""


def consensus_with(facets: list[Loaded], monkeypatch: pytest.MonkeyPatch, window: int, **patches: object) -> tuple:
    """`consensus` at `_WINDOW_READINGS = window` (`atlas=None, default_rate=0.01`), the names in `patches` replaced
    where they are looked up: its calls, support, rates and facet row collected, its warnings, and the windows cut."""
    cut: list[list[tuple[int, int | None]]] = []
    windows = patches.pop("_windows", W._windows)

    def spy_windows(*args: object) -> list:
        cut.append(windows(*args))
        return cut[-1]

    with monkeypatch.context() as patch:
        patch.setattr(W, "_WINDOW_READINGS", window)
        patch.setattr(W, "_windows", spy_windows)
        for name, value in patches.items():
            patch.setattr(W if hasattr(W, name) else C, name, value)
        result = consensus(facets, atlas=None, default_rate=0.01)
    return (result.calls.collect(), result.support.collect(), result.rates, result.facets.collect()), result.warnings, cut


def same_consensus(a, b) -> bool:
    return all(x.equals(y) for x, y in zip(a[0], b[0])) and a[1] == b[1]


def test_consensus_read_in_windows_gives_the_whole_contigs_facet(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch, isolated_cache: Path) -> None:
    """RM386: `consensus` reads a contig in `readings`' windows, so every window size gives the same calls, support,
    rates, facet row and warnings as the whole contig, read whole before RM386. A filtered SNV stated twice alone
    at the contig's end is a window of its own with no row `consensus` reads: its duplicate is still counted, as
    the whole contig counted it. The working copy goes when the run ends."""
    facets = windowed_grid(tmp_path, store)
    g = facet(tmp_path, "g", [snv("1", 1990, "0/1", filt="LowQual"), snv("1", 1990, "1/1", filt="LowQual"), snv("1", 300, "0/1")], store)
    facets = [*facets, g]
    whole = consensus_with(facets, monkeypatch, WHOLE)
    assert [len(windows) for windows in whole[2]] == [1, 1]
    assert any(line.startswith(f"facet {fid(g)}: 1 allele(s) stated by several rows") for line in whole[1])
    finest = consensus_with(facets, monkeypatch, 1)
    assert 1990 in {start for windows in finest[2] for start, _ in windows}
    assert same_consensus(finest, whole)
    for window in (2 * len(facets), 3 * len(facets), 5 * len(facets), 12 * len(facets)):
        assert same_consensus(consensus_with(facets, monkeypatch, window), whole), window
    work = [path for path in (isolated_cache / "readings").iterdir() if path.is_dir()]
    assert work and all(not any(path.iterdir()) for path in work)


# --------------------------------------------------------------------------------------------------
# A long record handed to the windows it reaches (RM386)

LONG_AT, LONG_LEN, SV_AT, SV_END = 1600, 300, 1620, 1800
"""A 300-base deletion at 1600 (1600..1900) and a symbolic `<DEL>` from 1620 to 1800, long at `LONG = 100`."""
INSIDE = (1750, 1850)
"""SNVs inside both, or inside the deletion alone, each a window of its own at the finest windows."""
LONG = 100
"""A `_LONG_RECORD` the grid's other records stay under (c's and e's deletions span 5 positions)."""


def long_grid(tmp_path: Path, store: ReferenceStore) -> list[Loaded]:
    """`windowed_grid`'s facets and four more around a long deletion: `g` and `h` state it (h also a `<DEL>` with END
    over part of it), `i` states SNVs inside it, and `j`'s `ref` blocks tile its whole REF span, the second from 1701.
    At `LONG`, cuts fall at 1620, 1750 and 1850, inside the deletion: a silent facet reads `covered` there only from
    the deletion carried into the window, and `j` reads the deletion over both blocks only if its window reads blocks
    past its end."""
    facets = windowed_grid(tmp_path, store)
    g = facet(tmp_path, "g", [deletion(LONG_AT, LONG_LEN)], store)
    h = facet(tmp_path, "h", [deletion(LONG_AT, LONG_LEN, "1/1"), ("1", SV_AT, base("1", SV_AT), "<DEL>", "0/1", "PASS", {"END": str(SV_END)})], store)
    i = facet(tmp_path, "i", [snv("1", INSIDE[0], "0/1"), snv("1", INSIDE[1], "1/1"), snv("1", 1950, "0/1"), snv("2", PADDED_AT + 1, "0/1", alt=SNV_ALT)], store)
    j = facet(tmp_path, "j", [block(1590, 1700, GQ="40"), block(1701, 1960, GQ="30")], store)
    k = facet(tmp_path, "k", [("2", PADDED_AT, base("2", PADDED_AT, LONG_LEN + 1), base("2", PADDED_AT, 2), "0/1", "PASS", {})], store)
    return [*facets, g, h, i, j, k]


PADDED_AT = next(p for p in range(200, 300) if base("2", p + 1) != "A" and base("2", p + LONG_LEN) != base("2", p + 1))
"""Where `k` deletes 299 bases of contig 2 behind a base of padding (`XY...` to `XY`): trimmed, its allele is `Y...` to
`Y` a base later (its REF's last base is not `Y`, so no suffix is trimmed), at `PADDED_AT + 1`, where `i` states an SNV
to `A`, which sorts before it. A cut at `PADDED_AT + 1` would read the deletion in the window before the SNV's, out of
the contig's order: `_core_end` holds it back."""
SNV_ALT = "A"


def test_a_long_record_is_handed_to_each_window_it_reaches(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM386: a record spanning more than `_LONG_RECORD` positions no longer holds back the cuts inside it. Cut inside
    a long deletion at every window size, `readings` and `consensus` give the whole contig's frame, summary, pairs and
    warnings, and its calls, support and warnings: the deletion stated once, in the window it starts in, and read as
    `covered` by the facets stating it at each allele inside it, in later windows; a facet silent on it reads its
    whole REF span over its blocks."""
    facets = long_grid(tmp_path, store)
    g, h, j = (fid(facets[n]) for n in (6, 7, 9))
    monkeypatch.setattr(W, "_LONG_RECORD", LONG)
    whole = read_with(facets, monkeypatch, WHOLE)
    finest = read_with(facets, monkeypatch, 1)
    starts = {start for windows in finest[2] for start, _ in windows}
    assert {SV_AT, *INSIDE} <= starts and not starts & {802, RIGHT}
    assert PADDED_AT + 1 not in {start for windows in finest[2][1:] for start, _ in windows}
    for at in INSIDE:
        assert reading(whole, at, g) == [("other", "covered")] and reading(whole, at, h) == [("other", "covered")]
    assert reading(whole, LONG_AT, j) == [("reference", "ref_block")]
    assert same_reading(finest, whole)
    for window in (2 * len(facets), 3 * len(facets), 5 * len(facets), 12 * len(facets)):
        assert same_reading(read_with(facets, monkeypatch, window), whole), window
    whole_c = consensus_with(facets, monkeypatch, WHOLE)
    for window in (1, 2 * len(facets), 5 * len(facets)):
        assert same_consensus(consensus_with(facets, monkeypatch, window), whole_c), window


def reading(result: tuple, pos: int, facet_id: str) -> list[tuple]:
    return result[1].filter((pl.col("pos") == pos) & (pl.col("facet_id") == facet_id)).select("state", "reading").rows()


def stating_carried(real):
    """`_contig_windows` whose windows state the records carried into them: the hand-off broken into a double count."""

    def windows(*args: object, **kwargs: object):
        for window in real(*args, **kwargs):
            yield window._replace(evidence=window.context)

    return windows


def test_each_hand_off_rule_is_needed(tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch) -> None:
    """The control: each part of the hand-off broken alone, at the finest windows, gives another frame than the whole
    contig's, and another consensus, at the edge it guards. Without the carried records the deletion's facets read
    nothing at the SNVs inside it; stating the carried records reads the deletion again in each later window (a
    second allele, a pair counted twice); reading only the blocks over the window loses `j`'s second block under the
    deletion's REF span."""
    facets = long_grid(tmp_path, store)
    g, j = fid(facets[6]), fid(facets[9])
    monkeypatch.setattr(W, "_LONG_RECORD", LONG)
    whole = read_with(facets, monkeypatch, WHOLE)
    whole_c = consensus_with(facets, monkeypatch, WHOLE)

    def unhanded(frame: pl.DataFrame, _carried: pl.DataFrame, _start: int) -> pl.DataFrame:
        return frame

    def window_only(_frames: list[pl.DataFrame], end: int | None) -> int | None:
        return end

    lost = read_with(facets, monkeypatch, 1, _hand_off=unhanded)
    assert not same_reading(lost, whole) and all(reading(lost, at, g) != [("other", "covered")] for at in INSIDE)
    assert not same_consensus(consensus_with(facets, monkeypatch, 1, _hand_off=unhanded), whole_c)
    with monkeypatch.context() as patch:
        patch.setattr(R, "_contig_windows", stating_carried(R._contig_windows))
        patch.setattr(C, "_contig_windows", stating_carried(C._contig_windows))
        doubled = read_with(facets, monkeypatch, 1)
        doubled_c = consensus_with(facets, monkeypatch, 1)
    assert not same_reading(doubled, whole) and doubled[1].filter(pl.col("pos") == LONG_AT).height > whole[1].filter(pl.col("pos") == LONG_AT).height
    assert not doubled[0].pairs.equals(whole[0].pairs)
    assert not same_consensus(doubled_c, whole_c) and doubled_c[0][1].filter(pl.col("pos") == LONG_AT).height > 1
    short = read_with(facets, monkeypatch, 1, _reach=window_only)
    assert not same_reading(short, whole) and reading(short, LONG_AT, j) != [("reference", "ref_block")]
    assert not same_consensus(consensus_with(facets, monkeypatch, 1, _reach=window_only), whole_c)
    # A long record holding no cut back past its start lets a cut fall where its trimmed allele lies: the padded
    # deletion is read before the SNV it sorts after.
    def at_start() -> pl.Expr:
        return pl.col("pos").cast(pl.Int64)

    def order(result: tuple) -> list[str]:
        return result[1].filter((pl.col("chrom") == "2") & (pl.col("pos") == PADDED_AT + 1)).unique("alt", maintain_order=True)["alt"].to_list()

    assert order(whole) == [SNV_ALT, base("2", PADDED_AT + 1)]
    early = read_with(facets, monkeypatch, 1, _core_end=at_start)
    assert PADDED_AT + 1 in {start for windows in early[2] for start, _ in windows}
    assert not same_reading(early, whole) and order(early) == [base("2", PADDED_AT + 1), SNV_ALT]
    assert not same_consensus(consensus_with(facets, monkeypatch, 1, _core_end=at_start), whole_c)
