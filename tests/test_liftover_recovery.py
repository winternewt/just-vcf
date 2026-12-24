"""What `liftover` takes from bcftools +liftover's recovery (D8, the pm's proposal items 3 to 5).

A synthetic pair of assemblies under tmp_path: contig 1's target is its source with single-base edits at
chosen positions, through one plus-strand block; contig 2's target is its source reverse-complemented, with
edits likewise, through one minus-strand block. Contig 3 is a run of `T`s one base longer on the target, the
chain's one-base gap inside it, so an indel there is judged by its haplotypes (RM335). Each row sits on its own
position, so the loader sees no pre-split site. Expected values are read off the construction and the source rows, never off the code's own
strings.

- RM353: a swapped row's dosage is ploidy minus dosage, for one ALT and a ploidy the genotype shows.
- RM354: a `*` beside a sequence ALT is carried as it is, and never compared with the target.
"""

import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Lifted, Loaded, ReferenceStore, liftover, load, normalize, resolve_ref, write_vcf

rng = random.Random(352)


def random_bases(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


def other(*bases: str) -> str:
    return next(b for b in "ACGT" if b not in bases)


S1 = random_bases(400)
S2 = random_bases(200)
# Flanks that cannot extend the run: the base before it is G, the base after it A.
LEFT3, RIGHT3 = random_bases(59) + "G", "A" + random_bases(60)
RUN0 = len(LEFT3)
"""0-based source position of contig 3's first T; its G is at 1-based `RUN0`."""
S3, T3 = LEFT3 + "T" * 4 + RIGHT3, LEFT3 + "T" * 5 + RIGHT3

HEADER = [
    "##fileformat=VCFv4.2",
    f"##contig=<ID=1,length={len(S1)}>",
    f"##contig=<ID=2,length={len(S2)}>",
    f"##contig=<ID=3,length={len(S3)}>",
    '##INFO=<ID=CN,Number=A,Type=Integer,Description="Copy number per ALT">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
    '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posteriors">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

CHAIN = "\n".join(
    [
        f"chain 100 1 {len(S1)} + 0 {len(S1)} 1 {len(S1)} + 0 {len(S1)} 1",
        f"{len(S1)}",
        "",
        f"chain 90 2 {len(S2)} + 0 {len(S2)} 2 {len(S2)} - 0 {len(S2)} 2",
        f"{len(S2)}",
        "",
        f"chain 80 3 {len(S3)} + 0 {len(S3)} 3 {len(T3)} + 0 {len(T3)} 3",
        f"{RUN0 + 2} 0 1",
        f"{len(S3) - RUN0 - 2}",
        "",
    ]
)


def s(chrom: str, pos: int, length: int = 1) -> str:
    seq = {"1": S1, "2": S2, "3": S3}[chrom]
    return seq[pos - 1 : pos - 1 + length]


def record(name: str, chrom: str, pos: int, ref: str, alt: str, sample: str, fmt: str = "GT", info: str = ".") -> str:
    return f"{chrom}\t{pos}\t{name}\t{ref}\t{alt}\t50\tPASS\t{info}\t{fmt}\t{sample}"


def lift(tmp_path: Path, records: list[str], edits: dict[tuple[str, int], str], extra=None) -> tuple[dict, Lifted]:
    """Lift `records` to a target holding the source's bases with `edits` ((chrom, 1-based source pos) → base on
    the source's strand; contig 2's target stores it reverse-complemented). `extra` may change the resolved
    calls before the lift. Returns the source rows by id and the lift."""
    t1, t2 = list(S1), list(S2)
    for (chrom, pos), base in edits.items():
        (t1 if chrom == "1" else t2)[pos - 1] = base
    store = ReferenceStore.open(tmp_path / "store")
    fasta = tmp_path / "s.fa"
    fasta.write_text(f">1\n{S1}\n>2\n{S2}\n>3\n{S3}\n")
    source = store.add_fasta(fasta, assembly_label="GRCh37")
    fasta = tmp_path / "t.fa"
    fasta.write_text(f">1\n{''.join(t1)}\n>2\n{revcomp(''.join(t2))}\n>3\n{T3}\n")
    target = store.add_fasta(fasta, assembly_label="GRCh38")
    chain = tmp_path / "s_to_t.chain"
    chain.write_text(CHAIN)
    vcf = tmp_path / "s.vcf"
    ordered = sorted(records, key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))
    vcf.write_text("\n".join([*HEADER, *ordered]) + "\n")
    resolved = resolve_ref(load(vcf), store, collection=source)
    if extra is not None:
        resolved = extra(resolved)
    return by_id(resolved.calls.collect()), liftover(resolved, chain, store, target=target)


def by_id(frame: pl.DataFrame) -> dict[str, dict]:
    return {r["ids"][0]: r for r in frame.iter_rows(named=True)}


# RM353 --------------------------------------------------------------------------------------------------------

DOSAGE_CASES = {
    # name: (position on contig 1, GT, DS, carried as ploidy - DS)
    "diploid": (20, "0/1", "0.3", True),
    "haploid": (30, "1", "0.9", True),
    "triploid": (40, "0/1/1", "2.2", True),
    "no_genotype": (50, ".", "0.5", False),
    "past_ploidy": (60, "0/1", "2.5", False),
    "haploid_past_ploidy": (70, "0", "1.5", False),
}


def dosage_records() -> tuple[list[str], dict[tuple[str, int], str]]:
    records, edits = [], {}
    for name, (pos, gt, ds, _) in DOSAGE_CASES.items():
        alt = other(s("1", pos))
        records.append(record(name, "1", pos, s("1", pos), alt, f"{gt}:{ds}", "GT:DS"))
        edits[("1", pos)] = alt
    # Not swapped: the dosage carries as it was (the control for the rule being a swap's).
    records.append(record("kept", "1", 80, s("1", 80), other(s("1", 80)), "0/1:0.4", "GT:DS"))
    # Swapped on a minus-strand block: the strand changes no count.
    alt = other(s("2", 100))
    records.append(record("minus", "2", 100, s("2", 100), alt, "0/1:0.6", "GT:DS"))
    edits[("2", 100)] = alt
    # Two ALTs, the target's base the first: the loader keeps no DS on such a site, so it is set below.
    alt1, alt2 = other(s("1", 90)), other(s("1", 90), other(s("1", 90)))
    records.append(record("two_alts", "1", 90, s("1", 90), f"{alt1},{alt2}", "1/2"))
    edits[("1", 90)] = alt1
    return records, edits


def with_two_alts_dosage(resolved):
    calls = resolved.calls.with_columns(
        pl.when(pl.col("ids").list.first() == "two_alts").then(pl.lit(0.7, dtype=pl.Float32)).otherwise(pl.col("dosage")).alias("dosage")
    )
    return Loaded(facets=resolved.facets, calls=calls, blocks=resolved.blocks)


def test_a_swapped_rows_dosage_is_ploidy_minus_dosage_where_one_alt_and_the_ploidy_are_known(tmp_path: Path) -> None:
    """DS counts copies of the ALT. After a swap the ALT is the old REF, so the count is the genotype's length
    less the old count: `0/1` DS 0.3 is 1.7, haploid `1` DS 0.9 is 0.1 (never 2 - 0.9: no ploidy of 2 is
    assumed), triploid `0/1/1` DS 2.2 is 0.8. A row whose genotype is `.` shows no ploidy, and a dosage past
    its ploidy contradicts the genotype: both withheld, as is a row with two ALTs, whose one DS counted one of them."""
    records, edits = dosage_records()
    source, lifted = lift(tmp_path, records, edits, with_two_alts_dosage)
    calls, report = by_id(lifted.loaded.calls.collect()), by_id(lifted.report.collect())
    assert {name for name, r in report.items() if r["lift_reason"] is not None} == set()
    assert {name for name, r in report.items() if r["lift_swapped"]} == set(report) - {"kept"}
    assert all(source[name]["dosage"] is not None for name in calls)
    for name, (_, _, _, carried) in DOSAGE_CASES.items():
        if carried:
            ploidy = len(source[name]["gt"])
            assert calls[name]["dosage"] == pytest.approx(ploidy - source[name]["dosage"], abs=1e-6), name
        else:
            assert calls[name]["dosage"] is None, name
    assert calls["haploid"]["dosage"] == pytest.approx(1 - source["haploid"]["dosage"], abs=1e-6)
    assert calls["kept"]["dosage"] == source["kept"]["dosage"]
    assert calls["minus"]["dosage"] == pytest.approx(2 - source["minus"]["dosage"], abs=1e-6)
    assert calls["two_alts"]["dosage"] is None
    warnings = lifted.loaded.warnings
    assert any(w.startswith("4 swapped row(s): dosage carried as ploidy minus dosage") for w in warnings), warnings
    assert any(w.startswith("4 swapped row(s): dosage withheld") for w in warnings), warnings


# RM354 --------------------------------------------------------------------------------------------------------


def star_records() -> tuple[list[str], dict[tuple[str, int], str]]:
    alt, swap_alt = other(s("1", 100)), other(s("1", 110))
    # On contig 2 the source's A>AT is, reverse-complemented, a padded indel ending in its old padding base.
    minus_ref = s("2", 150)
    records = [
        record("star_plus", "1", 100, s("1", 100), f"{alt},*", "1/2"),
        record("star_swap", "1", 110, s("1", 110), f"{swap_alt},*", "1/2"),
        record("star_minus_indel", "2", 150, minus_ref, f"{minus_ref}T,*", "1/2"),
        record("star_repeat", "3", RUN0, "G", "GT,*", "1/2"),
        # An MNV across the run's gap, its change on the base before the G: lifted across the gap (step 2b).
        record("star_gap", "3", RUN0 - 1, s("3", RUN0 - 1, 7), other(s("3", RUN0 - 1)) + s("3", RUN0, 6) + ",*", "1/2"),
        # Controls: a `*` with no sequence ALT beside it, and `<*>`, are still no allele the lift reads.
        record("star_alone", "1", 120, s("1", 120), "*", "0/1"),
        record("any_allele", "1", 130, s("1", 130), f"{other(s('1', 130))},<*>", "0/1"),
    ]
    return records, {("1", 110): swap_alt}


def test_a_star_beside_a_sequence_alt_is_carried_and_never_compared(tmp_path: Path) -> None:
    """`*` (the allele a deletion upstream spans) has no bases of its own to compare or complement: it is carried
    in its slot, the genotype indexing it as before, on a kept row, a swapped one, a minus-strand indel (which
    is still re-anchored: its sequence alleles share their padding base) and an indel judged by its haplotypes in
    a repeat. A `*` with no sequence ALT beside it, and `<*>`, stay behind as before."""
    records, edits = star_records()
    source, lifted = lift(tmp_path, records, edits)
    calls, report = by_id(lifted.loaded.calls.collect()), by_id(lifted.report.collect())
    reasons = {name: r["lift_reason"] for name, r in report.items()}
    assert reasons == {
        "star_plus": None,
        "star_swap": None,
        "star_minus_indel": None,
        "star_repeat": None,
        "star_gap": None,
        "star_alone": "allele_not_sequence",
        "any_allele": "allele_not_sequence",
    }
    plus = calls["star_plus"]
    assert (plus["ref"], plus["alts"], plus["gt"]) == (s("1", 100), [source["star_plus"]["alts"][0], "*"], [1, 2])
    swap = calls["star_swap"]
    assert report["star_swap"]["lift_swapped"] is True
    assert (swap["ref"], swap["alts"], swap["gt"]) == (edits[("1", 110)], [s("1", 110), "*"], [0, 2])
    # Reverse-complemented and re-anchored on the target's base before the span: the image of source base 151.
    minus = calls["star_minus_indel"]
    anchor_pos = len(S2) - 150
    anchor = revcomp(S2)[anchor_pos - 1]
    assert (minus["pos"], minus["ref"], minus["alts"]) == (anchor_pos, anchor, [anchor + revcomp(s("2", 150) + "T")[:-1], "*"])
    assert minus["gt"] == [1, 2] and minus["gt_alleles"] == [minus["alts"][0], "*"]
    # The person's five Ts are the target's run: REF and the insertion swap, `*` keeps its slot.
    repeat = calls["star_repeat"]
    assert report["star_repeat"]["lift_swapped"] is True
    assert (repeat["pos"], repeat["ref"], repeat["alts"], repeat["gt"]) == (RUN0, "GT", ["G", "*"], [0, 2])
    # Across the gap every sequence allele takes the target's fifth T; `*` takes nothing.
    gap = calls["star_gap"]
    assert (gap["pos"], gap["ref"], gap["alts"], gap["gt"]) == (RUN0 - 1, T3[RUN0 - 2 : RUN0 + 6], [other(s("3", RUN0 - 1)) + T3[RUN0 - 1 : RUN0 + 6], "*"], [1, 2])
    for name in ("star_plus", "star_swap", "star_minus_indel", "star_repeat", "star_gap"):
        row = calls[name]
        alleles = [row["ref"], *row["alts"]]
        assert [alleles[g] for g in row["gt"]] == row["gt_alleles"], name

    # The lifted rows normalize (split per ALT, as any multi-allelic site) and round-trip through the writer with their `*`.
    normalized = normalize(lifted.loaded, tmp_path / "store").calls.collect()
    assert set(normalized.filter(pl.col("alts").list.contains("*"))["ids"].list.first()) == set(calls)
    out = tmp_path / "lifted.vcf"
    write_vcf(lifted.loaded, out)
    back = by_id(load(out).calls.collect())
    assert {name: back[name]["alts"] for name in calls} == {name: calls[name]["alts"] for name in calls}
