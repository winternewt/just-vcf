"""What `liftover` takes from bcftools +liftover's recovery (D8, the pm's proposal items 3 to 5).

A synthetic pair of assemblies under tmp_path: contig 1's target is its source with single-base edits at
chosen positions, through one plus-strand block; contig 2's target is its source reverse-complemented, with
edits likewise, through one minus-strand block. Contig 3 is a run of `T`s one base longer on the target, the
chain's one-base gap inside it, so an indel there is judged by its haplotypes (RM335). Each row sits on its own
position, so the loader sees no pre-split site. Expected values are read off the construction and the source rows, never off the code's own
strings.

- RM353: a swapped row's dosage is ploidy minus dosage, for one ALT and a ploidy the genotype shows.
- RM354: a `*` beside a sequence ALT is carried as it is, and never compared with the target.
- RM352: where the target's REF is none of a row's alleles, it is added as REF and every allele kept as an ALT;
  `gl`, `gp` and `ad` stay over `source_alleles`, and `write_vcf` writes the added allele's slots as missing.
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
    '##INFO=<ID=XA,Number=A,Type=Integer,Description="Per-ALT, kept">',
    '##INFO=<ID=XU,Number=.,Type=String,Description="Undeclared count, kept">',
    '##FORMAT=<ID=XR,Number=R,Type=Integer,Description="Per-allele, kept">',
    '##FORMAT=<ID=XG,Number=G,Type=Integer,Description="Per-genotype, kept">',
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


def assemblies(tmp_path: Path, edits: dict[tuple[str, int], str]) -> tuple[ReferenceStore, str, str, Path]:
    """The store holding the source and a target with the source's bases and `edits` ((chrom, 1-based source pos)
    → base on the source's strand; contig 2's target stores it reverse-complemented), and the chain."""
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
    return store, source, target, chain


def lift(tmp_path: Path, records: list[str], edits: dict[tuple[str, int], str], extra=None, keep_fields: list[str] | None = None) -> tuple[dict, Lifted]:
    """Lift `records` to the target `assemblies` builds with `edits`. `extra` may change the resolved calls before
    the lift. Returns the source rows by id and the lift."""
    store, source, target, chain = assemblies(tmp_path, edits)
    vcf = tmp_path / "s.vcf"
    ordered = sorted(records, key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))
    vcf.write_text("\n".join([*HEADER, *ordered]) + "\n")
    resolved = resolve_ref(load(vcf, keep_fields=keep_fields) if keep_fields else load(vcf), store, collection=source)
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
    # `./.` writes two haplotypes: its ploidy is 2, though neither is called.
    "no_call_diploid": (75, "./.", "0.4", True),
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
    assert any(w.startswith("5 swapped row(s): dosage carried as ploidy minus dosage") for w in warnings), warnings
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


# RM352 --------------------------------------------------------------------------------------------------------


def third(*bases: str) -> str:
    """A base that is none of `bases` (the target's, where it matches no allele of the row)."""
    return other(*bases)


def added_records() -> tuple[list[str], dict[tuple[str, int], str]]:
    records, edits = [], {}

    def snv(name: str, chrom: str, pos: int, gt: str, fmt: str = "GT", values: str = "", info: str = ".") -> None:
        ref = s(chrom, pos)
        alt = other(ref)
        sample = gt if fmt == "GT" else f"{gt}:{values}"
        records.append(record(name, chrom, pos, ref, alt, sample, fmt, info))
        edits[(chrom, pos)] = third(ref, alt)

    snv("het", "1", 200, "0/1", "GT:AD:PL:GP:DS", "7,5:30,0,50:0.01,0.9,0.09:0.9", "CN=3")
    snv("hom", "1", 210, "1/1")
    snv("haploid", "1", 220, "1", "GT:AD:PL", "0,9:40,0")
    snv("minus", "2", 60, "0/1")
    # `*` beside the ALT keeps its slot after the two the row names (RM354).
    ref = s("1", 230)
    records.append(record("star", "1", 230, ref, f"{other(ref)},*", "1/2"))
    edits[("1", 230)] = third(ref, other(ref))
    # A minus-strand deletion: re-anchored, and the base it deletes on the source written otherwise on the target.
    records.append(record("deletion_minus", "2", 80, s("2", 80, 2), s("2", 80), "0/1"))
    edits[("2", 81)] = third(s("2", 81))
    # Controls: a target base of N is no allele to add, and a row with no ALT is D9's, not this rule's (RM355
    # derives it: the target's base REF, the source's ALT).
    ref = s("1", 240)
    records.append(record("target_n", "1", 240, ref, other(ref), "0/1"))
    edits[("1", 240)] = "N"
    records.append(record("no_alt", "1", 250, s("1", 250), ".", "0/0"))
    edits[("1", 250)] = third(s("1", 250))
    return records, edits


def test_the_targets_base_is_added_as_ref_where_it_matches_no_allele(tmp_path: Path) -> None:
    """`G>C` 0/1 on a target `A` is `A>G,C` 1/2: the same two bases, the genotype naming no allele the caller did
    not weigh. REF is the target's (charter 10); every allele the row had is kept, in its order, after it. The
    vectors stay over `source_alleles`, so nothing is invented for the added allele, and a dosage counting one ALT of
    what are now two is withheld; INFO CN, one per ALT, gains a missing slot for the old REF."""
    records, edits = added_records()
    source, lifted = lift(tmp_path, records, edits)
    calls, report = by_id(lifted.loaded.calls.collect()), by_id(lifted.report.collect())
    assert {name: r["lift_reason"] for name, r in report.items()} == {
        **{name: None for name in ("het", "hom", "haploid", "minus", "star", "deletion_minus")},
        "target_n": "ref_mismatch_after_lift",
        "no_alt": None,
    }
    # The row with no ALT lifts by D9's rule (step 3a), never by this one: one ALT, the source's base, no added REF.
    no_alt = calls.pop("no_alt")
    assert (no_alt["ref"], no_alt["alts"], no_alt["gt"], no_alt["evidence_basis"]) == (edits[("1", 250)], [s("1", 250)], [1, 1], "ref_block")
    assert (report["no_alt"]["lift_ref_added"], report["no_alt"]["lift_derived"]) == (False, True)
    for name, row in calls.items():
        parent = source[name]
        assert report[name]["lift_derived"] is False and row["evidence_basis"] == "assay", name
        assert report[name]["lift_swapped"] is False and report[name]["lift_ref_added"] is True, name
        # The target's REF, then the parent's REF and ALTs as the target's strand reads them (the re-anchored
        # deletion is checked on its own below).
        if name != "deletion_minus":
            minus = report[name]["lift_strand"] == "-"
            assert row["alts"] == [revcomp(a) if minus and a != "*" else a for a in [parent["ref"], *parent["alts"]]], name
        assert row["gt"] == [g + 1 for g in parent["gt"]], name
        alleles = [row["ref"], *row["alts"]]
        assert [alleles[g] for g in row["gt"]] == row["gt_alleles"], name
        assert row["ref"] not in row["gt_alleles"], name
        for column in ("gl", "gp", "ad", "source_alleles"):
            expected = parent[column]
            if column == "source_alleles" and expected is not None and report[name]["lift_strand"] == "-":
                expected = [revcomp(allele) for allele in expected]
            assert row[column] == expected, (name, column)
    het = calls["het"]
    assert (het["ref"], het["alts"], het["gt"]) == (edits[("1", 200)], [s("1", 200), source["het"]["alts"][0]], [1, 2])
    assert het["dosage"] is None and source["het"]["dosage"] is not None
    assert het["alt_copy_numbers"] == [None, *source["het"]["alt_copy_numbers"]]
    assert calls["haploid"]["gt"] == [2]
    minus = calls["minus"]
    assert (minus["ref"], minus["alts"]) == (revcomp(edits[("2", 60)]), [revcomp(s("2", 60)), revcomp(source["minus"]["alts"][0])])
    assert calls["star"]["alts"][2] == "*" and calls["star"]["gt"] == [2, 3]
    # Re-anchored on the base before the image of the deleted base: REF is the target's two bases there.
    deletion = calls["deletion_minus"]
    stored = revcomp("".join(edits.get(("2", i + 1), b) for i, b in enumerate(S2)))
    anchor_pos = len(S2) - 81
    assert deletion["pos"] == anchor_pos and deletion["ref"] == stored[anchor_pos - 1 : anchor_pos + 1]
    anchor = deletion["ref"][0]
    assert deletion["alts"] == [anchor + revcomp(s("2", 81)), anchor]
    warnings = lifted.loaded.warnings
    assert any(w.startswith("6 lifted row(s) had a target REF that is none of their alleles") for w in warnings), warnings


@pytest.mark.parametrize("chrom", ["1", "2"], ids=["plus", "minus"])
def test_a_hom_ref_call_naming_an_alt_gains_the_targets_ref_and_is_marked_derived(tmp_path: Path, chrom: str) -> None:
    """A `0/0` naming an ALT, over a base the target writes as neither, lifts by RM352's rule: the target's REF added,
    the source's REF and ALT after it, `1/1`. Every haplotype is the source's REF, so the row restates a reference
    call against the target, and step 3a (D9) marks such a row `ref_block`, never `assay`, which would read as a
    caller's hom-ALT call. The report says both `lift_ref_added` (the alleles are RM352's) and `lift_derived`.
    Controls on the same rule: a `0/1`, a `1/1` and a half-called `0/.` with their REF added stay `assay`, not
    derived; a `0/.` with no ALT is neither rule's and stays behind."""
    records, edits = [], {}
    cases = {"hom_ref": (40, "0/0:9,0"), "het": (50, "0/1:4,5"), "hom_alt": (60, "1/1:0,8"), "half": (70, "0/.:3,0")}
    for name, (pos, sample) in cases.items():
        ref, alt = s(chrom, pos), other(s(chrom, pos))
        records.append(record(name, chrom, pos, ref, alt, sample, "GT:AD"))
        edits[(chrom, pos)] = third(ref, alt)
    records.append(record("half_no_alt", chrom, 80, s(chrom, 80), ".", "0/."))
    edits[(chrom, 80)] = third(s(chrom, 80))
    source, lifted = lift(tmp_path, records, edits)
    calls, report = by_id(lifted.loaded.calls.collect()), by_id(lifted.report.collect())
    assert {name: (r["lift_reason"], r["lift_ref_added"], r["lift_derived"]) for name, r in report.items()} == {
        "hom_ref": (None, True, True),
        "het": (None, True, False),
        "hom_alt": (None, True, False),
        "half": (None, True, False),
        "half_no_alt": ("ref_mismatch_after_lift", None, None),
    }
    assert {name: row["evidence_basis"] for name, row in calls.items()} == {"hom_ref": "ref_block", "het": "assay", "hom_alt": "assay", "half": "assay"}
    minus = chrom == "2"
    row, parent = calls["hom_ref"], source["hom_ref"]
    lifted_ref = revcomp(parent["ref"]) if minus else parent["ref"]
    target = revcomp(edits[(chrom, 40)]) if minus else edits[(chrom, 40)]
    assert (row["ref"], row["alts"], row["gt"], row["gt_alleles"]) == (target, [lifted_ref, revcomp(parent["alts"][0]) if minus else parent["alts"][0]], [1, 1], [lifted_ref] * 2)
    assert row["ad"] == parent["ad"]
    assert any(w.startswith("1 0/0 record(s) naming an ALT lifted with the target's REF added") for w in lifted.loaded.warnings), lifted.loaded.warnings
    # Written, the mark is INFO JUST_VCF_EVIDENCE and reads back; AD is written as on any added row, a missing first value.
    written = write_vcf(lifted.loaded, tmp_path / "lifted.vcf")
    back = by_id(load(written.path).calls.collect())
    assert {name: r["evidence_basis"] for name, r in back.items()} == {name: r["evidence_basis"] for name, r in calls.items()}
    assert back["hom_ref"]["ad"] == [None, *parent["ad"]] and back["hom_ref"]["gt"] == [1, 1]


def test_write_vcf_writes_the_added_alleles_slots_as_missing(tmp_path: Path) -> None:
    """The vectors are indexed over `source_alleles`, which are the written ALTs on an added row: AD gains a
    missing value for the added REF, and GL and GP are re-placed into VCF's genotype order over one more allele, every
    genotype holding the added allele missing. Read back, each value is where its genotype now is."""
    records, edits = added_records()
    _, lifted = lift(tmp_path, records, edits)
    calls = by_id(lifted.loaded.calls.collect())
    written = write_vcf(lifted.loaded, tmp_path / "lifted.vcf")
    back = by_id(load(written.path).calls.collect())
    het, haploid = calls["het"], calls["haploid"]
    # Diploid over three alleles: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2; the source's G/G, G/C, C/C are 1/1, 1/2, 2/2.
    assert back["het"]["ad"] == [None, *het["ad"]]
    assert len(back["het"]["gl"]) == 6 and len(back["het"]["gp"]) == 6
    assert [back["het"]["gl"][i] for i in (0, 1, 3)] == [None, None, None]
    assert [back["het"]["gl"][i] for i in (2, 4, 5)] == pytest.approx(het["gl"])
    assert [back["het"]["gp"][i] for i in (0, 1, 3)] == [None, None, None]
    assert [back["het"]["gp"][i] for i in (2, 4, 5)] == pytest.approx(het["gp"])
    # Haploid over three alleles: 0, 1, 2.
    assert back["haploid"]["ad"] == [None, *haploid["ad"]]
    assert back["haploid"]["gl"][0] is None and back["haploid"]["gl"][1:] == pytest.approx(haploid["gl"])
    assert back["het"]["source_alleles"] == [het["ref"], *het["alts"]]
    assert not any("GL/GP/AD indexed over another allele list" in w for w in written.warnings), written.warnings


def test_an_array_rows_alts_are_derived_again_against_the_added_ref(tmp_path: Path) -> None:
    """An array row states no REF, so its ALTs are the genotype's alleles other than REF, sorted, as `resolve_ref`
    derives them. Where the target's base is neither of a genotype's alleles, they are derived again against it,
    as on a swap: `GC` on a target `A` is `A>C,G`. Its old REF is no allele of the genotype, so it is no ALT."""
    het, hom = 300, 310
    het_gt, hom_gt = s("1", het) + other(s("1", het)), other(s("1", hom)) * 2
    edits = {("1", het): third(*het_gt), ("1", hom): third(s("1", hom), hom_gt[0])}
    store, source, target, chain = assemblies(tmp_path, edits)
    path = tmp_path / "genome.txt"
    path.write_text(
        "# This data file generated by 23andMe at: Wed Apr 11 08:10:59 2018\n"
        "# We are using reference human assembly build 37 (also known as Annotation Release 104).\n"
        f"# rsid\tchromosome\tposition\tgenotype\nrs{het}\t1\t{het}\t{het_gt}\nrs{hom}\t1\t{hom}\t{hom_gt}\n"
    )
    lifted = liftover(resolve_ref(load(path), store, collection=source), chain, store, target=target)
    report, calls = by_id(lifted.report.collect()), by_id(lifted.loaded.calls.collect())
    assert {name: (r["lift_reason"], r["lift_ref_added"]) for name, r in report.items()} == {f"rs{het}": (None, True), f"rs{hom}": (None, True)}
    for name, row in calls.items():
        assert row["ref"] == edits[("1", int(name[2:]))]
        assert row["alts"] == sorted(set(row["gt_alleles"]) - {row["ref"]}), name
        assert [[row["ref"], *row["alts"]][g] for g in row["gt"]] == row["gt_alleles"], name
    assert calls[f"rs{hom}"]["alts"] == [hom_gt[0]] and calls[f"rs{hom}"]["gt"] == [1, 1]


def test_kept_lists_on_an_added_row_gain_a_missing_slot_for_the_added_ref(tmp_path: Path) -> None:
    """`keep_fields` lists follow the alleles as the vectors do, but are shifted in the frame (they are no
    `source_alleles` vector): a Number R list has no value for the added REF, a Number A list none for the old REF
    now ALT 1, and a FORMAT Number G list keeps a value only for genotypes of the row's own alleles, every genotype
    holding the added REF missing. A list of no declared count is withheld, as on a swap; a scalar stands."""
    ref, alt = s("1", 260), other(s("1", 260))
    sample = "0/1:4,6:10,20,30"
    records = [record("kept", "1", 260, ref, alt, sample, "GT:XR:XG", "XA=7;XU=a,b")]
    keep = ["info.XA", "info.XU", "format.XR", "format.XG"]
    source, lifted = lift(tmp_path, records, {("1", 260): third(ref, alt)}, keep_fields=keep)
    (row,) = lifted.loaded.calls.collect().iter_rows(named=True)
    before, after = source["kept"]["extra"], row["extra"]
    assert row["alts"] == [ref, alt] and row["gt"] == [1, 2]
    assert after["format.XR"] == [None, *before["format.XR"]]
    assert after["info.XA"] == [None, *before["info.XA"]]
    # Diploid over three alleles: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2; the source's 0/0, 0/1, 1/1 are now 1/1, 1/2, 2/2.
    assert after["format.XG"] == [None, None, before["format.XG"][0], None, before["format.XG"][1], before["format.XG"][2]]
    assert after["info.XU"] is None and before["info.XU"] is not None
    assert any("withheld" in w and "the target's REF was added" in w for w in lifted.loaded.warnings), lifted.loaded.warnings
