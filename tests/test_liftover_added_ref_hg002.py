"""RM352 on real data: HG002's rows lifted with the target's REF added, checked against GIAB's GRCh38 benchmark.

Opt-in, as `tests/test_liftover_gap_base_hg002.py`: GIAB HG002 v4.2.1's GRCh37 and GRCh38 benchmark VCFs and their
confident regions in `JUST_VCF_GIAB_DIR` (a VCF may be a cut of the contigs used), a store holding GRCh37 and GRCh38
(`JUST_VCF_TEST_REFERENCE_DIR`) and UCSC's hg19ToHg38 chain (`JUST_VCF_TEST_CHAIN_DIR`). Public data only; counts
only, no record is printed.

The GRCh37 benchmark, cut to the autosomes the store holds once in both assemblies, is lifted. Every row the lift
gives an added REF (the report's `lift_ref_added`) whose REF span is confident on GRCh37 is spelled on GRCh38 over a
window around it, grown until no record of either side crosses its edge, twice: from the lifted facet's calls in the
window and from the GRCh38 benchmark's records there, each over the target's sequence. Unphased: every assignment of
a het record's alleles to the two copies is tried on both sides, and the row agrees where some pair of copies is the
same. A window not inside GRCh38's confident regions is not compared.

What it shows (measured 2026-12-24 on chr21 and chr22): most added rows that can be compared agree. The control is
the same window without the lifted row, what the code before RM352 left there: it must disagree at every compared
row, so the check can fail and the added row carries what agrees. A second control, every swapped row, shows the
spelling agrees where the lift is long established.
"""

import gzip
from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, liftover, load, resolve_ref

CHAIN = "hg19ToHg38.over.chain.gz"
VCF37, VCF38 = "HG002_GRCh37_*v4.2.1*benchmark*.vcf.gz", "HG002_GRCh38_*v4.2.1*benchmark*.vcf.gz"
BED37, BED38 = "HG002_GRCh37_*v4.2.1*benchmark*.bed", "HG002_GRCh38_*v4.2.1*benchmark*.bed"
PAD = 25
"""Bases of GRCh38 either side of a lifted row's position in the first window."""

Record = tuple[int, str, list[str], list[int | None]]
"""0-based position, REF, ALTs, GT indices."""


def _one(directory: Path, pattern: str) -> Path:
    found = sorted(directory.glob(pattern))
    if not found:
        pytest.skip(f"{directory} holds no {pattern}")
    return found[0]


def _bed(path: Path, contigs: list[str]) -> dict[str, tuple[list[int], list[int]]]:
    found = defaultdict(list)
    for line in path.read_text().splitlines():
        chrom, start, end = line.split("\t")[:3]
        chrom = chrom.removeprefix("chr")
        if chrom in contigs:
            found[chrom].append((int(start), int(end)))
    return {chrom: ([s for s, _ in sorted(found[chrom])], [e for _, e in sorted(found[chrom])]) for chrom in contigs}


def _inside(regions: dict[str, tuple[list[int], list[int]]], chrom: str, lo: int, hi: int) -> bool:
    starts, ends = regions[chrom]
    index = bisect_right(starts, lo) - 1
    return index >= 0 and hi <= ends[index]


def _records(path: Path, contigs: list[str]) -> dict[str, list[Record]]:
    found = defaultdict(list)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom = fields[0].removeprefix("chr")
            if chrom not in contigs:
                continue
            gt = fields[9].split(":")[0].replace("|", "/").split("/")
            found[chrom].append((int(fields[1]) - 1, fields[3].upper(), [a.upper() for a in fields[4].split(",")], [None if g == "." else int(g) for g in gt]))
    return {chrom: sorted(found[chrom]) for chrom in contigs}


def _cut(path: Path, contigs: list[str], out: Path) -> Path:
    """The GRCh37 benchmark's header and its records on `contigs`."""
    with gzip.open(path, "rt") as source, out.open("w") as sink:
        for line in source:
            if line.startswith("##contig"):
                if any(f"ID={chrom}," in line or f"ID=chr{chrom}," in line for chrom in contigs):
                    sink.write(line)
            elif line.startswith("#") or line.split("\t", 1)[0].removeprefix("chr") in contigs:
                sink.write(line)
    return out


def _within(rows: list[Record], lo: int, hi: int) -> list[Record]:
    return [row for row in rows if row[0] < hi and row[0] + len(row[1]) > lo]


def _copies(seq: str, lo: int, hi: int, records: list[Record]) -> set[tuple[str, str]] | None:
    """Every unordered pair of copies `records` spell over `seq[lo:hi]`; None where one is not spellable (a missing
    or non-diploid GT, a symbolic allele, records that overlap)."""
    choices = []
    for _, ref, alts, gt in records:
        if None in gt or len(gt) != 2 or any(not set(allele) <= set("ACGTN") for allele in alts):
            return None
        alleles = [ref, *alts]
        first, second = alleles[gt[0]], alleles[gt[1]]
        choices.append([(first, second), (second, first)] if first != second else [(first, second)])
    pairs = set()
    for pick in product(*choices):
        copies = []
        for side in (0, 1):
            text, at = [], lo
            for (pos, ref, _, _), alleles in zip(records, pick):
                if pos < at:
                    return None
                text += [seq[at:pos], alleles[side]]
                at = pos + len(ref)
            copies.append("".join(text) + seq[at:hi])
        pairs.add(tuple(sorted(copies)))
    return pairs


def test_hg002_rows_lifted_with_an_added_ref_agree_with_grch38(giab_dir: Path, test_reference_dir: Path, test_chain_dir: Path, tmp_path: Path) -> None:
    vcf37, vcf38, bed37, bed38 = (_one(giab_dir, pattern) for pattern in (VCF37, VCF38, BED37, BED38))
    chain = test_chain_dir / CHAIN
    if not chain.is_file():
        pytest.skip(f"{chain} is absent")
    store = ReferenceStore.open(test_reference_dir)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    if not {"GRCh37", "GRCh38"} <= set(by_label):
        pytest.skip(f"{test_reference_dir} holds no GRCh37 and GRCh38 collections")
    held = [{chrom: one[0] for chrom, one in store.contigs_by_chrom(by_label[label]).items() if len(one) == 1} for label in ("GRCh37", "GRCh38")]
    theirs = _records(vcf38, [chrom for chrom in (str(n) for n in range(1, 23)) if chrom in held[0] and chrom in held[1]])
    contigs = [chrom for chrom, rows in theirs.items() if rows]
    if not contigs:
        pytest.skip("no autosome is held in both assemblies by the store and has records in the GRCh38 VCF")
    resolved = resolve_ref(load(_cut(vcf37, contigs, tmp_path / "grch37.vcf")), store, collection=by_label["GRCh37"])
    lifted = liftover(resolved, chain, store, target=by_label["GRCh38"])
    report = lifted.report.collect()
    sequence = {chrom: store.fetch(held[1][chrom], [(0, held[1][chrom].length)])[0].upper() for chrom in contigs}
    mine: dict[str, list[Record]] = defaultdict(list)
    for chrom, pos, ref, alts, gt in lifted.loaded.calls.collect().select("chrom", "pos", "ref", "alts", "gt").iter_rows():
        mine[chrom].append((pos - 1, ref.upper(), [a.upper() for a in alts], list(gt) if gt is not None else [None]))
    mine = {chrom: sorted(rows) for chrom, rows in mine.items()}
    regions37, regions38 = _bed(bed37, contigs), _bed(bed38, contigs)

    def judged(rows: pl.DataFrame) -> tuple[Counter[str], Counter[str]]:
        """Per row: agrees, differs, or why it is not compared; and the control, the window without the row."""
        verdicts, control = Counter(), Counter()
        for chrom, pos, ref, lift_chrom, lift_pos in rows.select("chrom", "pos", "ref", "lift_chrom", "lift_pos").iter_rows():
            if not _inside(regions37, chrom, pos - 1, pos - 1 + len(ref)):
                verdicts["not confident on GRCh37"] += 1
                continue
            ours, bench = mine.get(lift_chrom, []), theirs.get(lift_chrom, [])
            lo, hi = lift_pos - 1 - PAD, lift_pos + PAD
            while True:
                found = _within(ours, lo, hi) + _within(bench, lo, hi)
                grown = min([lo, *(p for p, *_ in found)]), max([hi, *(p + len(r) for p, r, *_ in found)])
                if grown == (lo, hi):
                    break
                lo, hi = grown[0] - 1, grown[1] + 1
            if not _inside(regions38, lift_chrom, lo, hi):
                verdicts["not confident on GRCh38"] += 1
                continue
            stated, truth = _copies(sequence[lift_chrom], lo, hi, _within(ours, lo, hi)), _copies(sequence[lift_chrom], lo, hi, _within(bench, lo, hi))
            if stated is None or truth is None:
                verdicts["not comparable"] += 1
                continue
            verdicts["agrees" if stated & truth else "differs"] += 1
            without = _copies(sequence[lift_chrom], lo, hi, [row for row in _within(ours, lo, hi) if row[0] != lift_pos - 1])
            control["agrees" if without is not None and without & truth else "differs"] += 1
        return verdicts, control

    added, without = judged(report.filter(pl.col("lift_ref_added").fill_null(False)))
    compared = added["agrees"] + added["differs"]
    assert compared > 0, added
    # Most added rows agree with the benchmark; without them, none does.
    assert added["agrees"] > added["differs"], added
    assert without == Counter({"differs": compared}), without
    swapped, _ = judged(report.filter(pl.col("lift_swapped").fill_null(False)))
    assert swapped["agrees"] >= 0.99 * (swapped["agrees"] + swapped["differs"]), swapped
