"""RM337: an indel whose room in a repeat runs past the edge of the chain that lifts it.

Step 2c judges an indel by its haplotypes only where its room (every place its change could equally sit,
a flank base either side) meets a gap of one chain. A room that runs past the first or last block of every
chain holding the row's REF span meets no such gap, so the row lifts by step 2 as written, and where the
assemblies' repeat differs across that edge the genotype can be the one RM335 fixed elsewhere.

This opt-in check counts such rows on real data: GIAB HG002 v4.2.1 on GRCh37 (`JUST_VCF_GIAB_DIR`), the
GRCh37 sequence of a reference store (`JUST_VCF_TEST_REFERENCE_DIR`, which may hold only some contigs) and
UCSC's hg19ToHg38 chain (`JUST_VCF_TEST_CHAIN_DIR`), over every contig the store, the chain and the VCF
share. Measured 2026-12-24 over the benchmark's autosomes, 1 to 22: none (docs/SCHEMA.md, "Lifting", step 2c,
its "Not changed" bullet), so liftover does not change. Over every autosome it holds about 3 GB and runs about
15 minutes. Its control: an insertion duplicating each chain's first and last mapped base, whose room has to
count as past the edge. Counts only; no record is printed.
"""

import gzip
from bisect import bisect_right
from collections import Counter
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore
from just_vcf.liftover import _rooms, read_chain

CHAIN = "hg19ToHg38.over.chain.gz"
GIAB = "HG002_GRCh37_*v4.2.1*.vcf.gz"
"""GIAB's HG002 v4.2.1 GRCh37 benchmark, `HG002_GRCh37_1_22_v4.2.1_benchmark.vcf.gz`, or a cut of it."""


@pytest.fixture(scope="module")
def inputs(giab_dir: Path, test_reference_dir: Path, test_chain_dir: Path) -> tuple[Path, dict[str, str], Path]:
    """The GIAB VCF, the GRCh37 sequence of every contig it shares with the store, and the chain."""
    found = sorted(giab_dir.glob(GIAB))
    if not found:
        pytest.skip(f"{giab_dir} holds no {GIAB}")
    chain = test_chain_dir / CHAIN
    if not chain.is_file():
        pytest.skip(f"{chain} is absent")
    store = ReferenceStore.open(test_reference_dir)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    if "GRCh37" not in by_label:
        pytest.skip(f"{test_reference_dir} holds no GRCh37 collection")
    with gzip.open(found[0], "rt") as handle:
        in_vcf = {line.split("\t", 1)[0].removeprefix("chr") for line in handle if not line.startswith("#")}
    contigs = {chrom: one[0] for chrom, one in store.contigs_by_chrom(by_label["GRCh37"]).items() if len(one) == 1 and chrom in in_vcf}
    if not contigs:
        pytest.skip("the store's GRCh37 collection shares no contig with the GIAB VCF")
    sequences = {chrom: store.fetch(contig, [(0, contig.length)])[0].upper() for chrom, contig in contigs.items()}
    return found[0], sequences, chain


class Chains:
    """Each chain's runs on one source contig: its blocks merged where they abut or overlap."""

    def __init__(self, blocks: pl.DataFrame) -> None:
        self.runs: dict[int, list[tuple[int, int]]] = {}
        for chain, start, end in blocks.sort("chain", "t_start").select("chain", "t_start", "t_end").iter_rows():
            runs = self.runs.setdefault(chain, [])
            if runs and start <= runs[-1][1]:
                runs[-1] = (runs[-1][0], max(runs[-1][1], end))
            else:
                runs.append((start, end))

    def holds(self, chain: int, x: int) -> bool:
        runs = self.runs[chain]
        index = bisect_right(runs, x, key=lambda run: run[0]) - 1
        return index >= 0 and x < runs[index][1]

    def where(self, seq: str, s0: int, ref: str, alts: list[str]) -> str:
        """`not held` where no chain holds the REF span's first and last base; `past edge` where the
        row's room runs past the first or last run of every chain holding them; else `inside`."""
        e0 = s0 + len(ref)
        holders = [chain for chain in self.runs if self.holds(chain, s0) and self.holds(chain, e0 - 1)]
        if not holders:
            return "not held"
        rooms = _rooms(seq, 0, len(seq), s0, ref, alts)
        assert rooms is not None, "the whole contig is read"
        lo, hi = min([s0, *(room.lo for room in rooms)]), max([e0, *(room.hi for room in rooms)])
        inside = any(self.runs[chain][0][0] <= lo and hi <= self.runs[chain][-1][1] for chain in holders)
        return "inside" if inside else "past edge"


def test_no_hg002_indel_has_a_room_past_its_chains_edge(inputs: tuple[Path, dict[str, str], Path]) -> None:
    vcf, sequences, chain_path = inputs
    blocks = read_chain(chain_path).blocks
    chains = {chrom: Chains(blocks.filter(pl.col("t_chrom") == chrom)) for chrom in sequences}

    # The control: an insertion duplicating a chain's first or last mapped base can sit past the chain's edge,
    # where the chain stops short of the contig's own ends and no other chain holds that base. Every one counts
    # so, or the count below proves nothing.
    control: Counter[str] = Counter()
    edges = 0
    for chrom, axis in chains.items():
        seq = sequences[chrom]
        for chain, runs in axis.runs.items():
            for at in (runs[0][0], runs[-1][1] - 1):
                alone = [other for other in axis.runs if axis.holds(other, at)] == [chain]
                if alone and 0 < at < len(seq) - 1 and seq[at] in "ACGT":
                    edges += 1
                    control[axis.where(seq, at, seq[at], [seq[at] * 2])] += 1
    assert edges > 0
    assert control == {"past edge": edges}

    found: Counter[str] = Counter()
    with gzip.open(vcf, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt = line.split("\t", 5)[:5]
            chrom = chrom.removeprefix("chr")
            alts = alt.split(",")
            if chrom not in sequences or all(len(one) == len(ref) for one in alts):
                continue
            found[chains[chrom].where(sequences[chrom], int(pos) - 1, ref.upper(), [one.upper() for one in alts])] += 1
    assert found["inside"] > 0
    assert found["past edge"] == 0, (
        f"{found['past edge']} of {found.total()} indels have a room past their chain's edge: RM337's case is met here, "
        "and step 2 lifts them as written"
    )
