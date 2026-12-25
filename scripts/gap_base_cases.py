"""Count RM356's cases: what reaches a one-base chain gap's base, and whether the two references write it alike.

A one-base gap (a `size 1 1` chain line, its base in no other block and read by one mapping, as
`liftover._contig_gap_bases` finds it) is read as aligned for single-base rows since RM351. This script counts, per
VCF given, the records that reach such a base in another way: an indel anchored on it, an indel whose REF span ends
on it, an indel or MNV whose REF span covers it beyond its first base, and a symbolic SV whose POS or END, or a
breakend whose mate, lands on it. With `--store`, it also counts the gap bases where the two references write the same
base (the branch where step 3 keeps a gap base's row, which no real site reaches on UCSC hg19ToHg38).

    uv run python scripts/gap_base_cases.py CHAIN [VCF ...] [--store STORE]

Counts only; no record is printed. The figures in docs/SCHEMA.md ("Lifting", step 2a) were made with it on HG002's
public files (docs/PROVENANCE.md, RM367's row).
"""

import bisect
import gzip
import logging
from collections import Counter
from pathlib import Path

import polars as pl
import typer

from just_vcf import ReferenceStore, read_chain
from just_vcf.liftover import _contig_gap_bases

CONTIGS = [str(n) for n in range(1, 23)] + ["X", "Y"]
_COMP = str.maketrans("ACGTN", "TGCAN")


def gap_bases(chain_path: Path) -> dict[str, list[int]]:
    """Each source contig's one-base gap bases read by one mapping, 0-based, sorted."""
    chain = read_chain(chain_path)
    return {chrom: sorted(_contig_gap_bases(chain, chrom).filter(pl.col("gap_targets") == 1)["g"].to_list()) for chrom in CONTIGS}


def references_agree(chain_path: Path, store_path: Path) -> Counter[str]:
    """The gap bases by whether GRCh37 and GRCh38 (the store's collections so labelled) write them alike."""
    chain = read_chain(chain_path)
    store = ReferenceStore.open(store_path)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    held = [{c: one[0] for c, one in store.contigs_by_chrom(by_label[label]).items() if len(one) == 1} for label in ("GRCh37", "GRCh38")]
    out: Counter[str] = Counter()
    for chrom in CONTIGS:
        if chrom not in held[0] or chrom not in held[1]:
            continue
        found = _contig_gap_bases(chain, chrom).filter(pl.col("gap_targets") == 1)
        blocks = chain.blocks.filter(pl.col("t_chrom") == chrom).select("block", "t_start", "q_chrom", "q_start", "q_size", "q_minus")
        rows = [r for r in found.join(blocks, left_on="gap_block", right_on="block").select("g", "t_start", "q_chrom", "q_start", "q_size", "q_minus").rows() if r[2].removeprefix("chr") == chrom]
        if not rows:
            continue
        targets = [q_size - 1 - (q0 + g - t0) if minus else q0 + g - t0 for g, t0, _, q0, q_size, minus in rows]
        sources = store.fetch(held[0][chrom], [(g, g + 1) for g, *_ in rows])
        bases = store.fetch(held[1][chrom], [(q, q + 1) for q in targets])
        for (*_, minus), source, base in zip(rows, sources, bases):
            base = base.upper().translate(_COMP) if minus else base.upper()
            out["agree" if source.upper() == base else "differ"] += 1
    return out


def cases(path: Path, gaps: dict[str, list[int]]) -> Counter[str]:
    """The records of one VCF that reach a gap base, by case."""

    def touching(chrom: str, s0: int, e0: int) -> list[int]:
        xs = gaps.get(chrom, [])
        i = bisect.bisect_left(xs, s0)
        out = []
        while i < len(xs) and xs[i] <= e0:
            out.append(xs[i])
            i += 1
        return out

    found: Counter[str] = Counter()
    with (gzip.open(path, "rt") if path.name.endswith(".gz") else path.open()) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            chrom = fields[0].removeprefix("chr")
            if chrom not in gaps:
                continue
            s0, ref, alts = int(fields[1]) - 1, fields[3], fields[4].split(",")
            if any(a.startswith("<") or "[" in a or "]" in a for a in alts):
                end = next((int(x[4:]) for x in fields[7].split(";") if x.startswith("END=")), s0 + 1) - 1
                found["sv_pos_on_gap"] += bool(touching(chrom, s0, s0))
                found["sv_end_on_gap"] += bool(touching(chrom, end, end))
                for alt in alts:
                    if "[" in alt or "]" in alt:
                        mate_chrom, mate_pos = alt.replace("[", "]").split("]")[1].rsplit(":", 1)
                        found["bnd_mate_on_gap"] += bool(touching(mate_chrom.removeprefix("chr"), int(mate_pos) - 1, int(mate_pos) - 1))
                continue
            hits = touching(chrom, s0, s0 + len(ref) - 1)
            if not hits:
                continue
            lengths = {len(a) for a in alts if a not in ("*", ".")}
            if len(ref) == 1 and lengths <= {1}:
                found["single_base"] += 1
            elif lengths and lengths != {len(ref)}:
                found["indel_anchored_on_gap" if hits == [s0] else "indel_ends_on_gap" if hits == [s0 + len(ref) - 1] else "indel_covers_gap"] += 1
            else:
                found["mnv_covers_gap"] += 1
    return found


def main(chain: Path, vcfs: list[Path] = typer.Argument(None), store: Path | None = typer.Option(None, help="a store holding GRCh37 and GRCh38")) -> None:
    gaps = gap_bases(chain)
    typer.echo(f"one-base gap bases read by one mapping: {sum(map(len, gaps.values()))}")
    if store is not None:
        typer.echo(f"references write the gap base: {dict(sorted(references_agree(chain, store).items()))}")
    for path in vcfs or []:
        typer.echo(f"{path.name}: {dict(sorted(cases(path, gaps).items()))}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    typer.run(main)
