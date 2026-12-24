"""Lift bare positions through a chain file: coordinates that carry no alleles (RM318).

`liftover` lifts a facet. It needs each row's REF read and a reference store holding both assemblies,
and it checks the chain and every lifted allele against them. A chip's manifest or a list of sites has
no alleles, so there is nothing to compare: `lift_positions` looks each position up in the chain's
blocks (`liftover.read_chain`) and says where the chain sends it. **Nothing checks the result**: not
that the positions are on the chain's source assembly, not that either side's base agrees. Each lifted
row says so (`lift_check = not_run`) and so does the first warning. Where alleles exist, use `liftover`.

One base lifts where exactly one mapping of the chain covers it. A mapping is a target contig, a strand
and an offset, so blocks that repeat one (Ensembl's GRCh38_to_GRCh37 lists every block twice, F14) are
one place, not two (`liftover._segments`). On a minus-strand block the lifted position is still counted
from the target contig's first base on its forward strand, as `pos` always is, and `lift_strand` says `-`:
whatever sits there (an allele, a probe's sequence) reads as its complement on the target.

Coordinates: positions are 1-based in and out; the chain is 0-based half-open. `reference._span` and
`liftover._to_pos` convert, the same two places `liftover` uses (charter 13).
"""

import logging
from collections.abc import Callable
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf.contig_names import PRIMARY_ACCESSIONS
from just_vcf.liftover import Chain, _contig_segments, _to_pos, read_chain
from just_vcf.reference import _span
from just_vcf.schema import CHM13_ACCESSIONS, CONTIG_RANK, RefCheck, canonical_chrom, enum_dtype

logger = logging.getLogger(__name__)

RCRS_LENGTH = 16_569
"""The bases of the mitochondrial sequence GRCh37, GRCh38 and T2T-CHM13 callsets are written on (rCRS's
length; CHM13's own mitochondrion has the same). UCSC's hg19 `chrM` is another sequence of 16,571."""

UNLIFTED_POSITION_REASONS: dict[str, str] = {
    "position_missing": "no contig name or no position",
    "position_invalid": "a position below 1 (positions are 1-based)",
    "contig_not_in_chain": "a contig the chain does not cover",
    "chain_sizes_disagree": "a contig the chain file gives more than one size, so it names more than one sequence",
    "past_contig_end": "a position past the contig's size in the chain, so the position or the chain is another assembly's",
    "outside_chains": "no chain spans it: the target has nothing aligned there",
    "chain_gap": "inside a chain's span, in a gap between its blocks: the target has no base for it",
    "multiple_targets": "the chain file sends it to more than one place, so its target is ambiguous",
    "target_sizes_disagree": "the chain file gives the contig it sends it to more than one size, so that name is more than one sequence",
}
"""Why a position did not lift: `lift_reason`, each with its meaning. An open vocabulary (str).
`contig_not_in_chain` and `multiple_targets` mean what they do in `liftover`'s report; `outside_chains`
and `chain_gap` are its `no_chain_block` told apart."""

POSITION_COLUMNS = pl.Schema(
    {"lift_chrom": pl.String, "lift_pos": pl.UInt32, "lift_strand": pl.String, "lift_check": enum_dtype(RefCheck), "lift_reason": pl.String}
)
"""What `lift_positions` adds to the caller's columns."""

_ACCESSIONS = frozenset({*CHM13_ACCESSIONS, *PRIMARY_ACCESSIONS})
_PREFIXES = ("chr", "Chr", "CHR")


class LiftedPositions(BaseModel):
    """What `lift_positions` returns."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    positions: pl.DataFrame
    """The caller's rows, every one, in their order and with their columns, then `POSITION_COLUMNS`:

    - `lift_chrom`, `lift_pos` (1-based, on the target contig's forward strand) and `lift_strand` (`+` or
      `-`), all three null where the position did not lift;
    - `lift_check`: `not_run` on each lifted row, since no reference was read (null on the others);
    - `lift_reason`: null where it lifted, else a key of `UNLIFTED_POSITION_REASONS`."""
    reasons: dict[str, int]
    """Rows that did not lift, per reason, sorted by reason."""
    warnings: tuple[str, ...] = ()


def lift_positions(
    positions: pl.DataFrame | pl.LazyFrame, chain: Chain | Path | str, *, chrom: str = "chrom", pos: str = "pos"
) -> LiftedPositions:
    """Where `chain` sends each of `positions`, a frame with a contig name column (`chrom`) and a 1-based
    position column (`pos`, of an integer type). `chain` is a `read_chain` result or a chain file's path.

    Every row comes back, lifted or with its reason, duplicates included. Nothing is dropped, and a
    position on a minus-strand block is told by `lift_strand`, never passed as a plain one.

    Contig names. The caller's are read through the schema's alias table (`chrM`, `M` and `MT` are one
    contig; nothing is stripped by pattern), and `chrom` itself is returned as written. `lift_chrom` is
    spelled as the same row's `chrom` is: the very name where the target is the same contig; else the
    target's number or letter with the row's `chr` prefix, or without one (the mitochondrion `chrM` and
    `MT`). A sequence accession names one assembly's contig, so it is never carried to the target, whose
    plain name is given. A target that is no chromosome (an alt, a scaffold) is named as the chain names it.

    No reference is read, so nothing is checked: see the module docstring. A chain built from another
    assembly than the positions' lifts them to wrong places without a sign, but for a position past the
    chain's own contig size (`past_contig_end`). Raises `ValueError` for a frame that lacks either column,
    already has one of `POSITION_COLUMNS`, or whose `pos` is not of an integer type.
    """
    chain = chain if isinstance(chain, Chain) else read_chain(chain)
    return _lift_positions(positions, chain, lambda rows, t_chrom: _place_contig(rows, chain, t_chrom), chrom, pos)


def _lift_positions(
    positions: pl.DataFrame | pl.LazyFrame, chain: Chain, place: Callable[[pl.DataFrame, str], pl.DataFrame], chrom: str, pos: str
) -> LiftedPositions:
    """`lift_positions`' body: `chain`'s name and contig sizes check the rows, and `place(rows, t_chrom)`
    gives each row on canonical source contig `t_chrom` its place or reason (`_PLACED`, as `_place_contig`
    does by the chain's own blocks; the tests' `pyliftover_oracle` passes pyliftover's, D8)."""
    frame = positions.lazy().collect()
    _check_columns(frame, chrom, pos)
    asked = frame.select(pl.col(chrom).cast(pl.String).alias("_name"), pl.col(pos).cast(pl.Int64).alias("_pos")).with_row_index("_row")
    names = asked["_name"].drop_nulls().unique().sort().to_list()
    contigs = pl.DataFrame(
        {
            "_name": names,
            "_t_chrom": [canonical_chrom(name) for name in names],
            "_sizes": [len(chain.source_sizes.get(canonical_chrom(name), ())) for name in names],
            "_size": [max(chain.source_sizes.get(canonical_chrom(name), {0})) for name in names],
        },
        schema={"_name": pl.String, "_t_chrom": pl.String, "_sizes": pl.Int64, "_size": pl.Int64},
    )
    start, _ = _span(pl.col("_pos"), pl.lit(1))
    asked = asked.join(contigs, on="_name", how="left", maintain_order="left").with_columns(
        pl.when(pl.col("_name").is_null() | pl.col("_pos").is_null()).then(pl.lit("position_missing"))
        .when(pl.col("_pos") < 1).then(pl.lit("position_invalid"))
        .when(pl.col("_sizes") == 0).then(pl.lit("contig_not_in_chain"))
        .when(pl.col("_sizes") > 1).then(pl.lit("chain_sizes_disagree"))
        .when(pl.col("_pos") > pl.col("_size")).then(pl.lit("past_contig_end"))
        .alias("_reason"),
    )  # fmt: skip
    looked_up = asked.filter(pl.col("_reason").is_null()).select("_row", "_name", "_t_chrom", start.alias("_s0"))
    places = [place(rows, t_chrom) for (t_chrom,), rows in looked_up.group_by("_t_chrom", maintain_order=True)]
    placed = _target_sizes_agree(pl.concat(places) if places else pl.DataFrame(schema=_PLACED), chain)
    placed = placed.join(_spellings(placed), on=["_name", "_q_chrom"], how="left")
    done = asked.select("_row", "_reason").join(placed.drop("_name", "_q_chrom"), on="_row", how="left").sort("_row")
    lifted = pl.col("_q0").is_not_null()
    added = done.select(
        pl.col("_spelled").alias("lift_chrom"),
        _to_pos(pl.col("_q0")).alias("lift_pos"),
        pl.when(lifted).then(pl.when("_minus").then(pl.lit("-")).otherwise(pl.lit("+"))).alias("lift_strand"),
        pl.when(lifted).then(pl.lit(RefCheck.NOT_RUN.value)).alias("lift_check"),
        pl.coalesce("_reason", "_unplaced").alias("lift_reason"),
    ).cast(dict(POSITION_COLUMNS))
    counted = added["lift_reason"].drop_nulls().value_counts().sort("lift_reason")
    reasons = dict(counted.iter_rows())
    warnings = _warnings(chain, added, asked, reasons)
    for warning in warnings:
        logger.warning("%s: %s", chain.name, warning)
    return LiftedPositions(positions=frame.hstack(added), reasons=reasons, warnings=tuple(warnings))


_PLACED = pl.Schema(
    {"_row": pl.UInt32, "_name": pl.String, "_q_chrom": pl.String, "_q0": pl.Int64, "_minus": pl.Boolean, "_unplaced": pl.String}
)


def _check_columns(frame: pl.DataFrame, chrom: str, pos: str) -> None:
    missing = [name for name in (chrom, pos) if name not in frame.columns]
    if missing:
        raise ValueError(f"the positions have no column {', '.join(missing)}")
    taken = [name for name in POSITION_COLUMNS if name in frame.columns]
    if taken:
        raise ValueError(f"the positions already have column(s) {', '.join(taken)}, which the lift writes")
    if not (frame[pos].dtype.is_integer() or frame[pos].dtype == pl.Null):
        raise ValueError(f"column {pos} is {frame[pos].dtype}; 1-based positions are of an integer type")


def _place_contig(rows: pl.DataFrame, chain: Chain, t_chrom: str) -> pl.DataFrame:
    """Each row's target contig, 0-based target start and strand on source contig `t_chrom`, or why it has none."""
    blocks = chain.blocks.filter(pl.col("t_chrom") == t_chrom)
    # The last chain starting at or before a base, with the furthest end of the chains up to it: a base
    # inside a long chain that a shorter one starts within is still spanned.
    spans = (
        blocks.group_by("chain").agg(pl.col("t_start").min().alias("_from"), pl.col("t_end").max().alias("_to"))
        .sort("_from", "_to").select("_from", pl.col("_to").cum_max())
    )  # fmt: skip
    placed = (
        rows.sort("_s0")
        .join_asof(_contig_segments(chain, t_chrom).select("seg_start", "depth", "seg_block"), left_on="_s0", right_on="seg_start", strategy="backward")
        .join_asof(spans, left_on="_s0", right_on="_from", strategy="backward")
        .join(blocks.select(pl.col("block").alias("seg_block"), "t_start", "q_chrom", "q_start", "q_size", "q_minus"), on="seg_block", how="left")
    )
    # `seg_block` is null unless one mapping covers the segment, and then so is every `q_` column.
    along = pl.col("q_start") + pl.col("_s0") - pl.col("t_start")
    return placed.select(
        "_row",
        "_name",
        pl.col("q_chrom").alias("_q_chrom"),
        # On a minus chain the q coordinates count from the contig's last base.
        pl.when("q_minus").then(pl.col("q_size") - along - 1).otherwise(along).alias("_q0"),
        pl.col("q_minus").alias("_minus"),
        pl.when(pl.col("depth") > 1).then(pl.lit("multiple_targets"))
        .when(pl.col("depth") == 1).then(None)
        .when(pl.col("_to") > pl.col("_s0")).then(pl.lit("chain_gap"))
        .otherwise(pl.lit("outside_chains"))
        .alias("_unplaced"),
    ).cast(dict(_PLACED))  # fmt: skip


def _target_sizes_agree(placed: pl.DataFrame, chain: Chain) -> pl.DataFrame:
    """`placed` with no place on a target contig the chain gives more than one size, by canonical name as
    `liftover._target_contigs` reads it. On a minus strand the size places the base, and the mapping key
    (`liftover._segments`) leaves it out, so blocks that differ only in it would be read as one."""
    sizes: dict[str, set[int]] = {}
    for name, found in chain.target_sizes.items():
        sizes.setdefault(canonical_chrom(name), set()).update(found)
    torn = sorted(name for name in chain.target_sizes if len(sizes[canonical_chrom(name)]) > 1)
    if not torn:
        return placed
    hit = pl.col("_q_chrom").is_in(torn).fill_null(False)
    return placed.with_columns(
        *(pl.when(~hit).then(name).alias(name) for name in ("_q_chrom", "_q0", "_minus")),
        pl.when(hit).then(pl.lit("target_sizes_disagree")).otherwise("_unplaced").alias("_unplaced"),
    )


def _spellings(placed: pl.DataFrame) -> pl.DataFrame:
    """`_spelled` per distinct pair of the caller's contig name and the chain's target contig."""
    pairs = placed.select("_name", "_q_chrom").drop_nulls().unique().sort("_name", "_q_chrom")
    return pairs.with_columns(pl.Series("_spelled", [_spelled(*pair) for pair in pairs.iter_rows()], dtype=pl.String))


def _spelled(name: str, target: str) -> str:
    """The chain's target contig `target`, spelled as the caller spelled `name` (`lift_positions`)."""
    chrom = canonical_chrom(target)
    if chrom not in CONTIG_RANK:
        return target
    if canonical_chrom(name) == chrom and name not in _ACCESSIONS:
        return name
    if name.startswith(_PREFIXES):
        return name[:3] + ("M" if chrom == "MT" else chrom)
    return chrom


def _warnings(chain: Chain, added: pl.DataFrame, asked: pl.DataFrame, reasons: dict[str, int]) -> list[str]:
    lifted = added["lift_reason"].null_count()
    warnings = []
    if lifted:
        warnings.append(
            f"{lifted} position(s) lifted by the chain alone and checked against neither assembly (lift_check not_run); "
            "where alleles exist, liftover checks them"
        )
    minus = int((added["lift_strand"] == "-").sum())
    if minus:
        warnings.append(f"{minus} position(s) lifted to the minus strand (lift_strand -): an allele there reads as its complement on the target")
    mito = asked.select((pl.col("_t_chrom") == "MT").fill_null(False).alias("_mt")).hstack(added.select("lift_reason"))
    on_mito = mito.filter(pl.col("_mt") & pl.col("lift_reason").is_null()).height
    size = max(chain.source_sizes.get("MT", {0}))
    if on_mito and size != RCRS_LENGTH:
        warnings.append(
            f"{on_mito} mitochondrial position(s) lifted from the chain's mitochondrion of {size} bases, which is not the "
            f"{RCRS_LENGTH}-base rCRS: positions written on rCRS are not its positions"
        )
    warnings += [f"{n} position(s) not lifted ({reason}): {UNLIFTED_POSITION_REASONS[reason]}" for reason, n in reasons.items()]
    return warnings
