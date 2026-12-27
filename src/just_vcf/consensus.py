"""A consensus posterior across one person's facets (RM280; charter invariants 5, 7, 8, 9).

`consensus(person, atlas=...)` reads every facet of one person at the union of the alleles they state
on one assembly, and gives each allele a posterior over the copies of it the person carries, combining
each facet's evidence as independent and weighting it by that facet's method error rate from a
method-error atlas (RM279). The result is one more facet, derived from all of them (`relation =
consensus`): the parents keep their own calls, and each consensus row says how many facets supported
its most probable genotype, how many contradicted it, and how many were silent (charter 8). The rules
are in docs/SCHEMA.md ("A consensus posterior"); in short:

1. **The unit is one ALT allele**, as in `concordance` and the atlas: a row is `(chrom, pos, REF,
   ALT)`, and its vector is over the copies of that ALT (0, 1, 2 diploid; 0, 1 haploid), which is VCF
   genotype order over `[REF, ALT]`. A multi-allelic site gives one row per ALT, each a marginal. Alleles
   meet by VRS id where the parents minted one, as `readings` meets them (RM361): two spellings of one
   indel are one row, at the least of the stating rows' minimal spellings (`_allele_sites`).
2. **What each facet says** about an allele: a row stating it (its vector where it has one, else its
   genotype); one row at the position over the same REF span without it (zero copies, `site`), unless
   the facet carries no allele of the allele's class (none among its `variant_classes` where it wrote
   alleles of another, or the class cut by its `content_filter`): then that row says nothing
   (`class_not_carried`, RM300). An array's rows are read per probe instead (RM303): only its rows of
   the allele's own class are read for it, and rows of other classes alone leave it silent
   (`class_not_carried`); a `ref` block over it (zero copies, graded by the block's likelihoods where
   it has them), and of an allele whose REF is longer than a base, `ref` over every base of the REF
   span, else silent (RM329: a block over a deletion's first bases says nothing of the rest), but a
   one-base block of a facet whose blocks are probe-shaped (a GET-Evidence GFF's
   listed site) only for an SNV, silent (`class_not_carried`) for any other allele (RM303); its silence
   where `absence_is_reference` says it reads as reference; otherwise nothing.
3. **An error rate turns a statement into a likelihood.** A statement whose row's own confidence
   falls in a band the atlas measured for its method gets that band's rate `e_b`, the measured share
   of such rows whose genotype was wrong: `L(top) = 1 - e_b`, and `e_b` shared among the other copies
   as the row's own distribution `q` ranks them (evenly where it puts nothing there). Any other
   reading is tempered by its method's average rate: `L(k) = (1 - e)·q(k) + e·(1 - q(k))/P`, where `q`
   is the facet's own distribution over copies (a genotype is a point mass), `P` the ploidy; a
   statement gets the method's genotype error, a block or a silence its silence error
   (`method_error_rates`). A method the atlas never measured gets a stated default, and the row says
   how many of its facets did.
4. **Posterior** `∝ prior(k) · ∏ L_f(k)`, computed in log space. The prior is flat over the copies
   unless the caller supplies an allele-frequency table (`AlleleFrequencyPrior`, desk #96): then an
   allele the table holds gets Hardy-Weinberg genotype priors from its frequency, and every row says
   which prior it used.
"""

import hashlib
import json
import logging
import math
import shutil
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from contextlib import contextmanager
from enum import Enum
from itertools import combinations
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict, field_validator

from just_vcf import cache
from just_vcf.atlas import ALL, ALL_BANDS, CI_Z, CONFIDENCE_BANDS, NO_CONFIDENCE, RegionSet, confidence_band
from just_vcf.callset import (
    CLASS_UNSAID,
    NOT_A_VARIANT,
    absence_is_reference,
    blocks_per_probe,
    class_gate,
    reads_per_probe,
    row_class_expr,
    variant_class_expr,
)
from just_vcf.cache import cache_dir
from just_vcf.concordance import _covered, _declared_contigs
from just_vcf.contig_windows import _contig_windows
from just_vcf.evidence import BlockGrade, GradeBasis, _calls_evidence, _ref_block_grade, _ref_block_phred
from just_vcf.intervals import SPAN, SpanReading, covering, nearest_block, span_blocks
from just_vcf.links import CONSENSUS, LINEAGE_RELATIONS, canonical_links, links_frame
from just_vcf.loading import WORK_VERSION, Loaded
from just_vcf.person import Person, SubjectError, _pieces
from just_vcf.one_assembly import shared_contigs
from just_vcf.reference import ReferenceMismatchError, ReferenceStore
from just_vcf.schema import (
    BLOCKS,
    CALLS,
    CONTIG_RANK,
    DERIVED_EVIDENCE,
    FACETS,
    LINKS,
    SCHEMA_VERSION,
    SOURCE_REF_READ,
    STATED_COLUMNS,
    AbsenceMeans,
    EvidenceBasis,
    RefCheck,
    VariantClass,
    derived_evidence,
    canonical_chrom_expr,
    enum_dtype,
    unstated_sequence_alt,
)

logger = logging.getLogger(__name__)

__all__ = [
    "ALLELE_FREQUENCIES",
    "CONSENSUS_SUPPORT",
    "CONSENSUS_VERSION",
    "FACET_RATES",
    "FLAT_PRIOR",
    "METHOD_RATES",
    "AlleleFrequencyPrior",
    "Consensus",
    "GpReading",
    "RateBasis",
    "consensus",
    "method_error_rates",
]

CONSENSUS_VERSION = 16
"""Part of the consensus `facet_id` and its links' `step_version`: bumped whenever the rule changes
what it emits (3: a CGI row graded by its allele scores, `hq`, speaks with its confidence band; 4: so
does a VCF row graded by its FORMAT HQ, which the loader now reads into `hq`; 5: a row whose source
REF states no base, `ref_check = unstated`, states no sequence ALT, and its genotype is not read for
another facet's allele at its position, `ref_unstated`, F23; 6: the one row of a facet that carries
no allele of an allele's class is not read for its copies, `class_not_carried`, RM300; 7: a facet
that wrote no allele of any class, `variant_classes` `[]`, is not such a facet, and its rows are read,
`no_variant_allele`, audit 18; 8: an array's row is read only for alleles of its own probe's class,
whatever classes the chip carries, RM303; 9: a one-base `ref` block of a facet whose blocks are
probe-shaped, a GET-Evidence GFF's listed site, votes for an SNV at its base only, RM303; 10: parents
read against several collections are compared contig by contig, as in `concordance`, and only the
contigs that share one sequence are read, where they were refused, RM330; 11: a `ref` block votes for an allele
whose REF is longer than a base only where every base of the REF span reads `ref`, RM329; 12: where
several `ref` blocks tile that span, the weakest of them by the block rule grades the vote, where the
block over the first base did, RM339; 13: a row `liftover` derived from a reference call, `evidence_basis =
ref_block` on a `calls` row, speaks with its method's silence error as its block would, not its genotype error,
counted in the support's `derived`, RM355; 14: alleles meet by VRS id, as the N-way reading and `concordance`
meet them, one row per allele however the parents spell it, at the least of the stating rows' minimal
spellings, where indels met by spelling as written, RM361; 15: a vector's copies and an allele's log posterior are
each site's own values summed correctly rounded (`math.fsum`), never `group_by` sums in the frame's order, so an exact
tie between two numbers of copies is read as one wherever the readings sit, and goes to the fewer, RM387; 16: the
most probable copies are the top of the posterior as `gp` writes it, in Float32, the fewer where two entries round to
one value, so `gt` is always `gp`'s own top, RM388)."""

CALLER = "just-vcf consensus"
"""The consensus facet's `caller`: the rule that made its rows, versioned by `CONSENSUS_VERSION`."""

_SMALL = (VariantClass.SNV.value, VariantClass.MNV.value, VariantClass.INDEL.value)
_LN10 = math.log(10.0)
_BLOCK_TIES = (pl.col("_gq"), pl.col("_gl").list.eval(pl.element().cast(pl.String)).list.join(","))
"""What breaks the last ties between blocks over one base (`intervals.nearest_block`'s `then`): the lower
GQ, then the likelihoods as text, so the block that grades a reading never depends on the order a join
emits rows."""


class RateBasis(str, Enum):
    """Where a facet's error rate for one region class and variant class came from."""

    METHOD = "method"
    """Atlas rows of the facet's caller at its version."""
    CALLER = "caller"
    """Atlas rows of the facet's caller at other versions, pooled (the facet's version has none)."""
    DEFAULT = "default"
    """No atlas row for the caller: the stated default (`consensus(default_rate=...)`, else the worst
    rate any measured method has in that class). A confidence band is never defaulted: without a
    measured band a row takes its method's average rate."""


class GpReading(str, Enum):
    """How a row whose evidence is a posterior (GP) is read (docs/SCHEMA.md Decision 3)."""

    CALL = "call"
    """As the genotype it calls, weighted by the method's error rate: the posterior's own prior is not
    multiplied in. The default."""
    LIKELIHOOD = "likelihood"
    """Its vector multiplied in as if it were a likelihood. The source's prior (a population panel)
    then counts once per such facet; the support frame counts how many facets were read so."""


METHOD_RATES = pl.Schema(
    {
        "caller": pl.String,
        "caller_version": pl.String,
        "region_class": pl.String,
        "variant_class": enum_dtype(VariantClass),
        "confidence_band": pl.String,
        "genotype_error": pl.Float64,
        "genotype_attribution": pl.String,
        "silence_error": pl.Float64,
        "partners": pl.UInt32,
        "compared": pl.UInt64,
    }
)
"""What `method_error_rates` returns: one method's error rates per region class, variant class and
confidence band (`all`, its average; else a band of its rows' own confidence, `atlas.CONFIDENCE_BANDS`,
where the atlas counted one). `caller_version` is null for rates pooled over a caller's versions
(`by="caller"`). `partners` is how many methods its genotype rate rests on, `compared` the fewest
alleles one of those pairs compared."""

FACET_RATES = pl.Schema(
    {
        "facet_id": pl.String,
        "caller": pl.String,
        "caller_version": pl.String,
        "region_class": pl.String,
        "variant_class": enum_dtype(VariantClass),
        "confidence_band": pl.String,
        "genotype_error": pl.Float64,
        "silence_error": pl.Float64,
        "rate_basis": enum_dtype(RateBasis),
    }
)
"""`Consensus.rates`: the rates each parent facet was weighted by, per region class, variant class and
confidence band (`all`, the average every class has; a band only where the atlas measured one)."""

CONSENSUS_SUPPORT = pl.Schema(
    {
        "chrom": pl.String,
        "pos": pl.UInt32,
        "ref": pl.String,
        "alt": pl.String,
        "variant_class": enum_dtype(VariantClass),
        "ploidy": pl.UInt8,
        "copies": pl.UInt8,
        "confidence": pl.Float64,
        "facets": pl.UInt32,
        "supported": pl.UInt32,
        "contradicted": pl.UInt32,
        "silent": pl.UInt32,
        "defaulted": pl.UInt32,
        "gp_as_likelihood": pl.UInt32,
        "banded": pl.UInt32,
        "derived": pl.UInt32,
        "prior": pl.String,
    }
)
"""`Consensus.support`: one row per consensus row, in its order. `copies` is the most probable number
of copies of `alt` as `gp` writes it (its top, the fewest on a tie, RM388), `confidence` `-10·log10(1 - p)` of it from the log-space posterior (the `gp`
column is Float32 and can round a tiny remainder to zero). `supported` + `contradicted` + `silent` =
`facets`, the parents. `defaulted` counts the facets that spoke with a default rate,
`gp_as_likelihood` those whose posterior was multiplied in (`GpReading.LIKELIHOOD`), `banded` those
weighted by the measured rate of their row's confidence band rather than their method's average,
`derived` those that spoke through a row `liftover` derived from a reference call (`evidence_basis =
ref_block` on a `calls` row, RM355): a reference block's or `0/0` record's statement re-spelled against the
target, weighted by its method's silence error as a block is, never as a variant call.
`prior` names the prior the row's posterior took: `flat`, or the `AlleleFrequencyPrior`'s name where its
table holds the allele."""

FLAT_PRIOR = "flat"
"""`consensus(prior=...)`'s default: every number of copies equally likely beforehand."""

ALLELE_FREQUENCIES = pl.Schema({"chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String, "alt_frequency": pl.Float64})
"""An `AlleleFrequencyPrior`'s table: one row per allele, keyed as consensus rows are (`chrom`
canonical, `pos` 1-based, `ref` and `alt` upper-cased), `alt_frequency` the population frequency of
`alt` in [0, 1]."""


class AlleleFrequencyPrior(BaseModel):
    """A population prior for `consensus` (desk #96): a caller-supplied allele-frequency table.

    Which catalogue to use, and whether to use one, is the person's decision; nothing is downloaded or
    packaged. An allele the table holds gets Hardy-Weinberg genotype priors over its row's ploidy from
    its frequency `f` (diploid `(1-f)², 2f(1-f), f²`; haploid `1-f, f`), the marginal of copies of this
    ALT against anything else; every other allele keeps the flat prior. A frequency of 0 or 1 makes the
    genotypes it rules out impossible whatever the facets say."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    name: str
    """What the table is (a catalogue and its release); each consensus row it reaches names it in
    `Consensus.support.prior`. Never `flat`, the name of the default."""
    assembly_label: str
    """The assembly the table's positions are on; a consensus on another one is refused."""
    frequencies: pl.DataFrame
    """`ALLELE_FREQUENCIES`, normalized: contigs canonical, REF and ALT upper-cased, sorted. Validated
    on the way in: every key column present and non-null, `pos` at least 1, `alt_frequency` a number in
    [0, 1], no allele twice; anything else is refused, never patched."""

    @field_validator("name")
    @classmethod
    def _named(cls, name: str) -> str:
        if not name.strip():
            raise ValueError("a prior needs a name: each consensus row it reaches names it")
        if name == FLAT_PRIOR:
            raise ValueError(f"`{FLAT_PRIOR}` names the default prior; give the table its own name")
        return name

    @field_validator("frequencies", mode="before")
    @classmethod
    def _validated(cls, frame: object) -> pl.DataFrame:
        if isinstance(frame, pl.LazyFrame):
            frame = frame.collect()
        if not isinstance(frame, pl.DataFrame):
            raise ValueError(f"frequencies is a polars DataFrame, not {type(frame).__name__}")
        missing = [name for name in ALLELE_FREQUENCIES.names() if name not in frame.columns]
        if missing:
            raise ValueError(f"the allele-frequency table lacks column(s) {', '.join(missing)}")
        nulls = [name for name in ALLELE_FREQUENCIES.names() if frame[name].null_count()]
        if nulls:
            raise ValueError(f"the allele-frequency table has null values in {', '.join(nulls)}")
        if not frame["pos"].dtype.is_integer() or (frame.height and frame["pos"].min() < 1):
            raise ValueError("`pos` is a 1-based integer position")
        if not frame["alt_frequency"].dtype.is_numeric():
            raise ValueError(f"`alt_frequency` is a number, not {frame['alt_frequency'].dtype}")
        f = frame["alt_frequency"].cast(pl.Float64)
        outside = (f.is_nan() | (f < 0.0) | (f > 1.0)).sum()
        if outside:
            raise ValueError(f"{outside} allele frequenc(ies) outside [0, 1]")
        # A catalogue may type its contigs as integers; their names are strings here, as in the frames.
        table = frame.with_columns(pl.col("chrom").cast(pl.String)).select(
            canonical_chrom_expr("chrom").alias("chrom"),
            pl.col("pos").cast(pl.UInt32),
            pl.col("ref").cast(pl.String).str.to_uppercase(),
            pl.col("alt").cast(pl.String).str.to_uppercase(),
            pl.lit(f).alias("alt_frequency"),
        )
        empty = table.filter((pl.col("ref") == "") | (pl.col("alt") == "")).height
        if empty:
            raise ValueError(f"{empty} row(s) with an empty REF or ALT")
        twice = table.filter(pl.struct("chrom", "pos", "ref", "alt").is_duplicated()).height
        if twice:
            raise ValueError(f"{twice} row(s) name an allele (chrom, pos, REF, ALT) another row names too; one frequency per allele")
        rank = pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16)
        return table.sort([rank, "chrom", "pos", "ref", "alt"])

    @property
    def sha256(self) -> str:
        """The digest of the normalized table, as the consensus facet's `derivation_inputs` records it."""
        return hashlib.sha256(self.frequencies.write_csv().encode()).hexdigest()


class Consensus(Loaded):
    """What `consensus` returns: the derived facet as a `Loaded`, plus how each row came about."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    support: pl.LazyFrame
    """`CONSENSUS_SUPPORT`: per row, the copies it gives, its confidence and who agreed."""
    rates: pl.DataFrame
    """`FACET_RATES`: the rates each parent was weighted by."""


# --------------------------------------------------------------------------------------------------
# Rates


def _floor(n: pl.Expr) -> pl.Expr:
    """The 95% Wilson upper bound of zero events in `n`: the least rate `n` trials can rule out."""
    z2 = CI_Z * CI_Z
    return pl.lit(z2) / (n.cast(pl.Float64) + z2)


def method_error_rates(atlas: pl.DataFrame, *, scope: str = "carried_pass", by: str = "method") -> pl.DataFrame:
    """Per method, its error rates by region class and variant class, from an atlas's pair rates.

    The atlas states how often two methods disagree, not which one erred. With independent rare
    errors a pair's genotype disagreement `d = mismatch / (match + mismatch)` is about the sum of the
    two methods' error rates. A haploid call against the same allele's diploid homozygote (a male X
    written two ways) is a `match` in the atlas (F22), so two conventions are no genotype error; a
    haploid call against a het stays a mismatch. So:

    - **`genotype_error`**, the rate at which a method's stated genotype is wrong: where the method
      forms a triangle with two partners that were also compared with each other, `(d_xy + d_xz -
      d_yz) / 2`, averaged over its triangles and kept at or below its lowest pair discordance
      (`genotype_attribution = triangle`); otherwise half of each pair's discordance, averaged over
      its partners (`half_pair`);
    - **`silence_error`**, the rate at which a method is silent where a variant is: the share of the
      alleles a partner carries that the method left one-sided, the lowest over its partners. It is an
      upper bound: a partner's false calls count against the method too.

    - **by confidence band** (`confidence_band`, beside `all`), from the atlas's cells of both sides'
      bands of their own rows' confidence: per pair and class, the least-squares fit of each cell's
      discordance as the sum of one rate per band of each side. One pair fixes the rates only up to
      a constant moved from one side to the other, as it fixes the average rates only up to the
      split; the split taken is even in the cell where both sides are at their most confident band
      (the `half_pair` rule, applied where neither row's confidence explains a disagreement). A band
      is given where it holds `MIN_BAND_ALLELES` alleles both called and both sides have two such
      bands; averaged over partners (`genotype_attribution = band`). The `all` rate stays the
      pooled rule above, so a method's bands, weighted by their alleles, need not average to it.
      Silence is not banded: a band row carries the method's average silence rate.

    No rate goes below the 95% Wilson upper bound of zero events in the alleles it rests on, so a
    method that never disagreed in a million alleles gets about 4e-6, never zero. Rows of `scope` only;
    rows of an unknown caller are left out (an unknown method matches no facet). `by="caller"` pools
    each caller's versions into one method and drops the pairs of one caller with itself, whose
    disagreement is version drift. Assemblies are pooled. Returns `METHOD_RATES`.
    """
    if by not in ("method", "caller"):
        raise ValueError(f"by is 'method' or 'caller', not {by!r}")
    # An atlas built before the bands has no band columns, and a row naming no band is pooled.
    atlas = atlas.with_columns(
        *[(pl.col(name).fill_null(ALL_BANDS) if name in atlas.columns else pl.lit(ALL_BANDS)).alias(name) for name in ("a_band", "b_band")]
    )
    rows = atlas.filter((pl.col("scope") == scope) & pl.col("a_caller").is_not_null() & pl.col("b_caller").is_not_null())
    banded_rows = rows.filter((pl.col("a_band") != ALL_BANDS) | (pl.col("b_band") != ALL_BANDS))
    rows = rows.filter((pl.col("a_band") == ALL_BANDS) & (pl.col("b_band") == ALL_BANDS))
    if by == "caller":
        rows = rows.filter(pl.col("a_caller") != pl.col("b_caller")).with_columns(
            pl.lit(None, dtype=pl.String).alias("a_caller_version"), pl.lit(None, dtype=pl.String).alias("b_caller_version")
        )
    if rows.is_empty():
        return pl.DataFrame(schema=METHOD_RATES)
    sep, unknown = "\x1f", "\x00"
    key_a = pl.concat_str([pl.col("a_caller"), pl.col("a_caller_version").fill_null(unknown)], separator=sep)
    key_b = pl.concat_str([pl.col("b_caller"), pl.col("b_caller_version").fill_null(unknown)], separator=sep)
    pooled = (
        rows.with_columns(key_a.alias("_a"), key_b.alias("_b"), pl.col("variant_class").cast(pl.String))
        .group_by("_a", "_b", "region_class", "variant_class")
        .agg(pl.col("match", "mismatch", "alleles", "only_a", "only_b").sum())
        .with_columns((pl.col("match") + pl.col("mismatch")).alias("_compared"))
        .with_columns(pl.when(pl.col("_compared") > 0).then(pl.col("mismatch") / pl.col("_compared")).alias("_d"))
    )
    cls = ["region_class", "variant_class"]
    forward = pooled.select(
        pl.col("_a").alias("_x"), pl.col("_b").alias("_y"), *cls, "_d", pl.col("_compared").alias("_n"),
        pl.col("only_b").alias("_silent"), (pl.col("alleles") - pl.col("only_a")).alias("_carried"),
    )  # fmt: skip
    backward = pooled.select(
        pl.col("_b").alias("_x"), pl.col("_a").alias("_y"), *cls, "_d", pl.col("_compared").alias("_n"),
        pl.col("only_a").alias("_silent"), (pl.col("alleles") - pl.col("only_b")).alias("_carried"),
    )  # fmt: skip
    edges = pl.concat([forward, backward]).filter(pl.col("_x") != pl.col("_y"))
    measured = edges.filter(pl.col("_d").is_not_null())
    halves = measured.group_by("_x", *cls).agg(
        pl.max_horizontal(pl.col("_d") / 2, _floor(pl.col("_n"))).mean().alias("_half"),
        pl.col("_d").min().alias("_bound"),
        pl.len().cast(pl.UInt32).alias("partners"),
        pl.col("_n").min().cast(pl.UInt64).alias("compared"),
    )
    second = measured.select(pl.col("_x"), pl.col("_y").alias("_z"), *cls, pl.col("_d").alias("_d_xz"), pl.col("_n").alias("_n_xz"))
    opposite = measured.select(pl.col("_x").alias("_y"), pl.col("_y").alias("_z"), *cls, pl.col("_d").alias("_d_yz"), pl.col("_n").alias("_n_yz"))
    triangles = (
        measured.join(second, on=["_x", *cls])
        .filter(pl.col("_y") < pl.col("_z"))
        .join(opposite, on=["_y", "_z", *cls])
        .with_columns(
            pl.max_horizontal(
                (pl.col("_d") + pl.col("_d_xz") - pl.col("_d_yz")) / 2, _floor(pl.min_horizontal("_n", "_n_xz", "_n_yz"))
            ).alias("_t")
        )
        .group_by("_x", *cls)
        .agg(pl.col("_t").mean().alias("_triangle"))
    )
    silence = (
        edges.filter(pl.col("_carried") > 0)
        .group_by("_x", *cls)
        .agg(pl.max_horizontal(pl.col("_silent") / pl.col("_carried"), _floor(pl.col("_carried"))).min().alias("silence_error"))
    )
    methods = edges.select("_x", *cls).unique()
    rates = (
        methods.join(halves, on=["_x", *cls], how="left")
        .join(triangles, on=["_x", *cls], how="left")
        .join(silence, on=["_x", *cls], how="left")
        .with_columns(
            pl.when(pl.col("_triangle").is_not_null()).then(pl.min_horizontal("_triangle", "_bound")).otherwise(pl.col("_half")).alias("genotype_error"),
            pl.when(pl.col("_triangle").is_not_null()).then(pl.lit("triangle")).when(pl.col("_half").is_not_null()).then(pl.lit("half_pair")).alias("genotype_attribution"),
            pl.col("_x").str.split_exact(sep, 1).struct.rename_fields(["caller", "_version"]).alias("_m"),
        )
        .unnest("_m")
        .with_columns(pl.when(pl.col("_version") != unknown).then(pl.col("_version")).alias("caller_version"))
        .with_columns(pl.col("partners").fill_null(0), pl.col("compared").fill_null(0), pl.lit(ALL_BANDS).alias("confidence_band"))
    )
    banded = _banded_rates(banded_rows, rates, by, key_a, key_b, sep, unknown)
    if banded is not None:
        rates = pl.concat([rates.select(METHOD_RATES.names()).cast(dict(METHOD_RATES)), banded.select(METHOD_RATES.names()).cast(dict(METHOD_RATES))])
    order = {label: rank for rank, label in enumerate([ALL, *sorted(set(rates["region_class"].to_list()) - {ALL})])}
    bands = {label: rank for rank, label in enumerate([ALL_BANDS, *CONFIDENCE_BANDS])}
    return (
        rates.select(METHOD_RATES.names())
        .cast(dict(METHOD_RATES))
        .sort(
            ["caller", "caller_version", pl.col("region_class").replace_strict(order, return_dtype=pl.UInt16), "variant_class",
             pl.col("confidence_band").replace_strict(bands, default=len(bands), return_dtype=pl.UInt16)],
            nulls_last=True,
        )  # fmt: skip
    )


MIN_BAND_ALLELES = 1000
"""The fewest alleles both called a band of one method's confidence must hold, over a pair, for its
rate to be given: a smaller band is noise (a handful of rows at 99%) and its rows take the average."""

_FIT_TOLERANCE = 1e-12
_FIT_ROUNDS = 10_000


def _additive_fit(cells: dict[tuple[str, str], tuple[int, int]]) -> tuple[dict[str, float], dict[str, float], dict[str, int], dict[str, int]] | None:
    """`cells` maps (band of side a, band of side b) to (alleles both called, mismatches). Returns each
    side's rate per band from the least-squares fit of `mismatch / n = e_a(i) + e_b(j)` (weighted by
    `n`), the two sides' rates shifted so that their most confident bands holding `MIN_BAND_ALLELES`
    share that cell's disagreement evenly, and each band's alleles; None where either side has fewer
    than two such bands (nothing to tell its confident rows from its unsure ones)."""
    bands_a = sorted({i for i, _ in cells}, key=CONFIDENCE_BANDS.index)
    bands_b = sorted({j for _, j in cells}, key=CONFIDENCE_BANDS.index)
    n_a = {i: sum(n for (x, _), (n, _m) in cells.items() if x == i) for i in bands_a}
    n_b = {j: sum(n for (_, y), (n, _m) in cells.items() if y == j) for j in bands_b}
    graded_a = [i for i in bands_a if i != NO_CONFIDENCE and n_a[i] >= MIN_BAND_ALLELES]
    graded_b = [j for j in bands_b if j != NO_CONFIDENCE and n_b[j] >= MIN_BAND_ALLELES]
    if len(graded_a) < 2 or len(graded_b) < 2:
        return None
    a = dict.fromkeys(bands_a, 0.0)
    b = dict.fromkeys(bands_b, 0.0)
    for _ in range(_FIT_ROUNDS):
        change = 0.0
        for i in bands_a:
            value = sum(m - n * b[j] for (x, j), (n, m) in cells.items() if x == i) / n_a[i]
            change, a[i] = max(change, abs(value - a[i])), value
        for j in bands_b:
            value = sum(m - n * a[i] for (i, y), (n, m) in cells.items() if y == j) / n_b[j]
            change, b[j] = max(change, abs(value - b[j])), value
        if change < _FIT_TOLERANCE:
            break
    shift = (a[graded_a[-1]] - b[graded_b[-1]]) / 2
    return {i: v - shift for i, v in a.items()}, {j: v + shift for j, v in b.items()}, n_a, n_b


def _banded_rates(rows: pl.DataFrame, pooled: pl.DataFrame, by: str, key_a: pl.Expr, key_b: pl.Expr, sep: str, unknown: str) -> pl.DataFrame | None:
    """Per method, class and band of its own confidence, from the atlas's cells of both sides' bands
    (`method_error_rates`): `_additive_fit` per pair and class, each band holding `MIN_BAND_ALLELES`
    floored at the Wilson bound of its alleles, averaged over partners."""
    if by == "caller":
        rows = rows.filter(pl.col("a_caller") != pl.col("b_caller")).with_columns(
            pl.lit(None, dtype=pl.String).alias("a_caller_version"), pl.lit(None, dtype=pl.String).alias("b_caller_version")
        )
    rows = rows.filter((pl.col("a_band") != ALL_BANDS) & (pl.col("b_band") != ALL_BANDS))
    if rows.is_empty():
        return None
    cls = ["region_class", "variant_class"]
    cells = (
        rows.with_columns(key_a.alias("_a"), key_b.alias("_b"), pl.col("variant_class").cast(pl.String))
        .filter(pl.col("_a") != pl.col("_b"))
        .group_by("_a", "_b", *cls, "a_band", "b_band").agg(pl.col("match", "mismatch").sum())
        .with_columns((pl.col("match") + pl.col("mismatch")).alias("_n"))
        .filter(pl.col("_n") > 0)
        .sort("_a", "_b", *cls, "a_band", "b_band")
    )  # fmt: skip
    tables: dict[tuple[str, str, str, str], dict[tuple[str, str], tuple[int, int]]] = {}
    for row in cells.iter_rows(named=True):
        tables.setdefault((row["_a"], row["_b"], row["region_class"], row["variant_class"]), {})[(row["a_band"], row["b_band"])] = (row["_n"], row["mismatch"])
    estimates = []
    for (x_a, x_b, region, variant), table in tables.items():
        fit = _additive_fit(table)
        if fit is None:
            continue
        rate_a, rate_b, n_a, n_b = fit
        for method, rates, counts in ((x_a, rate_a, n_a), (x_b, rate_b, n_b)):
            for band, rate in rates.items():
                if counts[band] >= MIN_BAND_ALLELES:
                    z2 = CI_Z * CI_Z
                    estimates.append({"_x": method, "region_class": region, "variant_class": variant, "confidence_band": band,
                                      "_e": max(rate, z2 / (counts[band] + z2)), "_n": counts[band]})  # fmt: skip
    if not estimates:
        return None
    own = pooled.select(
        pl.concat_str([pl.col("caller"), pl.col("caller_version").fill_null(unknown)], separator=sep).alias("_x"),
        pl.col("region_class"), pl.col("variant_class").cast(pl.String), "silence_error", "caller", "caller_version",
    )  # fmt: skip
    banded = (
        pl.DataFrame(estimates, schema={"_x": pl.String, "region_class": pl.String, "variant_class": pl.String, "confidence_band": pl.String, "_e": pl.Float64, "_n": pl.Int64})
        .group_by("_x", *cls, "confidence_band")
        .agg(pl.col("_e").mean().alias("genotype_error"), pl.len().cast(pl.UInt32).alias("partners"), pl.col("_n").min().cast(pl.UInt64).alias("compared"))
        .join(own, on=["_x", *cls], how="inner")
        .with_columns(pl.lit("band").alias("genotype_attribution"))
    )  # fmt: skip
    return banded if banded.height else None


def _facet_rates(facets: list[dict], atlas: pl.DataFrame | None, classes: tuple[str, ...], default_rate: float | None, scope: str) -> pl.DataFrame:
    """`FACET_RATES` for every parent: its method's rates, else its caller's, else the default."""
    grid = pl.DataFrame(
        [{"region_class": c, "variant_class": v} for c in classes for v in _SMALL],
        schema={"region_class": pl.String, "variant_class": enum_dtype(VariantClass)},
    )
    empty = pl.DataFrame(schema=METHOD_RATES)
    by_method = method_error_rates(atlas, scope=scope) if atlas is not None else empty
    by_caller = method_error_rates(atlas, scope=scope, by="caller") if atlas is not None else empty
    if default_rate is not None:
        if not 0.0 < default_rate < 1.0:
            raise ValueError(f"default_rate must lie strictly between 0 and 1, not {default_rate}")
        default = grid.with_columns(pl.lit(default_rate).alias("_dg"), pl.lit(default_rate).alias("_ds"))
    else:
        worst = by_method.filter(pl.col("confidence_band") == ALL_BANDS).group_by("region_class", "variant_class").agg(
            pl.col("genotype_error").max().alias("_dg"), pl.col("silence_error").max().alias("_ds")
        )
        default = grid.join(worst, on=["region_class", "variant_class"], how="left")
    out = []
    for facet in facets:
        caller, version = facet["caller"], facet["caller_version"]
        own = by_method.filter((pl.col("caller") == caller) & pl.col("caller_version").eq_missing(pl.lit(version, dtype=pl.String))) if caller else empty
        kin = by_caller.filter(pl.col("caller") == caller) if caller else empty
        own_avg, kin_avg = own.filter(pl.col("confidence_band") == ALL_BANDS), kin.filter(pl.col("confidence_band") == ALL_BANDS)
        rows = (
            grid.join(own_avg.select("region_class", "variant_class", pl.col("genotype_error").alias("_mg"), pl.col("silence_error").alias("_ms")), on=["region_class", "variant_class"], how="left")
            .join(kin_avg.select("region_class", "variant_class", pl.col("genotype_error").alias("_cg"), pl.col("silence_error").alias("_cs")), on=["region_class", "variant_class"], how="left")
            .join(default, on=["region_class", "variant_class"], how="left")
        )
        measured_m = pl.col("_mg").is_not_null() & pl.col("_ms").is_not_null()
        measured_c = pl.col("_cg").is_not_null() & pl.col("_cs").is_not_null()
        rows = rows.with_columns(
            pl.when(measured_m).then(pl.col("_mg")).when(measured_c).then(pl.col("_cg")).otherwise(pl.col("_dg")).alias("genotype_error"),
            pl.when(measured_m).then(pl.col("_ms")).when(measured_c).then(pl.col("_cs")).otherwise(pl.col("_ds")).alias("silence_error"),
            pl.when(measured_m).then(pl.lit(RateBasis.METHOD.value)).when(measured_c).then(pl.lit(RateBasis.CALLER.value)).otherwise(pl.lit(RateBasis.DEFAULT.value)).alias("rate_basis"),
            pl.lit(facet["facet_id"]).alias("facet_id"),
            pl.lit(caller, dtype=pl.String).alias("caller"),
            pl.lit(version, dtype=pl.String).alias("caller_version"),
        )
        missing = rows.filter(pl.col("genotype_error").is_null() | pl.col("silence_error").is_null())
        if missing.height:
            where = ", ".join(sorted({f"{r['region_class']}/{r['variant_class']}" for r in missing.iter_rows(named=True)}))
            raise ValueError(
                f"facet {facet['facet_id']} has no atlas rate in {where} and no measured method gives a default there; pass default_rate=..."
            )
        out.append(rows.with_columns(pl.lit(ALL_BANDS).alias("confidence_band")).select(FACET_RATES.names()).cast(dict(FACET_RATES)))
        # Its bands: the method's own where it has any, else the caller's; a band no atlas row
        # measured is left out, and a row in it takes the average above.
        bands = own_bands if (own_bands := own.filter(pl.col("confidence_band") != ALL_BANDS)).height else kin.filter(pl.col("confidence_band") != ALL_BANDS)
        bands = bands.join(grid, on=["region_class", "variant_class"], how="semi")
        if bands.height:
            basis = RateBasis.METHOD.value if own_bands.height else RateBasis.CALLER.value
            out.append(
                bands.select(
                    pl.lit(facet["facet_id"]).alias("facet_id"), pl.lit(caller, dtype=pl.String).alias("caller"), pl.lit(version, dtype=pl.String).alias("caller_version"),
                    "region_class", "variant_class", "confidence_band", "genotype_error", "silence_error", pl.lit(basis).alias("rate_basis"),
                ).cast(dict(FACET_RATES))
            )  # fmt: skip
    return pl.concat(out)


# --------------------------------------------------------------------------------------------------
# Inputs


def _parents(
    person: Person | Loaded | Iterable[Loaded], *, refuse_lineage: bool = True, what: str = "a consensus", one: str = "one consensus"
) -> tuple[list[Loaded], pl.LazyFrame, list[str]]:
    """One `Loaded` per parent facet, sorted by `facet_id`, the links they carried, and warnings.
    `refuse_lineage` refuses two facets whose lineages meet (`_lineage_meetings`); otherwise each
    meeting is a warning (the N-way reading, which weighs nothing)."""
    warnings: list[str] = []
    if isinstance(person, Person):
        if person.one_person is False:
            raise SubjectError(f"the relatedness check read the facets of subject {person.subject!r} as more than one person; a consensus needs one")
        if person.one_person is None:
            warnings.append("the facets were not all checked as one person (a pair not run or not told); the consensus takes them as given")
        whole = Loaded(facets=person.facets, calls=person.calls, blocks=person.blocks, links=person.links, schema_version=person.schema_version)
        pieces = _pieces((whole,))
    else:
        given = (person,) if isinstance(person, Loaded) else tuple(person)
        pieces = _pieces(given)
    rows = [piece.facets.collect().row(0, named=True) for piece in pieces]
    ids = [row["facet_id"] for row in rows]
    twice = sorted({i for i in ids if ids.count(i) > 1})
    if twice:
        raise ValueError(f"facet(s) given more than once: {', '.join(twice)}")
    if len(pieces) < 2:
        raise ValueError(f"{what} needs two facets or more; {len(pieces)} given")
    subjects = sorted({row["subject"] for row in rows if row["subject"] is not None})
    if len(subjects) > 1:
        raise SubjectError(f"facets under {len(subjects)} different subjects cannot make {one}")
    already = sorted(row["facet_id"] for row in rows if row["relation"] == CONSENSUS)
    if already:
        raise ValueError(f"facet(s) {', '.join(already)} are consensus facets; their parents' evidence would count twice")
    order = sorted(range(len(pieces)), key=lambda i: ids[i])
    pieces = [pieces[i] for i in order]
    links = canonical_links(pl.concat([piece.links.select(LINKS.names()) for piece in pieces], how="vertical"))
    meetings = _lineage_meetings([rows[i] for i in order], links.collect())
    if meetings and refuse_lineage:
        raise ValueError(meetings[0])
    warnings += [f"{line} (read side by side, not refused: nothing is weighed here)" for line in meetings]
    return pieces, links, warnings


def _shared_libraries(rows: list[dict]) -> list[str]:
    """Warnings on parents that are not independent evidence by what their callers state (RM324): one
    line per stated library two facets or more share, naming them, and, where some parent states a
    library, one counting the facets that state none, whose independence is unknown. Where none states
    one, every parent is unknown alike, as in any store of unstated facets, and the line would say
    nothing new. The posterior still weighs every parent as independent; nothing is refused. Labels are
    compared exactly, as recorded, so the warning agrees with the consensus row's `stated_library`. A
    label is the caller's own and may name a person, so no line prints it: a shared library is told by
    its ordinal, the groups ordered by their first facet id."""
    groups: dict[str, list[str]] = {}
    unstated = 0
    for row in rows:
        library = row["stated_library"]
        if library is None:
            unstated += 1
        else:
            groups.setdefault(library, []).append(row["facet_id"])
    shared = sorted(sorted(ids) for ids in groups.values() if len(ids) > 1)
    lines = [
        f"{len(ids)} facet(s) share one stated library ({k} of {len(shared)} shared), not independent evidence though the posterior weighs them as such: {', '.join(ids)}"
        for k, ids in enumerate(shared, start=1)
    ]
    if unstated and groups:
        lines.append(
            f"{unstated} of {len(rows)} facet(s) state no library: whether they share reads with another facet is unknown, and the posterior weighs them as independent"
        )
    return lines


def _lineage_meetings(rows: list[dict], links: pl.DataFrame) -> list[str]:
    """Each pair of parents whose lineages meet, as the message `consensus` refuses it with, pairs in
    `facet_id` order: one made from the other, or both made from one facet (a chip's normalized facet
    beside an imputation stated from the chip, two derivations of one file). The same reads would count
    twice. Each facet's lineage is itself and every ancestor, through the lineage relations
    (`links.LINEAGE_RELATIONS`, `imputed_from` among them) and `derived_from`."""
    parents: dict[str, set[str]] = {}
    for link in links.filter(pl.col("relation").is_in(sorted(LINEAGE_RELATIONS))).iter_rows(named=True):
        parents.setdefault(link["to_facet_id"], set()).add(link["from_facet_id"])
    for row in rows:
        if row["derived_from"] is not None:
            parents.setdefault(row["facet_id"], set()).add(row["derived_from"])

    def lineage(facet_id: str) -> set[str]:
        seen: set[str] = set()
        todo = [facet_id]
        while todo:
            node = todo.pop()
            if node not in seen:
                seen.add(node)
                todo += list(parents.get(node, ()))
        return seen

    ids = sorted(row["facet_id"] for row in rows)
    lineages = {facet_id: lineage(facet_id) for facet_id in ids}
    found: list[str] = []
    for a, b in combinations(ids, 2):
        shared = lineages[a] & lineages[b]
        if not shared:
            continue
        made = [(child, parent) for child, parent in ((a, b), (b, a)) if parent in lineages[child]]
        if made:
            child, parent = made[0]
            found.append(f"facet {child} was made from facet(s) {parent}, also given; pass one of them, not both")
            continue
        # The nearest: a shared ancestor that is no ancestor of another shared one.
        nearest = sorted(node for node in shared if not any(node in lineage(other) for other in shared - {node}))
        found.append(f"facets {a} and {b} were both made from facet(s) {', '.join(nearest)}; its reads would count twice, so pass one of them, not both")
    return found


def _assembly(rows: list[dict], reference: "ReferenceStore | Path | str | None", warnings: list[str]) -> tuple[str | None, str | None, set[str] | None]:
    """The parents' one assembly (`assembly_label`, `ref_seqcol_digest`, the canonical contigs read, None
    for all of them), or a refusal. Parents read against several collections are compared contig by
    contig, as `concordance` compares two (`one_assembly.shared_contigs`), and name no one digest."""
    digests = {row["ref_seqcol_digest"] for row in rows}
    labels = {row["assembly_label"] for row in rows}
    read = [row for row in rows if row["ref_seqcol_digest"] is not None]
    if None not in digests:
        shared = shared_contigs(rows, reference, warnings)
        label = labels.pop() if len(labels) == 1 else None
        return label, digests.pop() if len(digests) == 1 else None, shared
    if len(labels) == 1 and None not in labels:
        label = labels.pop()
        warnings.append(f"assembly not checked by content: REF not read on every facet, all labelled {label}")
        shared = shared_contigs(read, reference, warnings) if len(digests - {None}) > 1 else None
        return label, None, shared
    if len(labels - {None}) > 1:
        raise ReferenceMismatchError(f"the facets are on {', '.join(sorted(labels - {None}))}; lift them onto one assembly first")
    raise ValueError("cannot tell the facets are on one assembly; run resolve_ref on them first")


# --------------------------------------------------------------------------------------------------
# Readings


_SILENT = (
    "filtered", "no_call", "covered", "several_rows", "other_span", "ref_unstated", "class_not_carried", "no_call_block", "unknown", "ploidy_differs",
)  # fmt: skip
"""Why a facet said nothing about an allele (the counts in the warnings). `ref_unstated`: its one row at
the position has a source REF that states no base and spells a sequence ALT (F23), so its genotype was
spelled against that `N` and says nothing of this allele's copies; the row is still there, so its
silence is not read by a block or the absence rule either. `class_not_carried`: its one row at the
position over the allele's REF would be read for copies (`site`), but the facet carries no allele of
the allele's class (none among its `variant_classes` where it wrote alleles of another, or the class
cut by its `content_filter`, `callset.class_gate`), so the row says no more of the allele than its silence would (RM300): an
SNV-only facet's row at the base an insertion is anchored on. Of an array (`callset.reads_per_probe`),
it wrote rows at the position and none of the allele's class (`callset.row_class_expr`): each row
probes its own allele, whatever classes the chip carries (RM303). Likewise a one-base `ref` block
over the position of a facet whose blocks are probe-shaped (`callset.blocks_per_probe`: a
GET-Evidence GFF's listed `REF` site) for any allele but an SNV (RM303). `no_call_block` and `unknown`
also where a `ref` block covers the position of an allele whose REF is longer than a base and a base of
the REF span reads `no_call`, or no block (RM329, `intervals.span_blocks`)."""


def _passes(filters: pl.Expr) -> pl.Expr:
    return filters.is_null() | filters.list.eval(~pl.element().is_in(["PASS", ""])).list.any().not_()


def _evidence(piece: Loaded, chrom: str, gq_on_reference: bool, *, vrs: bool = False) -> pl.DataFrame:
    """The facet's rows on `chrom`, graded as `genotype_evidence` grades them, with what matching needs;
    with `vrs`, their `vrs_allele_ids` too (the N-way reading meets alleles by them, RM323)."""
    ref = pl.coalesce("ref", "source_ref")
    calls = piece.calls.filter(pl.col("chrom") == chrom).with_row_index("_row").with_columns(
        ref.str.to_uppercase().alias("_ref_key"), pl.col("ref").is_not_null().alias("_ref_read"),
        unstated_sequence_alt().alias("_unstated"),
        # The class of the allele the row probes, read only for an array (`_readings`, RM303).
        row_class_expr(ref, pl.col("alts"), pl.col("source_gt")).alias("_row_class"),
    )
    keep = ("_row", "_ref_key", "_ref_read", "_unstated", "_row_class", "alts", "gt_alleles", "filters", *(("vrs_allele_ids",) if vrs else ()))
    # `evidence_basis` comes along: a row `liftover` derived from a reference call (RM355) speaks as its block would.
    return _calls_evidence(calls, gq_on_reference, piece.facets, keep=keep).collect()


def _stated_alleles(evidence: pl.DataFrame) -> pl.DataFrame:
    """One row per sequence ALT allele a row states, with the row's evidence. A row whose source REF
    states no base and which spells a sequence ALT (`_unstated`, F23) states none: its ALTs were spelled
    against the `N`, and read beside `ref` would be alleles the source never wrote. Its other ALTs are
    symbolic, never a small allele, so the whole row goes. Where `evidence` carries `vrs_allele_ids`,
    each allele gets `_vid`, the id in its ALT's slot (`k + 1`; the REF's is slot 0), as `concordance`
    reads it."""
    rows = evidence.filter((pl.col("alts").list.len() > 0) & ~pl.col("_unstated"))
    if "vrs_allele_ids" in rows.columns:
        rows = (
            rows.with_columns(pl.int_ranges(pl.col("alts").list.len(), dtype=pl.Int64).alias("_k"))
            .explode(["alts", "_k"], empty_as_null=False)
            .with_columns(pl.col("vrs_allele_ids").list.get(pl.col("_k") + 1, null_on_oob=True).alias("_vid"))
            .drop("_k", "vrs_allele_ids")
        )
    else:
        rows = rows.explode("alts", empty_as_null=False)
    exploded = (
        rows.rename({"alts": "alt"})
        .filter(pl.col("_ref_key").is_not_null() & ~pl.col("alt").is_in(sorted(NOT_A_VARIANT)))
        .with_columns(variant_class_expr(pl.col("_ref_key"), pl.col("alt")).alias("variant_class"))
    )
    return exploded.filter(pl.col("variant_class").is_in(list(_SMALL)))


def _minimal_spelling(frame: pl.DataFrame) -> pl.DataFrame:
    """`frame` (`pos`, `_ref_key`, `alt`) with `_mpos`, `_mref`, `_malt`: each spelling at its least, a common
    suffix trimmed, then a common prefix, while both alleles keep a base, so an indel keeps its anchor
    (RM361). `GA`→`GTA` is `G`→`GT`, `CG`→`CGT` is `G`→`GT` a base later, `CA`→`TA` the SNV `C`→`T`. The
    alleles are compared upper-cased, as VRS reads them, and `alt` keeps its own case. No base is shifted
    across a repeat: that needs the contig's sequence."""
    ref, alt = pl.col("_mref"), pl.col("_malt")
    both = (ref.str.len_chars() > 1) & (alt.str.len_chars() > 1)
    work = frame.with_columns(pl.col("pos").cast(pl.Int64).alias("_mpos"), pl.col("_ref_key").alias("_mref"), pl.col("alt").alias("_malt"))
    # The suffix first, then the prefix, a base at a time over every row that still can be trimmed: a padded
    # spelling has a base or two to lose, so the loops run a few times at most.
    for prefix in (False, True):
        while True:
            same = ref.str.slice(0, 1) == alt.str.slice(0, 1).str.to_uppercase() if prefix else ref.str.slice(-1) == alt.str.slice(-1).str.to_uppercase()
            trim = (both & same).fill_null(False)
            if not work.select(trim.any()).item():
                break
            work = work.with_columns(
                pl.when(trim).then(ref.str.slice(1) if prefix else ref.str.slice(0, ref.str.len_chars() - 1)).otherwise(ref).alias("_mref"),
                pl.when(trim).then(alt.str.slice(1) if prefix else alt.str.slice(0, alt.str.len_chars() - 1)).otherwise(alt).alias("_malt"),
                pl.when(trim & pl.lit(prefix)).then(pl.col("_mpos") + 1).otherwise(pl.col("_mpos")).alias("_mpos"),
            )
    return work


def _allele_sites(stated: list[pl.DataFrame], chrom: str, *, meet: str, read: list[pl.DataFrame] | None = None) -> tuple[pl.DataFrame, Callable[[pl.DataFrame], pl.DataFrame]]:
    """The alleles of one contig and how a facet's stated alleles meet them (RM323, RM361): `sites`
    (`_allele`, `pos`, `_ref_key`, `alt`, `variant_class`, `_vid`, `_site`, `chrom`, and `_read` where `read`
    is given) and `keyed`, which gives a frame of stated alleles (`_stated_alleles`) `_allele`, the key it
    meets them by: under `meet = "vrs"` the VRS id in its ALT's slot, else the id a stated row of the same
    minimal spelling (`_minimal_spelling`) carries, else that spelling; under `spelling` (the tests'
    control, as `consensus` met alleles before RM361) its spelling as written, alone. Trimming keeps a
    spelling's VRS allele, so two rows of one minimal spelling are one allele, minted or not: a padded
    `GA`→`GTA` without an id meets `G`→`GT`.

    Every row of `stated` (each facet's stated alleles, filtered and no-call rows included) keys the
    spelling-to-id map and spells the alleles: an allele's own spelling, where a facet that does not state
    it is read, is the least `(pos, REF, ALT)` of the minimal spellings of the rows stating it, and its
    class is that spelling's. With `read` (the rows `consensus` reads, a subset of `stated` per facet), only
    the alleles some row of `read` states are sites, `_read` saying whether one of those rows had its REF
    read; the spelling is still the least over every stating row, so the N-way reading and `consensus` read
    a silent facet at the same spelling. Sites are in canonical order, two alleles of one spelling (the
    control's) by their key."""
    columns = ("pos", "_ref_key", "alt", "variant_class", "_vid", "_ref_read")
    union = _minimal_spelling(pl.concat([frame.select(columns) for frame in stated]))
    written = pl.concat_str([pl.col("pos").cast(pl.String), pl.col("_ref_key"), pl.col("alt")], separator=":")
    minimal = pl.concat_str([pl.col("_mpos").cast(pl.String), pl.col("_mref"), pl.col("_malt").str.to_uppercase()], separator=":")
    by_spelling = union.filter(pl.col("_vid").is_not_null()).group_by(minimal.alias("_spell")).agg(pl.col("_vid").min().alias("_spell_vid"))

    def keyed(frame: pl.DataFrame) -> pl.DataFrame:
        if meet == "spelling":
            return frame.with_columns((pl.lit("spelling:") + written).alias("_allele"))
        trimmed = frame if "_mpos" in frame.columns else _minimal_spelling(frame)
        return (
            trimmed.with_columns(minimal.alias("_spell"))
            .join(by_spelling, on="_spell", how="left", maintain_order="left")
            .with_columns(pl.coalesce("_vid", "_spell_vid", pl.lit("spelling:") + pl.col("_spell")).alias("_allele"))
            .select(*frame.columns, "_allele")
        )

    sites = (
        keyed(union)
        .sort("_mpos", "_mref", "_malt")
        .group_by("_allele", maintain_order=True)
        .agg(pl.col("_mpos", "_mref", "_malt").first(), pl.col("_vid").min())
        .select(
            "_allele", pl.col("_mpos").cast(union.schema["pos"]).alias("pos"), pl.col("_mref").alias("_ref_key"), pl.col("_malt").alias("alt"),
            variant_class_expr(pl.col("_mref"), pl.col("_malt")).cast(union.schema["variant_class"]).alias("variant_class"), "_vid",
        )
    )  # fmt: skip
    if read is not None:
        speaking = keyed(pl.concat([frame.select(columns) for frame in read])).group_by("_allele").agg(pl.col("_ref_read").any().alias("_read"))
        sites = sites.join(speaking, on="_allele", how="inner")
    sites = sites.sort("pos", "_ref_key", "alt", "_allele").with_columns(pl.int_range(pl.len(), dtype=pl.UInt32).alias("_site"), pl.lit(chrom).alias("chrom"))
    return sites, keyed


def _refuse_mixed_ids(pieces: list[Loaded], rows: list[dict], what: str) -> None:
    """Refuse facets of which some carry VRS ids and some carry none where one of the latter states an
    indel or an MNV (RM361). Alleles meet by id, and a row with none by its spelling, so such a facet's
    indel spelled otherwise than the minted facets spell it would be two alleles, each read where the
    facet did not write it: a `ref` block there reads `reference` beside its own call. A facet stating SNVs
    alone is read, since a single base has one spelling and meets the minted rows' ids. Ids withheld for
    some alleles of a minted facet (charter 4) are not refused, nor a facet `mint_vrs_ids` ran on that had
    every id withheld: its `vrs_errors` say so, and minting it again would change nothing. One pass over each facet's rows, before any
    contig is read."""
    ref = pl.coalesce("ref", "source_ref")
    sequence = pl.element().str.contains(r"^[ACGTNacgtn]*$")
    longer = (
        (ref.str.len_chars() > 1) & pl.col("alts").list.eval(sequence & (pl.element().str.len_chars() > 0)).list.any()
    ) | pl.col("alts").list.eval(sequence & (pl.element().str.len_chars() != 1)).list.any()
    found = pl.collect_all(
        [
            piece.calls.select(
                (pl.col("vrs_allele_ids").is_not_null() | pl.col("vrs_errors").is_not_null()).any().alias("minted"), longer.fill_null(False).any().alias("longer")
            )
            for piece in pieces
        ]
    )
    minted = [frame["minted"][0] for frame in found]
    if not any(minted):
        return
    unminted = [row["facet_id"] for row, is_minted, frame in zip(rows, minted, found) if not is_minted and frame["longer"][0]]
    if unminted:
        raise ValueError(
            f"{len(unminted)} of {len(rows)} facet(s) carry no VRS ids and state an indel or MNV, beside facets that carry them: "
            f"{', '.join(unminted)}. Alleles meet by VRS id, so such an indel spelled otherwise would read as two alleles in {what}; "
            "run mint_vrs_ids on those facets first"
        )


def _copies_of(gt_alleles: str, alt: str) -> pl.Expr:
    """Copies of the row's `alt` among the haplotypes of `gt_alleles` (two slots at most are counted)."""
    slots = [(pl.col(gt_alleles).list.get(i, null_on_oob=True) == pl.col(alt)).fill_null(False).cast(pl.Int8) for i in range(2)]
    return pl.sum_horizontal(slots).cast(pl.Int8)


def _fully_called(gt_alleles: str) -> pl.Expr:
    col = pl.col(gt_alleles)
    return (col.is_not_null() & col.list.len().is_between(1, 2) & ~col.list.eval(pl.element().is_null()).list.any()).fill_null(False)


def _fsum_each(lists: pl.Series) -> pl.Series:
    """`math.fsum` of each list of `lists` (a null list stays null)."""
    return pl.Series(lists.name, [None if values is None else math.fsum(values) for values in lists.to_list()], dtype=pl.Float64)


def _exact_sum(terms: pl.Expr) -> pl.Expr:
    """The correctly rounded sum of each list of `terms` (RM387): the float nearest the exact sum of its values, by
    `math.fsum`, nulls dropped. It depends on the values alone, never on their order, so a site reads alike in any
    window and at any thread count, and two sums whose values add to the same exact number are equal to the bit: an
    exact tie between two numbers of copies is read as one even where their terms differ (a graded block and an absence
    on one side, two stated rows on the other). A `group_by` sum adds in the order of the frame's rows, and any fixed
    order (ascending included) rounds such a tie one way or the other."""
    return terms.list.drop_nulls().map_batches(_fsum_each, return_dtype=pl.Float64, is_elementwise=True)


def _vector_copies(frame: pl.DataFrame) -> pl.DataFrame:
    """Per `_site`, the distribution over copies of `alt` from `genotype_probabilities` over
    `genotype_alleles` (VCF genotype order), as `_q0`, `_q1`, `_q2` and `_ploidy`.

    Haploid when the vector has one entry per allele, diploid when it has `n(n+1)/2`; diploid genotype
    `j/k` (j <= k) sits at index `k(k+1)/2 + j`. A vector of another length, an allele list that does
    not hold `alt` exactly once, or a total of zero gives no row: the reading falls back to the
    genotype."""
    empty = pl.DataFrame(schema={"_site": pl.UInt32, "_q0": pl.Float64, "_q1": pl.Float64, "_q2": pl.Float64, "_ploidy": pl.Int8})
    if frame.is_empty():
        return empty
    alleles, probabilities = pl.col("genotype_alleles"), pl.col("genotype_probabilities")
    n = alleles.list.len().cast(pl.Int64)
    length = probabilities.list.len().cast(pl.Int64)
    work = frame.select(
        "_site",
        probabilities.alias("_v"),
        alleles.alias("_alleles"),
        pl.col("alt"),
        pl.when(length == n).then(1).when(length == n * (n + 1) // 2).then(2).cast(pl.Int8).alias("_ploidy"),
    )
    hits = work.select("_site", "_alleles", "alt").explode("_alleles", empty_as_null=False).with_columns(
        pl.int_range(pl.len(), dtype=pl.Int64).over("_site").alias("_j")
    )
    found = hits.filter(pl.col("_alleles") == pl.col("alt")).group_by("_site").agg(pl.len().alias("_hits"), pl.col("_j").first().alias("_i"))
    work = work.join(found.filter(pl.col("_hits") == 1).select("_site", "_i"), on="_site", how="inner").filter(pl.col("_ploidy").is_not_null())
    if work.is_empty():
        return empty
    g = pl.col("_g")
    high = (((8 * g + 1).cast(pl.Float64).sqrt() - 1) / 2).floor().cast(pl.Int64)
    long = (
        work.with_columns(pl.int_ranges(pl.col("_v").list.len(), dtype=pl.Int64).alias("_g"))
        .explode(["_v", "_g"], empty_as_null=False)
        .with_columns(high.alias("_k"))
        .with_columns((g - pl.col("_k") * (pl.col("_k") + 1) // 2).alias("_jj"))
        .with_columns(
            pl.when(pl.col("_ploidy") == 1).then((g == pl.col("_i")).cast(pl.Int8))
            .otherwise(((pl.col("_jj") == pl.col("_i")).cast(pl.Int8) + (pl.col("_k") == pl.col("_i")).cast(pl.Int8)))
            .alias("_copies")
        )
    )  # fmt: skip
    # Each sum is the correctly rounded sum of its site's own entries (`_exact_sum`, RM387), never a `group_by` sum, whose
    # order follows the frame's rows: a site reads alike in any window and at any thread count, and a tie is a tie.
    v = pl.col("_v")
    wide = (
        long.group_by("_site")
        .agg(v.alias("_total"), *[v.filter(pl.col("_copies") == k).alias(f"_c{k}") for k in range(3)])
        .with_columns(_exact_sum(pl.col(name)) for name in ("_total", "_c0", "_c1", "_c2"))
        .filter(pl.col("_total") > 0)
    )
    # Divided on each site's own row, never by a total joined beside every copy of it: joined from a frame of one site,
    # polars broadcasts the total and multiplies by its reciprocal, a last bit off the division (RM386).
    total = pl.col("_total")
    return wide.join(work.select("_site", "_ploidy"), on="_site").select(
        pl.col("_site").cast(pl.UInt32),
        (pl.col("_c0") / total).alias("_q0"),
        (pl.col("_c1") / total).alias("_q1"),
        pl.when(pl.col("_ploidy") == 2).then(pl.col("_c2") / total).alias("_q2"),
        "_ploidy",
    )


_READING = pl.Schema(
    {"_site": pl.UInt32, "_reading": pl.String, "_ploidy": pl.Int8, "_hard": pl.Int8, "_q0": pl.Float64, "_q1": pl.Float64, "_q2": pl.Float64, "_gp_lik": pl.Boolean,
     "_band": pl.String, "_spread": pl.Float64}
)  # fmt: skip
"""One facet's reading of one allele: `_reading` is `stated`, `site`, `ref_block`, `absence` or one of
`_SILENT`; a hard reading has `_hard` copies (its ploidy, or null where the source did not say), a
graded one `_q0.._q2`. A stated one has `_band`, the band of its row's own confidence (`none` where
the row states none). A block graded by its GQ (`BlockGrade.GQ`) is hard at zero copies with
`_spread`, the share `10^(-GQ/10)` spread evenly over the other copies once the site's ploidy is known."""

_DETAIL = pl.Schema(
    {"_part": pl.String, "_vid": pl.String, "_fpos": pl.UInt32, "_fref": pl.String, "_falt": pl.String, "_gt": pl.List(pl.String), "_filters": pl.List(pl.String),
     "_conf": pl.Float64, "_basis": pl.String, "_bgq": pl.Float64, "_derived_row": pl.Boolean, "_cover_state": pl.String}
)  # fmt: skip
"""What `_readings(detail=True)` adds for the N-way reading (`just_vcf.readings`, RM323): `_part`, which of
the three readings answered (`stated`, `site`, `absence`, the last also for a block); the row read (a
row stating the allele: its own spelling `_fpos`, `_fref`, `_falt` and VRS id `_vid`; the one row at the
position, its `_fpos`), its genotype `_gt` and `filters`, whatever its filters say, and its grade
(`_conf`, `_basis`, `genotype_evidence`'s); of a block, its grade by the block rule (`_conf`, `_basis`) and
its GQ (`_bgq`), over a REF span the least GQ of the blocks tiling it, which need not be the weakest
block's by the block rule (RM339) that `_conf` grades; `_derived_row`, whether the row read is one `liftover`
derived from a reference call (RM355), filtered or not; of an allele inside another record (`covered`), that
record (`_fpos`, `_gt`, `_filters`, `_conf`, `_basis`) and `_cover_state`, the N-way state it gives
(`_cover_reading`, RM361)."""


def _cover_reading(probe: pl.DataFrame, evidence: pl.DataFrame, chrom: str) -> pl.DataFrame:
    """Of each allele of `probe` inside another record of the facet (`_covered`), the record that answers
    for it and the N-way state it gives (RM361): `_cover_state`, and the record's position, genotype,
    filters and grade (`_fpos`, `_gt`, `_filters`, `_cover_conf`, `_cover_basis`).

    A record that failed a filter (DeepVariant's `RefCall`) gives `filtered`, whatever its genotype; a
    passing one holding an allele other than its REF on a haplotype (a deletion held, `1/.` included) gives
    `other`; a passing one with a haplotype uncalled and none holding an allele gives `no_call`; a passing call of REF on every haplotype gives
    `reference` where its span holds the allele's whole REF span, and `not_looked` where it holds only
    part of it (it says nothing of the rest, as a block over part of a span says nothing, RM329). Where
    several records cover the allele, a passing one answers before a filtered one, and among passing ones
    an allele held before a call of REF, before a no-call; then the first in file order."""
    empty = pl.DataFrame(schema={"_site": pl.UInt32, "_cover_state": pl.String, "_fpos": pl.UInt32, "_gt": pl.List(pl.String), "_filters": pl.List(pl.String),
                                 "_cover_conf": pl.Float64, "_cover_basis": pl.String})  # fmt: skip
    asked = probe.filter(pl.col("_covered")).select(
        "_site", pl.lit(chrom).alias("chrom"), "_at", (pl.col("_at") + pl.col("_ref_key").str.len_chars().cast(pl.Int64) - 1).alias("_last")
    )
    if asked.is_empty():
        return empty
    records = evidence.select(
        pl.lit(chrom).alias("chrom"), "_row", pl.col("pos").cast(pl.Int64).alias("_rstart"), pl.coalesce("end_pos", "pos").cast(pl.Int64).alias("_rend"),
        pl.col("_ref_key").alias("_rref"), "gt_alleles", "filters", "confidence", pl.col("grade_basis").cast(pl.String).alias("_rbasis"),
    )  # fmt: skip
    hits = covering(asked.lazy(), records.lazy(), [chrom], at="_at", start="_rstart", end="_rend").filter(pl.col("_rstart") < pl.col("_at"))
    holds = pl.any_horizontal(
        [(pl.col("gt_alleles").list.get(i, null_on_oob=True).str.to_uppercase() != pl.col("_rref")).fill_null(False) for i in range(2)]
    )
    rank = (
        pl.when(~_passes(pl.col("filters"))).then(3)
        .when(holds).then(0)
        .when(~_fully_called("gt_alleles")).then(2)
        .otherwise(1)
    )  # fmt: skip
    picked = hits.with_columns(rank.alias("_rank")).sort("_site", "_rank", "_row").unique("_site", keep="first", maintain_order=True)
    state = (
        pl.when(pl.col("_rank") == 3).then(pl.lit("filtered"))
        .when(pl.col("_rank") == 2).then(pl.lit("no_call"))
        .when(pl.col("_rank") == 0).then(pl.lit("other"))
        .when(pl.col("_rend") >= pl.col("_last")).then(pl.lit("reference"))
        .otherwise(pl.lit("not_looked"))
    )  # fmt: skip
    return picked.select(
        pl.col("_site").cast(pl.UInt32), state.alias("_cover_state"), pl.col("_rstart").cast(pl.UInt32).alias("_fpos"), pl.col("gt_alleles").alias("_gt"),
        pl.col("filters").alias("_filters"), pl.col("confidence").cast(pl.Float64).alias("_cover_conf"), pl.col("_rbasis").alias("_cover_basis"),
    )  # fmt: skip


def _readings(
    sites: pl.DataFrame,
    evidence: pl.DataFrame,
    stated: pl.DataFrame,
    piece: Loaded,
    facet: dict,
    chrom: str,
    declared: set[str],
    *,
    pass_only: bool,
    gp_as: GpReading,
    force: bool,
    duplicates: Counter,
    part_spans: Counter,
    block_grade: BlockGrade = BlockGrade.LIKELIHOODS,
    detail: bool = False,
) -> pl.DataFrame:
    """What one facet says about each allele of `sites` on `chrom` (`_READING`). `part_spans` counts, per
    facet, the alleles whose position a `ref` block covers and the rest of whose REF span it does not.

    A stated row (of `stated`, keyed by `_allele_sites`' `keyed`) meets an allele of `sites` by `_allele`: a
    VRS id where there is one (RM323, RM361). A facet that does not state an allele is read at the spelling
    `sites` gives it. With `detail`, each reading carries
    `_DETAIL` too, what the N-way reading gives out: the row read, its genotype, filters and grade, and
    the block's; and a vector is turned into copies for a filtered row and for a posterior as well (the
    N-way reading weighs nothing, so neither `pass_only` nor `gp_as` hides one)."""
    mine = stated.sort("_row").unique(subset="_allele", keep="first", maintain_order=True)
    duplicates[facet["facet_id"]] += stated.height - mine.height
    hit = sites.select("_site", "_allele").join(mine, on="_allele", how="inner")
    vector = pl.col("grade_basis").cast(pl.String).is_in([GradeBasis.GL.value, GradeBasis.GQ.value]) | (
        (pl.col("grade_basis").cast(pl.String) == GradeBasis.GP.value) & pl.lit(gp_as is GpReading.LIKELIHOOD or detail)
    )
    hit = hit.with_columns(
        (_passes(pl.col("filters")) | pl.lit(not pass_only)).alias("_pass"),
        (vector & pl.col("genotype_probabilities").is_not_null()).alias("_vector"),
        _fully_called("gt_alleles").alias("_called"),
        _copies_of("gt_alleles", "alt").alias("_count"),
        pl.col("gt_alleles").list.len().cast(pl.Int8).alias("_gt_ploidy"),
        (pl.col("grade_basis").cast(pl.String) == GradeBasis.GP.value).alias("_gp_lik"),
    )
    graded = _vector_copies(hit.filter((pl.col("_pass") | pl.lit(detail)) & pl.col("_vector")))
    hit = hit.join(graded, on="_site", how="left")
    # A row `liftover` derived from a reference call (RM355) states what the source's reference block or `0/0`
    # record stated, re-spelled against the target: it speaks as a block does (`derived`, the silence error).
    derived = derived_evidence()
    stated_detail = [
        pl.lit("stated").alias("_part"), pl.col("pos").alias("_fpos"), pl.col("_ref_key").alias("_fref"), pl.col("alt").alias("_falt"),
        pl.col("gt_alleles").alias("_gt"), pl.col("filters").alias("_filters"), pl.col("confidence").alias("_conf"),
        pl.col("grade_basis").cast(pl.String).alias("_basis"), pl.col("_vid").alias("_vid") if "_vid" in hit.columns else pl.lit(None, dtype=pl.String).alias("_vid"),
        derived.alias("_derived_row"),
    ] if detail else []  # fmt: skip
    stated_reading = hit.select(
        *stated_detail,
        "_site",
        pl.when(~pl.col("_pass")).then(pl.lit("filtered"))
        .when((pl.col("_q0").is_not_null() | pl.col("_called")) & derived).then(pl.lit("derived"))
        .when(pl.col("_q0").is_not_null() | pl.col("_called")).then(pl.lit("stated"))
        .otherwise(pl.lit("no_call")).alias("_reading"),
        pl.when(pl.col("_q0").is_not_null()).then(pl.col("_ploidy")).when(pl.col("_called")).then(pl.col("_gt_ploidy")).alias("_ploidy"),
        pl.when(pl.col("_q0").is_null() & pl.col("_called")).then(pl.col("_count")).alias("_hard"),
        "_q0", "_q1", "_q2",
        (pl.col("_q0").is_not_null() & pl.col("_gp_lik")).alias("_gp_lik"),
        confidence_band(pl.col("confidence")).alias("_band"),
    )  # fmt: skip

    rest = sites.join(hit.select("_site"), on="_site", how="anti")
    first = [
        pl.len().alias("_rows"),
        *[pl.col(name).sort_by("_row").first().alias(alias) for name, alias in (
            ("_ref_key", "_other_ref"), ("end_pos", "_other_end"), ("gt_alleles", "_other_gt"), ("filters", "_other_filters"),
            ("_unstated", "_other_unstated"), ("evidence_basis", "_other_evidence"),
            *((("confidence", "_other_conf"), ("grade_basis", "_other_basis")) if detail else ()),
        )],
    ]  # fmt: skip
    per_probe = reads_per_probe(facet)
    if per_probe:
        # An array's rows are read per probe (RM303): each allele meets the rows at its position, and a
        # row is there for it only where it probes the allele's class. A row whose class is unknown (its
        # REF not read, no `I`/`D` code) is there for every allele, as a facet's rows whose classes were
        # not counted are read: not knowing is not another class.
        met = rest.select("_site", "pos", pl.col("variant_class").cast(pl.String).alias("_class")).join(evidence, on="pos", how="inner")
        speaks = (pl.col("_row_class") == pl.col("_class")) | pl.col("_row_class").is_null()
        rest = rest.join(met.filter(speaks).group_by("_site").agg(first), on="_site", how="left")
        rest = rest.join(met.group_by("_site").agg(pl.len().alias("_rows_any")), on="_site", how="left")
        # Rows there, none of the allele's class: the chip's other probes, silent on it. The rows are
        # still there, so no block or absence rule reads the position either.
        rest = rest.with_columns((pl.col("_rows").is_null() & pl.col("_rows_any").is_not_null()).alias("_probe_other"))
        rest = rest.with_columns(pl.coalesce("_rows", "_rows_any").alias("_rows")).drop("_rows_any")
    else:
        rest = rest.join(evidence.group_by("pos").agg(first), on="pos", how="left").with_columns(pl.lit(False).alias("_probe_other"))
    same_span = (pl.col("_other_ref") == pl.col("_ref_key")) | (
        pl.col("_other_ref").is_null() & (pl.col("variant_class").cast(pl.String) == VariantClass.SNV.value)
        & (pl.col("_other_end").is_null() | (pl.col("_other_end").cast(pl.Int64) == pl.col("pos").cast(pl.Int64)))
    )  # fmt: skip
    one = (pl.col("_rows") == 1).fill_null(False) & same_span.fill_null(False)
    # The one row there spells its sequence ALTs against an `N` (F23): `N` → `G`, `0/0`, read over `T`
    # would be zero copies of `T` → `C` from a base the source never named. Silent, never `site`.
    unstated = one & pl.col("_other_unstated").fill_null(False)
    # Nor the one row of a facet that carries no allele of this allele's class (RM300, concordance's
    # RM299): an SNV-only facet's row at the base an insertion is anchored on holds REF there whatever
    # the insertion, and would vote zero copies of it. Where `class_gate` says the facet's silence
    # speaks for no allele of the class, its rows speak for none either. Classes not counted (null),
    # or counted with no allele of any class (`[]`, `no_variant_allele`), are unknown, and the row is
    # read as it is. An array is not asked of `class_gate` (RM303): its rows were met by class above.
    unsaid = [] if per_probe else [cls.value for cls in VariantClass if class_gate(facet, cls) in CLASS_UNSAID]
    not_carried = pl.col("_probe_other") | (one & ~unstated & pl.col("variant_class").cast(pl.String).is_in(unsaid))
    readable = one & ~unstated & ~not_carried
    rest = rest.with_columns(
        _fully_called("_other_gt").alias("_called"),
        _copies_of("_other_gt", "alt").alias("_count"),
        pl.col("_other_gt").list.len().cast(pl.Int8).alias("_gt_ploidy"),
        (_passes(pl.col("_other_filters")) | pl.lit(not pass_only)).alias("_pass"),
    )
    site_detail = [
        pl.lit("site").alias("_part"), pl.when(readable).then(pl.col("pos")).alias("_fpos"),
        pl.when(readable).then(pl.col("_other_gt")).alias("_gt"), pl.when(readable).then(pl.col("_other_filters")).alias("_filters"),
        pl.when(readable).then(pl.col("_other_conf")).alias("_conf"), pl.when(readable).then(pl.col("_other_basis").cast(pl.String)).alias("_basis"),
        pl.when(readable).then(pl.col("_other_evidence").cast(pl.String).is_in(sorted(DERIVED_EVIDENCE)).fill_null(False)).alias("_derived_row"),
    ] if detail else []  # fmt: skip
    site_reading = rest.filter(pl.col("_rows").is_not_null()).select(
        *site_detail,
        "_site",
        pl.when(not_carried).then(pl.lit("class_not_carried"))
        .when(pl.col("_rows") > 1).then(pl.lit("several_rows")).when(~one).then(pl.lit("other_span"))
        .when(unstated).then(pl.lit("ref_unstated"))
        .when(~pl.col("_pass")).then(pl.lit("filtered"))
        .when(pl.col("_called") & pl.col("_other_evidence").cast(pl.String).is_in(sorted(DERIVED_EVIDENCE)).fill_null(False)).then(pl.lit("derived"))
        .when(pl.col("_called")).then(pl.lit("site"))
        .otherwise(pl.lit("no_call")).alias("_reading"),
        pl.when(readable & pl.col("_pass") & pl.col("_called")).then(pl.col("_gt_ploidy")).alias("_ploidy"),
        pl.when(readable & pl.col("_pass") & pl.col("_called")).then(pl.col("_count")).alias("_hard"),
    )  # fmt: skip

    silent = rest.filter(pl.col("_rows").is_null()).select("_site", "pos", "variant_class", "_ref_key").with_columns(pl.col("pos").cast(pl.Int64).alias("_at"))
    # Inside a record that starts before the position and spans it (a deletion): not absent, and no
    # reading of this allele either.
    spans = (
        evidence.select(pl.col("pos").cast(pl.Int64).alias("_start"), pl.coalesce("end_pos", "pos").cast(pl.Int64).alias("_end"))
        .sort("_start")
        .with_columns(pl.col("_end").cum_max().alias("_reach"))
    )
    probe = silent.sort("_at").join_asof(spans.select("_start", "_reach"), left_on="_at", right_on="_start", strategy="backward", allow_exact_matches=False)
    probe = probe.with_columns((pl.col("_reach").is_not_null() & (pl.col("_reach") >= pl.col("_at"))).alias("_covered"))
    if detail:
        probe = probe.join(_cover_reading(probe, evidence, chrom), on="_site", how="left", maintain_order="left")
    # Every block over the position (a lifted facet keeps overlapping ones), then the one
    # `reference_support` answers with, its GQ and likelihoods breaking what ties remain.
    blocks = piece.blocks.select(
        "chrom", pl.col("pos").cast(pl.Int64).alias("_bstart"), pl.col("end_pos").cast(pl.Int64).alias("_bend"), pl.col("kind").cast(pl.String).alias("_kind"),
        pl.col("gl").cast(pl.List(pl.Float64)).alias("_gl"), pl.col("gq").cast(pl.Float64).alias("_gq"),
    )  # fmt: skip
    hits = covering(probe.select("_site", "_at").with_columns(pl.lit(chrom).alias("chrom")).lazy(), blocks, [chrom], at="_at", start="_bstart", end="_bend")
    chosen = nearest_block(hits, "_site", start="_bstart", end="_bend", kind="_kind", then=_BLOCK_TIES).select(
        "_site", "_kind", "_gl", "_gq", (pl.col("_bstart") == pl.col("_bend")).alias("_one_base")
    )
    probe = probe.join(chosen, on="_site", how="left", maintain_order="left")
    reads_reference = [cls for cls in _SMALL if absence_is_reference(facet, cls, force=force) is True] if chrom in declared else []
    gl = pl.col("_gl")
    usable = (gl.list.len().is_between(2, 3) & gl.list.eval(pl.element().is_finite() | (pl.element() == float("-inf"))).list.all() & gl.list.max().is_finite()).fill_null(False)
    weights = gl.list.eval(((pl.element() - pl.element().max()) * _LN10).exp())
    total = weights.list.sum()
    # A one-base `ref` block of a facet whose blocks are probe-shaped (RM303, `blocks_per_probe`: an
    # array, a GET-Evidence GFF's listed `REF` site) speaks for an SNV at its base only: for any other
    # allele it is silent (`class_not_carried`), never a vote of zero copies. A caller's block votes,
    # where it holds the allele's whole REF span (RM329, below).
    probe_block = (
        pl.lit(blocks_per_probe(facet))
        & (pl.col("_kind") == "ref")
        & pl.col("_one_base")
        & (pl.col("variant_class").cast(pl.String) != VariantClass.SNV.value)
    ).fill_null(False)
    is_ref = (pl.col("_kind") == "ref").fill_null(False) & ~probe_block
    # A deletion or an MNV replaces every base of its REF (RM329): a `ref` block over its position says
    # nothing of the bases after it, so the block speaks only where every base of the span reads `ref`
    # (`span_blocks`, the position rule at each base). A no-call block over a base of it leaves the facet
    # silent as `no_call_block`, a base nothing covers as `unknown`. An insertion's REF is its anchor
    # base, read as before: a caller that called that base looked for an insertion there. Where every
    # base reads `ref`, the weakest block over the span grades it (RM339): the one stating the least
    # confidence in hom-ref by the block rule, or one lacking what the rule reads, which withholds the
    # number for the whole span; its GQ and likelihoods take the place of the first base's block's.
    longer = probe.filter((is_ref & ~pl.col("_covered") & (pl.col("_ref_key").str.len_chars() > 1)).fill_null(False))
    span_reads = span_blocks(
        longer.select("_site", pl.lit(chrom).alias("chrom"), "_at", (pl.col("_at") + pl.col("_ref_key").str.len_chars().cast(pl.Int64) - 1).alias("_last")),
        blocks, key="_site", at="_at", last="_last", start="_bstart", end="_bend", kind="_kind", one_base_ref_silent=blocks_per_probe(facet),
        then=_BLOCK_TIES, weakest=_ref_block_phred(gl, pl.col("_gq"), usable, gq_on_reference=False, block_grade=block_grade),
        carry={"_gl": "_span_gl", "_gq": "_span_gq"}, least={"_gq": "_span_least_gq"} if detail else None,
    )  # fmt: skip
    whole = (pl.col(SPAN) == SpanReading.REF.value).fill_null(False)
    probe = probe.join(span_reads, on="_site", how="left", maintain_order="left").with_columns(
        pl.when(whole).then(pl.col("_span_gl")).otherwise(pl.col("_gl")).alias("_gl"),
        pl.when(whole).then(pl.col("_span_gq")).otherwise(pl.col("_gq")).alias("_gq"),
        *([pl.when(whole).then(pl.col("_span_least_gq")).otherwise(pl.col("_gq")).alias("_least_gq")] if detail else []),
    )
    part = (pl.col(SPAN).is_not_null() & (pl.col(SPAN) != SpanReading.REF.value)).fill_null(False)
    part_spans[facet["facet_id"]] += probe.filter(part).height
    is_ref = is_ref & ~part
    # The block rule (`BlockGrade`), as `genotype_evidence` applies it; `gq_on_reference` speaks for
    # calls only here, so a block is graded by GQ only under the rule that says so.
    rule = _ref_block_grade(gl, pl.col("_gq"), usable, gq_on_reference=False, block_grade=block_grade)
    graded_block = is_ref & (rule == GradeBasis.GL.value).fill_null(False)
    gq_block = is_ref & (rule == GradeBasis.GQ.value).fill_null(False)
    absent_reference = pl.col("_kind").is_null() & pl.col("variant_class").cast(pl.String).is_in(reads_reference)
    absence_detail = [
        pl.lit("absence").alias("_part"),
        pl.when(~pl.col("_covered") & is_ref).then(pl.col("_least_gq")).alias("_bgq"),
        "_cover_state", "_fpos", "_gt", "_filters",
        pl.when(pl.col("_covered")).then(pl.col("_cover_basis"))
        .when(is_ref).then(pl.coalesce(rule, pl.lit(GradeBasis.BLOCK.value)))
        .when(probe_block).then(None)
        .when(part & (pl.col(SPAN) == SpanReading.NO_CALL.value)).then(pl.lit(GradeBasis.NO_CALL.value))
        .when(part).then(pl.lit(GradeBasis.ABSENT_UNKNOWN.value))
        .when(pl.col("_kind").is_not_null()).then(pl.lit(GradeBasis.NO_CALL.value))
        .when(absent_reference).then(pl.lit(GradeBasis.ABSENT_REFERENCE.value))
        .otherwise(pl.lit(GradeBasis.ABSENT_UNKNOWN.value)).alias("_basis"),
        pl.when(pl.col("_covered")).then(pl.col("_cover_conf"))
        .when(is_ref).then(_ref_block_phred(gl, pl.col("_gq"), usable, gq_on_reference=False, block_grade=block_grade)).alias("_conf"),
    ] if detail else []  # fmt: skip
    absence_reading = probe.select(
        *absence_detail,
        "_site",
        pl.when(pl.col("_covered")).then(pl.lit("covered"))
        .when(is_ref).then(pl.lit("ref_block"))
        .when(probe_block).then(pl.lit("class_not_carried"))
        .when(part & (pl.col(SPAN) == SpanReading.NO_CALL.value)).then(pl.lit("no_call_block"))
        .when(part).then(pl.lit("unknown"))
        .when(pl.col("_kind").is_not_null()).then(pl.lit("no_call_block"))
        .when(pl.col("variant_class").cast(pl.String).is_in(reads_reference)).then(pl.lit("absence"))
        .otherwise(pl.lit("unknown")).alias("_reading"),
        pl.when(~pl.col("_covered") & (graded_block | (gq_block & usable))).then(gl.list.len() - 1).cast(pl.Int8).alias("_ploidy"),
        pl.when(~pl.col("_covered") & graded_block).then(None)
        .when(~pl.col("_covered") & (is_ref | (pl.col("_kind").is_null() & pl.col("variant_class").cast(pl.String).is_in(reads_reference)))).then(0)
        .cast(pl.Int8).alias("_hard"),
        pl.when(~pl.col("_covered") & graded_block).then(weights.list.get(0) / total).alias("_q0"),
        pl.when(~pl.col("_covered") & graded_block).then(weights.list.get(1) / total).alias("_q1"),
        pl.when(~pl.col("_covered") & graded_block & (gl.list.len() == 3)).then(weights.list.get(2, null_on_oob=True) / total).alias("_q2"),
        # A product with the reciprocal, never a division by a literal: polars divides a column of one row truly and a
        # longer one by the reciprocal, so a window of one allele would read otherwise than the contig (RM386).
        pl.when(~pl.col("_covered") & gq_block).then((-pl.col("_gq") * (1.0 / 10.0) * _LN10).exp()).alias("_spread"),
    )  # fmt: skip
    schema = {**_READING, **_DETAIL} if detail else _READING
    pieces = [frame for frame in (stated_reading, site_reading, absence_reading) if frame.height]
    if not pieces:
        return pl.DataFrame(schema=schema)
    return pl.concat(
        [frame.select([pl.col(name).cast(dtype) if name in frame.columns else pl.lit(None, dtype=dtype).alias(name) for name, dtype in schema.items()]) for frame in pieces]
    ).with_columns(pl.col("_gp_lik").fill_null(False))


# --------------------------------------------------------------------------------------------------
# The posterior


def _site_rates(sites: pl.DataFrame, rates: pl.DataFrame, regions: RegionSet | None) -> pl.DataFrame:
    """Per allele and parent, the genotype and silence error rates it is weighted by: the highest rate
    among the region classes holding the allele (`all` where none does), and whether any of those
    came from the default. `_ge_<band>` is the genotype rate of a row of that confidence band, where
    the facet has one measured in `all` for the allele's variant class (else null); a class holding
    the allele that did not measure the band gives its average there."""
    probe = sites.select("_site", "chrom", "variant_class", pl.col("pos").cast(pl.Int64).alias("_at")).sort("chrom", "_at")
    classes = sorted(regions.intervals) if regions is not None else []
    members = {label: _covered(probe, regions.intervals[label]) for label in classes} if regions is not None else {}
    held = probe.with_columns(*[series.alias(f"_in_{label}") for label, series in members.items()])
    none_held = ~pl.any_horizontal([pl.col(f"_in_{label}") for label in classes]) if classes else pl.lit(True)
    out = []
    for facet_id in rates["facet_id"].unique(maintain_order=True).to_list():
        own = rates.filter(pl.col("facet_id") == facet_id)

        def lookup(label: str, column: str, band: str = ALL_BANDS) -> pl.Expr:
            table = own.filter((pl.col("region_class") == label) & (pl.col("confidence_band") == band))
            mapping = dict(zip(table["variant_class"].cast(pl.String).to_list(), table[column].to_list()))
            return pl.col("variant_class").cast(pl.String).replace_strict(mapping, default=None, return_dtype=pl.Float64)

        def defaulted(label: str) -> pl.Expr:
            table = own.filter((pl.col("region_class") == label) & (pl.col("confidence_band") == ALL_BANDS))
            mapping = dict(zip(table["variant_class"].cast(pl.String).to_list(), (b == RateBasis.DEFAULT.value for b in table["rate_basis"].cast(pl.String).to_list())))
            return pl.col("variant_class").cast(pl.String).replace_strict(mapping, default=False, return_dtype=pl.Boolean)

        def pick(column: str, band: str = ALL_BANDS) -> pl.Expr:
            def rate(label: str) -> pl.Expr:
                return lookup(label, column) if band == ALL_BANDS else pl.coalesce(lookup(label, column, band), lookup(label, column))

            inside = [pl.when(pl.col(f"_in_{label}")).then(rate(label)) for label in classes]
            chosen = pl.when(none_held).then(rate(ALL)).otherwise(pl.max_horizontal(inside) if inside else rate(ALL))
            return chosen if band == ALL_BANDS else pl.when(lookup(ALL, column, band).is_not_null()).then(chosen)

        bands = [band for band in CONFIDENCE_BANDS if own.filter(pl.col("confidence_band") == band).height]
        flag = pl.when(none_held).then(defaulted(ALL)).otherwise(pl.any_horizontal([pl.col(f"_in_{label}") & defaulted(label) for label in classes]) if classes else defaulted(ALL))
        out.append(
            held.select(
                "_site", pl.lit(facet_id).alias("_facet"), pick("genotype_error").alias("_ge"), pick("silence_error").alias("_se"), flag.alias("_defaulted"),
                *[pick("genotype_error", band).alias(f"_ge_{band}") if band in bands else pl.lit(None, dtype=pl.Float64).alias(f"_ge_{band}") for band in CONFIDENCE_BANDS],
            )  # fmt: skip
        )
    return pl.concat(out)


def _posterior(readings: pl.DataFrame, site_prior: pl.DataFrame | None, prior_name: str) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Per allele: ploidy, the log posterior's three entries, the most probable copies and the prior
    taken; and per reading, whether it supported, contradicted or was silent. `site_prior` holds the
    alleles an `AlleleFrequencyPrior` covers (`_site`, `_af`), None under the flat prior."""
    speaking = ~pl.col("_reading").is_in(list(_SILENT))
    ploidy = (
        readings.filter(speaking & pl.col("_ploidy").is_in([1, 2]))
        .group_by("_site")
        .agg((pl.col("_ploidy") == 1).sum().alias("_p1"), (pl.col("_ploidy") == 2).sum().alias("_p2"))
        .select("_site", pl.when(pl.col("_p1") > pl.col("_p2")).then(1).otherwise(2).cast(pl.Int8).alias("_P"))
    )
    work = readings.join(ploidy, on="_site", how="left").with_columns(pl.col("_P").fill_null(2))
    P = pl.col("_P")
    work = work.with_columns(
        pl.when(speaking & pl.col("_ploidy").is_not_null() & (pl.col("_ploidy") != P)).then(pl.lit("ploidy_differs")).otherwise(pl.col("_reading")).alias("_reading")
    )
    speaking = ~pl.col("_reading").is_in(list(_SILENT))
    hard, spread = pl.col("_hard"), pl.col("_spread")
    # A GQ-graded block: its hard copies get `1 - spread`, every other copy `spread / P`.
    spread_q = [pl.when(spread.is_not_null()).then(pl.when(hard == k).then(1.0 - spread).otherwise(spread / P.cast(pl.Float64))) for k in range(3)]
    q = [pl.coalesce(pl.col(f"_q{k}"), spread_q[k], (hard == k).cast(pl.Float64)) for k in range(3)]
    e = pl.when(pl.col("_reading").is_in(["stated", "site"])).then(pl.col("_ge")).otherwise(pl.col("_se"))
    # The rate of the row's own confidence band, where its method has one measured: a stated reading only.
    banded = pl.coalesce([pl.when(pl.col("_band") == band).then(pl.col(f"_ge_{band}")) for band in CONFIDENCE_BANDS])
    e_band = pl.when(pl.col("_reading") == "stated").then(banded)
    tempered = [((1 - e) * q[k] + e * (1 - q[k]) / P.cast(pl.Float64)).log() for k in range(3)]
    # The copies this facet says: the top of its distribution, the lowest on a tie.
    says = (
        pl.when(q[0] >= pl.max_horizontal(q[1], pl.when(P == 2).then(q[2]).otherwise(-1.0))).then(0)
        .when(q[1] >= pl.when(P == 2).then(q[2]).otherwise(-1.0)).then(1)
        .otherwise(2)
    ).cast(pl.Int8)  # fmt: skip
    work = work.with_columns(pl.when(speaking).then(says).alias("_says"))
    # A banded row says its top genotype with the band's measured error, and shares that error among
    # the other copies as its distribution, tempered by the same rate, ranks them: never zero, and
    # evenly where the row puts nothing there.
    eb = pl.col("_eb")
    shaped = [(1 - eb) * q[k] + eb * (1 - q[k]) / P.cast(pl.Float64) for k in range(3)]
    others = [pl.when((pl.col("_says") != k) & (pl.lit(k) <= P)).then(shaped[k]).otherwise(0.0) for k in range(3)]
    rest = others[0] + others[1] + others[2]
    measured = [pl.when(pl.col("_says") == k).then(1.0 - eb).otherwise(eb * shaped[k] / rest).log() for k in range(3)]
    work = work.with_columns(e_band.alias("_eb")).with_columns(
        *[
            pl.when(speaking & (pl.lit(k) <= P)).then(pl.when(pl.col("_eb").is_not_null()).then(measured[k]).otherwise(tempered[k])).alias(f"_l{k}")
            for k in range(3)
        ],
    )
    # Each allele's readings summed correctly rounded (`_exact_sum`, RM387): the same in any window and at any thread
    # count, and equal to the bit wherever two numbers of copies are read by terms adding to the same exact number.
    sums = work.group_by("_site").agg(
        pl.col("_P").first(),
        *[pl.col(f"_l{k}").alias(f"_s{k}") for k in range(3)],
    ).with_columns(_exact_sum(pl.col(f"_s{k}")) for k in range(3))
    if site_prior is None:
        # The flat prior adds the same constant to every entry: nothing to add.
        sums = sums.with_columns(pl.lit(FLAT_PRIOR).alias("_prior"))
    else:
        # Hardy-Weinberg over the site's ploidy from the ALT's frequency f, in log space: a zero prior
        # is -inf and rules that number of copies out.
        sums = sums.join(site_prior, on="_site", how="left")
        f, haploid = pl.col("_af"), pl.col("_P") == 1
        log_f, log_rest = f.log(), (1.0 - f).log()
        log_prior = [
            pl.when(haploid).then(log_rest).otherwise(2.0 * log_rest),
            pl.when(haploid).then(log_f).otherwise(math.log(2.0) + log_f + log_rest),
            2.0 * log_f,
        ]
        sums = sums.with_columns(
            *[pl.when(f.is_null()).then(pl.col(f"_s{k}")).otherwise(pl.col(f"_s{k}") + log_prior[k]).alias(f"_s{k}") for k in range(3)],
            pl.when(f.is_null()).then(pl.lit(FLAT_PRIOR)).otherwise(pl.lit(prior_name)).alias("_prior"),
        ).drop("_af")
    s = [pl.col(f"_s{k}") for k in range(3)]
    s2 = pl.when(pl.col("_P") == 2).then(s[2]).otherwise(float("-inf"))
    top = pl.max_horizontal(s[0], s[1], s2)
    sums = sums.with_columns(top.alias("_top")).with_columns(
        *[((pl.col(f"_s{k}") - pl.col("_top")) if k < 2 else (s2 - pl.col("_top"))).exp().alias(f"_w{k}") for k in range(3)]
    )
    total = pl.col("_w0") + pl.col("_w1") + pl.col("_w2")
    sums = sums.with_columns(*[(pl.col(f"_w{k}") / total).alias(f"_p{k}") for k in range(3)])
    # The most probable copies as `gp` writes them (RM388, docs/SCHEMA.md "Sums, and a tie between copies"): the top of
    # the Float32 probabilities, the fewest where they tie (RM387). The readings and the prior do not choose between
    # copies the written posterior cannot tell apart, and a copy of the ALT is a claim only evidence makes. The facets'
    # `_says` ties alike.
    written = [pl.col(f"_p{k}").cast(pl.Float32) for k in range(3)]
    written2 = pl.when(pl.col("_P") == 2).then(written[2]).otherwise(pl.lit(float("-inf"), dtype=pl.Float32))
    copies = pl.when(written[0] >= pl.max_horizontal(written[1], written2)).then(0).when(written[1] >= written2).then(1).otherwise(2).cast(pl.Int8)
    sums = sums.with_columns(copies.alias("_copies"))
    others = total - pl.when(pl.col("_copies") == 0).then(pl.col("_w0")).when(pl.col("_copies") == 1).then(pl.col("_w1")).otherwise(pl.col("_w2"))
    sums = sums.with_columns(
        # By the reciprocal, as polars divides any column longer than a row (`_readings`' `_spread`, RM386).
        (-10.0 * (others.log() - total.log()) * (1.0 / _LN10)).alias("confidence"),
    )
    votes = work.join(sums.select("_site", "_copies"), on="_site").select(
        "_site", "_facet", "_defaulted", "_gp_lik", "_reading", pl.col("_eb").is_not_null().alias("_banded"),
        pl.when(~speaking).then(pl.lit("silent")).when(pl.col("_says") == pl.col("_copies")).then(pl.lit("supported")).otherwise(pl.lit("contradicted")).alias("_vote"),
    )  # fmt: skip
    return sums, votes


# --------------------------------------------------------------------------------------------------
# The facet


def consensus(
    person: Person | Loaded | Iterable[Loaded],
    *,
    atlas: pl.DataFrame | None,
    regions: RegionSet | None = None,
    prior: str | AlleleFrequencyPrior = FLAT_PRIOR,
    default_rate: float | None = None,
    scope: str | None = None,
    pass_only: bool = True,
    gp_as: GpReading | str = GpReading.CALL,
    gq_on_reference: bool = False,
    block_grade: BlockGrade | str = BlockGrade.LIKELIHOODS,
    force: bool = False,
    reference: "ReferenceStore | Path | str | None" = None,
) -> Consensus:
    """A consensus facet over one person's facets: per allele, a posterior over its copies (module
    docstring, docs/SCHEMA.md "A consensus posterior").

    `person` is a `Person` (refused when its check read two people) or `Loaded`s of one subject, two
    facets or more, none made from another and no two made from one ancestor (the same reads would
    count twice), all on one assembly: equal `ref_seqcol_digest`s read every contig; parents read against
    several collections are compared contig by contig, as `concordance` compares two
    (`one_assembly.shared_contigs`): only the contigs whose sequence is one in every collection are read,
    with a warning counting them and one naming the contigs with calls left out, and a primary contig
    whose sequence differs, or none shared, is refused (lift first, or, for two editions of one
    assembly, read their REF against one collection). Where a parent's REF was not read, one equal
    `assembly_label` stands for it with a warning, and the parents read are compared as above;
    otherwise lift first. `reference` is the store holding the parents' collections, opened only where
    they differ (default: `reference_dir()`).
    Facets that state one library (`stated_library`) are named in a warning, one line per library, and
    facets that state none, where another does, are counted as unknown: both are weighed as independent
    all the same (RM324). Alleles meet by VRS id where the parents carry ids (RM361), so parents some of
    which carry ids are refused (`ValueError`) where one carrying none states an indel or an MNV: run
    `mint_vrs_ids` on it first.
    `atlas` is a `method_atlas` table; its pair rates become per-method rates (`method_error_rates`,
    rows of `scope`). `regions` places each allele in its region classes, and a facet is weighted by
    the highest rate among them; without it, by its `all` rate. A facet whose caller the atlas never
    measured gets `default_rate`, or, when that is None, the worst rate a measured method has in the
    class; `atlas=None` needs `default_rate`. `pass_only` reads a row that failed its filters as
    silent; `scope` picks the atlas rows (by default `carried_pass` under `pass_only`, else
    `carried`); `gp_as` says how a posterior is read (`GpReading`); `gq_on_reference` and `force`
    are `genotype_evidence`'s and `absence_is_reference`'s, and `gq_on_reference` reaches calls only.
    `block_grade` (`BlockGrade`) is how a `ref` block covering an allele speaks: by its likelihoods
    (the default), by its GQ (hom-ref at `1 - 10^(-GQ/10)`, the rest spread evenly over the other
    copies), or by the lower of the two; a block lacking what the rule needs speaks as zero copies,
    unquantified, as a block without likelihoods does under the default. `prior` is `flat` (every
    number of copies equally likely), or an `AlleleFrequencyPrior` on the facets' assembly: an allele
    its table holds gets Hardy-Weinberg priors from its frequency, the rest keep the flat prior, and
    `support.prior` names which each row took.

    The rows are every sequence ALT allele a parent states in a row it would be read by, on every
    contig, in canonical order. Each is a `calls` row of the consensus facet: `alts = [alt]`,
    `source_alleles = [REF, ALT]`, `gp` the posterior over 0..ploidy copies (VCF genotype order over
    `[REF, ALT]`), `gt` the most probable as `gp` writes it (its top, the fewest copies on a tie), `ref` the REF
    where a parent read it from the reference.
    """
    return _consensus(
        person, atlas=atlas, regions=regions, prior=prior, default_rate=default_rate, scope=scope, pass_only=pass_only, gp_as=gp_as,
        gq_on_reference=gq_on_reference, block_grade=block_grade, force=force, reference=reference, meet="vrs",
    )  # fmt: skip


def _consensus(
    person: Person | Loaded | Iterable[Loaded], *, atlas: pl.DataFrame | None, regions: RegionSet | None, prior: str | AlleleFrequencyPrior,
    default_rate: float | None, scope: str | None, pass_only: bool, gp_as: GpReading | str, gq_on_reference: bool, block_grade: BlockGrade | str,
    force: bool, reference: "ReferenceStore | Path | str | None", meet: str,
) -> Consensus:
    """`consensus`, with how alleles meet: `vrs` (the rule), or `spelling` (as it met them before RM361; the
    tests' control)."""
    gp_as = GpReading(gp_as)
    block_grade = BlockGrade(block_grade)
    table = prior if isinstance(prior, AlleleFrequencyPrior) else None
    if table is None and prior != FLAT_PRIOR:
        raise ValueError(f"prior is 'flat' (every number of copies equally likely beforehand) or an AlleleFrequencyPrior, not {prior!r}")
    if atlas is None and default_rate is None:
        raise ValueError("without an atlas every facet is weighted by the default rate; pass default_rate=...")
    pieces, parent_links, warnings = _parents(person)
    rows = [piece.facets.collect().row(0, named=True) for piece in pieces]
    warnings += _shared_libraries(rows)
    label, digest, shared = _assembly(rows, reference, warnings)
    if meet == "vrs":
        _refuse_mixed_ids(pieces, rows, "a consensus")
    if regions is not None and regions.assembly_label != label:
        raise ValueError(f"the regions are on {regions.assembly_label}, the facets on {label}; lift one first")
    if table is not None and table.assembly_label != label:
        raise ValueError(f"the prior {table.name!r} is on {table.assembly_label}, the facets on {label}; lift one first")
    if table is not None and gp_as is GpReading.LIKELIHOOD:
        warnings.append(f"prior {table.name!r} with gp_as=likelihood: a posterior read as a likelihood already holds its source's prior, so a population prior counts more than once")
    classes = regions.classes if regions is not None else (ALL,)
    if regions is None and atlas is not None and "region_class" in atlas.columns and atlas.filter(pl.col("region_class") != ALL).height:
        named = sorted(set(atlas["region_class"].to_list()) - {ALL})
        warnings.append(
            f"the atlas has rates in {len(named)} region class(es) but no regions were given: every allele weighted by its method's `all` rate; pass regions=giab_stratifications(...)"
        )
    scope = scope if scope is not None else ("carried_pass" if pass_only else "carried")
    rates = _facet_rates(rows, atlas, classes, default_rate, scope)
    defaulted = sorted({r["facet_id"] for r in rates.filter(pl.col("rate_basis") == RateBasis.DEFAULT.value).iter_rows(named=True)})
    if defaulted:
        warnings.append(f"{len(defaulted)} facet(s) weighted by a default rate in some class (no atlas row for their caller): {', '.join(defaulted)}")
    borrowed = rates.filter((pl.col("rate_basis") == RateBasis.CALLER.value) & (pl.col("confidence_band") != ALL_BANDS))
    borrowed_ids = sorted(set(borrowed["facet_id"].to_list()))
    if borrowed_ids:
        warnings.append(
            f"{len(borrowed_ids)} facet(s) weighted by confidence-band rates their caller was measured at in other versions: {', '.join(borrowed_ids)}; "
            "a band's error measured on one facet's confidence scale need not hold on another's (docs/CONSENSUS.md)"
        )

    options = {"prior": table.name if table is not None else FLAT_PRIOR, "default_rate": default_rate, "scope": scope, "pass_only": pass_only, "gp_as": gp_as.value,
               "gq_on_reference": gq_on_reference, "force": force, "regions": regions.name if regions is not None else None}  # fmt: skip
    # An option added after facets were made enters the id only when it is not its default, so a
    # default consensus keeps the id it had: its absence means the default.
    if block_grade is not BlockGrade.LIKELIHOODS:
        options["block_grade"] = block_grade.value
    prior_digest = table.sha256 if table is not None else None
    if prior_digest is not None:
        options["prior_sha256"] = prior_digest
    rates_digest = hashlib.sha256(rates.write_csv().encode()).hexdigest()
    facet_id = hashlib.sha256(
        json.dumps({"derived_from": [r["facet_id"] for r in rows], "operation": CONSENSUS, "version": CONSENSUS_VERSION, "options": options, "rates": rates_digest}, sort_keys=True).encode()
    ).hexdigest()[:32]

    contigs = sorted(
        {chrom for piece in pieces for chrom in piece.calls.select(pl.col("chrom").unique()).collect()["chrom"].to_list()},
        key=lambda c: (CONTIG_RANK.get(c, len(CONTIG_RANK)), c),
    )
    if shared is not None:
        left_out = [chrom for chrom in contigs if chrom not in shared]
        if left_out:
            warnings.append(f"{len(left_out)} contig(s) carrying calls not read, their sequence not shared by every collection: {', '.join(left_out)}")
        contigs = [chrom for chrom in contigs if chrom in shared]
    declared = {row["facet_id"]: _declared_contigs(piece, row) for piece, row in zip(pieces, rows)}
    silent_counts: Counter[tuple[str, str]] = Counter()
    duplicates: Counter[str] = Counter()
    part_spans: Counter[str] = Counter()
    calls_out, support_out = [], []
    covered, alleles = 0, 0
    with _work_copy(rows) as work:
        for chrom in contigs:

            def grade(piece: Loaded, chrom: str = chrom) -> pl.DataFrame:
                return _evidence(piece, chrom, gq_on_reference, vrs=True)

            # Alleles stated by several rows are counted on a contig some row of which is read, as they were when a contig
            # was read whole: a window none of whose rows is read keeps its count here until another window reads.
            held: Counter[str] = Counter()
            read_any = False
            for window in _contig_windows(pieces, chrom, grade, work=work / "contig"):
                stated = [_stated_alleles(frame) for frame in window.evidence]
                reads = [
                    frame.filter(
                        _passes(pl.col("filters")) if pass_only else pl.lit(True),
                        ~pl.col("grade_basis").cast(pl.String).is_in([GradeBasis.NO_CALL.value, GradeBasis.DOSAGE.value]),
                    )
                    for frame in stated
                ]
                if not reads or all(frame.is_empty() for frame in reads):
                    if any(frame.height for frame in stated):
                        _unread, keyed = _allele_sites(stated, chrom, meet=meet)
                        for row, own in zip(rows, stated):
                            mine = keyed(own)
                            held[row["facet_id"]] += mine.height - mine.select(pl.col("_allele").n_unique()).item()
                    continue
                read_any = True
                # Alleles meet by VRS id, as the N-way reading meets them (RM361): one row per allele however the
                # parents spell it, at the least of their minimal spellings.
                sites, keyed = _allele_sites(stated, chrom, meet=meet, read=reads)
                site_rates = _site_rates(sites, rates, regions)
                per_facet = []
                # A facet is read by its rows starting in the window and the long records carried into it (RM386).
                for piece, row, frame, own in zip(window.pieces, rows, window.context, stated):
                    reading = _readings(
                        sites, frame, keyed(own), piece, row, chrom, declared[row["facet_id"]], pass_only=pass_only, gp_as=gp_as, force=force, duplicates=held,
                        part_spans=part_spans, block_grade=block_grade,
                    ).with_columns(pl.lit(row["facet_id"]).alias("_facet"))
                    per_facet.append(reading)
                readings = pl.concat(per_facet).join(site_rates, on=["_site", "_facet"], how="left")
                site_prior = None
                if table is not None:
                    site_prior = sites.select("_site", pl.col("pos").cast(pl.UInt32), "_ref_key", pl.col("alt").str.to_uppercase().alias("_alt_key")).join(
                        table.frequencies.filter(pl.col("chrom") == chrom).select("pos", pl.col("ref").alias("_ref_key"), pl.col("alt").alias("_alt_key"), pl.col("alt_frequency").alias("_af")),
                        on=["pos", "_ref_key", "_alt_key"], how="inner",
                    ).select("_site", "_af")  # fmt: skip
                    covered += site_prior.height
                    alleles += sites.height
                sums, votes = _posterior(readings, site_prior, table.name if table is not None else FLAT_PRIOR)
                for facet, reason, count in votes.filter(pl.col("_vote") == "silent").group_by("_facet", "_reading").len().iter_rows():
                    silent_counts[(facet, reason)] += count
                tally = votes.group_by("_site").agg(
                    pl.len().cast(pl.UInt32).alias("facets"),
                    *[(pl.col("_vote") == v).sum().cast(pl.UInt32).alias(v) for v in ("supported", "contradicted", "silent")],
                    ((pl.col("_vote") != "silent") & pl.col("_defaulted").fill_null(False)).sum().cast(pl.UInt32).alias("defaulted"),
                    ((pl.col("_vote") != "silent") & pl.col("_gp_lik")).sum().cast(pl.UInt32).alias("gp_as_likelihood"),
                    ((pl.col("_vote") != "silent") & pl.col("_banded")).sum().cast(pl.UInt32).alias("banded"),
                    ((pl.col("_vote") != "silent") & (pl.col("_reading") == "derived")).sum().cast(pl.UInt32).alias("derived"),
                )
                done = sites.join(sums, on="_site").join(tally, on="_site").sort("_site")
                support_out.append(
                    done.select(
                        "chrom", "pos", pl.col("_ref_key").alias("ref"), "alt", "variant_class", pl.col("_P").alias("ploidy"), pl.col("_copies").alias("copies"),
                        "confidence", "facets", "supported", "contradicted", "silent", "defaulted", "gp_as_likelihood", "banded", "derived", pl.col("_prior").alias("prior"),
                    ).cast(dict(CONSENSUS_SUPPORT))
                )  # fmt: skip
                calls_out.append(_calls(done, facet_id))
            if read_any:
                duplicates.update(held)

    if table is not None:
        hint = "; none matched: are its contigs, positions and alleles on the facets' assembly, spelled as the facets spell them?" if covered == 0 else ""
        warnings.append(f"prior {table.name!r}: {covered} of {alleles} allele(s) found in its table, the rest under the flat prior{hint}")
    for facet, count in sorted(duplicates.items()):
        if count:
            warnings.append(f"facet {facet}: {count} allele(s) stated by several rows; the first row in file order was read")
    for facet, count in sorted(part_spans.items()):
        if count:
            warnings.append(
                f"facet {facet}: {count} deletion or MNV allele(s) lie in a ref block over part of their REF span only (a no-call or uncovered "
                "base in the rest); silent there (no_call_block, unknown), not a vote of zero copies"
            )
    by_facet: dict[str, list[str]] = {}
    for (facet, reason), count in sorted(silent_counts.items()):
        by_facet.setdefault(facet, []).append(f"{reason} {count}")
    for facet, parts in by_facet.items():
        warnings.append(f"facet {facet} silent on alleles others stated: {', '.join(parts)}")
    for line in warnings:
        logger.warning("consensus %s: %s", facet_id, line)

    calls = pl.concat(calls_out) if calls_out else pl.DataFrame(schema=CALLS)
    support = pl.concat(support_out) if support_out else pl.DataFrame(schema=CONSENSUS_SUPPORT)
    prior_input = {"role": "prior", "name": table.name, "sha256": prior_digest} if table is not None else None
    facet_row = _facet_row(facet_id, rows, label, digest, calls, rates_digest, prior_input)
    added = links_frame(
        [
            {"from_facet_id": row["facet_id"], "to_facet_id": facet_id, "relation": CONSENSUS,
             "provenance": {"step": "consensus", "step_version": str(CONSENSUS_VERSION), "derivation_inputs": []}}
            for row in rows
        ]
    )  # fmt: skip
    return Consensus(
        facets=facet_row.lazy(),
        calls=calls.lazy(),
        blocks=pl.LazyFrame(schema=BLOCKS),
        links=canonical_links(pl.concat([parent_links, added], how="vertical")),
        warnings=tuple(warnings),
        schema_version=SCHEMA_VERSION,
        support=support.lazy(),
        rates=rates,
    )


@contextmanager
def _work_copy(rows: list[dict]) -> Iterator[Path]:
    """Where `consensus` keeps a contig's working copy while it reads the contig in windows (RM386,
    `contig_windows`): a cache entry of kind `work_copy` under `readings/`, keyed by the parents' ids, held under
    its lock and in the index, so `clear_cache(source=...)` given any parent's root source finds one a dead run
    left. Its files go when the run ends, whether it succeeded or not; the manifest stays, with size 0."""
    key = hashlib.sha256(json.dumps({"consensus_work": [row["facet_id"] for row in rows]}).encode()).hexdigest()[:32]
    origin = cache.Origin(
        source_sha256=None,
        source_path=None,
        source_sha256s=tuple(sorted({row["source_sha256"] for row in rows if row["source_sha256"]})),
        source_paths=tuple(sorted({row["source_path"] for row in rows if row["source_path"]})),
    )
    entry = cache_dir() / "readings" / key
    with cache.writing(entry, cache.WORK_COPY, {"WORK_VERSION": WORK_VERSION}, origin):
        entry.mkdir(parents=True, exist_ok=True)
        try:
            yield entry
        finally:
            for leftover in entry.iterdir():
                if leftover.is_dir():
                    shutil.rmtree(leftover)
                else:
                    leftover.unlink()


def _calls(done: pl.DataFrame, facet_id: str) -> pl.DataFrame:
    """The consensus facet's `calls` rows for one contig's alleles."""
    P, copies = pl.col("_P"), pl.col("_copies")
    gt = (
        pl.when(P == 1).then(pl.concat_list(copies.cast(pl.UInt8)))
        .when(copies == 0).then(pl.lit([0, 0], dtype=pl.List(pl.UInt8)))
        .when(copies == 1).then(pl.lit([0, 1], dtype=pl.List(pl.UInt8)))
        .otherwise(pl.lit([1, 1], dtype=pl.List(pl.UInt8)))
    )  # fmt: skip
    probabilities = pl.when(P == 1).then(pl.concat_list("_p0", "_p1")).otherwise(pl.concat_list("_p0", "_p1", "_p2"))
    ref = pl.col("_ref_key")
    frame = done.select(
        pl.lit(facet_id).alias("facet_id"),
        "chrom",
        pl.col("pos").cast(pl.UInt32),
        (pl.col("pos").cast(pl.Int64) + pl.max_horizontal(ref.str.len_chars().cast(pl.Int64), pl.lit(1)) - 1).cast(pl.UInt32).alias("end_pos"),
        pl.when(pl.col("_read")).then(ref).alias("ref"),
        ref.alias("source_ref"),
        # The consensus states each row's REF and ALT itself: never an array row's alleles, derived from a
        # genotype (RM314), so a step that clears `source_ref` keeps them.
        pl.lit(True).alias(SOURCE_REF_READ),
        pl.lit(RefCheck.NOT_RUN.value).alias("ref_check"),
        pl.concat_list("alt").alias("alts"),
        pl.concat_list(ref, "alt").alias("source_alleles"),
        gt.alias("gt"),
        probabilities.cast(pl.List(pl.Float32)).alias("gp"),
        pl.lit(EvidenceBasis.ASSAY.value).alias("evidence_basis"),
        ref.alias("_r"),
        pl.col("alt").alias("_a"),
    )
    first = pl.when(pl.col("gt").list.get(0) == 0).then(pl.col("_r")).otherwise(pl.col("_a"))
    second = pl.when(pl.col("gt").list.get(1, null_on_oob=True) == 0).then(pl.col("_r")).otherwise(pl.col("_a"))
    gt_alleles = pl.when(pl.col("gt").list.len() == 1).then(pl.concat_list(first)).otherwise(pl.concat_list(first, second))
    frame = frame.with_columns(gt_alleles.alias("gt_alleles"))
    return frame.select([pl.col(name).cast(dtype) if name in frame.columns else pl.lit(None, dtype=dtype).alias(name) for name, dtype in CALLS.items()])


def parents_ref_states(rows: list[dict]) -> str:
    """A consensus facet's `resolve_inputs`: one digest of every parent's REF state (`store.REF_STATE`,
    with its `facet_id`), in `facet_id` order. The consensus's REF and rows come from its parents', and
    neither its `facet_id` (the parents' ids, which `resolve_ref` keeps) nor `resolve_version` (null
    where the parents differ) tells two builds over parents in other states apart; this does."""
    states = sorted([row["facet_id"], row["ref_seqcol_digest"], row["resolve_version"], row["resolve_inputs"]] for row in rows)
    return hashlib.sha256(json.dumps(states).encode()).hexdigest()[:16]


def _facet_row(facet_id: str, rows: list[dict], label: str | None, digest: str | None, calls: pl.DataFrame, rates_digest: str,
               prior_input: dict | None = None) -> pl.DataFrame:  # fmt: skip
    """The consensus facet's `facets` row."""

    def shared(name: str) -> object:
        values = {json.dumps(row[name], sort_keys=True, default=str) for row in rows}
        return rows[0][name] if len(values) == 1 else None

    counted = (
        calls.with_columns(variant_class_expr(pl.col("source_ref"), pl.col("alts").list.first()).alias("_v"))
        .group_by("_v").len()
    )  # fmt: skip
    classes = sorted(({"variant_class": v, "alleles": n} for v, n in counted.iter_rows() if v is not None), key=lambda item: _SMALL.index(item["variant_class"]))
    row = {name: None for name in FACETS.names()}
    row.update(
        facet_id=facet_id,
        caller=CALLER,
        caller_version=str(CONSENSUS_VERSION),
        assembly_label=label,
        assembly_label_basis=shared("assembly_label_basis") if label is not None else None,
        ref_seqcol_digest=digest,
        resolve_version=shared("resolve_version"),
        resolve_inputs=parents_ref_states(rows),
        callset_type=shared("callset_type"),
        absence_means=AbsenceMeans.UNKNOWN.value,
        variant_classes=classes,
        method_steps=[{"tool": CALLER, "version": str(CONSENSUS_VERSION), "role": "merge", "options": [], "line": None}],
        relation=CONSENSUS,
        contig_map=[{"source": chrom, "chrom": chrom} for chrom in sorted(set(calls["chrom"].to_list()))] if calls.height else [],
        derivation_inputs=[{"role": "error_rates", "name": "method_error_rates", "sha256": rates_digest}, *([prior_input] if prior_input else [])],
        subject=shared("subject"),
        # What the callers stated of the reads: the parents' where they all state the same, else not one (RM320).
        **{name: shared(name) for name in STATED_COLUMNS},
    )
    return pl.DataFrame([row], schema=FACETS)
