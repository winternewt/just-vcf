"""A method-error atlas: how often two methods disagree, by region of the genome (RM279, charter 8).

`method_atlas(pairs, regions)` compares pairs of facets of one person (`concordance`) and pools the
result per (method of each side, region class, variant class, scope): how many alleles each pair
compared, how often both sides called a genotype and it differed, how often only one side carried
the allele, and the mean `p_same` where the comparison was graded, each rate with a binomial
confidence interval. The output never holds a per-site row, only counts and rates. The rules are in
docs/SCHEMA.md ("A method-error atlas"); in short:

1. **Regions are a `RegionSet`**: named classes of 1-based closed intervals on one assembly, merged
   once when the set is built and reused for every pair. `giab_stratifications` reads the GIAB
   v3.6 stratification BEDs (easy and difficult, low mappability, segmental duplications,
   homopolymers and tandem repeats by length, GC extremes, X and Y). The class `all` is no region:
   every compared allele.
2. **One comparison per pair.** `concordance(a, b)` runs once, and each allele is placed in every
   class whose intervals hold its `pos`, so an indel the two facets spelled at two positions stays
   one paired allele (cutting each facet per class would split it at an edge).
3. **Rates are over carried alleles**: an allele counts when at least one side's genotype holds a
   copy of it. A stated but not carried allele (a DeepVariant `RefCall`, a split row's `0`) says
   nothing about a method's error. Scope `carried_pass` keeps those whose every stating row passed
   its filters (`PASS`, or no filter written).
4. **`p_same` is pooled per basis**, likelihoods and posteriors apart (Decision 3).
5. **Rows by confidence band.** Beside each pooled row (`a_band = b_band = all`), the same counts
   split by both sides' own confidence in the allele (`genotype_evidence`'s `confidence` of the row
   stating it, in `CONFIDENCE_BANDS`), one row per cell of the two bands where alleles fall: how
   often two methods disagree where each was sure, and where it was not.
6. **Counted per contig, reported per contig group** (RM327). The autosomes, X, Y, MT and the other
   contigs are rows of their own (`contigs`). Beside each plain Wilson interval, a block interval: the
   Wilson interval at the effective number of alleles the delete-one-autosome jackknife gives, since
   errors cluster (docs/METHOD_ATLAS.md measured 4 to 43 times the binomial spread between
   chromosomes). Withheld, with its reason, off the autosomes, at 30 events or fewer, and on fewer than
   ten autosomes.
7. **Keys that never pool unlike counts** (RM334): the region set's content digest and the version of
   the counting rules. A filtered `0/0` row's miss, which `carried_pass` leaves out by its rule, is
   counted beside it (`filtered_reference_miss`).
"""

import hashlib
import logging
import math
from collections.abc import Iterable, Mapping, Sequence
from functools import cached_property
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf.concordance import SITES, AbsenceReading, Agreement, ComparisonBasis, _covered, _merged_intervals, concordance
from just_vcf.coverage import _RAGGED
from just_vcf.evidence import _calls_evidence
from just_vcf.jackknife import weighted_block_jackknife
from just_vcf.loading import Loaded
from just_vcf.reference import ReferenceStore
from just_vcf.schema import VariantClass, enum_dtype

logger = logging.getLogger(__name__)

ALL = "all"
"""The region class that is no region: every allele the pair compared."""

GIAB_V36_FILES: dict[str, str] = {
    "easy": "{asm}_notinalldifficultregions.bed.gz",
    "difficult": "{asm}_alldifficultregions.bed.gz",
    "low_mappability": "{asm}_lowmappabilityall.bed.gz",
    "segdups": "{asm}_segdups.bed.gz",
    "homopolymer_4to6": "{asm}_SimpleRepeat_homopolymer_4to6_slop5.bed.gz",
    "homopolymer_7to11": "{asm}_SimpleRepeat_homopolymer_7to11_slop5.bed.gz",
    "homopolymer_ge12": "{asm}_SimpleRepeat_homopolymer_ge12_slop5.bed.gz",
    "tandem_repeat_le50bp": "{asm}_AllTandemRepeats_le50bp_slop5.bed.gz",
    "tandem_repeat_51to200bp": "{asm}_AllTandemRepeats_51to200bp_slop5.bed.gz",
    "tandem_repeat_201to10000bp": "{asm}_AllTandemRepeats_201to10000bp_slop5.bed.gz",
    "tandem_repeat_ge10001bp": "{asm}_AllTandemRepeats_ge10001bp_slop5.bed.gz",
    "gc_lt25_or_gt65": "{asm}_gclt25orgt65_slop50.bed.gz",
    "x_par": "{asm}_chrX_PAR.bed.gz",
    "x_nonpar": "{asm}_chrX_nonPAR.bed.gz",
    "y_nonpar": "{asm}_chrY_nonPAR.bed.gz",
}
"""Each GIAB v3.6 region class and its BED's file name (`{asm}` is `GRCh37` or `GRCh38`). The names
are the release's; where the files sit under the directory does not matter."""

REGION_CLASSES: frozenset[str] = frozenset({ALL, *GIAB_V36_FILES})
"""The region classes `giab_stratifications` knows. A `RegionSet` built from frames may name others."""

SCOPES: frozenset[str] = frozenset({"carried", "carried_pass"})
"""Which alleles a row counts: those either side carries, and of those, the ones every stating row
passed its filters."""

CI_Z = 1.959963984540054
"""The normal quantile of the 95% Wilson score interval every rate carries."""

ALL_BANDS = "all"
"""The confidence band that is no band: every allele, whatever either side's confidence."""

NO_CONFIDENCE = "none"
"""The band of an allele whose row states no confidence (a genotype alone, `gt_only`), or where the
side wrote no row."""

BAND_EDGES: tuple[float, ...] = (10.0, 20.0, 30.0, 40.0, 60.0, 100.0)
"""Where the confidence bands (phred-like, `genotype_evidence`'s `confidence`) break, each band
closed below: `[0, 10)`, `[10, 20)`, ... `[100, inf)`."""

CONFIDENCE_BANDS: tuple[str, ...] = ("0-10", "10-20", "20-30", "30-40", "40-60", "60-100", "100+", NO_CONFIDENCE)
"""The bands of one side's confidence in an allele, in order: what `a_band` and `b_band` hold beside
`all`."""


def confidence_band(confidence: pl.Expr) -> pl.Expr:
    """The `CONFIDENCE_BANDS` label of a phred-like confidence; `none` where it is null."""
    labels = CONFIDENCE_BANDS[:-1]
    band = pl.lit(labels[0])
    for edge, label in zip(BAND_EDGES, labels[1:]):
        band = pl.when(confidence >= edge).then(pl.lit(label)).otherwise(band)
    return pl.when(confidence.is_null() | confidence.is_nan()).then(pl.lit(NO_CONFIDENCE)).otherwise(band)

_GIAB_ASSEMBLIES = ("GRCh37", "GRCh38")

AUTOSOMES = "autosomes"
"""The contig group of chromosomes 1 to 22, the blocks of the jackknife (`BLOCK_WITHHELD`)."""

CONTIG_GROUPS: frozenset[str] = frozenset({AUTOSOMES, "X", "Y", "MT", "other"})
"""What the `contigs` column holds: the autosomes, X, Y and MT apart (a haploid call or another kind
of copy number makes their rates a difference of kind, RM327), and every other contig (unplaced,
decoys) as `other`."""

COUNTING_RULES = 2
"""The version of the rules a count follows, in the key (`counting_rules`), so counts made under
other rules never pool into one row. Raise it with any change to `concordance` or to this module that
changes what an allele counts as; counts written before the column carry null. A test pins each version's
counts of a pair holding every rule (`tests/test_atlas.py`, `RULE_DIGESTS`, RM347), so such a change fails
until this is raised. 2: an allele either side
read from a row `liftover` derived from a reference call (`concordance`'s `a_derived`, `b_derived`, RM355) is
left out of every count, and counted apart (`derived_left_out`)."""

MIN_BLOCK_EVENTS = 30
"""At this many events or fewer (or this many non-events or fewer), no block interval is given: a
simulation (docs/METHOD_ATLAS.md, RM327) found no interval reaching 95% coverage at about 30 clustered
errors or fewer."""

MIN_BLOCKS = 10
"""The fewest autosomes holding trials a block interval rests on; fewer leave the jackknife's
standard error too uncertain to state."""

BLOCK_WITHHELD: frozenset[str] = frozenset({"no_contigs", "not_autosomal", "too_few_events", "too_few_blocks"})
"""Why a row has no block interval: counts written before per-contig counts (`no_contigs`); a row of
X, Y, MT or other contigs, which are not blocks (`not_autosomal`); `MIN_BLOCK_EVENTS` events or fewer
(`too_few_events`); fewer than `MIN_BLOCKS` autosomes holding trials (`too_few_blocks`)."""


def contig_group(chrom: pl.Expr) -> pl.Expr:
    """The `CONTIG_GROUPS` label of a canonical contig name."""
    autosome = chrom.is_in([str(n) for n in range(1, 23)])
    return pl.when(autosome).then(pl.lit(AUTOSOMES)).when(chrom.is_in(["X", "Y", "MT"])).then(chrom).otherwise(pl.lit("other"))


class RegionSet(BaseModel):
    """Named classes of intervals on one assembly, merged once (`from_frames`) and reused per pair."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    name: str
    """What the set is, as the atlas's `region_set` column states it (`GIAB v3.6`)."""
    assembly_label: str
    """The assembly the intervals are on; a pair on another one is refused."""
    intervals: dict[str, pl.DataFrame]
    """Per class, its merged intervals (`chrom`, `_start`, `_end`, 1-based closed), sorted."""

    @classmethod
    def from_frames(cls, name: str, assembly_label: str, frames: Mapping[str, pl.DataFrame | pl.LazyFrame]) -> "RegionSet":
        """A set from one frame per class, each with `chrom`, `pos` and `end_pos`, 1-based and closed as
        `blocks` writes them (a BED's 0-based start is `pos - 1`), any contig spelling."""
        if ALL in frames:
            raise ValueError(f"`{ALL}` is the class with no region; it cannot be given intervals")
        return cls(name=name, assembly_label=assembly_label, intervals={label: _merged_intervals(frame) for label, frame in sorted(frames.items())})

    @property
    def classes(self) -> tuple[str, ...]:
        """`all`, then the set's classes in name order."""
        return (ALL, *sorted(self.intervals))

    @cached_property
    def digest(self) -> str:
        """SHA-256 of the set's content: each class's name and merged intervals, in name order. Two sets
        of one name and other intervals differ here, so their counts never pool (`region_set_digest`)."""
        sha = hashlib.sha256()
        for label in sorted(self.intervals):
            frame = self.intervals[label].select("chrom", pl.col("_start").cast(pl.Int64), pl.col("_end").cast(pl.Int64))
            sha.update(f"{label}\n".encode())
            sha.update(frame.write_csv(include_header=False).encode())
        return sha.hexdigest()


def read_bed(path: Path | str) -> pl.LazyFrame:
    """A BED file's intervals as `chrom`, `pos`, `end_pos`, 1-based closed (`pos` is the BED start + 1).
    `#` comments and headers, and UCSC `track` and `browser` lines, are skipped wherever they stand;
    columns beyond the third are ignored.

    The first three fields are read by name (`schema=`), never by a width taken from the first line: a
    `track` line is one field, and a frame of that width has no second column (RM292). No quote
    character, as BED has none: a track line's `description="a b"` is text. A BED of comments alone
    has no intervals, on polars 1.x (which raises `NoDataError` for it) as on 2.x."""
    schema = {"chrom": pl.String, "start": pl.String, "end": pl.String}
    try:
        # read_csv, not scan_csv: it decompresses a gzipped BED, as the GIAB releases are.
        frame = pl.read_csv(
            Path(path),
            separator="\t",
            has_header=False,
            comment_prefix="#",
            quote_char=None,
            schema=schema,
            truncate_ragged_lines=True,
            **_RAGGED,
        )
    except pl.exceptions.NoDataError:
        frame = pl.DataFrame(schema=schema)
    return (
        frame.lazy()
        .filter(~pl.col("chrom").str.contains(r"^(?:track|browser)(?:\s|$)"))
        .select("chrom", (pl.col("start").cast(pl.Int64) + 1).alias("pos"), pl.col("end").cast(pl.Int64).alias("end_pos"))
    )


def giab_stratifications(directory: Path | str, assembly_label: str, classes: Iterable[str] | None = None) -> RegionSet:
    """The GIAB v3.6 stratifications for `assembly_label` (`GRCh37` or `GRCh38`) read from the BEDs
    under `directory`, found by file name at any depth (`GIAB_V36_FILES`). `classes` picks some (all
    by default). A missing file is refused with `FileNotFoundError` naming it: a class is never
    silently left out. The files come from
    `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/`."""
    if assembly_label not in _GIAB_ASSEMBLIES:
        raise ValueError(f"GIAB v3.6 stratifications are read here for {', '.join(_GIAB_ASSEMBLIES)}, not {assembly_label}")
    wanted = sorted(set(classes) if classes is not None else set(GIAB_V36_FILES))
    unknown = sorted(set(wanted) - set(GIAB_V36_FILES))
    if unknown:
        raise ValueError(f"unknown GIAB region class(es): {', '.join(unknown)}; known: {', '.join(sorted(GIAB_V36_FILES))}")
    root = Path(directory)
    found: dict[str, Path] = {}
    missing = []
    for label in wanted:
        name = GIAB_V36_FILES[label].format(asm=assembly_label)
        hits = sorted(root.rglob(name))
        if not hits:
            missing.append(name)
        else:
            found[label] = hits[0]
    if missing:
        raise FileNotFoundError(f"{root}: no {', '.join(missing)}")
    return RegionSet.from_frames(f"GIAB v3.6 {assembly_label}", assembly_label, {label: read_bed(path) for label, path in found.items()})


COUNTS = pl.Schema(
    {
        "region_set": pl.String,
        "region_set_digest": pl.String,
        "assembly_label": pl.String,
        "counting_rules": pl.UInt16,
        "a_caller": pl.String,
        "a_caller_version": pl.String,
        "b_caller": pl.String,
        "b_caller_version": pl.String,
        "region_class": pl.String,
        "variant_class": enum_dtype(VariantClass),
        "scope": pl.String,
        "contigs": pl.String,
        "a_band": pl.String,
        "b_band": pl.String,
        "chrom": pl.String,
        "pairs": pl.UInt32,
        "alleles": pl.UInt64,
        "match": pl.UInt64,
        "mismatch": pl.UInt64,
        "ploidy_differs": pl.UInt64,
        "uncalled": pl.UInt64,
        "unreadable": pl.UInt64,
        "only_a": pl.UInt64,
        "only_b": pl.UInt64,
        "one_sided_reference": pl.UInt64,
        "filtered_reference_miss": pl.UInt64,
        "derived_left_out": pl.UInt64,
        "graded_gl": pl.UInt64,
        "p_same_gl_sum": pl.Float64,
        "graded_gp": pl.UInt64,
        "p_same_gp_sum": pl.Float64,
    }
)
"""Per pair (`pair_counts`) or pooled (`pool_counts`), the counts the atlas's rates come from, one row
per contig (`chrom`) so the rates' block intervals can be taken over the autosomes."""

_KEYS = [
    "region_set", "region_set_digest", "assembly_label", "counting_rules", "a_caller", "a_caller_version", "b_caller",
    "b_caller_version", "region_class", "variant_class", "scope", "contigs", "a_band", "b_band",
]  # fmt: skip
_SUMMED = [name for name in COUNTS.names() if name not in (*_KEYS, "chrom")]
_UNKNOWN_IF_ANY_UNKNOWN = ("filtered_reference_miss", "derived_left_out")
"""Counts that older counts did not make: one null among the pooled frames makes the sum null."""

ATLAS = pl.Schema(
    {
        **{name: COUNTS[name] for name in _KEYS},
        "pairs": pl.UInt32,
        "alleles": pl.UInt64,
        "match": pl.UInt64,
        "mismatch": pl.UInt64,
        "ploidy_differs": pl.UInt64,
        "called_both": pl.UInt64,
        "discordant": pl.UInt64,
        "discordance_rate": pl.Float64,
        "discordance_ci_low": pl.Float64,
        "discordance_ci_high": pl.Float64,
        "discordance_block_n": pl.Float64,
        "discordance_block_ci_low": pl.Float64,
        "discordance_block_ci_high": pl.Float64,
        "discordance_block_withheld": pl.String,
        "only_a": pl.UInt64,
        "only_b": pl.UInt64,
        "one_sided_rate": pl.Float64,
        "one_sided_ci_low": pl.Float64,
        "one_sided_ci_high": pl.Float64,
        "one_sided_block_n": pl.Float64,
        "one_sided_block_ci_low": pl.Float64,
        "one_sided_block_ci_high": pl.Float64,
        "one_sided_block_withheld": pl.String,
        "one_sided_reference": pl.UInt64,
        "filtered_reference_miss": pl.UInt64,
        "derived_left_out": pl.UInt64,
        "uncalled": pl.UInt64,
        "unreadable": pl.UInt64,
        "graded_gl": pl.UInt64,
        "p_same_gl_mean": pl.Float64,
        "graded_gp": pl.UInt64,
        "p_same_gp_mean": pl.Float64,
    }
)
"""One row per (region set and its digest, assembly, counting rules, each side's caller and version,
region class, variant class, scope, contig group, each side's band). docs/SCHEMA.md ("A method-error
atlas") defines every column."""


def method_atlas(
    pairs: Iterable[tuple[Loaded, Loaded]],
    regions: RegionSet,
    *,
    reference: "ReferenceStore | Path | str | None" = None,
) -> pl.DataFrame:
    """The atlas over `pairs` (each two facets of one person on `regions`' assembly): `pair_counts`
    per pair, pooled by `pool_counts`. A pair `concordance` refuses raises as it does."""
    return pool_counts([pair_counts(a, b, regions, reference=reference) for a, b in pairs])


def pair_counts(
    a: Loaded,
    b: Loaded,
    regions: RegionSet,
    *,
    reference: "ReferenceStore | Path | str | None" = None,
    by_contig: bool = False,
) -> pl.DataFrame:
    """`COUNTS` for one pair: `concordance(a, b)` once, each allele placed in every class of `regions`
    holding its `pos`, counted per contig. The two sides are put in method order (caller, then version),
    `only_a` and `only_b` swapped with them, so a pair counts the same whichever facet is given first.
    A pair with no carried allele has no rows.

    `by_contig` runs `concordance` once per contig either facet has rows on: the same counts
    (concordance pairs alleles within a position), with one contig's sites in memory at a time instead
    of a whole genome's."""
    fa = _facet(a)
    fb = _facet(b)
    for facet in (fa, fb):
        if facet["assembly_label"] != regions.assembly_label:
            raise ValueError(f"facet {facet['facet_id']} is on {facet['assembly_label']}, the regions on {regions.assembly_label}; lift one first")
    if by_contig:
        contigs = sorted(set(_contigs(a)) | set(_contigs(b)))
        counts = pl.concat([_counts(_NO_SITES, regions), *[_pair_chunk(_on(a, chrom), _on(b, chrom), regions, reference) for chrom in contigs]], how="vertical")
    else:
        counts = _pair_chunk(a, b, regions, reference)
    swap = _method(fb) < _method(fa)
    if swap:
        fa, fb = fb, fa
    counts = counts.with_columns(
        pl.lit(regions.name).alias("region_set"),
        pl.lit(regions.digest).alias("region_set_digest"),
        pl.lit(regions.assembly_label).alias("assembly_label"),
        pl.lit(COUNTING_RULES, dtype=pl.UInt16).alias("counting_rules"),
        pl.lit(fa["caller"], dtype=pl.String).alias("a_caller"),
        pl.lit(fa["caller_version"], dtype=pl.String).alias("a_caller_version"),
        pl.lit(fb["caller"], dtype=pl.String).alias("b_caller"),
        pl.lit(fb["caller_version"], dtype=pl.String).alias("b_caller_version"),
        pl.lit(1, dtype=pl.UInt32).alias("pairs"),
        contig_group(pl.col("chrom")).alias("contigs"),
    )
    if swap:
        counts = counts.rename({"only_a": "only_b", "only_b": "only_a", "a_band": "b_band", "b_band": "a_band"})
    return _sorted(counts.select(COUNTS.names()).cast(dict(COUNTS)))


def _pair_chunk(a: Loaded, b: Loaded, regions: RegionSet, reference: "ReferenceStore | Path | str | None") -> pl.DataFrame:
    """One comparison's counts, each allele banded by each side's confidence in it."""
    sites = concordance(a, b, reference=reference).sites.collect()
    return _counts(sites, regions, (_confidence_at(a), _confidence_at(b)))


def _confidence_at(loaded: Loaded) -> pl.DataFrame:
    """Per `(chrom, pos)` the facet wrote a row at, the lowest `genotype_evidence` confidence among its
    rows there (null where none states one): what an allele the facet wrote there is banded by."""
    graded = _calls_evidence(loaded.calls, False, loaded.facets).select("chrom", "pos", "confidence")
    return graded.group_by("chrom", "pos").agg(pl.col("confidence").min()).collect()


def pool_counts(counts: Iterable[pl.DataFrame]) -> pl.DataFrame:
    """The `ATLAS` from `COUNTS` frames (one per pair, or already pooled ones): counts summed per key,
    rates and their Wilson intervals computed from the sums, and beside each the Wilson interval at the
    effective number of alleles the delete-one-autosome jackknife gives (`_block_interval`). A rate
    whose denominator is zero is null, never zero.

    Counts written before a column pool with it null: before the bands as the pooled rows, before the
    region set's digest, the counting rules or the contigs as rows of their own (null in that key),
    before `filtered_reference_miss` as an unknown count. One region set name with two digests is
    warned about, and its rows stay apart."""
    frames = list(counts)
    if not frames:
        return pl.DataFrame(schema=ATLAS)
    frames = [_complete(frame) for frame in frames]
    summed = [pl.col(name).sum() for name in _SUMMED if name not in (*_UNKNOWN_IF_ANY_UNKNOWN, "pairs")]
    summed += [pl.when(pl.col(name).is_null().any()).then(None).otherwise(pl.col(name).sum()).alias(name) for name in _UNKNOWN_IF_ANY_UNKNOWN]
    per_contig = pl.concat(frames).group_by([*_KEYS, "chrom"]).agg(summed)
    # A pair counts once per key, however many contigs it has rows on: the most any contig of a frame holds.
    pairs = pl.concat([frame.group_by(_KEYS).agg(pl.col("pairs").max()) for frame in frames]).group_by(_KEYS).agg(pl.col("pairs").sum())
    pooled = per_contig.group_by(_KEYS).agg(summed).join(pairs, on=_KEYS, how="left", nulls_equal=True)
    digests = pooled.filter(pl.col("region_set_digest").is_not_null()).group_by("region_set").agg(pl.col("region_set_digest").n_unique())
    for name, count in digests.filter(pl.col("region_set_digest") > 1).iter_rows():
        logger.warning("region set %r has %d different contents (digests) among the counts: their rows are kept apart", name, count)
    called = pl.col("match") + pl.col("mismatch")
    discordant = pl.col("mismatch")
    one_sided = pl.col("only_a") + pl.col("only_b")
    atlas = pooled.with_columns(
        called.alias("called_both"),
        discordant.alias("discordant"),
        *_wilson(discordant, called, "discordance"),
        *_wilson(one_sided, pl.col("alleles"), "one_sided"),
        pl.when(pl.col("graded_gl") > 0).then(pl.col("p_same_gl_sum") / pl.col("graded_gl")).alias("p_same_gl_mean"),
        pl.when(pl.col("graded_gp") > 0).then(pl.col("p_same_gp_sum") / pl.col("graded_gp")).alias("p_same_gp_mean"),
    )
    blocks = _block_columns(per_contig, called, discordant, "discordance").join(
        _block_columns(per_contig, pl.col("alleles"), one_sided, "one_sided"), on=_KEYS, how="left", nulls_equal=True
    )
    atlas = atlas.join(blocks, on=_KEYS, how="left", nulls_equal=True)
    return _sorted(atlas.select(ATLAS.names()).cast(dict(ATLAS)))


def _complete(frame: pl.DataFrame) -> pl.DataFrame:
    """A `COUNTS` frame with every column, those an older build did not write added: the bands as
    `all`, the rest null."""
    missing = [name for name in COUNTS.names() if name not in frame.columns]
    added = [(pl.lit(ALL_BANDS) if name in ("a_band", "b_band") else pl.lit(None)).alias(name) for name in missing]
    return frame.with_columns(added).select(COUNTS.names()).cast(dict(COUNTS))


def _block_columns(per_contig: pl.DataFrame, trials: pl.Expr, events: pl.Expr, name: str) -> pl.DataFrame:
    """Per key, `{name}_block_n`, its interval and why it is withheld, from the per-contig counts."""
    # Blocks in contig order, so the jackknife sums them in one order and its result is the same to the bit.
    lists = per_contig.with_columns(trials.alias("_n"), events.alias("_x")).sort("chrom", nulls_last=True).group_by(_KEYS, maintain_order=True).agg(
        pl.col("chrom"), pl.col("_n"), pl.col("_x")
    )  # fmt: skip
    rows = []
    for row in lists.iter_rows(named=True):
        size, low, high, withheld = _block_interval(row["contigs"], row["chrom"], row["_x"], row["_n"])
        rows.append({**{key: row[key] for key in _KEYS}, f"{name}_block_n": size, f"{name}_block_ci_low": low, f"{name}_block_ci_high": high, f"{name}_block_withheld": withheld})
    schema = {**{key: COUNTS[key] for key in _KEYS}, f"{name}_block_n": pl.Float64, f"{name}_block_ci_low": pl.Float64, f"{name}_block_ci_high": pl.Float64, f"{name}_block_withheld": pl.String}
    return pl.DataFrame(rows, schema=schema)


def _block_interval(contigs: str | None, chroms: Sequence[str | None], events: Sequence[int], trials: Sequence[int]) -> tuple[float | None, float | None, float | None, str | None]:
    """The effective number of alleles behind a rate and the Wilson interval at it, or why there is none.

    Each autosome is a block weighted by its trials (`weighted_block_jackknife`, delete one autosome).
    The effective number is `p (1 - p)` over the jackknife's squared standard error: the number of
    independent alleles whose binomial variance equals the variance the blocks show. It is capped at the
    trials, so the interval is never narrower than the plain one. Withheld (`BLOCK_WITHHELD`) for a row
    of other contigs, at `MIN_BLOCK_EVENTS` events or non-events or fewer, and on fewer than
    `MIN_BLOCKS` autosomes holding trials."""
    if contigs is None or any(chrom is None for chrom in chroms):
        return None, None, None, "no_contigs"
    if contigs != AUTOSOMES:
        return None, None, None, "not_autosomal"
    x, n = sum(events), sum(trials)
    if min(x, n - x) <= MIN_BLOCK_EVENTS:
        return None, None, None, "too_few_events"
    held = [(xi, ni) for xi, ni in zip(events, trials) if ni > 0]
    if len(held) < MIN_BLOCKS:
        return None, None, None, "too_few_blocks"
    p = x / n
    replicates = [(x - xi) / (n - ni) for xi, ni in held]
    _, error = weighted_block_jackknife(p, replicates, [ni for _, ni in held])
    size = float(n) if error == 0 else min(float(n), p * (1 - p) / (error * error))
    low, high = wilson_bounds(p * size, size)
    return size, low, high, None


def _wilson(successes: pl.Expr, trials: pl.Expr, name: str) -> list[pl.Expr]:
    """`{name}_rate` and its 95% Wilson score interval; all three null when `trials` is zero."""
    n = trials.cast(pl.Float64)
    p = successes.cast(pl.Float64) / n
    z2 = CI_Z * CI_Z
    centre = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = CI_Z * ((p * (1 - p) / n + z2 / (4 * n * n)).sqrt()) / (1 + z2 / n)
    some = trials > 0
    return [
        pl.when(some).then(p).alias(f"{name}_rate"),
        pl.when(some).then((centre - half).clip(lower_bound=0.0)).alias(f"{name}_ci_low"),
        pl.when(some).then((centre + half).clip(upper_bound=1.0)).alias(f"{name}_ci_high"),
    ]


def wilson_interval(successes: int, trials: int) -> tuple[float, float] | None:
    """The 95% Wilson score interval of `successes` out of `trials`; None when `trials` is zero."""
    if trials == 0:
        return None
    return wilson_bounds(successes, trials)


def wilson_bounds(successes: float, trials: float) -> tuple[float, float]:
    """The 95% Wilson score interval at counts that may be fractional (an effective number of alleles);
    `trials` must be above zero."""
    p = successes / trials
    z2 = CI_Z * CI_Z
    centre = (p + z2 / (2 * trials)) / (1 + z2 / trials)
    half = CI_Z * math.sqrt(p * (1 - p) / trials + z2 / (4 * trials * trials)) / (1 + z2 / trials)
    return max(0.0, centre - half), min(1.0, centre + half)


def _facet(loaded: Loaded) -> dict:
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"an atlas pair takes one facet per side; this Loaded holds {facets.height}")
    return facets.row(0, named=True)


_NO_SITES = pl.DataFrame(schema=SITES)


def _contigs(loaded: Loaded) -> list[str]:
    return loaded.calls.select(pl.col("chrom").unique()).collect()["chrom"].to_list()


def _on(loaded: Loaded, chrom: str) -> Loaded:
    """The facet's rows and blocks on one contig; its `facets` row as it is."""
    return Loaded(facets=loaded.facets, calls=loaded.calls.filter(pl.col("chrom") == chrom), blocks=loaded.blocks.filter(pl.col("chrom") == chrom))


def _method(facet: Mapping) -> tuple[str, str]:
    """The sort key of a side's method; unknown sorts first."""
    return (facet["caller"] or "", facet["caller_version"] or "")


def _passes(side: str) -> pl.Expr:
    """Whether `side`'s row passed its filters: no row there, no filter written, or `PASS` only."""
    filters = pl.col(f"{side}_filters")
    return filters.is_null() | filters.list.eval(~pl.element().is_in(["PASS", ""])).list.any().not_()


def _carries(side: str) -> pl.Expr:
    """Whether `side`'s genotype holds a copy of the allele: spelled, or held under another ALT of its row."""
    return pl.col(f"{side}_gt_alleles").list.contains(pl.col("alt")).fill_null(False) | (pl.col(f"{side}_copies") > 0).fill_null(False)


def _filtered_reference_miss() -> pl.Expr:
    """An allele one side carries on rows that pass, where the other side wrote a row that failed its
    filters and whose called genotype holds no copy of it (a filtered `0/0`): `carried_pass` leaves it
    out, though the other side's caller said the allele was not there."""
    def missed(silent: str, carrier: str) -> pl.Expr:
        return pl.col(f"{silent}_filters").is_not_null() & ~_passes(silent) & (pl.col(f"{silent}_copies") == 0).fill_null(False) & _carries(carrier) & _passes(carrier)

    return missed("a", "b") | missed("b", "a")


def _counts(sites: pl.DataFrame, regions: RegionSet, confidence: tuple[pl.DataFrame, pl.DataFrame] | None = None) -> pl.DataFrame:
    """Counts per (contig, region class, variant class, scope), pooled (`a_band = b_band = all`) and,
    where both sides' confidence at their rows is given (`_confidence_at`), per cell of the two sides'
    bands."""
    # A genotype carries the allele where it spells it, or where it holds it under another ALT of its
    # row (a complex row met by VRS id, whose copies `concordance` read from the change).
    # An allele either side read from a row `liftover` derived from a reference call (RM355) restates that side's
    # reference call, not a variant call by its method: no error of the method's is measured there. Left out of
    # every count, and counted apart (`derived_left_out`), in both scopes.
    derived = (pl.col("a_derived").fill_null(False) | pl.col("b_derived").fill_null(False)).alias("_derived")
    probe = sites.filter(_carries("a") | _carries("b")).with_columns(
        pl.col("pos").cast(pl.Int64).alias("_at"), (_passes("a") & _passes("b")).alias("_pass"), _filtered_reference_miss().alias("_frm"), derived
    )
    if confidence is not None:
        for side, frame in zip("ab", confidence):
            at = frame.select("chrom", pl.col("pos").cast(pl.UInt32).alias(f"{side}_pos"), pl.col("confidence").alias(f"_{side}_confidence"))
            probe = probe.join(at, on=["chrom", f"{side}_pos"], how="left", maintain_order="left").with_columns(
                confidence_band(pl.col(f"_{side}_confidence")).alias(f"{side}_band")
            )
    probe = probe.sort("chrom", "_at")
    chroms = sorted(set(probe["chrom"].to_list()))
    members = {ALL: pl.Series("_covered", [True] * probe.height, dtype=pl.Boolean)}
    for label, merged in regions.intervals.items():
        members[label] = _covered(probe, merged)
    pieces = []
    for label in regions.classes:
        held = probe.filter(members[label])
        inside, left_out = held.filter(~pl.col("_derived")), held.filter(pl.col("_derived"))
        for scope, kept in (("carried", inside), ("carried_pass", inside.filter(pl.col("_pass")))):
            tags = [pl.lit(label).alias("region_class"), pl.lit(scope).alias("scope")]
            # A filtered 0/0's miss is counted in both scopes: inside `carried`'s counts, outside `carried_pass`'s.
            missed = inside.filter(pl.col("_frm"))
            pieces.append(
                _tally(kept, chroms, missed=missed, derived=left_out).with_columns(*tags, pl.lit(ALL_BANDS).alias("a_band"), pl.lit(ALL_BANDS).alias("b_band"))
            )
            if confidence is not None:
                pieces.append(_tally(kept, chroms, by=["a_band", "b_band"], missed=missed, derived=left_out).with_columns(*tags))
    columns = pieces[0].columns
    return pl.concat([piece.select(columns) for piece in pieces], how="vertical")


def _tally(sites: pl.DataFrame, chroms: list[str], by: list[str] | None = None, *, missed: pl.DataFrame, derived: pl.DataFrame) -> pl.DataFrame:
    """Counts per contig and variant class, one row for every class on every contig in `chroms` even
    where it has no allele; with `by`, per contig, variant class and value of those columns, only where
    alleles (or `missed` or `derived` alleles) fall. `missed` are the class's filtered-`0/0` misses, `derived`
    the alleles left out as read from a row derived from a reference call (RM355)."""
    agreement = pl.col("agreement").cast(pl.String)
    gl = (pl.col("basis").cast(pl.String) == ComparisonBasis.GL_FLAT_PRIOR.value) & pl.col("p_same").is_not_null()
    gp = (pl.col("basis").cast(pl.String) == ComparisonBasis.GP.value) & pl.col("p_same").is_not_null()
    one_sided_reference = pl.col("absence").cast(pl.String).is_in([AbsenceReading.REFERENCE.value, AbsenceReading.REF_BLOCK.value])
    keys = ["chrom", "variant_class", *(by or [])]
    tallied = sites.group_by(keys).agg(
        pl.len().cast(pl.UInt64).alias("alleles"),
        *[_count(agreement == value.value).alias(value.value) for value in Agreement],
        _count(pl.col("ploidy_differs") & agreement.is_in([Agreement.MATCH.value, Agreement.MISMATCH.value])).alias("ploidy_differs"),
        _count(one_sided_reference & agreement.is_in([Agreement.ONLY_A.value, Agreement.ONLY_B.value])).alias("one_sided_reference"),
        _count(gl).alias("graded_gl"),
        pl.col("p_same").filter(gl).sum().cast(pl.Float64).alias("p_same_gl_sum"),
        _count(gp).alias("graded_gp"),
        pl.col("p_same").filter(gp).sum().cast(pl.Float64).alias("p_same_gp_sum"),
    )
    misses = missed.group_by(keys).agg(pl.len().cast(pl.UInt64).alias("filtered_reference_miss"))
    left = derived.group_by(keys).agg(pl.len().cast(pl.UInt64).alias("derived_left_out"))
    cls = enum_dtype(VariantClass)
    tallied = tallied.with_columns(pl.col("variant_class").cast(cls))
    misses = misses.with_columns(pl.col("variant_class").cast(cls))
    left = left.with_columns(pl.col("variant_class").cast(cls))
    if by is not None:
        cells = pl.concat([tallied.select(keys), misses.select(keys), left.select(keys)]).unique(maintain_order=True)
        joined = (
            cells.join(tallied, on=keys, how="left", nulls_equal=True)
            .join(misses, on=keys, how="left", nulls_equal=True)
            .join(left, on=keys, how="left", nulls_equal=True)
        )
        return joined.filter(pl.col("variant_class").cast(pl.String) != VariantClass.SV.value).with_columns(pl.exclude(keys).fill_null(0))
    every = pl.DataFrame({"chrom": chroms}, schema={"chrom": pl.String}).join(
        pl.DataFrame({"variant_class": [c.value for c in VariantClass if c is not VariantClass.SV]}, schema={"variant_class": cls}), how="cross"
    )
    return every.join(tallied, on=keys, how="left").join(misses, on=keys, how="left").join(left, on=keys, how="left").fill_null(0)


def _count(condition: pl.Expr) -> pl.Expr:
    return condition.fill_null(False).sum().cast(pl.UInt64)


def _sorted(frame: pl.DataFrame) -> pl.DataFrame:
    order = {label: rank for rank, label in enumerate([ALL, *GIAB_V36_FILES])}
    rank = pl.col("region_class").replace_strict(order, default=len(order), return_dtype=pl.UInt16)
    bands = {label: rank for rank, label in enumerate([ALL_BANDS, *CONFIDENCE_BANDS])}
    band = [pl.col(name).replace_strict(bands, default=len(bands), return_dtype=pl.UInt16) for name in ("a_band", "b_band")]
    groups = {label: rank for rank, label in enumerate([AUTOSOMES, "X", "Y", "MT", "other"])}
    group = pl.col("contigs").replace_strict(groups, default=len(groups), return_dtype=pl.UInt16)
    method = ["region_set", "region_set_digest", "assembly_label", "counting_rules", "a_caller", "a_caller_version", "b_caller", "b_caller_version"]
    within = [pl.col("chrom")] if "chrom" in frame.columns else []
    return frame.sort(
        [pl.col(name) for name in method] + [rank, pl.col("region_class"), pl.col("variant_class"), pl.col("scope"), group, *band, *within],
        nulls_last=True,
    )
