"""Reading a facet's genotype at each site of a panel: an alternate-allele count of 0, 1 or 2, or unknown.

Shared by population inference (`just_vcf.ancestry`, RM5) and relatedness (`just_vcf.relatedness`,
RM274). Polars only, so it sits in the core; `just_vcf.ancestry.sites` turns its answer into the numpy
arrays the projections need.

just-prs read `chrom, pos, ref, alt, GT` strings and took an absent site as homozygous reference
unless told otherwise. Here the facet itself says what an absence means (`facets.absence_means`,
charter invariant 11), and a genotype is read from its literal haplotype alleles (`calls.gt_alleles`),
so an array export, which writes no REF, is read the same way as a VCF.

Per panel site, in this order:

1. **Rows at the site.** Every `calls` row of the facet at the site's `(chrom, pos)` is read against
   the panel's two alleles. A row is usable when it states the panel's reference allele as its own REF
   (`ref`, else `source_ref`; RM405) or the site and the row's REF are single bases (below), has no `split_signal` (in a pre-split file a `0`
   can mean another ALT; `rejoin_split` re-joins such rows first), exactly two haplotypes, and both
   of them one of the panel's two alleles (a null haplotype is neither), unless its source REF states
   no base and an ALT of it is a sequence allele (`ref_check = unstated`, `schema.unstated_sequence_alt`,
   F23): that ALT was spelled against the `N`, so `N` → `G`, `1/1`, names no base beside `G` and is
   not read. Its count is the number of haplotypes carrying the panel's effect allele. Exactly one
   usable row gives the site's count. Rows that are there but none usable, or two usable rows, make
   the site **unusable**: unknown, never 0. A no-call is the source saying it looked and could not
   tell. Where every row at the site is one spelled against an unstated REF, the site is
   **ref_unstated** instead: unknown too, and still rows at the position, so step 2 does not apply.
   Where every row at the site states a REF of its own that is not the panel's reference allele, the
   site is **panel_ref_mismatch** (RM405): the row and the site disagree about what the reference is
   there, so the row's alleles are not the panel's, and a copy count read from them is not the row's
   answer. At an indel site a hom-ref deletion row, `AT` > `A` `0/0`, spells both its haplotypes `AT`,
   which is the string of an `A` > `AT` panel site's effect allele, and read by position alone gave two
   copies of the panel's insertion, the opposite of what the row says; it is unknown now (charter
   invariant 9). **Where the panel's two alleles and the row's REF are each one base, the REFs need not agree**:
   a one-base haplotype there is the base the person carries at that position, whichever allele either side calls
   the reference, so `C` > `A` at an `A`/`C` site reads as it did before RM405 (Privé's reference states the
   assembly's base as its second allele at 252 sites). A REF of `N` states no base and is not one. Only the spelling is compared, not an equivalence: at one position the haplotype
   strings a row carries come from its own REF and ALT, so a row spelled another way — the same
   insertion against one more reference base, a left-aligned or differently trimmed allele, a symbolic
   ALT, a `*` — already names no panel allele and was already unknown. Normalizing the two spellings
   together would need the reference sequence, which a panel site does not carry. A row that states no
   REF at all (an array export before `resolve_ref`) is read from its haplotype letters as it always
   was. Before `resolve_ref` a row's `ref_check` is `not_run` and it is read as written. Where the facet
   carries no SNV at all (`callset.class_gate(facet, "snv")` in `CLASS_UNSAID`: no SNV among its
   `variant_classes`, or its `content_filter` cut SNVs away, even where a residue is left), its rows
   say no more of a panel SNV than its silence would, and a site with rows is **class_not_carried**:
   unknown, and still rows at the position, so step 2 does not apply (RM302, the rule `concordance`
   and `consensus` read rows by, RM299 and RM300). An indel-only facet's hom-ref insertion row at a
   panel SNV's position has haplotypes REF and REF, both panel alleles, and would otherwise read as
   zero copies of the panel's ALT from a class the facet never looked at. A facet whose classes were
   not counted (`variant_classes` null), or were counted and hold no allele of any class (`[]`, every
   row hom-ref: `no_variant_allele`, audit 18), is unknown, not a facet without SNVs, and its rows are
   read. An array is read per probe instead (RM303, `callset.reads_per_probe`): only its rows whose
   own class is SNV (`callset.row_class_expr`) are rows at the site, whatever classes the chip carries,
   and a site where it wrote rows but none of them an SNV probe's is **class_not_carried**. A chip's
   hom-ref insertion probe row (`DD`, a one-base REF twice) at a panel SNV's position would otherwise
   read as zero copies of the panel's ALT. A row whose class cannot be told (an export read before
   `resolve_ref`, its letters without REF) is read as written.
2. **No row.** What that means is the facet's `absence_means`: `weak_reference` (a whole-genome callset
   without blocks of its own) reads it as homozygous for the panel's reference allele, count 0, outside
   every block (the no-call blocks over a masked reference's spans, RM332); `blocks` (a gVCF) does so
   only inside a `ref` block; `reference` (CGI's VCF, whose producer called what it omits reference)
   does so outside every block, a no-call block being no omission; `unknown`, or
   null, leaves it unknown. Absence is read as reference only on the autosomes, where homozygous
   means two copies. `weak_reference` and `reference` hold only where the facet's silence speaks for
   SNVs, a panel's sites (`callset.absence_is_reference(facet, "snv", force=True)`): a facet that wrote
   no SNV, or a genome cut to its indels (`content_filter = indel_only`), leaves it unknown. `force`
   is passed because a panel read has always read an SNV-only half's silence through its filter's
   hold; a class the filter cut is not lifted by it. Such a facet is marked (`Facet.silence_forced`), and
   every estimate that read its silence names it in `filtered_absence_facets` (RM400). A one-base `ref`
   block of a facet whose blocks are probe-shaped (`callset.blocks_per_probe`, a GET-Evidence GFF's
   listed `REF` site) speaks for an SNV at its base, and a panel's sites are SNVs, so it is read here as
   any block (RM303 withholds it only from other classes, in `concordance` and `consensus`).

3. **Regions left out** (`exclude_regions`, RM392). A caller may pass a file of regions to leave out,
   in BED's layout (`atlas.read_bed`: tab-separated `chrom`, 0-based `start`, exclusive `end`, more
   columns ignored, `#`, `track` and `browser` lines skipped, gzip read through), converted to 1-based
   closed intervals as it is read; its contig names are mapped as every reader maps them (`chr1` is `1`,
   `chrM`, `M` and `MT` are `MT`), never by stripping `chr`. A site inside one is **excluded_region**:
   unknown whatever steps 1 and 2 gave, a row the facet wrote there included. Leaving out only the absent
   sites inside such a region would keep the carriers the facet lists there and drop those it does not,
   which biases a reading towards the ALT allele (just-dna-lite's reason for the same rule, its
   docs/ANCESTRY.md). just-vcf ships no region file; with none, no site is left out.

The panel's first allele is taken as the reference allele; a panel whose first allele is not the
assembly's REF would turn every absence into the wrong genotype. Panel loaders state where their
first allele comes from. docs/ANCESTRY_PANELS.md ("Absent sites") compares these rules with
just-dna-lite's case by case.
"""

from dataclasses import dataclass
from enum import Enum
from pathlib import Path

import polars as pl

from just_vcf.atlas import read_bed
from just_vcf.callset import CLASS_UNSAID, AbsenceReason, absence_support, class_gate, reads_per_probe, row_class_expr
from just_vcf.concordance import _covered, _merged_intervals
from just_vcf.loading import Loaded
from just_vcf.loaders.text import scan_text_lines
from just_vcf.schema import AbsenceMeans, BlockKind, VariantClass, canonical_chrom_expr, unstated_sequence_alt

AUTOSOMES: frozenset[str] = frozenset(str(n) for n in range(1, 23))
"""Canonical `chrom` names on which an absence can be read as homozygous reference."""

PANEL_SITE_COLUMNS = ("chrom", "pos", "ref_allele", "effect_allele")
"""What a panel hands to `read_site_genotypes`, one row per site in the panel's own order."""


class SiteBasis(str, Enum):
    """Where a site's genotype came from, or why there is none."""

    OBSERVED = "observed"
    """One usable row of the facet at the site."""
    ABSENT_AS_REFERENCE = "absent_as_reference"
    """No row, and the facet's `absence_means` reads the silence as homozygous reference."""
    UNUSABLE = "unusable"
    """Rows at the site, none usable or more than one usable: unknown."""
    REF_UNSTATED = "ref_unstated"
    """Rows at the site, every one with a source REF that states no base and a sequence ALT spelled
    against it (`ref_check = unstated`, F23): unknown. Still rows at the position, so the facet's
    silence is not read there."""
    ABSENT = "absent"
    """No row, and the facet's silence says nothing: unknown."""
    CLASS_NOT_CARRIED = "class_not_carried"
    """Rows at the site, but the facet carries no SNV (`Facet.snv_not_carried`): its rows say no more of
    a panel SNV than its silence would (RM302), so unknown. Still rows at the position, so the facet's
    silence is not read there either. Of an array (`Facet.per_probe`), none of its rows there probes an
    SNV (RM303)."""
    PANEL_REF_MISMATCH = "panel_ref_mismatch"
    """Rows at the site, every one stating a REF that is not the panel's reference allele, where that REF or a
    panel allele is longer than one base (RM405): the row
    and the panel's site disagree about the reference, so the row's alleles are not the panel's however
    they are spelled. Unknown, never a copy count (charter invariant 9). Still rows at the position, so the
    facet's silence is not read there."""
    EXCLUDED_REGION = "excluded_region"
    """The site lies inside a region the caller asked to leave out (`exclude_regions`, RM392): unknown,
    whatever the facet wrote there or its silence would say."""


@dataclass(frozen=True)
class Facet:
    """The facet facts reading a panel needs."""

    facet_id: str
    assembly_label: str | None
    absence_means: str | None
    silent_snv_is_reference: bool
    """`absence_is_reference(facet, "snv", force=True) is True`: the facet's silence speaks for SNVs, so
    `weak_reference` and `reference` may read an absent panel site as reference (module docstring)."""
    snv_not_carried: bool
    """`class_gate(facet, "snv") in CLASS_UNSAID`: the facet carries no SNV (none among its
    `variant_classes`, or its `content_filter` cut SNVs away), so its rows are not read at a panel site
    (`SiteBasis.CLASS_NOT_CARRIED`). False where its classes were not counted or hold no allele of any
    class (`no_variant_allele`), and for an array, whose rows are read per probe (`per_probe`)."""
    per_probe: bool = False
    """`callset.reads_per_probe(facet)`: an array, whose rows are read only where they probe an SNV
    (`callset.row_class_expr`, RM303), not by `snv_not_carried`."""
    silence_forced: bool = False
    """`absence_support(facet, "snv", force=True)` answers `content_filter_forced`: a genome cut to its SNVs, whose
    silence `silent_snv_is_reference` allows only because a panel read passes `force`. An estimate that read an
    absent site of it as reference says so (RM400). A gVCF cut to its SNVs is not one: its `ref` blocks state
    the reference, which is no silence."""


_ABSENCE_COLUMNS = ("facet_id", "assembly_label", "absence_means", "callset_type", "variant_classes", "content_filter")


def facets_of(loaded: Loaded) -> list[Facet]:
    """Every facet of `loaded`, in its `facets` order."""
    return [_facet(row) for row in loaded.facets.select(_ABSENCE_COLUMNS).collect().iter_rows(named=True)]


def _facet(row: dict[str, object]) -> Facet:
    silence = absence_support(row, VariantClass.SNV, force=True)
    return Facet(
        facet_id=row["facet_id"],
        assembly_label=row["assembly_label"],
        absence_means=None if row["absence_means"] is None else str(row["absence_means"]),
        silent_snv_is_reference=silence.reads_reference is True,
        snv_not_carried=not reads_per_probe(row) and class_gate(row, VariantClass.SNV) in CLASS_UNSAID,
        per_probe=reads_per_probe(row),
        silence_forced=silence.reason is AbsenceReason.CONTENT_FILTER_FORCED,
    )


def facet_of(loaded: Loaded, facet_id: str | None = None) -> Facet:
    """The one facet of `loaded` to read, or the one named `facet_id`."""
    facets = facets_of(loaded)
    if facet_id is not None:
        facets = [facet for facet in facets if facet.facet_id == facet_id]
        if not facets:
            raise ValueError(f"no facet {facet_id!r} in this Loaded")
    if len(facets) != 1:
        raise ValueError(f"{len(facets)} facets in this Loaded; name the one to read with facet_id")
    return facets[0]


def panel_sites(frame: pl.DataFrame) -> pl.DataFrame:
    """A panel's site table in the shape `read_site_genotypes` reads: canonical `chrom`, `pos` as `UInt32`.

    `frame` has the columns of `PANEL_SITE_COLUMNS`. Contig names, numbers included (Privé writes
    `chr` as an integer), are mapped by the schema's alias table (Decision 7), never by stripping a
    `chr` prefix. A panel is a human one numbered as PLINK numbers it, so its 23 to 26 read as X, Y, XY
    and MT (`schema.PLINK_CONTIG_CODES`, RM357).
    """
    return frame.select(
        canonical_chrom_expr("chrom", plink_codes=True),
        pl.col("pos").cast(pl.UInt32),
        pl.col("ref_allele").cast(pl.String),
        pl.col("effect_allele").cast(pl.String),
    )


def read_site_genotypes(loaded: Loaded, facet: Facet, sites: pl.DataFrame, *, exclude_regions: Path | None = None) -> pl.DataFrame:
    """The facet's effect-allele count at each panel site (module docstring has the rules).

    One row per site of `sites`, in its order: `site` (the row index in `sites`), `count` (`UInt8`,
    null when unknown) and `basis` (a `SiteBasis` value). `exclude_regions` is a BED file of regions
    whose sites are left out (`excluded_region`, step 3); a missing file, or a line that is not three
    tab-separated fields (a contig, a start and an end, whole numbers with 0 <= start <= end), is
    refused, never read as no region.
    """
    sites = sites.with_row_index("_site")
    keys = sites.lazy().select("_site", "chrom", "pos", "ref_allele", "effect_allele")
    # An array's row is at the site only where it probes an SNV, or its class is unknown (REF not read:
    # read as written) (RM303); any other facet's row is.
    probed = row_class_expr(pl.coalesce("ref", "source_ref"), pl.col("alts"), pl.col("source_gt"))
    own = (probed == VariantClass.SNV.value).fill_null(True) if facet.per_probe else pl.lit(True)
    rows = (
        loaded.calls.filter(pl.col("facet_id") == facet.facet_id)
        .select("chrom", "pos", "gt_alleles", "split_signal", _unstated=unstated_sequence_alt(), _own=own, _ref=pl.coalesce("ref", "source_ref"))
        .join(keys.select("chrom", "pos").unique(), on=["chrom", "pos"], how="semi")
        .with_row_index("_row")
    )
    pairs = keys.join(rows, on=["chrom", "pos"], how="inner").with_columns(
        _ploidy=pl.col("gt_alleles").list.len(),
        _split=pl.col("split_signal").is_not_null(),
        # The row's REF against the panel's reference allele (RM405). A row that states no REF — an array
        # export before `resolve_ref` — is read as written, as its haplotype letters always were; a row
        # whose REF states no base is `_unstated` and carries its own reason. Between single bases the REFs
        # need not agree: a one-base haplotype is the base carried there, whichever allele is called REF. An `N`
        # (or another ambiguity code) is one letter and no base, so it is a REF that is not the panel's.
        _ref_ok=pl.col("_unstated")
        | pl.col("_ref").is_null()
        | (pl.col("_ref") == pl.col("ref_allele"))
        | (pl.col("_ref").is_in(["A", "C", "G", "T"]) & pl.all_horizontal(pl.col("ref_allele", "effect_allele").str.len_chars() == 1)),
    )
    allele = pl.col("_allele")
    per_row = (
        pairs.select("_site", "_row", "_ploidy", "_split", "_unstated", "_own", "_ref_ok", "ref_allele", "effect_allele", pl.col("gt_alleles").alias("_allele"))
        .explode("_allele", empty_as_null=True)
        .group_by("_site", "_row")
        .agg(
            pl.col("_ploidy").first(),
            pl.col("_split").first(),
            pl.col("_unstated").first(),
            pl.col("_own").first(),
            pl.col("_ref_ok").first(),
            _in_pair=((allele == pl.col("ref_allele")) | (allele == pl.col("effect_allele"))).fill_null(False).sum(),
            _effect=(allele == pl.col("effect_allele")).fill_null(False).sum(),
        )
        .with_columns(
            _usable=pl.col("_own") & pl.col("_ref_ok") & (~pl.col("_split")) & (~pl.col("_unstated")) & (pl.col("_ploidy") == 2) & (pl.col("_in_pair") == 2)
        )
    )
    per_site = per_row.group_by("_site").agg(
        _n_usable=pl.col("_usable").sum(),
        _n_own=pl.col("_own").sum(),
        _all_unstated=pl.col("_unstated").all(),
        _all_ref_other=(~pl.col("_ref_ok")).all(),
        _count=pl.col("_effect").filter(pl.col("_usable")).first(),
    )
    reference = _absent_as_reference(loaded, facet, sites)
    # A facet that carries no SNV: its rows at a panel site say nothing of the panel's SNV (RM302). Nor
    # do an array's rows that probe another class (RM303).
    carried = pl.lit(not facet.snv_not_carried) & (pl.col("_n_own") > 0)
    read = (
        sites.lazy()
        .select("_site")
        .join(per_site, on="_site", how="left")
        .join(reference, on="_site", how="left")
        .select(
            pl.col("_site").alias("site"),
            pl.when((pl.col("_n_usable") == 1) & carried)
            .then(pl.col("_count").cast(pl.UInt8))
            .when(pl.col("_n_usable").is_null() & pl.col("_reference").fill_null(False))
            .then(pl.lit(0, dtype=pl.UInt8))
            .alias("count"),
            pl.when((pl.col("_n_usable") == 0) & pl.col("_all_unstated"))
            .then(pl.lit(SiteBasis.REF_UNSTATED.value))
            .when((pl.col("_n_usable") == 0) & pl.col("_all_ref_other"))
            .then(pl.lit(SiteBasis.PANEL_REF_MISMATCH.value))
            .when(pl.col("_n_usable").is_not_null() & ~carried)
            .then(pl.lit(SiteBasis.CLASS_NOT_CARRIED.value))
            .when(pl.col("_n_usable") == 1)
            .then(pl.lit(SiteBasis.OBSERVED.value))
            .when(pl.col("_n_usable").is_not_null())
            .then(pl.lit(SiteBasis.UNUSABLE.value))
            .when(pl.col("_reference").fill_null(False))
            .then(pl.lit(SiteBasis.ABSENT_AS_REFERENCE.value))
            .otherwise(pl.lit(SiteBasis.ABSENT.value))
            .alias("basis"),
        )
        .sort("site")
        .collect()
    )
    if exclude_regions is None:
        return read
    inside = _inside_regions(sites, Path(exclude_regions))
    return read.with_columns(
        pl.when(inside).then(pl.lit(None, dtype=pl.UInt8)).otherwise(pl.col("count")).alias("count"),
        pl.when(inside).then(pl.lit(SiteBasis.EXCLUDED_REGION.value)).otherwise(pl.col("basis")).alias("basis"),
    )


def _inside_regions(sites: pl.DataFrame, path: Path) -> pl.Series:
    """Per site of `sites` (with `_site`, its row index), in that order, whether an interval of the BED
    file at `path` holds it. The BED's 0-based half-open `[start, end)` is read as 1-based closed
    `[start + 1, end]` (`atlas.read_bed`), so a site at `pos` is inside where `start < pos <= end`."""
    intervals = read_bed(path).collect()
    # Every line that is not a comment, a header or blank must be an interval: `read_bed` reads three
    # tab-separated fields by name, so a space-separated line, a short one or one with no contig would
    # otherwise come out as nulls or not at all, and leave out nothing without a word.
    data_lines = (
        scan_text_lines(path, "line")
        .filter(~pl.col("line").str.contains(r"^(?:#|track(?:\s|$)|browser(?:\s|$))") & (pl.col("line").str.strip_chars() != ""))
        .select(pl.len())
        .collect()
        .item()
    )
    unread = intervals.filter(
        pl.any_horizontal(pl.all().is_null())
        | (pl.col("chrom").str.strip_chars() == "")
        | (pl.col("pos") < 1)
        | (pl.col("end_pos") < pl.col("pos") - 1)
    ).height
    if unread or data_lines != intervals.height:
        raise ValueError(
            f"{path}: {unread + data_lines - intervals.height} region line(s) that are not a tab-separated chrom, start "
            "and end with 0 <= start <= end"
        )
    merged = _merged_intervals(intervals)
    probe = sites.select("_site", "chrom", pl.col("pos").cast(pl.Int64).alias("_at")).sort("chrom", "_at")
    return probe.with_columns(_covered(probe, merged)).sort("_site")["_covered"]


def _absent_as_reference(loaded: Loaded, facet: Facet, sites: pl.DataFrame) -> pl.LazyFrame:
    """`_site, _reference`: whether the facet's `absence_means` reads a silence at the site as
    reference. Only sites with no row take it; the caller applies that."""
    autosomal = pl.col("chrom").is_in(list(AUTOSOMES))
    frame = sites.lazy().select("_site", "chrom", "pos")
    silence = (AbsenceMeans.WEAK_REFERENCE.value, AbsenceMeans.REFERENCE.value)
    if facet.absence_means in silence and not facet.silent_snv_is_reference:
        # No SNV written, or the SNVs cut away (an indel-only genome half): the silence says nothing here.
        return frame.select("_site", _reference=pl.lit(False))
    if facet.absence_means == AbsenceMeans.BLOCKS.value:
        covered = _inside_block(loaded, facet, sites, BlockKind.REF)
        return frame.join(covered, on="_site", how="left").select("_site", _reference=autosomal & pl.col("_covered").fill_null(False))
    if facet.absence_means in silence:
        # A site a block covers was not omitted: its block says what it is. Under `reference` that is a
        # no-call the producer wrote; under `weak_reference` the no-call blocks over a masked reference's
        # spans, where the caller saw `N` (RM332).
        covered = _inside_block(loaded, facet, sites, None)
        return frame.join(covered, on="_site", how="left").select("_site", _reference=autosomal & ~pl.col("_covered").fill_null(False))
    return frame.select("_site", _reference=pl.lit(False))


def _inside_block(loaded: Loaded, facet: Facet, sites: pl.DataFrame, kind: BlockKind | None) -> pl.LazyFrame:
    """`_site, _covered` for the sites a block of the facet covers, of `kind` or of any kind (blocks are
    1-based and inclusive). Each block start carries the furthest end of the blocks up to it, so a site
    inside a long block that a shorter one starts within is still covered."""
    chroms = sites["chrom"].unique().to_list()
    blocks = (
        loaded.blocks.filter(
            (pl.col("facet_id") == facet.facet_id)
            & (pl.lit(True) if kind is None else pl.col("kind") == kind.value)
            & pl.col("chrom").is_in(chroms)
        )
        .select("chrom", pl.col("pos").alias("_block_start"), pl.col("end_pos").alias("_block_end"))
        .sort("chrom", "_block_start")
        .with_columns(pl.col("_block_end").cum_max().over("chrom"))
    )
    probe = sites.lazy().select("_site", "chrom", "pos").sort("chrom", "pos")
    return (
        probe.join_asof(blocks, left_on="pos", right_on="_block_start", by="chrom", strategy="backward", check_sortedness=False)
        .filter(pl.col("_block_end") >= pl.col("pos"))
        .select("_site", _covered=pl.lit(True))
    )
