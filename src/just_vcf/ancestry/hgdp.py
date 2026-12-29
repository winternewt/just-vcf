"""Counts panels from the HGDP + 1000 Genomes PLINK 2 fileset (RM402).

The fileset is the PGS Catalog's `pgsc_HGDP+1kGP_v1`, gnomAD v3.1.2's joint call of the Human Genome
Diversity Project and the 1000 Genomes Project on GRCh38: 3,942 people, 84,325,213 variants after its own
`--geno 0.5 --mac 2` cut, with a `.psam` naming each person's project, region (`SuperPop`) and population,
and a `GRCh38_HGDP+1kGP.king.cutoff.out.id` list of the people its own KING cut leaves out.

Two panels come out of one reading of the fileset:

- **the world panel**, one group per region of the `.psam`: a mixture's sources across the world;
- **the European panel**, one group per European population, as just-dna-lite forms them
  (`european_build.PANEL_CLASSES` and `MERGED` at 2eb7ab90, D22): the frequency classifier's groups.

Both are written by `build_counts_panel`, so both are layout-version-0 counts panels (docs/ANCESTRY_PANELS.md).
No panel is committed or shipped: the sources' terms are unreviewed.

**Which people.** Everybody the release's own KING cut leaves out is left out here, and of the rest a
share of each group is held back for checks (`held_out`, named in the panel's `parameters` and returned).
A group with fewer than `MIN_CLASS_PEOPLE` left is no group of the European panel, as in lite.

**Which sites.** The fileset holds 84M variants and a panel wants a few hundred thousand, so the choice is
made before any genotype is read (`choose_sites`): an autosome, one base each way, neither allele pair
strand-ambiguous, the `.pvar`'s own `AF` between `MIN_AF` and `1 - MIN_AF`, outside the long-range-linkage
stretches lite masks, a record the `.pgen` carries on its own (`pgen_records.self_contained`), one record a
position, and then one site per `SPACING` of the genome, the commonest of its stretch. Whether a site is
common and well called *in the panel's own people* is checked afterwards, on the counts themselves.

**What lite does and this does not.** lite's candidate list also meets a Ukrainian cohort (GigaDB 100835)
and is pruned by `plink2 --indep-pairwise`; neither is here — the cohort is not on this machine and plink2 is
not a dependency — so the spacing stands in for the pruning and is said so in the panel's `parameters`.
"""

import logging
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.loaders.pgen_records import MISSING, PgenIndex, read_alt_copies, read_index, self_contained
from just_vcf.loaders.text import scan_text_lines

logger = logging.getLogger(__name__)

HGDP_ASSEMBLY = "GRCh38"
WORLD_PANEL = "hgdp_1kgp_world"
EUROPEAN_PANEL = "hgdp_1kgp_europe"

AUTOSOMES: tuple[str, ...] = tuple(str(number) for number in range(1, 23))
"""The `.pvar` of this fileset names its contigs `1` to `22`, without a `chr`, though its `##contig` lines
carry gnomAD's `chrN` names."""
BASES = frozenset("ACGT")
PALINDROMES: frozenset[tuple[str, str]] = frozenset({("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")})

MIN_AF = 0.05
"""The `.pvar`'s own frequency a site needs, each way, to be a candidate: lite's floor for its candidates."""
SPACING = 10_000
"""Bases a chosen site stands for. One site a stretch, the commonest of the candidates in it; a stand-in for
the `plink2` pruning lite runs, which needs a tool that is not a dependency here."""
MIN_CALL_RATE = 0.98
"""Alleles read in the panel's own people, as a share of twice their number, for a site to be kept (lite's)."""
MIN_PANEL_MAF = 0.05
"""The minor allele frequency a site needs among the panel's own people (lite's floor for its Europeans)."""

MASK: tuple[tuple[str, int, int], ...] = (
    ("6", 25_000_000, 35_000_000),
    ("8", 7_000_000, 13_000_000),
    ("17", 45_000_000, 48_000_000),
    ("2", 134_000_000, 138_000_000),
    ("11", 46_000_000, 57_000_000),
    ("5", 44_000_000, 51_000_000),
)
"""Long-range linkage and structurally hard stretches on GRCh38, as lite masks them
(`scripts/ancestry/european_reference/candidate_sites.py` at 2eb7ab90, D22)."""

MERGED: dict[str, str] = {"CEU": "CEU_GBR", "GBR": "CEU_GBR", "Tuscan": "TSI", "Italian": "Bergamo"}
"""Populations joined into one class, as lite joins them: CEU and GBR cannot be told apart, and HGDP and
1000 Genomes both sampled Tuscans. lite's table also names `BergamoItalian`; this release of the `.psam`
spells the same HGDP sample `Italian`, so that is what is mapped onto `Bergamo` here."""

EUROPEAN_CLASSES: tuple[str, ...] = ("CEU_GBR", "FIN", "IBS", "TSI", "French", "Russian", "Basque", "Sardinian", "Orcadian", "Adygei", "Bergamo")
"""The European panel's groups, in lite's order (`european_build.PANEL_CLASSES`). One with fewer than
`MIN_CLASS_PEOPLE` people left is dropped, as there."""
MIN_CLASS_PEOPLE = 8

REGION_ANCESTRY: dict[str, str | None] = {"AFR": "AFR", "AMR": "AMR", "EAS": "EAS", "EUR": "EUR", "CSA": "SAS", "MID": None}
"""The `.psam`'s regions folded onto just-dna-compiler's continental groups. `MID` folds onto none: 1000
Genomes sampled no Middle Eastern group, so none of its five stands for one (as `consensus.continental_of`
drops Middle Eastern groups of `aadr_ho`)."""

HELD_OUT_SHARE = 0.1
"""Of each group's unrelated people, the share kept out of the counts for checks."""
HELD_OUT_SEED = 402

_PEOPLE_AT_ONCE = 64
"""People whose genotypes are held as numbers at a time, as `panels.build_counts_panel` holds them."""


def read_people(psam: Path, king_cutoff: Path) -> pl.DataFrame:
    """The fileset's people: `iid, sex, region, population, project, related`.

    `related` is True for a person the release's own KING cut lists in `king_cutoff`; a listed id the `.psam`
    does not hold is refused, since a cut list of another fileset would quietly leave nobody out.
    """
    frame = pl.read_csv(psam, separator="\t", infer_schema=False, quote_char=None)
    named = {"#IID": "iid", "SEX": "sex", "SuperPop": "region", "Population": "population", "Project": "project"}
    missing = [column for column in named if column not in frame.columns]
    if missing:
        raise ValueError(f"{psam.name} has no {', '.join(missing)} column")
    people = frame.select(pl.col(column).alias(name) for column, name in named.items())
    cut = pl.read_csv(king_cutoff, separator="\t", infer_schema=False, quote_char=None)
    listed = set(cut[cut.columns[0]].to_list())
    unknown = listed - set(people["iid"].to_list())
    if unknown:
        raise ValueError(f"{king_cutoff.name} names {len(unknown)} people the .psam does not hold")
    return people.with_columns(related=pl.col("iid").is_in(sorted(listed)))


def hold_out(people: pl.DataFrame, group: str, *, share: float = HELD_OUT_SHARE, seed: int = HELD_OUT_SEED) -> pl.DataFrame:
    """`held_out` over the unrelated people: `share` of each group, at least one where the group has ten.

    Drawn without replacement from the group's ids in sorted order with a fixed seed, so the same people are
    held out whenever the same fileset is read.
    """
    rng = np.random.default_rng(seed)
    out: set[str] = set()
    for name in sorted(set(people.filter(~pl.col("related"))[group].to_list())):
        ids = sorted(people.filter(~pl.col("related") & (pl.col(group) == name))["iid"].to_list())
        take = int(len(ids) * share)
        if take:
            out |= set(rng.choice(ids, size=take, replace=False).tolist())
    return people.with_columns(held_out=pl.col("iid").is_in(sorted(out)))


def choose_sites(
    pvar: Path, index: PgenIndex, *, spacing: int = SPACING, min_af: float = MIN_AF, candidates: Path | None = None
) -> tuple[pl.DataFrame, dict[str, int]]:
    """The candidate sites of a `.pvar`, one per `spacing` bases (module docstring), and what each rule left.

    The frame is `variant` (the row's index in the `.pgen`), `chrom` (`1` to `22`), `pos`, `ref`, `alt` and
    `af`, sorted by chromosome and position. The `.pvar` is read once, its header lines counted first so that
    every row's index is the one the `.pgen` uses. With `candidates`, the rows left before the spacing is
    applied are written there and read back on a later call, so a spacing can be tried without reading the
    `.pvar` again (84M rows, ten minutes). The file records its `min_af`; one made at another, or that records
    none, is refused rather than read as if it had been cut at this one.
    """
    if candidates is not None and candidates.is_file():
        made_at = pl.read_parquet_metadata(candidates).get("min_af")
        if made_at != repr(min_af):
            raise ValueError(f"{candidates.name} holds candidates cut at min_af {made_at or 'not recorded'}, not {min_af!r}: remove it or name another file")
        table = pl.read_parquet(candidates)
        logger.info("%d candidates read back from %s", table.height, candidates.name)
        return _one_a_stretch(table, spacing), {"variants": index.variants, "candidates_read_back": table.height}
    lines = scan_text_lines(pvar, "line")
    header = lines.filter(pl.col("line").str.starts_with("##")).select(pl.len()).collect().item()
    fields = (
        lines.slice(header + 1, None)
        .with_row_index("variant")
        .with_columns(pl.col("line").str.split("\t").alias("f"))
        .select(
            "variant",
            pl.col("f").list.get(0).alias("chrom"),
            pl.col("f").list.get(1).cast(pl.Int64).alias("pos"),
            pl.col("f").list.get(3).alias("ref"),
            pl.col("f").list.get(4).alias("alt"),
            pl.col("f").list.get(6, null_on_oob=True).alias("info"),
        )
    )
    counts: dict[str, int] = {"variants": index.variants}
    kept = fields.filter(pl.col("chrom").is_in(AUTOSOMES))
    kept = kept.filter(pl.col("ref").is_in(sorted(BASES)) & pl.col("alt").is_in(sorted(BASES)))
    kept = kept.filter(~pl.concat_str("ref", "alt").is_in([a + b for a, b in sorted(PALINDROMES)]))
    masked = pl.lit(False)
    for chrom, start, end in MASK:
        masked = masked | ((pl.col("chrom") == chrom) & pl.col("pos").is_between(start, end))
    kept = kept.filter(~masked)
    kept = kept.with_columns(pl.col("info").str.extract(r"(?:^|;)AF=([^;,]*)").cast(pl.Float64, strict=False).alias("af")).drop("info")
    kept = kept.filter(pl.col("af").is_between(min_af, 1.0 - min_af))
    table = kept.collect(engine="streaming")
    counts["common_autosomal_snvs"] = table.height

    standing = self_contained(index)
    table = table.filter(pl.Series(standing[table["variant"].to_numpy()]))
    counts["record_stands_alone"] = table.height
    table = table.filter(pl.len().over("chrom", "pos") == 1)
    counts["one_record_a_position"] = table.height
    if candidates is not None:
        table.write_parquet(candidates, metadata={"min_af": repr(min_af)})
    chosen = _one_a_stretch(table, spacing)
    counts["one_a_stretch"] = chosen.height
    return chosen, counts


def _one_a_stretch(table: pl.DataFrame, spacing: int) -> pl.DataFrame:
    """One site per `spacing` bases: the commonest of the stretch, then the first by position, so the choice
    does not move with the order the rows came in."""
    return (
        table.with_columns(
            minor=pl.min_horizontal("af", 1.0 - pl.col("af")),
            stretch=pl.col("pos") // spacing,
            order=pl.col("chrom").cast(pl.Int32),
        )
        .sort("order", "stretch", "minor", "pos", descending=[False, False, True, False])
        .unique(["chrom", "stretch"], keep="first", maintain_order=True)
        .sort("order", "pos")
        .drop("minor", "stretch", "order")
    )


def read_genotypes(index: PgenIndex, sites: pl.DataFrame, people: pl.DataFrame) -> pl.DataFrame:
    """The chosen people's copies of each site's `alt`: `chrom, pos, ref, alt` and an `Int8` column a person.

    `people` names them in the `.psam`'s own order with a `row` column; a genotype nobody read is null, as
    `build_counts_panel` takes it.
    """
    copies = read_alt_copies(index, sites["variant"].to_numpy(), samples=people["row"].to_numpy())
    frame = sites.select("chrom", "pos", "ref", "alt")
    columns = []
    for column, iid in enumerate(people["iid"].to_list()):
        series = pl.Series(iid, copies[:, column], dtype=pl.Int8)
        unread = np.flatnonzero(copies[:, column] == MISSING)
        columns.append(series.scatter(unread, None) if unread.size else series)
    return frame.with_columns(columns)


def usable_sites(genotypes: pl.DataFrame, ids: list[str]) -> np.ndarray:
    """A mask over the rows: sites `ids` read at `MIN_CALL_RATE` of their alleles, minor allele `MIN_PANEL_MAF`
    or commoner among them. Neither is checked on the `.pvar`'s own numbers, which are over everybody."""
    alternate = np.zeros(genotypes.height, dtype=np.int64)
    alleles = np.zeros(genotypes.height, dtype=np.int64)
    for start in range(0, len(ids), _PEOPLE_AT_ONCE):  # a block at a time: the whole matrix as floats would be gigabytes
        copies = genotypes.select(ids[start : start + _PEOPLE_AT_ONCE]).to_numpy()
        read = ~np.isnan(copies) if copies.dtype.kind == "f" else copies >= 0
        alternate += np.where(read, np.nan_to_num(copies), 0).sum(axis=1).astype(np.int64)
        alleles += 2 * read.sum(axis=1)
    frequency = np.where(alleles > 0, alternate / np.maximum(alleles, 1), np.nan)
    minor = np.minimum(frequency, 1.0 - frequency)
    return (alleles >= MIN_CALL_RATE * 2 * len(ids)) & (minor >= MIN_PANEL_MAF)


__all__ = [
    "EUROPEAN_CLASSES",
    "EUROPEAN_PANEL",
    "HGDP_ASSEMBLY",
    "MERGED",
    "WORLD_PANEL",
    "choose_sites",
    "hold_out",
    "read_genotypes",
    "read_people",
    "usable_sites",
]
