"""Counts panels of ancient sources and of the archaic genomes, from AADR's 1240K files (RM402).

`just_vcf.ancestry.aadr` builds the PCA panel `aadr_ho` from AADR's Human Origins files. This module builds
the two **counts** panels (docs/ANCESTRY_PANELS.md, layout version 0) that RM395's methods read, from the
1240K files of the same release, because Vindija is read at 1,061,414 of the 1240K sites and only 263,138 of
the Human Origins ones:

- **the ancient-source panel** (`ANCIENT_PANEL`), one group per source of `SOURCE_DEFINITIONS`, for
  `ancient_mixture`;
- **the archaic panel** (`ARCHAIC_PANEL`), the Vindija and Altai Neanderthal genomes, the chimpanzee
  reference and a Yoruba baseline, for `f4_ratio`.

Both are ported from just-dna-lite's builders at 2eb7ab90 (`ancestry/ancient_panel.py`,
`ancestry/neanderthal.py`; D22, docs/PROVENANCE.md). What changed on the way in:

- **lite reads Poseidon packages of AADR v62.0, this reads AADR v66.p1's own EIGENSTRAT files.** So the
  people come from the `.anno` and `.ind` rather than a `.janno` and `.fam`, and the genotypes through
  `just_vcf.ancestry.eigenstrat` rather than a PLINK `.bed`.
- **The group labels are v66.p1's, which split v62's.** lite matched whole Poseidon group names ending in a
  data-type tag (`Germany_EN_LBK.AG`); v66.p1 writes the tag on the Genetic ID instead and names the groups
  more finely (`Germany_DerenburgMeerenstieg2_N_LBK`), so each source's pattern here matches the release's
  own labels. Every pattern is written out below with what it is meant to catch.
- **A QC-flagged label is left out by `aadr.group_label_flag`**, the rule the Human Origins panel already
  uses, in place of lite's "a pattern ends at the data-type tag, so an `_o` group cannot match".
- **Nothing is lifted.** lite carries the markers to GRCh38 with pyliftover; the panels here state GRCh37,
  the assembly the 1240K `.snp` is on, and are lifted only by `just_vcf.liftover` if a caller wants GRCh38.

**Pseudo-haploid people** are marked as lite marks them, from the genotypes: an ancient individual with no
heterozygous site at all carries one read a site written as a homozygote, so `build_counts_panel` counts one
allele a site for them (`observed_ploidy`).

**The ancient panel keeps transversions only**, as lite does: ancient-DNA damage imitates C>T and G>A.
The archaic panel keeps every site, as lite's does, and only the sites where Altai and the chimpanzee differ
(a site where they agree adds nothing to either sum of the ratio).
"""

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.ancestry.aadr import AADR_ASSEMBLY, PASSING_ASSESSMENTS, aadr_sites, group_label_flag
from just_vcf.ancestry.eigenstrat import MISSING, read_anno, read_ind, read_snp
from just_vcf.ancestry.eigenstrat import read_genotypes as read_eigenstrat
from just_vcf.ancestry.panels import AncestryPanel, FittedNumbers, PanelSource, build_counts_panel
from just_vcf.reference import ReferenceStore

logger = logging.getLogger(__name__)

ANCIENT_PANEL = "aadr_ancient_sources"
ARCHAIC_PANEL = "aadr_archaic"

TRANSITIONS: frozenset[frozenset[str]] = frozenset({frozenset("AG"), frozenset("CT")})
"""Purine to purine and pyrimidine to pyrimidine: the changes ancient-DNA damage imitates."""

MIN_SNPS = 100_000
"""Autosomal 1240K sites an individual must be read at to be a source person (lite's `SourceRules.min_snps`)."""
MIN_ALLELES = 20
"""Alleles every source needs at a site for the ancient panel to keep it (`ancient.DEFAULT_MIN_ALLELES`)."""
MIN_BASELINE_ALLELES = 50
"""Alleles the baseline needs at a site for the archaic panel to keep it (lite's `MIN_AFRICAN_ALLELES`)."""

DISTANCE_LIMIT = 0.095
"""The ancient mixture's fit limit for the panel this module builds, as its `fitted` numbers state it: just above
the largest distance among AADR v66.p1's 268 present-day diploid Europeans on these three sources (0.0902, an
`Italian_North`; mean 0.0171, median 0.0156, 99th percentile 0.0560, measured 2026-12-29). That is lite's rule for
its own 0.06 on its v62.0 panel, measured again here because the sources hold other people."""

MIN_SITES_MIXTURE = 50_000
MIN_SITES_RATIO = 90_000
"""just-dna-lite's floors, chosen and not measured; this panel's 212,648 and 185,950 sites leave room for both."""

PRESENT = 1950
"""`Date mean in BP` counts years before 1950 CE, so a year CE is `PRESENT - BP`."""


@dataclass(frozen=True)
class SourceDefinition:
    """One source: a pattern its group label matches whole, and the years its people lived between (BCE negative)."""

    pattern: str
    earliest: int
    latest: int
    about: str


SOURCE_DEFINITIONS: dict[str, SourceDefinition] = {
    "whg": SourceDefinition(
        # Mesolithic western and central Europe and the Iron Gates. lite names the countries; v66.p1 writes a
        # site between the country and the period, so the pattern allows one.
        pattern=r"(Luxembourg|Germany|France|Spain|Belgium|Netherlands|England|Italy|Denmark|Serbia|Romania|Croatia|Switzerland|Poland|Czechia|Austria|Hungary)(_[A-Za-z0-9]+)*_(Early|Late)?Mesolithic(_[A-Za-z0-9]+)*",
        earliest=-10000,
        latest=-4000,
        about="Mesolithic hunter-gatherers of western and central Europe",
    ),
    "farmer": SourceDefinition(
        # North-west Anatolia's Neolithic and the first farmers of central Europe and the Balkans: LBK,
        # Starčevo, Körös. lite lists the v62 labels; these are the families v66.p1 splits them into.
        pattern=r"(Turkey_Marmara_Barcin_N|Turkey_Marmara_Mentese_N|Turkey_N(_[A-Za-z0-9]+)*|(Austria|Germany|Slovakia|Czechia|Hungary|Serbia|Croatia|Poland|Romania)(_[A-Za-z0-9]+)*_(EN|MN|N)_?(LBK|Starcevo|Koros|LBKT)(_[A-Za-z0-9]+)*)",
        earliest=-7000,
        latest=-4800,
        about="the first farmers of Anatolia, central Europe and the Balkans",
    ),
    "steppe": SourceDefinition(
        # Yamnaya of the Pontic-Caspian steppe, Afanasievo, Poltavka, as lite names them.
        pattern=r"((Russia|Ukraine|Kazakhstan|Bulgaria|Romania|Hungary|Moldova)(_[A-Za-z0-9]+)*_(EBA_)?Yamnaya(_[A-Za-z0-9]+)*|Russia(_[A-Za-z0-9]+)*_Afanasievo(_[A-Za-z0-9]+)*|Russia(_[A-Za-z0-9]+)*_Poltavka(_[A-Za-z0-9]+)*)",
        earliest=-3500,
        latest=-2000,
        about="the Yamnaya of the Pontic-Caspian steppe, with Afanasievo and Poltavka",
    ),
}
"""Who belongs to each ancient source, lite's three (`ancient_panel.SOURCE_DEFINITIONS`) on v66.p1's labels."""

ARCHAIC_GENOMES: dict[str, str] = {
    "vindija": "Vindija.DG",
    "altai": "AltaiNeanderthal_snpAD.DG",
    "chimp": "Chimp.REF",
}
"""The archaic panel's single genomes, by Genetic ID. lite used `Vindija_snpAD.DG` of v62.0, which v66.p1 does
not hold; `Vindija.DG` is the same Vindija 33.19 genome, called another way."""

BASELINE_GROUPS: tuple[str, ...] = ("Yoruba", "YRI")
"""The archaic panel's African baseline: every person of these two group labels, 24 and 102 in v66.p1. The
`-o`, `-oRelative` and `-Discovery` labels are not these, and `group_label_flag` leaves them out anyway."""
BASELINE = "africa"
HELD_OUT_BASELINE = 6
"""Baseline people kept out of the archaic panel's counts, for checks: every person in the panel is pulled
towards their own group, so a share of an f4 ratio measured on one of them would not be the share of a
stranger. Taken evenly from the baseline's ids in sorted order, so the same people are held out every time."""


@dataclass(frozen=True)
class AadrCountsBuild:
    """A panel and what went into it."""

    panel: AncestryPanel
    people: pl.DataFrame
    """Who was counted: `genetic_id`, `group`, `label`, `pseudo_haploid`, and `date_bp` where there is one."""
    counts: dict[str, int]
    """How many people and sites each rule left."""
    held_out: pl.DataFrame
    """People of the release this build deliberately left out, for checks (empty where none were asked for)."""


def transversion(ref: pl.Expr, alt: pl.Expr) -> pl.Expr:
    """True where the two bases are not a transition, so not a change ancient-DNA damage imitates."""
    pair = pl.concat_str(ref, alt)
    return ~pair.is_in(sorted("".join(sorted(both)) for both in TRANSITIONS) + sorted("".join(sorted(both, reverse=True)) for both in TRANSITIONS))


def observed_ploidy(copies: np.ndarray) -> np.ndarray:
    """1 for a person with no heterozygous site (pseudo-haploid), else 2, over sites-by-people copies.

    lite's rule, read from the genotypes rather than from what the release says the data type is: a diploid
    genome is heterozygous at thousands of the panel's sites, and a pseudo-haploid one at none.
    """
    return np.where((copies == 1).any(axis=0), 2, 1).astype(np.int8)


def read_people(ind: Path, anno: Path) -> pl.DataFrame:
    """The release's individuals: the `.ind`'s rows with the `.anno`'s date, assessment and site count.

    An `.anno` that lists a Genetic ID twice is refused, as `build_aadr_panel` refuses it: joined to the
    `.ind` such a row would read that person's genotypes twice.
    """
    individuals = read_ind(ind).with_row_index("row")
    annotations = read_anno(anno).select("genetic_id", "individual_id", "date_bp", "assessment")
    table = pl.read_csv(anno, separator="\t", infer_schema=False, quote_char=None, encoding="utf8-lossy")
    wanted = "SNPs hit on autosomal targets (Computed using easystats on 1240k snpset)"
    found = [name for name, head in zip(table.columns, (h.strip().strip('"') for h in table.columns), strict=True) if head.startswith(wanted)]
    if len(found) != 1:
        raise ValueError(f"{anno.name}: {len(found)} columns headed {wanted!r}; need exactly one")
    annotations = annotations.with_columns(table[found[0]].cast(pl.Float64, strict=False).alias("snps"))
    repeated = int(annotations["genetic_id"].is_duplicated().sum())
    if repeated:
        raise ValueError(f"{anno.name}: {repeated} rows repeat a Genetic ID; each must be listed once")
    return individuals.join(annotations, on="genetic_id", how="left")


def choose_sources(people: pl.DataFrame, definitions: dict[str, SourceDefinition] | None = None, *, min_snps: int = MIN_SNPS) -> tuple[pl.DataFrame, dict[str, int]]:
    """The people of each source, one record a person: lite's `choose_sources` on v66.p1's labels.

    Each rule in order, the counts saying what it left: listed in the `.anno`, an assessment that passes, at
    least `min_snps` autosomal 1240K sites, a group label with no QC qualifier, the source's pattern over the
    whole label, the source's years; then, where AADR holds one person under two Genetic IDs, the record
    reading most sites.
    """
    rules = SOURCE_DEFINITIONS if definitions is None else definitions
    counts = {"individuals": people.height}
    eligible = people.filter(pl.col("date_bp").is_not_null())
    counts["listed in the .anno"] = eligible.height
    eligible = eligible.filter(pl.col("assessment").is_in(sorted(PASSING_ASSESSMENTS)))
    counts["assessment passes"] = eligible.height
    eligible = eligible.filter(pl.col("snps") >= min_snps)
    counts[f"read at {min_snps} sites or more"] = eligible.height
    flags = [group_label_flag(group) for group in eligible["group"].to_list()]
    eligible = eligible.filter(pl.Series([flag is None for flag in flags]))
    counts["group label not flagged"] = eligible.height

    parts = []
    for name, rule in rules.items():
        matching = eligible.filter(
            pl.col("group").str.contains(f"^(?:{rule.pattern})$")
            & (PRESENT - pl.col("date_bp")).is_between(rule.earliest, rule.latest)
        )
        counts[f"{name}: people matching"] = matching.height
        parts.append(matching.sort("snps", descending=True).unique("individual_id", keep="first", maintain_order=True).with_columns(group_name=pl.lit(name)))
    chosen = pl.concat(parts).sort("group_name", "row")
    counts["source people, once each"] = chosen.height
    twice = chosen.filter(pl.col("individual_id").is_duplicated())["individual_id"].n_unique()
    if twice:
        raise ValueError(f"{twice} people fall in two sources; the patterns must not overlap")
    return chosen, counts


def _counts_frame(copies: np.ndarray, ids: list[str], sites: pl.DataFrame, ploidy: np.ndarray) -> pl.DataFrame:
    """Copies of each site's `alt` as `build_counts_panel` takes them: null where nobody read the genotype."""
    frame = sites.select("chrom", "pos", "ref", "alt")
    columns = []
    for column, name in enumerate(ids):
        values = copies[:, column]
        if ploidy[column] == 1 and bool((values == 1).any()):
            raise ValueError(f"{name} is pseudo-haploid and has a heterozygous genotype")
        series = pl.Series(name, values, dtype=pl.Int8)
        unread = np.flatnonzero(values == MISSING)
        columns.append(series.scatter(unread, None) if unread.size else series)
    return frame.with_columns(columns)


def alt_copies(geno: Path, n_ind: int, n_snp: int, rows: np.ndarray, sites: pl.DataFrame) -> np.ndarray:
    """Copies of each kept site's `alt` for the chosen individuals: the `.geno` counts `allele1`, and
    `aadr_sites` says at which sites that is the reference base."""
    counted = read_eigenstrat(geno, n_ind, n_snp, rows)[sites["row"].to_numpy()]
    swapped = sites["swapped"].to_numpy()[:, None]
    return np.where(counted == MISSING, MISSING, np.where(swapped, counted, 2 - counted)).astype(np.int8)


def _store_and_sites(prefix: Path, reference: ReferenceStore | Path | None) -> tuple[ReferenceStore, pl.DataFrame, pl.DataFrame, pl.DataFrame, dict[str, int]]:
    store = reference if isinstance(reference, ReferenceStore) else ReferenceStore.open(reference)
    digest = store.collection_for(AADR_ASSEMBLY)
    snp = read_snp(Path(f"{prefix}.snp")).with_row_index("row")
    sites, dropped = aadr_sites(snp, store, digest)
    return store, snp, sites, read_ind(Path(f"{prefix}.ind")), dropped


def build_ancient_panel(
    prefix: Path,
    anno: Path,
    panel_dir: Path,
    *,
    source: PanelSource,
    version: str,
    reference: ReferenceStore | Path | None = None,
    panel: str = ANCIENT_PANEL,
    min_alleles: int = MIN_ALLELES,
    definitions: dict[str, SourceDefinition] | None = None,
) -> AadrCountsBuild:
    """Build the ancient-source counts panel from AADR's 1240K files at `prefix` and write it under `panel_dir`."""
    store, snp, sites, ind, dropped = _store_and_sites(prefix, reference)
    people = read_people(Path(f"{prefix}.ind"), anno)
    chosen, counts = choose_sources(people, definitions)
    counts |= {f"sites dropped: {reason}": number for reason, number in dropped.items() if number}

    sites = sites.filter(transversion(pl.col("ref"), pl.col("alt")))
    counts["sites, transversions"] = sites.height
    copies = alt_copies(Path(f"{prefix}.geno"), ind.height, snp.height, chosen["row"].to_numpy(), sites)
    ploidy = observed_ploidy(copies)
    chosen = chosen.with_columns(pseudo_haploid=pl.Series(ploidy == 1))
    counts["pseudo-haploid people"] = int((ploidy == 1).sum())

    names = sorted(SOURCE_DEFINITIONS if definitions is None else definitions)
    groups = pl.DataFrame(
        {"population": names, "source_label": names, "ancestry": [None] * len(names)},
        schema={"population": pl.String, "source_label": pl.String, "ancestry": pl.String},
    )
    members = chosen.select(pl.col("genetic_id").alias("iid"), pl.col("group_name").alias("population"), "pseudo_haploid")
    genotypes = _counts_frame(copies, chosen["genetic_id"].to_list(), sites, ploidy)
    fitted = [
        FittedNumbers(
            method="ancient_mixture",
            parameters={"distance_limit": DISTANCE_LIMIT, "min_sites": MIN_SITES_MIXTURE, "min_alleles": min_alleles},
            basis=(
                f"distance_limit just above the largest distance among 268 present-day diploid Europeans of this release on these "
                f"sources (0.0902); min_sites and min_alleles chosen, as just-dna-lite chose them"
            ),
        )
    ]
    built = build_counts_panel(
        genotypes,
        members,
        groups,
        fitted=fitted,
        panel=panel,
        version=version,
        assembly=AADR_ASSEMBLY,
        panel_dir=panel_dir,
        sources=[source],
        parameters={"release": anno.name, "sites": "1240K transversions", "min_alleles": min_alleles, "source_rules": {name: rule.pattern for name, rule in (definitions or SOURCE_DEFINITIONS).items()}},
        reference=store,
    )
    enough = np.ones(built.table.height, dtype=bool)
    for name in names:
        enough &= built.table[f"an_{name}"].to_numpy() >= min_alleles
    counts["sites every source reads"] = int(enough.sum())
    built = build_counts_panel(
        genotypes.filter(pl.Series(enough)),
        members,
        groups,
        fitted=fitted,
        panel=panel,
        version=version,
        assembly=AADR_ASSEMBLY,
        panel_dir=panel_dir,
        sources=[source],
        parameters={"release": anno.name, "sites": "1240K transversions", "min_alleles": min_alleles, "source_rules": {name: rule.pattern for name, rule in (definitions or SOURCE_DEFINITIONS).items()}},
        reference=store,
    )
    return AadrCountsBuild(panel=built, people=chosen, counts=counts, held_out=people.clear())


def build_archaic_panel(
    prefix: Path,
    anno: Path,
    panel_dir: Path,
    *,
    source: PanelSource,
    version: str,
    reference: ReferenceStore | Path | None = None,
    panel: str = ARCHAIC_PANEL,
    min_baseline_alleles: int = MIN_BASELINE_ALLELES,
    held_out_baseline: int = HELD_OUT_BASELINE,
) -> AadrCountsBuild:
    """Build the archaic counts panel (the three genomes and the Yoruba baseline) and write it under `panel_dir`.

    `held_out_baseline` of the baseline's people are left out of the counts and given back in `held_out`."""
    store, snp, sites, ind, dropped = _store_and_sites(prefix, reference)
    people = read_people(Path(f"{prefix}.ind"), anno)
    flags = [group_label_flag(group) for group in people["group"].to_list()]
    unflagged = people.filter(pl.Series([flag is None for flag in flags]))
    baseline = unflagged.filter(pl.col("group").is_in(list(BASELINE_GROUPS))).sort("genetic_id")
    held_out = baseline.gather(np.linspace(0, baseline.height - 1, held_out_baseline).round().astype(int)) if held_out_baseline else baseline.clear()
    baseline = baseline.filter(~pl.col("genetic_id").is_in(held_out["genetic_id"].to_list())).sort("row")
    counts = {
        "baseline people": baseline.height,
        "baseline people held out": held_out.height,
        **{f"sites dropped: {reason}": number for reason, number in dropped.items() if number},
    }
    singles = []
    for name, genetic_id in ARCHAIC_GENOMES.items():
        found = people.filter(pl.col("genetic_id") == genetic_id)
        if found.height != 1:
            raise ValueError(f"{found.height} individuals named {genetic_id}; the release must hold exactly one")
        singles.append(found.with_columns(group_name=pl.lit(name)))
    chosen = pl.concat([*singles, baseline.with_columns(group_name=pl.lit(BASELINE))]).sort("group_name", "row")

    copies = alt_copies(Path(f"{prefix}.geno"), ind.height, snp.height, chosen["row"].to_numpy(), sites)
    ploidy = observed_ploidy(copies)
    chosen = chosen.with_columns(pseudo_haploid=pl.Series(ploidy == 1))
    counts["pseudo-haploid people"] = int((ploidy == 1).sum())

    names = [*sorted(ARCHAIC_GENOMES), BASELINE]
    groups = pl.DataFrame(
        {"population": sorted(names), "source_label": sorted(names), "ancestry": [None] * len(names)},
        schema={"population": pl.String, "source_label": pl.String, "ancestry": pl.String},
    )
    members = chosen.select(pl.col("genetic_id").alias("iid"), pl.col("group_name").alias("population"), "pseudo_haploid")
    genotypes = _counts_frame(copies, chosen["genetic_id"].to_list(), sites, ploidy)
    parameters = {"release": anno.name, "sites": "1240K", "min_baseline_alleles": min_baseline_alleles, "genomes": dict(ARCHAIC_GENOMES), "baseline_groups": list(BASELINE_GROUPS)}
    fitted = [
        FittedNumbers(
            method="f4_ratio",
            parameters={"min_sites": MIN_SITES_RATIO, "min_baseline_alleles": min_baseline_alleles},
            basis="chosen, as just-dna-lite chose them; this panel keeps enough sites for the floor to bite only on a thinly read genome",
        )
    ]
    draft = build_counts_panel(
        genotypes, members, groups, fitted=fitted, panel=panel, version=version, assembly=AADR_ASSEMBLY, panel_dir=panel_dir, sources=[source], parameters=parameters, reference=store
    )
    read = np.ones(draft.table.height, dtype=bool)
    for name in sorted(ARCHAIC_GENOMES):
        read &= draft.table[f"an_{name}"].to_numpy() > 0
    # Where Altai and the chimpanzee agree a site adds nothing to either sum of the ratio, and would only be counted.
    altai = draft.table["ac_altai"].to_numpy() * draft.table["an_chimp"].to_numpy()
    chimp = draft.table["ac_chimp"].to_numpy() * draft.table["an_altai"].to_numpy()
    keep = read & (altai != chimp) & (draft.table[f"an_{BASELINE}"].to_numpy() >= min_baseline_alleles)
    counts["sites the three genomes read"] = int(read.sum())
    counts["sites Altai and chimp differ at, baseline read"] = int(keep.sum())
    built = build_counts_panel(
        genotypes.filter(pl.Series(keep)), members, groups, fitted=fitted, panel=panel, version=version, assembly=AADR_ASSEMBLY, panel_dir=panel_dir, sources=[source], parameters=parameters, reference=store
    )
    return AadrCountsBuild(panel=built, people=chosen, counts=counts, held_out=held_out)


__all__ = [
    "ANCIENT_PANEL",
    "ARCHAIC_PANEL",
    "ARCHAIC_GENOMES",
    "BASELINE_GROUPS",
    "DISTANCE_LIMIT",
    "SOURCE_DEFINITIONS",
    "AadrCountsBuild",
    "SourceDefinition",
    "alt_copies",
    "build_ancient_panel",
    "build_archaic_panel",
    "choose_sources",
    "observed_ploidy",
    "read_people",
    "transversion",
]
