"""The panel files the ancestry estimators read: one layout, its writer, its loader and a counts builder (RM393).

**Layout version 1**, agreed with just-dna-compiler. docs/ANCESTRY_PANELS.md, "A panel's files, layout version 1", is its
description; the contract is those files, never another package's. A panel is up to three files in one directory, named by `panel_files`:

- `ancestry_panel_<panel>_<assembly>.json`: the metadata (`PanelMetadata`), which hashes everything else;
- `ancestry_panel_<panel>_<assembly>_sites.parquet`: one row per site, with each group's allele counts (`ac_<group>`,
  `an_<group>`) or, where the source publishes no counts, its frequency (`af_<group>`), or PCA loadings (`mean`, `std`,
  `load_<axis>`), or group columns and loadings together;
- `ancestry_panel_<panel>_<assembly>_people.parquet`: the reference people's eigenvectors, a file of its own because a
  panel may have to travel without it.

Positions are 1-based. The counted allele is always `alt`, and `ref` is the assembly's reference allele.

`load_panel` refuses a panel whose files do not hold together (`PanelRefused`, whose `reason` is one of
`PANEL_REFUSALS`). An estimator that needs a sample size asks `AncestryPanel.carries_counts()`: a panel of bare
frequencies answers no and why, and no n is ever assumed for it.

The panels of just-prs's layout (`ancestry.pca`) and Privé's reference (`ancestry.prive`) are read as before, by their
own functions; nothing here reads or changes them.
"""

import hashlib
import json
import logging
import os
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Annotated

import numpy as np
import polars as pl
from pydantic import BaseModel, ConfigDict, Field, JsonValue, StringConstraints, ValidationError, field_validator, model_validator

from just_vcf.ancestry.consensus import CANONICAL_SUPERPOPS, continental_of
from just_vcf.ancestry.fitted import FittedNumbers, fitted_setting, settings_together
from just_vcf.ancestry.pca import PcaPanel
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.reference import ReferenceStore
from just_vcf.schema import CONTIG_RANK, canonical_chrom_expr
from just_vcf.site_genotypes import AUTOSOMES, panel_sites

logger = logging.getLogger(__name__)

PANEL_LAYOUT_VERSION = 1
"""The layout this module writes and the only one it reads. A key, a column or a rule added to it is a new version. 0 was
the draft before just-dna-compiler agreed to it; no release wrote one, and a file of it is refused."""

UNIT_LENGTH_TOLERANCE = 1e-6
"""How far from 1 an axis's sum of squares may be, over the sites or over the people, in a panel with reference people.
Chosen, not measured: the two real panels it was tried on hold it within 4e-15 on all 40 axes, and just-dna-compiler's
compile holds a module to the same number."""

COUNTS_METHOD = "allele_counts"
COUNTS_METHOD_VERSION = "1"
"""The rule `build_counts_panel` counts by. It changes when the same genotypes would give other numbers."""

SITE_KEY = ("chrom", "pos", "ref", "alt")

PANEL_REFUSALS: frozenset[str] = frozenset(
    {
        "file_missing",
        "not_readable",
        "layout_version_unknown",
        "metadata_hash_mismatch",
        "metadata_invalid",
        "assembly_unknown",
        "name_mismatch",
        "columns_mismatch",
        "dtype_mismatch",
        "row_count_mismatch",
        "table_hash_mismatch",
        "null_value",
        "not_an_autosome",
        "position_outside_assembly",
        "allele_not_a_base",
        "duplicate_site",
        "unsorted",
        "count_half_unknown",
        "count_negative",
        "count_over_number",
        "number_over_people",
        "frequency_out_of_range",
        "loading_not_finite",
        "scale_not_positive",
        "not_unit_length",
        "duplicate_person",
        "group_unknown",
        "ref_not_reference",
        "genotype_unreadable",
    }
)
"""Why a panel is refused (`PanelRefused.reason`). An open vocabulary: a later layout may add to it."""

PANEL_ANSWER_REASONS: frozenset[str] = frozenset({"frequencies_only", "no_group_data", "no_people", "people_file_absent"})
"""Why a panel does not carry what an estimator asked for (`PanelAnswer.reason`)."""

Token = Annotated[str, StringConstraints(pattern=r"^[a-z0-9_]+$")]
Text = Annotated[str, StringConstraints(min_length=1)]
Sha256 = Annotated[str, StringConstraints(pattern=r"^[0-9a-f]{64}$")]


class PanelRefused(ValueError):
    """A panel that cannot be used, with its `reason` (`PANEL_REFUSALS`) and what was found."""

    def __init__(self, reason: str, detail: str) -> None:
        super().__init__(f"{reason}: {detail}")
        self.reason = reason
        self.detail = detail


class GroupData(str, Enum):
    """What the site table holds for each group. Bound to the table's columns."""

    COUNTS = "counts"
    """`ac_<group>` and `an_<group>`: copies of `alt`, and alleles read."""
    FREQUENCIES = "frequencies"
    """`af_<group>` alone: the source publishes no counts, so no sample size is known."""


class _Model(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)


class PanelGroup(_Model):
    """One reference group. The first four fields are just-dna-compiler's `ancestry_groups.csv` columns."""

    population_index: int = Field(ge=1)
    """1 to N with no gap: the group's place among the others."""
    population: Token
    """The token its columns are named by."""
    source_label: Text
    """The source's own spelling, verbatim."""
    ancestry: str | None
    """The broad group it folds onto, one of `CANONICAL_SUPERPOPS`; None where it folds onto none, which is an answer
    and is never replaced by a guess from the name."""
    n_people: int | None = Field(default=None, ge=1)
    """How many reference people it holds, None where the source does not say."""
    source_group: Text | None = None
    """The source's own broader label for it, verbatim (`MID`, `CSA`), which `ancestry` may have no name for. Stated for
    every group of a panel or for none: a vote over a half-filled label has no meaning."""

    @field_validator("ancestry")
    @classmethod
    def _known_ancestry(cls, value: str | None) -> str | None:
        if value is not None and value not in CANONICAL_SUPERPOPS:
            raise ValueError(f"ancestry is {value!r}, not one of {', '.join(CANONICAL_SUPERPOPS)} or null")
        return value


class PanelAxis(_Model):
    """One PCA axis: the `load_<axis_index>` column of the sites and `v_<axis_index>` of the people."""

    axis_index: int = Field(ge=1)
    singular_value: float | None = Field(gt=0)
    correction: float | None = Field(gt=0)
    """The published shrinkage correction of a projection on this axis, None where there is none."""


class PanelSource(_Model):
    """One source the panel was made from, and the terms it came under."""

    name: Text
    version: Text | None
    url: Text | None
    sha256: Sha256 | None
    licence: Text | None
    """The licence as the source states it; None where it is not known or was not looked up."""
    licence_reviewed: bool
    """Whether someone read the source's terms for this use. A panel holding a source without a review is not to be
    published."""


class PanelTable(_Model):
    """A parquet file of the panel, by the content the layout's hash covers (`table_sha256`)."""

    rows: int = Field(ge=1)
    sha256: Sha256


class PanelMetadata(_Model):
    """The panel's JSON file. Unknown keys are refused."""

    layout_version: int
    panel: Token
    version: Text
    """The panel's own version, as its maker counts them."""
    assembly: str
    """A label of `assembly.ASSEMBLY_LENGTHS`."""
    ref_collection: str | None
    """The refget sequence collection every `ref` was checked against; None where none was checked."""
    method: Text
    """How the panel was made."""
    method_version: Text
    parameters: dict[str, JsonValue]
    """The settings it was made with."""
    group_data: GroupData | None
    """None for a panel of loadings alone."""
    groups: tuple[PanelGroup, ...]
    axes: tuple[PanelAxis, ...]
    fitted: tuple[FittedNumbers, ...]
    sources: tuple[PanelSource, ...] = Field(min_length=1)
    sites: PanelTable
    people: PanelTable | None
    """The reference people's file, None where the panel has none. Named here and absent from the directory is allowed:
    the panel loads without it and says so (`AncestryPanel.carries_people`)."""
    content_sha256: Sha256
    """The hash of this file without this key (`metadata_sha256`), so of the whole panel, through its tables' hashes."""

    @model_validator(mode="after")
    def _consistent(self) -> "PanelMetadata":
        if [g.population_index for g in self.groups] != list(range(1, len(self.groups) + 1)):
            raise ValueError("population_index does not run from 1 without a gap, in order")
        if [a.axis_index for a in self.axes] != list(range(1, len(self.axes) + 1)):
            raise ValueError("axis_index does not run from 1 without a gap, in order")
        for name, values in (
            ("population", [g.population for g in self.groups]),
            ("source_label", [g.source_label for g in self.groups]),
            ("fitted method", [f.method for f in self.fitted]),
        ):
            if len(set(values)) != len(values):
                raise ValueError(f"two entries share one {name}")
        stated = sum(g.source_group is not None for g in self.groups)
        if stated not in (0, len(self.groups)):
            raise ValueError(f"source_group is stated for {stated} of {len(self.groups)} groups: it is for every group or for none")
        if self.group_data is None and not self.axes:
            raise ValueError("a panel with neither group data nor axes holds nothing")
        if self.group_data is not None and not self.groups:
            raise ValueError("group data without groups")
        if self.people is not None and (not self.axes or not self.groups or any(a.singular_value is None for a in self.axes)):
            raise ValueError("reference people need groups, and axes that each state a singular value")
        return self


@dataclass(frozen=True)
class PanelAnswer:
    """Whether a panel carries what a method needs, and why not. True as a bool only where it does."""

    answer: bool
    reason: str | None = None
    """One of `PANEL_ANSWER_REASONS`, None where the answer is yes."""
    detail: str = ""

    def __bool__(self) -> bool:
        return self.answer


@dataclass(frozen=True)
class GroupCounts:
    """Copies of `alt` (`ac`) and alleles read (`an`) per site and group, `Int64`, sites by groups, both in the panel's
    order. An `an` of 0 is a group nothing is known of at the site."""

    ac: np.ndarray
    an: np.ndarray


class AncestryPanel(BaseModel):
    """A panel read and checked by `load_panel`."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    metadata: PanelMetadata
    table: pl.DataFrame
    """The site table as the file holds it, in genome order."""
    people: pl.DataFrame | None
    """`iid, population, v_1..`: a person's position on an axis is `v_<axis>` times the axis's singular value."""

    @property
    def groups(self) -> tuple[str, ...]:
        """The groups' tokens, in the order of every per-group array."""
        return tuple(group.population for group in self.metadata.groups)

    @property
    def sites(self) -> pl.DataFrame:
        """The sites as `ancestry.sites.site_dosages` takes them."""
        return panel_sites(self.table.select("chrom", "pos", pl.col("ref").alias("ref_allele"), pl.col("alt").alias("effect_allele")))

    def carries_counts(self) -> PanelAnswer:
        """Whether the groups' sample sizes are known. A method that shrinks a small group or takes sampling noise off
        reads them, and refuses a panel that answers no with the reason given here."""
        if self.metadata.group_data is GroupData.COUNTS:
            return PanelAnswer(True)
        if self.metadata.group_data is GroupData.FREQUENCIES:
            return PanelAnswer(False, "frequencies_only", f"panel {self.metadata.panel} holds frequencies without the number of alleles behind them")
        return PanelAnswer(False, "no_group_data", f"panel {self.metadata.panel} holds loadings and nothing per group")

    def carries_people(self) -> PanelAnswer:
        """Whether the reference people's eigenvectors are here: never made, or left behind, are two answers."""
        if self.people is not None:
            return PanelAnswer(True)
        if self.metadata.people is None:
            return PanelAnswer(False, "no_people", f"panel {self.metadata.panel} has no reference people")
        return PanelAnswer(False, "people_file_absent", f"panel {self.metadata.panel} has reference people, but their file is not beside it")

    def counts(self) -> GroupCounts:
        """The allele counts. Raises `ValueError` where `carries_counts` answers no."""
        carried = self.carries_counts()
        if not carried:
            raise ValueError(f"{carried.reason}: {carried.detail}")
        return GroupCounts(*(self.table.select(pl.col(f"{kind}_{g}").fill_null(0).cast(pl.Int64) for g in self.groups).to_numpy() for kind in ("ac", "an")))

    def frequencies(self) -> np.ndarray:
        """The frequency of `alt` per site and group, sites by groups, NaN where unknown: the source's own, or
        `ac / an`. Raises `ValueError` for a panel with nothing per group."""
        if self.metadata.group_data is None:
            raise ValueError(f"no_group_data: {self.carries_counts().detail}")
        if self.metadata.group_data is GroupData.FREQUENCIES:
            return self.table.select(pl.col(f"af_{g}").fill_null(float("nan")) for g in self.groups).to_numpy()
        counts = self.counts()
        return np.divide(counts.ac, counts.an, out=np.full(counts.ac.shape, np.nan), where=counts.an > 0)

    def fitted_for(self, method: str) -> FittedNumbers | None:
        """The numbers fitted for `method` on this panel, None where there are none."""
        return next((fitted for fitted in self.metadata.fitted if fitted.method == method), None)


def broad_groups(panel: "AncestryPanel | PcaPanel") -> dict[str, str | None]:
    """Each group of a panel and the broad group it folds onto (`CANONICAL_SUPERPOPS`), None where it folds onto none.

    A panel of this layout carries the map, and an empty entry stays None. A panel made before it (`PcaPanel`) carries
    none, so its broad labels go through `consensus.continental_of`'s rule on the name.
    """
    if isinstance(panel, AncestryPanel):
        return {group.population: group.ancestry for group in panel.metadata.groups}
    return {str(label): continental_of(str(label)) for label in sorted({str(x) for x in panel.superpops.tolist()})}


def population_token(source_label: str) -> str:
    """The plain token of a source's group name: lower case, every run of other characters one `_` (`Africa (West)` is
    `africa_west`). Two labels can give one token; the panel then refuses them and the caller names them apart."""
    token = "".join(c if c.isascii() and c.isalnum() else " " for c in source_label.lower())
    token = "_".join(token.split())
    if not token:
        raise ValueError(f"{source_label!r} has no letter or digit to make a token of")
    return token


def panel_files(panel_dir: Path, panel: str, assembly: str) -> dict[str, Path]:
    """The files of panel `panel` on `assembly` under `panel_dir`: `metadata`, `sites`, `people`."""
    stem = f"ancestry_panel_{panel}_{assembly}"
    return {
        "metadata": panel_dir / f"{stem}.json",
        "sites": panel_dir / f"{stem}_sites.parquet",
        "people": panel_dir / f"{stem}_people.parquet",
    }


# --- the hashes ------------------------------------------------------------------------------------------------------

_TYPE_NAMES: dict[pl.DataType, tuple[str, str]] = {pl.Int32(): ("int32", "<i4"), pl.Int64(): ("int64", "<i8"), pl.Float64(): ("float64", "<f8")}


def table_sha256(table: pl.DataFrame) -> str:
    """The hash of a table's content, whatever wrote its parquet file (docs/ANCESTRY_PANELS.md has the bytes).

    Two versions of a parquet writer give different bytes for one table, so the file's own hash would name the writer.
    """
    digest = hashlib.sha256()
    for series in table.iter_columns():
        present = series.is_not_null().to_numpy().astype("u1").tobytes()
        if series.dtype == pl.String:
            text = series.fill_null("")
            digest.update(f"{series.name}\tstring\t{series.len()}\n".encode())
            digest.update(present)
            digest.update(text.str.len_bytes().to_numpy().astype("<u4").tobytes())
            digest.update("".join(text.to_list()).encode())
        else:
            name, layout = _TYPE_NAMES[series.dtype]
            digest.update(f"{series.name}\t{name}\t{series.len()}\n".encode())
            digest.update(present)
            digest.update(series.fill_null(0).to_numpy().astype(layout).tobytes())
    return digest.hexdigest()


def metadata_sha256(metadata: Mapping[str, object]) -> str:
    """The hash of a panel's JSON object without its `content_sha256`: keys sorted, no spaces, UTF-8."""
    body = {key: value for key, value in metadata.items() if key != "content_sha256"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()).hexdigest()


# --- the checks ------------------------------------------------------------------------------------------------------


def _site_schema(metadata: PanelMetadata) -> dict[str, pl.DataType]:
    """The site table's columns, in order, for what the metadata says it holds."""
    schema: dict[str, pl.DataType] = {"chrom": pl.String(), "pos": pl.Int64(), "ref": pl.String(), "alt": pl.String()}
    for group in metadata.groups:
        if metadata.group_data is GroupData.COUNTS:
            schema |= {f"ac_{group.population}": pl.Int32(), f"an_{group.population}": pl.Int32()}
        elif metadata.group_data is GroupData.FREQUENCIES:
            schema[f"af_{group.population}"] = pl.Float64()
    if metadata.axes:
        schema |= {"mean": pl.Float64(), "std": pl.Float64()}
        schema |= {f"load_{axis.axis_index}": pl.Float64() for axis in metadata.axes}
    return schema


def _people_schema(metadata: PanelMetadata) -> dict[str, pl.DataType]:
    return {"iid": pl.String(), "population": pl.String()} | {f"v_{axis.axis_index}": pl.Float64() for axis in metadata.axes}


def _check_shape(table: pl.DataFrame, schema: dict[str, pl.DataType], name: str) -> None:
    if table.columns != list(schema):
        missing = [c for c in schema if c not in table.columns]
        extra = [c for c in table.columns if c not in schema]
        what = f"missing {missing}, not expected {extra}" if missing or extra else "the right columns in another order"
        raise PanelRefused("columns_mismatch", f"the {name} table has {what}")
    wrong = {c: str(table.schema[c]) for c, dtype in schema.items() if table.schema[c] != dtype}
    if wrong:
        raise PanelRefused("dtype_mismatch", f"the {name} table has {wrong}, expected {({c: str(schema[c]) for c in wrong})}")


def _refuse_rows(table: pl.DataFrame, bad: pl.Expr, reason: str, detail: str) -> None:
    n = int(table.select(bad.fill_null(True).sum()).item())
    if n:
        raise PanelRefused(reason, f"{n} of {table.height} rows: {detail}")


def _genome_order(table: pl.DataFrame) -> pl.DataFrame:
    return table.sort(pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16), "pos", "ref", "alt", maintain_order=True)


def _check_sites(table: pl.DataFrame, metadata: PanelMetadata) -> None:
    """What every site table must hold, whoever wrote it."""
    _refuse_rows(table, pl.any_horizontal(pl.col(*SITE_KEY).is_null()), "null_value", "a site without its chromosome, position or an allele")
    _refuse_rows(table, ~pl.col("chrom").is_in(sorted(AUTOSOMES)), "not_an_autosome", "the chromosome is not 1 to 22, spelled so")
    longest = {chrom: max(ASSEMBLY_LENGTHS[metadata.assembly][chrom]) for chrom in AUTOSOMES}
    end = pl.col("chrom").replace_strict(longest, return_dtype=pl.Int64)
    _refuse_rows(table, (pl.col("pos") < 1) | (pl.col("pos") > end), "position_outside_assembly", f"the position is not on the {metadata.assembly} chromosome")
    base = pl.col("ref").is_in(list("ACGT")) & pl.col("alt").is_in(list("ACGT"))
    _refuse_rows(table, ~base | (pl.col("ref") == pl.col("alt")), "allele_not_a_base", "ref and alt are not two different bases of A, C, G, T")
    _refuse_rows(table, pl.struct("chrom", "pos").is_duplicated(), "duplicate_site", "more than one row at the position")
    if not table.select(SITE_KEY).equals(_genome_order(table.select(SITE_KEY))):
        raise PanelRefused("unsorted", "the sites are not in the order of chromosome (1 to 22), position")
    if metadata.group_data is GroupData.COUNTS:
        for group in metadata.groups:
            _check_counts(table, group)
    if metadata.group_data is GroupData.FREQUENCIES:
        for group in metadata.groups:
            known = pl.col(f"af_{group.population}").fill_null(0.0)
            _refuse_rows(table, ~(known.is_finite() & known.is_between(0.0, 1.0)), "frequency_out_of_range", f"af_{group.population} is not between 0 and 1")
    if metadata.axes:
        numbers = pl.col("mean", "std", *(f"load_{axis.axis_index}" for axis in metadata.axes))
        _refuse_rows(table, ~pl.all_horizontal(numbers.is_finite().fill_null(False)), "loading_not_finite", "mean, std or a loading is missing or not a number")
        _refuse_rows(table, pl.col("std") <= 0, "scale_not_positive", "std is not above 0")
        if metadata.people is not None:
            _check_unit_length(table, "load", metadata, "the sites' loadings")


def _check_unit_length(table: pl.DataFrame, prefix: str, metadata: PanelMetadata, what: str) -> None:
    """Refuse where an axis's squares do not sum to 1 over the table's rows.

    With reference people, the loadings and the people's numbers are the two factors of one decomposition, and
    `ancestry.pca.project_restricted` reads them so. On another scale, or with rows lost after the decomposition,
    they would place a genome wrongly with nothing said. Loadings without people are held to no scale.
    """
    sums = table.select((pl.col(f"{prefix}_{axis.axis_index}") ** 2).sum() for axis in metadata.axes).row(0)
    off = [axis.axis_index for axis, total in zip(metadata.axes, sums, strict=True) if not abs(total - 1.0) <= UNIT_LENGTH_TOLERANCE]
    if off:
        worst = max((sums[index - 1] for index in off), key=lambda total: abs(total - 1.0))
        raise PanelRefused("not_unit_length", f"{what} are not of unit length on {len(off)} of {len(sums)} axes (a sum of squares of {worst:.9g}, not 1): rows were lost, or they were scaled")


def _check_counts(table: pl.DataFrame, group: PanelGroup) -> None:
    ac, an = pl.col(f"ac_{group.population}"), pl.col(f"an_{group.population}")
    where = f"group {group.population}"
    _refuse_rows(table, ac.is_null() != an.is_null(), "count_half_unknown", f"{where} has one of its two counts without the other")
    ac, an = ac.fill_null(0), an.fill_null(0)
    _refuse_rows(table, (ac < 0) | (an < 0), "count_negative", f"{where} has a count below 0")
    _refuse_rows(table, ac > an, "count_over_number", f"{where} has more copies of alt than alleles read")
    if group.n_people is not None:
        _refuse_rows(table, an > 2 * group.n_people, "number_over_people", f"{where} has more alleles read than its {group.n_people} people carry")


def _check_people(table: pl.DataFrame, metadata: PanelMetadata) -> None:
    _refuse_rows(table, pl.any_horizontal(pl.col("iid", "population").is_null()), "null_value", "a person without an id or a group")
    _refuse_rows(table, pl.col("iid").is_duplicated(), "duplicate_person", "an id is listed twice")
    _refuse_rows(table, ~pl.col("population").is_in([g.population for g in metadata.groups]), "group_unknown", "the group is not among the panel's")
    numbers = pl.col(*(f"v_{axis.axis_index}" for axis in metadata.axes))
    _refuse_rows(table, ~pl.all_horizontal(numbers.is_finite().fill_null(False)), "loading_not_finite", "a person's number on an axis is missing or not a number")
    if not table["iid"].equals(table["iid"].sort()):
        raise PanelRefused("unsorted", "the people are not in the order of their ids")
    _check_unit_length(table, "v", metadata, "the people's numbers")


def _check_reference(table: pl.DataFrame, assembly: str, reference: ReferenceStore | Path) -> str:
    """Compare every `ref` with the reference base there; the collection's digest. This is what finds swapped alleles."""
    store = reference if isinstance(reference, ReferenceStore) else ReferenceStore.open(reference)
    digest = store.collection_for(assembly)
    serving = store.contigs_by_chrom(digest)
    chroms = table["chrom"].unique(maintain_order=True).to_list()
    unserved = [chrom for chrom in chroms if len(serving.get(chrom, [])) != 1]
    if unserved:
        raise PanelRefused("ref_not_reference", f"collection {digest} has not one sequence for chromosome {', '.join(unserved)}, so ref cannot be checked")
    store.require_intact({chrom: serving[chrom][0] for chrom in chroms}, f"the panel sites on collection {digest}")
    wrong = 0
    for chrom in chroms:
        rows = table.filter(pl.col("chrom") == chrom)
        bases = store.fetch(serving[chrom][0], [(pos - 1, pos) for pos in rows["pos"].to_list()])
        wrong += int((rows["ref"] != pl.Series(bases, dtype=pl.String)).sum())
    if wrong:
        raise PanelRefused("ref_not_reference", f"{wrong} of {table.height} rows: ref is not the base of {assembly} (collection {digest}) there")
    return digest


# --- reading ---------------------------------------------------------------------------------------------------------


def load_panel(panel_dir: Path, panel: str, assembly: str, *, reference: ReferenceStore | Path | None = None) -> AncestryPanel:
    """Read panel `panel` on `assembly` from `panel_dir`, or raise `PanelRefused` saying what does not hold.

    With `reference`, a refget store holding the assembly, every `ref` is compared with the base there: the one check
    that finds a panel whose alleles were swapped before it was hashed. Without it `ref` is taken as the panel states it
    (`PanelMetadata.ref_collection` says whether its maker checked).
    """
    if assembly not in ASSEMBLY_LENGTHS:
        raise PanelRefused("assembly_unknown", f"{assembly!r} is not one of {', '.join(ASSEMBLY_LENGTHS)}")
    paths = panel_files(panel_dir, panel, assembly)
    for name in ("metadata", "sites"):
        if not paths[name].exists():
            raise PanelRefused("file_missing", f"no {paths[name].name} in the panel directory")
    metadata = _read_metadata(paths["metadata"])
    if (metadata.panel, metadata.assembly) != (panel, assembly):
        raise PanelRefused("name_mismatch", f"{paths['metadata'].name} says panel {metadata.panel} on {metadata.assembly}")
    table = _read_table(paths["sites"], _site_schema(metadata), metadata.sites, "sites")
    _check_sites(table, metadata)
    people = None
    if metadata.people is not None and paths["people"].exists():
        people = _read_table(paths["people"], _people_schema(metadata), metadata.people, "people")
        _check_people(people, metadata)
    if reference is not None:
        _check_reference(table, assembly, reference)
    return AncestryPanel(metadata=metadata, table=table, people=people)


def restate_fitted(panel_dir: Path, panel: str, assembly: str, fitted: Sequence[FittedNumbers]) -> AncestryPanel:
    """Replace the numbers a panel states as fitted, and change nothing else about it.

    A temperature or a prior weight is measured on people held out of the panel, which means after the panel
    exists (`scripts/ancestry_calibrate.py`); this is how the measurement gets back into the file. Only the
    metadata is rewritten — the tables, their hashes, `ref_collection` and every parameter stay as they are —
    and `content_sha256` is recomputed over the result, so the panel still checks out. `fitted` replaces what
    is there rather than adding to it, so a run that fits two methods states both.

    The file is written under a temporary name and moved over the old one. Refuses, writing nothing, whatever
    `load_panel` would refuse.
    """
    # Checked whole before anything is written: the new hash must never be put over a file that was changed
    # after it was written, nor over tables the metadata does not describe.
    load_panel(panel_dir, panel, assembly)
    paths = panel_files(panel_dir, panel, assembly)
    raw = json.loads(paths["metadata"].read_text(encoding="utf-8"), parse_constant=_refuse_constant)
    raw["fitted"] = [numbers.model_dump(mode="json") for numbers in sorted(fitted, key=lambda f: f.method)]
    raw["content_sha256"] = metadata_sha256(raw)
    _validated(_dump(raw), "the metadata")
    temporary = paths["metadata"].with_name(f".{paths['metadata'].name}.tmp-{os.getpid()}")
    try:
        temporary.write_text(_dump(raw), encoding="utf-8")
        os.replace(temporary, paths["metadata"])
    finally:
        temporary.unlink(missing_ok=True)
    logger.info("panel %s on %s: %d fitted entries restated", panel, assembly, len(raw["fitted"]))
    return load_panel(panel_dir, panel, assembly)


def _refuse_constant(name: str) -> None:
    raise ValueError(f"{name} is not JSON")


def _read_metadata(path: Path) -> PanelMetadata:
    text = path.read_text(encoding="utf-8")
    try:
        raw = json.loads(text, parse_constant=_refuse_constant)
    except ValueError as error:
        raise PanelRefused("not_readable", f"{path.name} is not JSON: {error}") from error
    if not isinstance(raw, dict):
        raise PanelRefused("metadata_invalid", f"{path.name} is not a JSON object")
    version = raw.get("layout_version")
    if type(version) is not int or version != PANEL_LAYOUT_VERSION:
        raise PanelRefused("layout_version_unknown", f"{path.name} has layout_version {version!r}, this release reads {PANEL_LAYOUT_VERSION}")
    if raw.get("content_sha256") != metadata_sha256(raw):
        raise PanelRefused("metadata_hash_mismatch", f"{path.name} does not hash to its content_sha256: it was changed after it was written")
    return _validated(text, path.name)


def _validated(text: str, name: str) -> PanelMetadata:
    try:
        metadata = PanelMetadata.model_validate_json(text, strict=True)
    except ValidationError as error:
        found = "; ".join(f"{'.'.join(str(part) for part in e['loc']) or 'the object'}: {e['msg']}" for e in error.errors())
        raise PanelRefused("metadata_invalid", f"{name}: {found}") from error
    if metadata.assembly not in ASSEMBLY_LENGTHS:
        raise PanelRefused("assembly_unknown", f"{name} says {metadata.assembly!r}, not one of {', '.join(ASSEMBLY_LENGTHS)}")
    return metadata


def _read_table(path: Path, schema: dict[str, pl.DataType], stated: PanelTable, name: str) -> pl.DataFrame:
    """The shape is checked before the hash, so a dropped column is named as one."""
    try:
        table = pl.read_parquet(path)
    except pl.exceptions.PolarsError as error:
        raise PanelRefused("not_readable", f"{path.name} is not a parquet file polars reads: {error}") from error
    _check_shape(table, schema, name)
    if table.height != stated.rows:
        raise PanelRefused("row_count_mismatch", f"the {name} table has {table.height} rows, the metadata says {stated.rows}")
    if table_sha256(table) != stated.sha256:
        raise PanelRefused("table_hash_mismatch", f"the {name} table does not hash to what the metadata says: a value was changed")
    return table


# --- writing ---------------------------------------------------------------------------------------------------------


def write_panel(
    panel_dir: Path,
    sites: pl.DataFrame,
    *,
    panel: str,
    version: str,
    assembly: str,
    method: str,
    method_version: str,
    parameters: Mapping[str, JsonValue],
    sources: Sequence[PanelSource],
    group_data: GroupData | None = None,
    groups: Sequence[PanelGroup] = (),
    axes: Sequence[PanelAxis] = (),
    fitted: Sequence[FittedNumbers] = (),
    people: pl.DataFrame | None = None,
    reference: ReferenceStore | Path | None = None,
) -> AncestryPanel:
    """Write a panel under `panel_dir` and give it back as `load_panel` reads it.

    `sites` has the columns the layout names for `group_data` and `axes`, in any order of rows and columns; both are put
    in the layout's order and the numbers in its types. `people` likewise. With `reference` every `ref` is checked
    against the assembly and the collection recorded; without it `ref_collection` is null and says nobody checked here.

    Everything `load_panel` refuses is refused here before a file is written. The files are written under temporary
    names and moved into place, the metadata last; a process killed between the moves leaves files whose hashes do not
    agree, which `load_panel` refuses. The same input gives the same `content_sha256` on any polars version.
    """
    if assembly not in ASSEMBLY_LENGTHS:
        raise PanelRefused("assembly_unknown", f"{assembly!r} is not one of {', '.join(ASSEMBLY_LENGTHS)}")
    pending = {"rows": 1, "sha256": "0" * 64}
    raw: dict[str, object] = {
        "layout_version": PANEL_LAYOUT_VERSION,
        "panel": panel,
        "version": version,
        "assembly": assembly,
        "ref_collection": None,
        "method": method,
        "method_version": method_version,
        "parameters": dict(parameters),
        "group_data": None if group_data is None else GroupData(group_data).value,
        "groups": [group.model_dump(mode="json") for group in groups],
        "axes": [axis.model_dump(mode="json") for axis in axes],
        "fitted": [numbers.model_dump(mode="json") for numbers in sorted(fitted, key=lambda f: f.method)],
        "sources": [source.model_dump(mode="json") for source in sources],
        "sites": pending,
        "people": None if people is None else pending,
        "content_sha256": "0" * 64,
    }
    # Read once with stand-in hashes: the tables' columns follow from the metadata, and their hashes go into it after.
    metadata = _validated(_dump(raw), "the metadata")
    table = _genome_order(_shaped(sites, _site_schema(metadata), "sites"))
    _check_sites(table, metadata)
    if reference is not None:
        raw["ref_collection"] = _check_reference(table, assembly, reference)
    raw["sites"] = {"rows": table.height, "sha256": table_sha256(table)}
    tables = {"sites": table}
    if people is not None:
        tables["people"] = _shaped(people, _people_schema(metadata), "people").sort("iid")
        _check_people(tables["people"], metadata)
        raw["people"] = {"rows": tables["people"].height, "sha256": table_sha256(tables["people"])}
    raw["content_sha256"] = metadata_sha256(raw)

    panel_dir.mkdir(parents=True, exist_ok=True)
    paths = panel_files(panel_dir, panel, assembly)
    temporary = {name: paths[name].with_name(f".{paths[name].name}.tmp-{os.getpid()}") for name in (*tables, "metadata")}
    try:
        for name, frame in tables.items():
            frame.write_parquet(temporary[name])
        temporary["metadata"].write_text(_dump(raw), encoding="utf-8")
        for name, path in temporary.items():
            os.replace(path, paths[name])
    finally:
        for path in temporary.values():
            path.unlink(missing_ok=True)
    logger.info("panel %s on %s: %d sites, %d groups, %d axes", panel, assembly, table.height, len(groups), len(axes))
    return load_panel(panel_dir, panel, assembly)


def _dump(raw: Mapping[str, object]) -> str:
    try:
        return json.dumps(raw, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    except (TypeError, ValueError) as error:
        raise PanelRefused("metadata_invalid", f"a parameter is not JSON: {error}") from error


def _shaped(frame: pl.DataFrame, schema: dict[str, pl.DataType], name: str) -> pl.DataFrame:
    """The frame's columns in the layout's order and types. A number the type cannot hold is refused, never rounded."""
    if set(frame.columns) != set(schema):
        _check_shape(frame, schema, name)
    for column, dtype in schema.items():
        if dtype.is_integer() and not frame.schema[column].is_integer():
            raise PanelRefused("dtype_mismatch", f"the {name} table's {column} is {frame.schema[column]}, not an integer")
    try:
        return frame.select(pl.col(column).cast(dtype) for column, dtype in schema.items())
    except pl.exceptions.InvalidOperationError as error:
        raise PanelRefused("dtype_mismatch", f"the {name} table holds a value its column's type cannot") from error


# --- the counts builder ----------------------------------------------------------------------------------------------

_PEOPLE_AT_ONCE = 64
"""How many people's genotypes are held as numbers at a time."""


def build_counts_panel(
    genotypes: pl.DataFrame,
    people: pl.DataFrame,
    groups: pl.DataFrame,
    *,
    panel: str,
    version: str,
    assembly: str,
    panel_dir: Path,
    sources: Sequence[PanelSource],
    parameters: Mapping[str, JsonValue] | None = None,
    fitted: Sequence[FittedNumbers] = (),
    reference: ReferenceStore | Path | None = None,
) -> AncestryPanel:
    """Count each group's alleles at each site and write the panel (`write_panel`).

    - `genotypes`: `chrom, pos, ref, alt` and one integer column per person, named by their id: copies of `alt`, 0, 1 or
      2, null where nothing was read. Any other number is refused, a `-9` or `-1` for missing too.
    - `people`: `iid, population, pseudo_haploid`. Everyone in it is in `genotypes` and the other way round.
      `pseudo_haploid` has no default, because it decides the sample size: True for a person whose every genotype is one
      read written twice, as most ancient ones are. They count as one allele a site, and a 1 of theirs is refused.
    - `groups`: `population` (a token, see `population_token`), `source_label`, `ancestry` (null where it folds onto
      none), a row for each group in `people` and no other; and, if the source has one, `source_group`, its own broader
      label, for every group or for none.

    No site is dropped: which sites and people belong in a panel is the caller's to decide before, and to record in
    `parameters`. The order of rows and columns in the three frames changes nothing, the groups being numbered in the
    order of their tokens.
    """
    for name, frame, needed in (
        ("genotypes", genotypes, SITE_KEY),
        ("people", people, ("iid", "population", "pseudo_haploid")),
        ("groups", groups, ("population", "source_label", "ancestry")),
    ):
        missing = [column for column in needed if column not in frame.columns]
        if missing:
            raise PanelRefused("columns_mismatch", f"the {name} frame has no {', '.join(missing)}")
        _refuse_rows(frame, pl.any_horizontal(pl.col(c).is_null() for c in needed if c != "ancestry"), "null_value", f"an empty value in {name}")
    _refuse_rows(people, pl.col("iid").is_duplicated(), "duplicate_person", "an id is listed twice")
    genotyped = [column for column in genotypes.columns if column not in SITE_KEY]
    listed = set(people["iid"].to_list())
    if listed != set(genotyped):
        raise PanelRefused(
            "columns_mismatch", f"{len(listed - set(genotyped))} listed people have no genotypes and {len(set(genotyped) - listed)} genotyped ones are not listed"
        )
    tokens = sorted(groups["population"].to_list())
    if len(set(tokens)) != len(tokens) or set(tokens) != set(people["population"].to_list()):
        raise PanelRefused("group_unknown", "the groups frame and the people's groups are not the same set, each once")

    labels = {row["population"]: row for row in groups.iter_rows(named=True)}
    described, columns = [], {}
    n_pseudo_haploid = 0
    for index, token in enumerate(tokens, start=1):
        members = people.filter(pl.col("population") == token)
        ac = np.zeros(genotypes.height, dtype=np.int64)
        an = np.zeros(genotypes.height, dtype=np.int64)
        for haploid in (False, True):
            ids = sorted(members.filter(pl.col("pseudo_haploid") == haploid)["iid"].to_list())
            n_pseudo_haploid += len(ids) if haploid else 0
            for start in range(0, len(ids), _PEOPLE_AT_ONCE):
                copies = _copies(genotypes.select(ids[start : start + _PEOPLE_AT_ONCE]), haploid)
                read = copies >= 0
                ac += np.where(read, copies, 0).sum(axis=1) // (2 if haploid else 1)
                an += read.sum(axis=1) * (1 if haploid else 2)
        columns |= {f"ac_{token}": ac, f"an_{token}": an}
        described.append(
            PanelGroup(
                population_index=index,
                population=token,
                source_label=labels[token]["source_label"],
                ancestry=labels[token]["ancestry"],
                n_people=members.height,
                source_group=labels[token].get("source_group"),
            )
        )
    sites = genotypes.select(canonical_chrom_expr("chrom"), "pos", "ref", "alt").with_columns(pl.Series(name, values) for name, values in columns.items())
    clash = {"n_people", "n_pseudo_haploid"} & set(parameters or {})
    if clash:
        raise ValueError(f"parameters would replace {sorted(clash)}")
    return write_panel(
        panel_dir,
        sites,
        panel=panel,
        version=version,
        assembly=assembly,
        method=COUNTS_METHOD,
        method_version=COUNTS_METHOD_VERSION,
        parameters={**(parameters or {}), "n_people": people.height, "n_pseudo_haploid": n_pseudo_haploid},
        sources=sources,
        group_data=GroupData.COUNTS,
        groups=described,
        fitted=fitted,
        reference=reference,
    )


def _copies(block: pl.DataFrame, haploid: bool) -> np.ndarray:
    """Sites by people, copies of `alt`, -1 where null; anything but the numbers a genotype can be is refused."""
    if not all(dtype.is_integer() for dtype in block.dtypes):
        raise PanelRefused("dtype_mismatch", "a person's genotypes are not integers")
    allowed = [0, 2] if haploid else [0, 1, 2]
    bad = int(block.select((pl.all().is_not_null() & ~pl.all().is_in(allowed)).sum()).sum_horizontal().item())
    if bad:
        who = "of pseudo-haploid people are not 0, 2" if haploid else "are not 0, 1, 2"
        raise PanelRefused("genotype_unreadable", f"{bad} genotypes {who} or null")
    return block.select(pl.all().cast(pl.Int64).fill_null(-1)).to_numpy()
