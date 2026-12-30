"""Load a genotype file into the `facets`, `calls` and `blocks` frames (docs/SCHEMA.md).

`load(path)` sniffs the file, reopens the payload `sniff` recognised and hands it to the loader for
that format. A format without a loader is refused with `UnsupportedFormatError`, never read by a
loader for a look-alike format.
"""

import gzip
import hashlib
import json
import logging
import zlib
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from functools import partial
from pathlib import Path
from typing import BinaryIO

import polars as pl
from pydantic import BaseModel, ConfigDict, Field

from just_vcf import bgzf, cache, callset, masked
from just_vcf.assembly import codes_longer_than_human, infer_assembly, sorted_name_length_pairs_digest
from just_vcf.chip import ChipOutcome, detect_chip, header_lines
from just_vcf.cache import cache_dir, file_sha256
from just_vcf.formats import get_spec
from just_vcf.formats.spec import Family
from just_vcf.links import APPENDED_EXPORT, CALLER_SPLIT, kin_links
from just_vcf.loaders import cgi, keyvalue, nirvana, pgen, rsid_table, site_tables, table, vcf, vcf_zarr
from just_vcf.loaders.vcf import KeepFieldsError, MultiSampleError, NoSampleError
from just_vcf.schema import (
    BLOCKS,
    CONTIG_RANK,
    FACETS,
    LINKS,
    PLINK_CODE_NAMES,
    SCHEMA_VERSION,
    AbsenceMeans,
    AssemblyLabelBasis,
    CallsetType,
    ContentFilter,
    ExtraDeclaration,
    canonical_chrom,
    canonical_keys,
    canonical_order,
    contig_map,
    empty,
    past_autosomes_warning,
    plink_human_set,
    plink_numbered_vcf,
    reads_plink_codes,
    stated_provenance,
)
from just_vcf.sniff import Sniffed, SniffOutcome, build_from_hints, open_payload, sniff
from just_vcf.source import detect_source

logger = logging.getLogger(__name__)

LOADABLE_FORMATS: frozenset[str] = (
    rsid_table.FORMATS | table.FORMATS | vcf.FORMATS | keyvalue.FORMATS | cgi.FORMATS | site_tables.FORMATS
    | nirvana.FORMATS | pgen.FORMATS | vcf_zarr.FORMATS
)
"""Format ids `load` can read. Grows as loaders land."""

PLINK_CODED_FORMATS: frozenset[str] = (rsid_table.FORMATS | table.FORMATS) - table.SEQUENCED
"""Formats whose loader always reads PLINK's codes 23 to 26 as X, Y, XY and MT (`schema.PLINK_CONTIG_CODES`): PLINK's
`--recode 23` table and the array exports, never a sequenced table (`table.SEQUENCED`, RM325). A PLINK 2 fileset and a VCF PLINK wrote read them only by their header
(`loaders.pgen`, `schema.plink_numbered_vcf`), which their `contig_map` shows (`schema.reads_plink_codes`)."""



def fileset_reads_codes(facet: Mapping) -> bool:
    """Whether a facet of a PLINK 2 fileset was read with PLINK's codes, from the facet alone (RM368 item 3), for a
    reader asked a coded name where the facet has no row on a coded contig (PLINK 2 names X `X` by default). A
    fileset is PLINK's own, so its codes are read unless the facet shows another set (`pgen_human`): a code kept as
    itself in its `contig_map` (a `##chrSet`, or a contig too long to be human), or a contig numbered past 26 among
    its rows' or header's. The facet keeps no `##chrSet` line, so a non-human set declared by one whose rows name no
    code and nothing past 26 reads as human here (docs/SCHEMA.md). False for any other format."""
    if facet.get("format_id") not in pgen.FORMATS:
        return False
    mapping = facet.get("contig_map") or []
    if any(PLINK_CODE_NAMES.get(entry["source"]) and entry["chrom"] == entry["source"] for entry in mapping):
        return False
    declared = facet.get("header_contigs") or []
    if codes_longer_than_human({contig["name"]: contig["length"] for contig in declared}):
        return False
    return plink_human_set([], [*(entry["source"] for entry in mapping), *(contig["name"] for contig in declared)])


SPILL_ROW_GROUP = 200_000
"""Rows per parquet row group in a spill. Small enough that a contig filter skips most of the file."""

_JOINT_SINKS: bool = int(pl.__version__.split(".", 1)[0]) >= 2
"""Whether frames sink to parquet together, in one `pl.collect_all` of lazy sinks, on the installed polars
(`sink_parquets`). polars 1.44 can wait forever there once a plan holds a `map_batches` function that runs
the engine itself (`schema.canonical_chrom_expr`'s `Series.replace`), on a small pool: two synthetic sinks at
2 threads, four at 2 to 4, `load`'s and a store add's at 1 and 2 (RM373, met 2026-12-25); a sink run alone
never did, and no rule from the pool size alone fits every case. Run alone, a 1.x sink reads nothing more: a load's joint sink
read the source file once per frame anyway, on both majors (328 MiB for a 164 MiB gVCF, RM373), so only the
sinks' parallelism goes. Drop the gate, and sink together always, once the floor is polars 2."""

SPILL_PART_ROWS = 1_000_000
"""Rows a part file of a load spill holds at most, unless one contig alone has more. A part holds whole
contigs, consecutive in canonical order, so the parts read one after another are the frame in canonical
order. A contig over the bound is a part of its own; contigs under it share one, so a header of decoys
with a few rows each costs a few files, not one each (F24). The sort at load holds one part in memory, where the part is not already in canonical order (`in_canonical_order`)."""

_IMPUTED_FORMATS = frozenset({"genes_for_good_imputed"})
_UNKNOWN_CALLSET_FORMATS = frozenset(
    {"plink_23", "genos", "color_genotypes", "dna_land", "named_genotype_table", "diagnomics", "circledna"}
)
"""Formats whose callset type the file does not say. PLINK's 23andMe layout is written from any source
(the one real file looks imputed or sequenced). Genos reports exome sequencing at a request list of
sites, and Color does not say which assay its trait SNPs come from; RM4 infers either. DNA.Land imputed
the uploads it took, and its 23andMe-layout file does not say whether it holds those or the measured
calls (RM325). A table found by its column line comes from anywhere (Sano's says its rows come from a VCF),
and Diagnomics does not say which assay its calls come from, while its no-call `.` is VCF's spelling, not an
array export's. CircleDNA's table is sequencing output (an exome
by `snps`' reading), never an array, and the file does not say whether exome or genome: null, so absence never
reads as reference.

The rule for every other genotype table is `array`: a vendor export of one genotype per site in an array export's
layout, its rows from a chip unless the file or its layout points elsewhere (an imputation, a VCF's spelling, a
source that may be anything). RM325's 23Mofang, tellmeGen (GSA probe names as ids), Mapmygenome, ADNTRO, WeGene,
MyHeritage, 23andMe's and Family Finder's allele layouts and the GenomeStudio table are `array` by it."""


class UnsupportedFormatError(ValueError):
    """The file was recognised, but no loader reads its format yet, or it was not recognised at all."""

    def __init__(self, sniffed: Sniffed) -> None:
        self.sniffed = sniffed
        what = sniffed.format or sniffed.kind or sniffed.reason or sniffed.outcome.value
        super().__init__(f"{sniffed.path}: no loader for {what} ({sniffed.outcome.value})")


class DamagedBgzfError(ValueError):
    """The input is BGZF and one of its blocks does not read back (`just_vcf.bgzf.find_damage`).

    Raised by `load` in place of the reader's own failure (polars-bio's `ComputeError`, or zlib's from
    a copy), which names neither the block nor the facet. Carries no path: a path is a label and can
    carry a person's name."""

    def __init__(self, damage: bgzf.BlockDamage, facet_id: str | None, source_sha256: str) -> None:
        self.offset = damage.offset
        """Compressed byte offset of the first damaged block."""
        self.reason = damage.reason
        """`BlockDamage.reason`: `not_a_block`, `truncated`, `inflate`, `crc32` or `isize`."""
        self.facet_id = facet_id
        """The facet being read, or None when the damage stopped the load before a facet was named (a
        VCF's header, a table read whole, the blocks `sniff` reads); the message then names the source."""
        self.source_sha256 = source_sha256
        what = f"facet {facet_id}" if facet_id is not None else f"source sha256 {source_sha256}"
        super().__init__(
            f"{what}: the BGZF input is damaged at compressed byte {damage.offset}, the first block that does "
            f"not read back ({damage.reason}: {damage.detail}); the file itself has to be replaced"
        )


_READ_FAILURES = (pl.exceptions.ComputeError, zlib.error, gzip.BadGzipFile, EOFError)
"""How a damaged compressed input fails a read: polars-bio's error at collect, or the standard
library's when the payload is read or copied in Python."""

_WALKED = "_just_vcf_bgzf_walked"
"""The attribute `_damage_named` sets on a read failure it walked the file for and found no damage."""


@contextmanager
def _damage_named(sniffed: Sniffed, facet_id: str | None, source_sha256: str | None = None) -> Iterator[None]:
    """Re-raise a read failure as `DamagedBgzfError` when the input's outer layer is BGZF and a block
    of it does not read back; any other failure, and a BGZF input whose blocks all read, unchanged.

    The walk reads the whole file, so it runs only once a read has failed, and once per failure: a
    failure an inner block already walked for is marked, and an outer block re-raises it unwalked."""
    try:
        yield
    except _READ_FAILURES as err:
        if getattr(err, _WALKED, False):
            raise
        damage = bgzf.find_damage(sniffed.path) if sniffed.layers[:1] == ("bgzf",) else None
        if damage is None:
            setattr(err, _WALKED, True)
            raise
        raise DamagedBgzfError(damage, facet_id, source_sha256 or file_sha256(sniffed.path)) from err


class Loaded(BaseModel):
    """One loaded input: its facet and its rows. The frames are lazy."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    facets: pl.LazyFrame
    calls: pl.LazyFrame
    blocks: pl.LazyFrame
    links: pl.LazyFrame = Field(default_factory=lambda: empty(LINKS))
    """The facet graph's edges (SCHEMA.md Decision 12): none for a plain load of one facet; the kin
    links of a load that returns several; a derived facet's lineage, its ancestors' links included."""
    warnings: tuple[str, ...] = ()
    """Rows the loader could not take as written, one line per reason with a count."""
    schema_version: str = SCHEMA_VERSION
    extra_declarations: tuple[ExtraDeclaration, ...] = ()
    """How the header declared each key `keep_fields` read into `calls.extra` (Number, Type, Description),
    sorted by name (SCHEMA.md Decision 9 B, RM312): what the writers write `extra` back under, and what
    tells a step that moves alleles which lists run over them. Empty without `extra`. Every step that
    passes `extra` on passes these with it; they describe fields, not facets, so a derived facet keeps
    its parent's."""


def load(
    source: Path | str | Sniffed,
    sample: str | None = None,
    subject: str | None = None,
    keep_fields: Sequence[str] | None = None,
    *,
    stated_library: str | None = None,
    stated_aligner: str | None = None,
    stated_route: str | None = None,
    sites: "pl.DataFrame | pl.LazyFrame | Path | str | None" = None,
) -> Loaded:
    """Load `source` (a path, or a `sniff` result for it) into the three frames, and the `links` between
    its facets when it holds several.

    `sample` picks one sample of a multi-sample VCF or of a table with a sample column (an Illumina
    Final Report); several samples and no choice is refused with `MultiSampleError`, and a sites-only
    VCF, which holds no sample, with `NoSampleError`. A table whose columns lack what its format needs (a
    Final Report without positions or plus-strand alleles) is refused with `TableLayoutError`. `sample`
    is ignored for formats that hold one person by construction. A BGZF input with a block that does
    not read back is refused with `DamagedBgzfError`, naming the facet and the block's offset.

    `subject` is the caller's label for the person the file belongs to (RM273), written to every facet
    the file loads as and inherited by every derived facet. Nothing fills it otherwise: not the sample
    name, not the file's contents. It does not enter `facet_id`, which identifies the data, not the
    claim. An empty or blank label is refused with `ValueError`.

    `stated_library`, `stated_aligner` and `stated_route` are how the caller says the calls were made
    (RM320): the sequencing library (the read set), the aligner, and the route the reads took to this
    reference, one of `STATED_ROUTES` (`linear`, `lifted_reads`, `graph_projected`). Each is written to
    every facet the file loads as, as stated, inherited by every derived facet, and null where not
    stated; none enters `facet_id`. Nothing fills them from the file, and they never fill what a header
    says: where the header records an aligner (`facets.aligner`) that is not `stated_aligner`
    (compared case-insensitively), both are kept and the load warns, one line per header aligner with a
    count of facets, choosing neither. A blank library or aligner, or a route outside the vocabulary, is
    refused with `ValueError` before the file is read. A lift of the reads before calling is a route;
    a lift of the calls is `liftover`'s `liftover_to` link.

    `keep_fields` opts in to INFO and FORMAT keys the schema does not carry (SCHEMA.md Decision 9 B),
    each named by its namespace and its key as the header declares it: `["info.DP", "format.JDP"]`. The
    keys land in one more `calls` column, `extra`, a struct with a field per name, sorted by name: an
    INFO value repeated on each call of its record, a FORMAT value the sample's, typed as the header
    declares it. A kept key leaves `facets.dropped_fields`. A key the file does not declare, or declares
    in a way polars-bio cannot read, is a field of nulls, named in a warning, and stays in
    `dropped_fields`: one list serves many files. Refused with `KeepFieldsError` (a `ValueError`), before
    the file is read: a name not shaped `info.KEY` or `format.KEY`, a name given twice, a key the frames
    carry as a column of their own (FORMAT GT, DP, AD…; INFO END, SVLEN…, named in the message), and any
    name for a format that is not a VCF, a gVCF or a VCF Zarr store (whose `variant_<KEY>` and `call_<KEY>`
    arrays are its keys, RM362), which has no INFO or FORMAT fields; once the header is
    read, a key the file uses to mark split records. Without it (or with an empty list) `calls` has no
    `extra` column: the shared schema. It does not enter `facet_id`, which identifies the data. Each
    key read keeps its header declaration (Number, Type, Description) in `Loaded.extra_declarations`
    (RM312), which `write_vcf` and `write_vcf_zarr` write it back under and which tells `normalize`,
    `rejoin_split` and `liftover` whether a list runs per ALT or per allele.

    `sites` restricts a PLINK 2 fileset's load to the rows at a list of sites (RM372): a polars frame, or a parquet
    or tab-separated file with a header, of `chrom` and `pos` (1-based) and optionally both `ref` and `alt`, where a
    row is then kept only if both of the site's alleles are among its own, in either order (`loaders.pgen.SiteList`).
    Contigs are matched as the rows read them (`schema.canonical_chrom`; a list naming `23` names contig 23). Every
    variant is still decoded, but only the kept rows are read further, so a load at 51,802 sites of an 84M-variant
    fileset holds and writes those rows alone. The list enters `facet_id` and the facet's `derivation_inputs` (`role`
    `site_list`, its digest), `content_filter` is not inferred from the subset, and a warning counts the rows kept
    and the listed sites with no row. Refused with `SiteListError` (a `ValueError`), before the file is read, where
    the list cannot be read as one or the format is not a PLINK 2 fileset (`pgen`).

    A VCF's or Complete Genomics or key=value table's rows are spilled to parquet under `cache_dir()`,
    as a generation the same rows find again (`just_vcf.cache.Spill`), so a load run again never
    touches the files an earlier `Loaded` reads. An input polars-bio cannot read as it is is first
    copied there; the lazy frames read the spill, never the copy. Each run first removes the cache
    entries an older `REWRITE_VERSION`, `SCHEMA_VERSION`, `SPILL_LAYOUT`, `FRAMES_LAYOUT`, `WORK_VERSION` or
    `STATS_VERSION` (or polars, or polars-bio) wrote, and the stats an edit of the VCF loader's code
    counted (`just_vcf.cache.sweep_stale`). A VCF's (and a VCF Zarr store's) warning
    counts come from one polars-bio pass over its records, stored in the cache by what they depend on
    (`loaders.vcf.stats_key`, `loaders.vcf_zarr.stats_key`), so a load of the same file run again reads
    the records once, to spill them.
    """
    if subject is not None and not subject.strip():
        raise ValueError("subject must be a non-empty label, or None for no subject")
    stated = stated_provenance(stated_library, stated_aligner, stated_route)
    keep = vcf.keep_names(keep_fields)
    restriction = None if sites is None else pgen.site_list(sites)
    loaded = _load(source, sample, keep, restriction)
    given = {name: value for name, value in {"subject": subject, **stated}.items() if value is not None}
    if not given:
        return loaded
    facets = loaded.facets.with_columns(pl.lit(value, dtype=FACETS[name]).alias(name) for name, value in given.items())
    disagreements = _aligner_disagreements(facets, stated_aligner)
    return loaded.model_copy(update={"facets": facets, "warnings": (*loaded.warnings, *disagreements)})


def _aligner_disagreements(facets: pl.LazyFrame, stated: str | None) -> list[str]:
    """One warning line per aligner a header records that is not the `stated` one, with a count of the
    facets, logged under the first of them. A facet whose header records none does not disagree: it
    says nothing. Neither value is changed (RM320)."""
    if stated is None:
        return []
    header = facets.select("facet_id", "aligner").filter(pl.col("aligner").is_not_null()).collect()
    differ = header.filter(pl.col("aligner").str.strip_chars().str.to_lowercase() != stated.strip().lower())
    lines = []
    for aligner, ids in sorted(differ.group_by("aligner").agg(pl.col("facet_id").sort()).iter_rows()):
        line = (
            f"{len(ids)} facet(s) whose header records the aligner {aligner!r}, not the stated one: both kept "
            "(aligner, stated_aligner), neither chosen"
        )
        logger.warning("%s: %s", ids[0], line)
        lines.append(line)
    return lines


def _load(source: Path | str | Sniffed, sample: str | None, keep: tuple[str, ...] = (), sites: "pgen.SiteList | None" = None) -> Loaded:
    cache.sweep_stale(cache.REWRITE_COPY, {"REWRITE_VERSION": vcf.REWRITE_VERSION})
    cache.sweep_stale(cache.FRAMES_SPILL, _FRAMES_VERSIONS)
    cache.sweep_stale(cache.WORK_COPY, _WORK_VERSIONS)
    cache.sweep_stale(cache.SCAN_STATS, vcf.stats_versions(), digests=vcf.STATS_DIGESTS)
    sniffed = source if isinstance(source, Sniffed) else sniff(Path(source))
    if sniffed.outcome is SniffOutcome.UNREADABLE and sniffed.layers[:1] == ("bgzf",) and (damage := bgzf.find_damage(sniffed.path)):
        # The first blocks did not read back, so sniff could not say what the file is.
        raise DamagedBgzfError(damage, None, file_sha256(sniffed.path))
    if not sniffed or sniffed.format not in LOADABLE_FORMATS:
        raise UnsupportedFormatError(sniffed)
    if keep and sniffed.format not in vcf.FORMATS | vcf_zarr.FORMATS:
        # A table's own extra columns are another matter (not built): a format without INFO or FORMAT has no key to keep.
        raise vcf.KeepFieldsError(
            f"keep_fields applies to VCF, gVCF and VCF Zarr loads only: {sniffed.format} has no INFO or FORMAT fields ({', '.join(keep)})"
        )
    if sites is not None and sniffed.format not in pgen.FORMATS:
        # Never a load of the whole file in its place: the caller asked for those sites' rows alone.
        raise pgen.SiteListError(f"sites restricts a PLINK 2 fileset's load only (pgen), not a {sniffed.format} load")
    # A damaged block hit before a facet is named (a VCF's header, a table read whole) names the source.
    with _damage_named(sniffed, None):
        if sniffed.format in vcf.FORMATS:
            return _load_vcf(sniffed, sample, keep)
        if sniffed.format in table.FORMATS:
            return _load_table(sniffed, sample)
        if sniffed.format in keyvalue.FORMATS:
            return _load_keyvalue(sniffed)
        if sniffed.format in cgi.FORMATS:
            return _load_cgi(sniffed)
        if sniffed.format in site_tables.FORMATS:
            return _load_site_table(sniffed)
        if sniffed.format in nirvana.FORMATS:
            return _load_nirvana(sniffed, sample)
        if sniffed.format in pgen.FORMATS:
            return _load_pgen(sniffed, sample, sites)
        if sniffed.format in vcf_zarr.FORMATS:
            return _load_vcf_zarr(sniffed, sample, keep)
        return _load_rsid_table(sniffed)


def _load_rsid_table(sniffed: Sniffed) -> Loaded:
    spec = rsid_table.spec_for(sniffed.format)
    with open_payload(sniffed) as handle:
        data = handle.read()
    calls, warnings, appended = rsid_table.read_calls(data, spec)
    if spec.columns and rsid_table.column_line_ok(data, spec) is False:
        warnings.append("the column line does not read rsid, chromosome, position, genotype; columns taken by position")
    # The four fields of the layout are all carried: none dropped, which is `[]`, not null (Decision 5).
    first = _array_facet(sniffed, calls, warnings, build=sniffed.build, options={}, extra={"dropped_fields": [], **_chip(sniffed.format, data, calls, warnings)})
    if appended is None:
        return _array_loaded(sniffed, first, warnings)
    # F3: the second export is its own facet, read by its own layout's rules; the two are never merged.
    # Its chip is not inferred: the 23andMe rule reads the first layout's rows, and no rule reads this one.
    # Nor is its build stated: the preamble that states one belongs to the first export, so the label
    # stays unknown until `resolve_ref` scores this export's own rows (F9).
    second = _array_facet(sniffed, appended.calls, appended.warnings, build=None, options={"part": 1}, extra={"relation": APPENDED_EXPORT, "dropped_fields": []})
    warnings.append(
        f"a second export in another layout (an allele per column) follows the first {appended.after_rows} data "
        f"row(s): its {appended.calls.height} row(s) are their own facet (relation {APPENDED_EXPORT})"
    )
    warnings += [f"appended export facet: {w}" for w in appended.warnings]
    links = kin_links([first[0]["facet_id"], second[0]["facet_id"]], APPENDED_EXPORT)
    return _multi_facet_loaded([first[0], second[0]], [first[1], second[1]], [empty(BLOCKS)] * 2, warnings, links)


def _load_table(sniffed: Sniffed, sample: str | None) -> Loaded:
    spec = table.spec_for(sniffed.format)
    with open_payload(sniffed) as handle:
        data = handle.read()
    read = table.read_table(data, spec, sample)
    build = read.build if read.rows_state_build else sniffed.build or _sibling_build(sniffed)
    options = {} if read.sample_index is None else {"sample_index": read.sample_index}
    extra = {"sample": read.sample, "dropped_fields": read.dropped_columns, **_chip(sniffed.format, data, read.calls, read.warnings)}
    plink_codes = sniffed.format not in table.SEQUENCED
    facet = _array_facet(sniffed, read.calls, read.warnings, build=build, options=options, extra=extra, plink_codes=plink_codes)
    return _array_loaded(sniffed, facet, read.warnings)


def _load_site_table(sniffed: Sniffed) -> Loaded:
    """A table that states REF at each site (CASAVA, SOAPsnp, GET-Evidence, Big Y, Color's variant set):
    one facet, its calls, and the reference sites it states as blocks."""
    spec = site_tables.spec_for(sniffed.format)
    with open_payload(sniffed) as handle:
        data = handle.read()
    read = site_tables.read_site_table(data, spec)
    source_sha256 = file_sha256(sniffed.path)
    facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options={})
    calls = canonical_order(site_tables.to_calls_frame(read.calls, facet_id))
    blocks = empty(BLOCKS) if read.blocks is None else canonical_order(site_tables.to_blocks_frame(read.blocks, facet_id))
    warnings = list(read.warnings)
    # Rows with no source_ref (GET-Evidence's build-36 layout) are genotype-table rows: no classes counted.
    if read.calls["source_ref"].is_not_null().any():
        classes, class_warnings = _variant_classes(facet_id, calls, [], callset.named_content_filter(sniffed.member or sniffed.path.name))
        warnings += class_warnings
    else:
        classes = {}
    contigs, past_22 = _contig_reading(read.calls["source_chrom"].drop_nulls().unique().to_list(), warnings)
    kind = _inferred_type(facet_id, past_22, lambda: callset.classify(calls, read.read_evidence, None, _content_filter(classes)))
    build = read.build or sniffed.build
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": sniffed.member,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": get_spec(sniffed.format).vendor,
        "sample": read.sample,
        "assembly_label": build,
        "assembly_label_basis": AssemblyLabelBasis.STATED.value if build else None,
        "callset_type": kind.value if kind else None,
        "absence_means": callset.absence_means(kind, read.blocks is not None).value,
        **classes,
        "contig_map": contigs,
        "dropped_fields": read.dropped_columns,
    }
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return Loaded(facets=_facet_frame(facet), calls=calls, blocks=blocks, warnings=tuple(warnings))


def _load_nirvana(sniffed: Sniffed, sample: str | None) -> Loaded:
    """Illumina's Annotation Engine JSON: the VCF records it annotated, one facet per chosen sample."""
    source_sha256 = file_sha256(sniffed.path)
    origin = _origin(sniffed, source_sha256)
    with _work_copy(origin, "nirvana") as work:
        return _load_nirvana_copy(sniffed, sample, source_sha256, origin, work / "positions.ndjson")


def _load_nirvana_copy(sniffed: Sniffed, sample: str | None, source_sha256: str, origin: cache.Origin, copy: Path) -> Loaded:
    with open_payload(sniffed) as handle:
        header, head, other = nirvana.copy_positions(handle, copy)
    index = nirvana.sample_index(header, sample)
    options = {} if len(nirvana.samples(header)) == 1 else {"sample_index": index}
    facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options=options)
    rows = nirvana.calls_rows(nirvana.scan(copy), index)
    spilled, _ = _spill(facet_id, nirvana.to_calls_frame(rows, facet_id), empty(BLOCKS), origin)
    counts = nirvana.stats(spilled)
    warnings = nirvana.warnings_for(counts, other)
    classes, class_warnings = _variant_classes(facet_id, spilled, [], callset.named_content_filter(sniffed.member or sniffed.path.name))
    warnings += class_warnings
    source_chroms = sorted(set(pl.scan_ndjson(copy, schema={"chromosome": pl.String}).select(pl.col("chromosome").unique()).collect()["chromosome"].drop_nulls().to_list()))
    contigs, past_22 = _contig_reading(source_chroms, warnings)
    kind = _inferred_type(facet_id, past_22, lambda: callset.classify(spilled, list(nirvana.READ_EVIDENCE), None, _content_filter(classes)))
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": sniffed.member,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": get_spec(sniffed.format).vendor,
        "sample": nirvana.samples(header)[index],
        "assembly_label": sniffed.build,
        "assembly_label_basis": AssemblyLabelBasis.STATED.value if sniffed.build else None,
        "callset_type": kind.value if kind else None,
        "absence_means": callset.absence_means(kind, False).value,
        **classes,
        "contig_map": contigs,
        "dropped_fields": nirvana.dropped_fields(head),
    }
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return Loaded(
        facets=_facet_frame(facet),
        calls=spilled,
        blocks=empty(BLOCKS),
        warnings=tuple(warnings),
    )


def _pgen_fileset(sniffed: Sniffed) -> tuple[Path, Path, Path | None]:
    """The companions of a `.pgen` that `sniff` read as a plain file; refused inside an archive or a
    compression layer, since polars-bio reads the three files of a fileset by their paths."""
    if sniffed.layers or sniffed.member is not None:
        raise pgen.PgenFilesetError("a PLINK 2 fileset is read from a plain .pgen beside its .pvar and .psam, not from inside an archive or a compression layer")
    return pgen.fileset(sniffed.path)


def pgen_samples(source: Path | str | Sniffed) -> list[str]:
    """The sample ids (IIDs) of a PLINK 2 fileset, in `.psam` order, given its `.pgen`. They can be real
    names: treat them as identifying."""
    sniffed = source if isinstance(source, Sniffed) else sniff(Path(source))
    if not sniffed or sniffed.format not in pgen.FORMATS:
        raise UnsupportedFormatError(sniffed)
    _, psam, _ = _pgen_fileset(sniffed)
    return pgen.read_psam(psam).iids


def _load_pgen(sniffed: Sniffed, sample: str | None, sites: "pgen.SiteList | None" = None) -> Loaded:
    """A PLINK 2 fileset: one facet for the chosen sample, its REF as the `.pvar` writes it only where the
    `.pgen` header states it is the reference's (`loaders.pgen`), at the `sites` listed where given (RM372)."""
    pvar_path, psam_path, pgi_path = _pgen_fileset(sniffed)
    psam = pgen.read_psam(psam_path)
    index = pgen.sample_index(psam, sample)
    header = pgen.read_pgen_header(sniffed.path, pgi_path)
    pvar = pgen.read_pvar_header(pvar_path)
    source_sha256 = file_sha256(sniffed.path)
    # The `.pgen` alone does not identify the data: its alleles and samples are in the companions.
    options: dict = {"pvar_sha256": file_sha256(pvar_path), "psam_sha256": file_sha256(psam_path)}
    if pgi_path is not None:
        options["pgi_sha256"] = file_sha256(pgi_path)
    if len(psam.iids) > 1:
        options["sample_index"] = index
    if sites is not None:
        # The rows at some sites are not the fileset's rows: another facet, never the spill of a whole load.
        options["sites_sha256"] = sites.sha256
    facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options=options)
    origin = _origin(sniffed, source_sha256)
    with _work_copy(origin, "pgen") as work:
        return _load_pgen_rows(sniffed, facet_id, source_sha256, origin, work / "rows.parquet", psam, index, header, pvar, sites)


def pgen_human(pvar: "pgen.PvarHeader", spans: dict[str, int], warnings: list[str]) -> bool:
    """Whether a PLINK 2 fileset's codes 23 to 26 are X, Y, XY and MT: no `##chrSet` and no contig numbered past 26
    (`schema.plink_human_set`, the header's contigs and the rows'), and no coded contig longer than the human one it
    numbers (`assembly.codes_longer_than_human`, RM368), by its `##contig` length where the `.pvar` states one and by
    its highest position everywhere, so a headerless `.pvar` or `.bim` is read too. A non-human set within those
    bounds (a dog's file cut to contigs 1 to 25) cannot be told from a human one (docs/SCHEMA.md)."""
    declared = {contig["name"]: contig["length"] for contig in pvar.contigs or []}
    if not plink_human_set(pvar.meta, [*declared, *spans]):
        # Under a `##chrSet` `warnings_for` says so; a set numbered past 26 with none gets the past-22 warning.
        past = past_autosomes_warning([*declared, *spans]) if pvar.chr_set is None else None
        warnings += [past] if past else []
        return False
    longest = {name: max(span for span in (declared.get(name), spans.get(name)) if span is not None) for name in {*declared, *spans} if declared.get(name) is not None or name in spans}
    return _fits_human([{"name": name, "length": span} for name, span in sorted(longest.items())], warnings)


def _load_pgen_rows(
    sniffed: Sniffed,
    facet_id: str,
    source_sha256: str,
    origin: cache.Origin,
    rows_path: Path,
    psam: "pgen.Psam",
    index: int,
    header: "pgen.PgenHeader",
    pvar: "pgen.PvarHeader",
    sites: "pgen.SiteList | None" = None,
) -> Loaded:
    """Read the sample's rows once into a working parquet (with what the counts need), count them, and
    spill the `calls` frame from it. The build is read first: it places the PARs a male's haploid X and Y
    rows are read outside of (RM360). How the contigs are read is decided on every variant, a restricted
    load's too (`pgen.scan_counts`, one pass). The fileset is registered once for both passes (`pgen.registered`,
    RM380), so polars-bio parses its `.pvar` once."""
    stated, _, hint_warnings = build_from_hints(get_spec(sniffed.format), "\n".join(pvar.meta))
    contigs = pvar.contigs or []
    label, basis, label_warnings = _assembly_label(stated, contigs)
    warnings: list[str] = []
    with pgen.registered(sniffed.path, psam.iids[index]) as variants:
        scanned = pgen.scan_counts(variants.select("chrom", "start"))
        human = pgen_human(pvar, scanned.spans, warnings)
        haploid = pgen.HaploidRule.for_sample(pgen.sex_of(psam.sexes[index] if psam.sexes else None), label, human)
        info = pgen.info_columns(_pgen_fileset(sniffed)[0], pvar)
        # A restricted load flushes small row groups: a kept row holds its scan batch's buffers until written.
        row_group = SPILL_ROW_GROUP if sites is None else pgen.RESTRICTED_ROW_GROUP
        pgen.calls_rows(variants, header, pvar, human, haploid, info, sites).sink_parquet(rows_path, row_group_size=row_group)
    rows = pl.scan_parquet(rows_path)
    counts = {"unplaced": scanned.unplaced, "source_chroms": scanned.source_chroms, **pgen.stats(rows)}
    warnings = pgen.warnings_for(counts, header, pvar, haploid) + warnings
    if sites is not None:
        warnings.append(pgen.site_list_warning(rows, sites))
    spilled, _ = _spill(facet_id, pgen.to_calls_frame(rows, facet_id), empty(BLOCKS), origin)
    warnings += list(hint_warnings)
    warnings += label_warnings
    # Classes are counted at load only where every row states its REF; otherwise `resolve_ref` counts
    # them once it has read REF and derived the ALTs, over every row (RM301).
    # A restricted load's rows are the sites the caller chose: their classes are counted, and no content filter is
    # inferred from them.
    if counts["provisional"]:
        classes: dict = {}
    else:
        classes, class_warnings = _variant_classes(
            facet_id, spilled, callset.stated_content_filters(pvar.meta), callset.named_content_filter(sniffed.path.name), infer_filter=sites is None
        )
        warnings += class_warnings
    imputed_by = callset.imputation_marker(pvar.meta, list(pvar.info))
    # No read evidence: a fileset states no depth, quality or likelihood, so RM4 types it only where the
    # header names an imputation (a `.pvar` written from an imputed VCF keeps its INFO declarations).
    kind = CallsetType.IMPUTED if imputed_by else None
    logger.info("%s: callset type %s (%s)", facet_id, kind.value if kind else "unknown", imputed_by or "a PLINK 2 fileset states no read evidence")
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": sniffed.member,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": get_spec(sniffed.format).vendor,
        "sample": psam.iids[index],
        "assembly_label": label,
        "assembly_label_basis": basis.value if basis else None,
        "sorted_name_length_pairs_digest": sorted_name_length_pairs_digest(contigs) if contigs else None,
        "reference": detect_source(pvar.meta).reference if pvar.meta else None,
        "callset_type": kind.value if kind else None,
        "absence_means": callset.absence_means(kind, False).value,
        **classes,
        "contig_map": pgen.contig_map_of(counts["source_chroms"], human),
        "header_contigs": pvar.contigs,
        "dropped_fields": pgen.dropped_fields(pvar, psam),
        "ploidy_statements": pgen.ploidy_statements(psam, index),
        "derivation_inputs": None if sites is None else [{"role": pgen.SITE_LIST_ROLE, "name": None, "sha256": sites.sha256}],
    }
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return Loaded(facets=_facet_frame(facet), calls=spilled, blocks=empty(BLOCKS), warnings=tuple(warnings))


def _load_keyvalue(sniffed: Sniffed) -> Loaded:
    """PGP's freeBayes+VarScan2 key=value table: one facet per caller (SCHEMA Decision 8)."""
    source_sha256 = file_sha256(sniffed.path)
    origin = _origin(sniffed, source_sha256)
    with _work_copy(origin, "keyvalue") as work:
        return _load_keyvalue_copy(sniffed, source_sha256, origin, work / "payload.tsv")


def _load_keyvalue_copy(sniffed: Sniffed, source_sha256: str, origin: cache.Origin, copy: Path) -> Loaded:
    with open_payload(sniffed) as handle:
        head = keyvalue.copy_payload(handle, copy)
    rows = keyvalue.scan(copy)
    counts = keyvalue.stats(rows)
    shared_warnings = []
    if counts["malformed"]:
        shared_warnings.append(
            f"{counts['malformed']} row(s) whose fields do not carry the twelve fixed keys in order, or whose "
            "position is not a 32-bit count, dropped"
        )
    facets, calls_parts, warnings = [], [], list(shared_warnings)
    for index, prefix, caller in keyvalue.CALLERS:
        facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options={"caller_index": index})
        calls = keyvalue.to_calls_frame(keyvalue.caller_rows(rows, prefix), facet_id)
        spilled, _ = _spill(facet_id, calls, empty(BLOCKS), origin)
        # No header line records a filtering command here; the member's own name is read for its words only.
        # The filter comes first: a facet cut to its indels has a whole genome's floor of its own (RM4).
        classes, class_warnings = _variant_classes(facet_id, spilled, [], callset.named_content_filter(sniffed.member or sniffed.path.name))
        contig_warnings: list[str] = []
        contigs, past_22 = _contig_reading(counts["chroms"], contig_warnings)
        kind = _inferred_type(facet_id, past_22, lambda: callset.classify(spilled, ["DP"], None, _content_filter(classes)))
        facets.append(
            {
                "facet_id": facet_id,
                "source_sha256": source_sha256,
                "source_path": str(sniffed.path),
                "member": sniffed.member,
                "format_id": sniffed.format,
                "family": sniffed.family.value if sniffed.family else None,
                "vendor": get_spec(sniffed.format).vendor,
                "caller": caller,
                "callset_type": kind.value if kind else None,
                "absence_means": callset.absence_means(kind, False).value,
                **classes,
                "relation": CALLER_SPLIT,
                "assembly_label": sniffed.build,
                "assembly_label_basis": AssemblyLabelBasis.STATED.value if sniffed.build else None,
                "contig_map": contigs,
                "dropped_fields": keyvalue.dropped_fields(head),
            }
        )
        calls_parts.append(spilled)
        warnings += [f"{caller} facet: {w}" for w in [*keyvalue.warnings_for(counts, prefix), *class_warnings, *contig_warnings]]
    links = kin_links([facet["facet_id"] for facet in facets], CALLER_SPLIT)
    return _multi_facet_loaded(facets, calls_parts, [empty(BLOCKS)] * len(facets), warnings, links)


def _load_cgi(sniffed: Sniffed) -> Loaded:
    """A Complete Genomics `var` or `masterVarBeta` file: one whole-genome facet, calls and blocks."""
    source_sha256 = file_sha256(sniffed.path)
    origin = _origin(sniffed, source_sha256)
    with _work_copy(origin, "cgi") as work:
        return _load_cgi_copy(sniffed, source_sha256, origin, work / "body.tsv")


def _load_cgi_copy(sniffed: Sniffed, source_sha256: str, origin: cache.Origin, body: Path) -> Loaded:
    """Read the payload into a typed parquet copy of its rows, then make the frames one locus range at
    a time (`cgi.range_frames`), each range's rows held in memory once, and spill what the ranges wrote.

    Every step from a row to a frame row works within one locus, so the ranges give the rows the whole
    file in one plan gave; that plan held every haplotype at once (9 GB for a whole `var`) and ran a
    second time for the warning counts. The range parts are not an order: `_spill` writes the rows in
    canonical order whatever order they come in."""
    with open_payload(sniffed) as handle:
        header = cgi.copy_body(handle, body)
    typed = body.with_name("rows.parquet")
    cgi.prepare(cgi.scan(body, header), sniffed.format).sink_parquet(typed, row_group_size=SPILL_ROW_GROUP)
    body.unlink()
    rows = pl.scan_parquet(typed)
    malformed, chromosomes = pl.collect_all(
        [
            rows.select(cgi.malformed(rows).sum().alias("malformed")),
            rows.filter(~cgi.malformed(rows)).select(pl.col("chromosome").unique()),
        ]
    )
    facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options={})
    tally = cgi.Tally()
    calls_parts: list[Path] = []
    blocks_parts: list[Path] = []
    for index, (low, high) in enumerate(cgi.locus_ranges(rows, cgi.CHUNK_ROWS)):
        calls, blocks, counted = cgi.range_frames(rows.filter(cgi.in_range(low, high)).collect(), sniffed.format)
        tally.add(counted)
        calls_frame, blocks_frame = cgi.to_frames(calls.lazy(), blocks.lazy(), facet_id)
        calls_parts.append(body.with_name(f"calls-{index:05d}.parquet"))
        blocks_parts.append(body.with_name(f"blocks-{index:05d}.parquet"))
        calls_frame.collect().write_parquet(calls_parts[-1], row_group_size=SPILL_ROW_GROUP)
        blocks_frame.collect().write_parquet(blocks_parts[-1], row_group_size=SPILL_ROW_GROUP)

    warnings = []
    if malformed["malformed"][0]:
        warnings.append(f"{malformed['malformed'][0]} row(s) whose locus, begin or end is not a number, or whose end lies before its begin, dropped")
    warnings += [f"{n} locus(es) with {problem} dropped" for problem, n in sorted(tally.problems.items())]
    warnings += [f"{n} row(s) without `ad`: {reason}" for reason, n in sorted(tally.ad_withheld.items())]
    if tally.link_conflicts:
        warnings.append(f"{tally.link_conflicts} haplotype(s) whose rows name more than one hapLink left without a phase set")
    if tally.hq_out:
        warnings.append(f"{tally.hq_out} haplotype score(s) outside 0..{cgi.HQ_MAX} left out of `hq`")
    if tally.not_whole:
        warnings.append(f"{tally.not_whole} haplotype score value(s) not a whole number left out of `hq`")
    if tally.not_number:
        warnings.append(f"{tally.not_number} haplotype score value(s) not a number left out of `hq`")
    if tally.vaf_differs:
        warnings.append(f"{tally.vaf_differs} haplotype(s) whose varScoreVAF differs from the varScoreEAF read into `hq`")
    if tally.uniform_types.get("PAR-called-in-X"):
        warnings.append(f"{tally.uniform_types['PAR-called-in-X']} chrY stretch(es) called on chrX (PAR-called-in-X) kept as no-call blocks")

    spilled, spilled_blocks = _spill(facet_id, pl.scan_parquet(calls_parts), pl.scan_parquet(blocks_parts), origin)
    # Unanchored alleles (`""`) count as indels; the member's own name is read for its words only.
    classes, class_warnings = _variant_classes(facet_id, spilled, [], callset.named_content_filter(sniffed.member or sniffed.path.name))
    warnings += class_warnings
    contigs, past_22 = _contig_reading(chromosomes["chromosome"].to_list(), warnings)
    if cgi.states_whole_genome(header):
        # Stated, so it stands whatever the contigs, as a VCF header's stated type does (RM357).
        kind: CallsetType | None = CallsetType.WGS
    else:
        # The header is silent (28 of 250 PGP-HMS files have no #TITLE): the rows say, as for a VCF (RM4).
        kind = _inferred_type(facet_id, past_22, lambda: callset.classify(spilled, list(cgi.READ_EVIDENCE), None, _content_filter(classes)))
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": sniffed.member,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": get_spec(sniffed.format).vendor,
        "caller": cgi.CALLER,
        "caller_version": header.first("SOFTWARE_VERSION"),
        "sample": header.first("ASSEMBLY_ID"),
        "assembly_label": sniffed.build,
        "assembly_label_basis": AssemblyLabelBasis.STATED.value if sniffed.build else None,
        "callset_type": kind.value if kind else None,
        # The files tile the genome in ref and no-call blocks, whatever the type (Decision 4).
        "absence_means": AbsenceMeans.BLOCKS.value,
        **classes,
        "contig_map": contigs,
        "dropped_fields": cgi.dropped_fields(sniffed.format, header),
    }
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return Loaded(
        facets=_facet_frame(facet),
        calls=spilled,
        blocks=spilled_blocks,
        warnings=tuple(warnings),
    )


FRAMES_LAYOUT = 1
"""How a load spill's files hold the rows, a key in its manifest and in its generation's key: 1 is the
rows in canonical order, in parts of whole contigs (`canonical_parts`), which the frames read as they
are (F27). A spill without the key held each frame unsorted in one file, sorted one contig at a time on
every read. Its generation key lacks the key, so no run of this version finds it. The sweep removes
such an entry once it is unused past the grace period, but only while its manifest still lacks the key:
a load of this version into the same entry rewrites the manifest with the current versions, so the
old generation then stays beside the new one, costing disk only, until `clear_cache` removes the
entry. `cache.SPILL_LAYOUT`, which every derived step's spill carries
too, is not what changed: bumping it would retire their spills as well."""

_FRAMES_VERSIONS = {"SCHEMA_VERSION": SCHEMA_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "FRAMES_LAYOUT": FRAMES_LAYOUT}
"""The version keys of a load spill, in its cache manifest."""

WORK_VERSION = 1
"""How a loader's working copy of a payload is written (`keyvalue/`, `cgi/`); a key in its manifest."""

_WORK_VERSIONS = {"WORK_VERSION": WORK_VERSION}


def _origin(sniffed: Sniffed, source_sha256: str) -> cache.Origin:
    return cache.Origin(source_sha256=source_sha256, source_path=str(sniffed.path.resolve()), member=sniffed.member)


@contextmanager
def _work_copy(origin: cache.Origin, directory: str) -> Iterator[Path]:
    """A cache entry for one source's decompressed payload while a loader reads it, under the entry's
    lock and in the index (kind `work_copy`), so `clear_cache(source)` finds a copy a dead loader left.

    The copy is a whole genome and no frame reads it once the rows are spilled, so its files go when
    the block ends, whether the load succeeded or not; the manifest stays, with size 0.
    """
    entry = cache_dir() / directory / hashlib.sha256(f"{origin.source_sha256}!{origin.member}".encode()).hexdigest()[:32]
    with cache.writing(entry, cache.WORK_COPY, _WORK_VERSIONS, origin):
        entry.mkdir(parents=True, exist_ok=True)
        try:
            yield entry
        finally:
            for leftover in entry.iterdir():
                leftover.unlink()


def _spill(facet_id: str, calls: pl.LazyFrame, blocks: pl.LazyFrame, origin: cache.Origin) -> tuple[pl.LazyFrame, pl.LazyFrame]:
    """Spill a facet's rows (`_spill_files`) and return scans of the calls and the blocks, each in
    canonical order as it is read."""
    calls_parts, blocks_parts = _spill_files(facet_id, calls, blocks, origin)
    return pl.scan_parquet(calls_parts), pl.scan_parquet(blocks_parts)


def _spill_files(facet_id: str, calls: pl.LazyFrame, blocks: pl.LazyFrame, origin: cache.Origin) -> tuple[list[Path], list[Path]]:
    """Write a facet's `calls` and `blocks` to parquet in canonical order, as a generation of
    `frames/<facet_id>-<SCHEMA_VERSION>/` (`just_vcf.cache.Spill`), and return each frame's part files
    in reading order.

    A global sort holds every column in memory (11 GB for a 6.4M-call VCF), so the rows are first sunk
    unsorted in one streaming pass, then sorted a part at a time (`canonical_parts`). The frames scan
    the parts as they are: no sort runs when they are read (F27), where one sort per contig used to run
    on every read. The generation is named by the unsorted bytes and `FRAMES_LAYOUT`: the same rows
    sink to the same bytes, so a load run again finds the generation an earlier one committed, skips
    the sort and leaves its files as they are, and the frames that earlier `Loaded` returned keep
    reading them. Rejected: reusing a complete spill by its `facet_id` without writing, which would
    skip the sink but hand a load the rows an earlier version of the loader wrote whenever a loader
    fix does not bump `SCHEMA_VERSION`.
    """
    entry = cache_dir() / "frames" / f"{facet_id}-{SCHEMA_VERSION}"
    with cache.spilling(entry, cache.FRAMES_SPILL, _FRAMES_VERSIONS, origin.model_copy(update={"facet_id": facet_id}), ("calls", "blocks")) as spill:
        staged_calls, staged_blocks = spill.stage / "calls.parquet", spill.stage / "blocks.parquet"
        sink_parquets([(calls, staged_calls, SPILL_ROW_GROUP), (blocks, staged_blocks, SPILL_ROW_GROUP)])
        key = spill.key([staged_calls, staged_blocks], {"facet_id": facet_id})
        done = spill.find(key)
        if done is None:
            parts = {"calls": canonical_parts(staged_calls, "calls"), "blocks": canonical_parts(staged_blocks, "blocks")}
            staged_calls.unlink()
            staged_blocks.unlink()
            done = spill.commit(key, parts, [])
    return done.files("calls"), done.files("blocks")


def sink_parquets(sinks: Sequence[tuple[pl.LazyFrame, Path, int | None]]) -> None:
    """Sink each `(frame, path, row_group_size)` to parquet: together in one streaming run on polars 2, one
    after the other on polars 1.x, where the joint run can wait forever (`_JOINT_SINKS`). `None` is polars'
    own row group size. `_spill_files` and `store`'s facet writes sink through it."""
    if _JOINT_SINKS:
        pl.collect_all([frame.sink_parquet(path, row_group_size=size, lazy=True) for frame, path, size in sinks])
        return
    for frame, path, size in sinks:
        frame.sink_parquet(path, row_group_size=size)


def canonical_batches(counts: dict[str, int]) -> list[list[str]]:
    """The contigs of a frame grouped as a spill's parts hold them, given each contig's row count: whole
    contigs, consecutive in canonical contig order, up to `SPILL_PART_ROWS` rows per group unless one
    contig alone has more. `canonical_parts` writes `load`'s and `rejoin_split`'s spills by it, and
    `resolve_ref`, `normalize` and `liftover` read and write theirs a group at a time by it (F24)."""
    ordered = sorted(counts, key=lambda c: (CONTIG_RANK.get(c, len(CONTIG_RANK)), c))
    return [[ordered[i] for i in group] for group in bounded_groups([counts[chrom] for chrom in ordered])]


def bounded_groups(sizes: list[int]) -> list[list[int]]:
    """The indices of `sizes` cut into groups of consecutive items, each up to `SPILL_PART_ROWS` rows
    unless one item alone has more: the rule `canonical_batches` groups contigs by. `mint_vrs_ids`
    groups its input's runs of one contig by it, in row order (F24)."""
    groups: list[list[int]] = []
    held = 0
    for index, size in enumerate(sizes):
        if groups and held + size <= SPILL_PART_ROWS:
            groups[-1].append(index)
            held += size
        else:
            groups.append([index])
            held = size
    return groups


def canonical_parts(staged: Path, name: str) -> list[Path]:
    """The rows of one unsorted spilled frame, written beside it as `<name>-<n>.parquet` parts in
    canonical order (`canonical_order`): whole contigs per part, consecutive in canonical contig order,
    up to `SPILL_PART_ROWS` rows unless one contig alone has more.

    Each part is filtered from the staged file and written, one at a time. A part whose rows are already in
    canonical order (`in_canonical_order`: a sorted VCF, a `.pvar` in PLINK's order) streams from the staged
    file to its part, so memory holds its sort keys only; any other part is sorted in memory, which holds
    the part (RM372: a contig of 6.7M rows held 5 GB or more). Rows with no `chrom` are left out, as the
    per-contig read before this did. A frame with no rows is one empty part, so its scan keeps the staged
    file's schema. `load`'s spill and `rejoin_split`'s are written through it.
    """
    scan = pl.scan_parquet(staged)
    batches = canonical_batches(dict(scan.group_by("chrom").len().drop_nulls("chrom").collect().iter_rows()))
    if not batches:
        part = staged.with_name(f"{name}-00000.parquet")
        scan.clear().collect().write_parquet(part)
        return [part]
    parts = []
    for index, batch in enumerate(batches):
        part = staged.with_name(f"{name}-{index:05d}.parquet")
        rows = scan.filter(pl.col("chrom") == batch[0]) if len(batch) == 1 else scan.filter(pl.col("chrom").is_in(batch))
        if in_canonical_order(rows):
            rows.sink_parquet(part, row_group_size=SPILL_ROW_GROUP)
        else:
            canonical_order(rows).collect().write_parquet(part, row_group_size=SPILL_ROW_GROUP)
        parts.append(part)
    return parts


def in_canonical_order(rows: pl.LazyFrame) -> bool:
    """Whether `rows` are already in `canonical_order`: their sort keys (`schema.canonical_keys`) sorted as it sorts
    them, stably, leave every row where it is. Only the keys and a row index are held, never the other columns."""
    keys = canonical_keys(rows.collect_schema().names())
    order = rows.with_row_index("_row").sort(keys, nulls_last=True, maintain_order=True)
    return bool(order.select((pl.col("_row").cast(pl.UInt64) == pl.int_range(pl.len(), dtype=pl.UInt64)).all()).collect().item())


def _multi_facet_loaded(
    facets: list[dict], calls: list[pl.LazyFrame], blocks: list[pl.LazyFrame], warnings: list[str], links: pl.LazyFrame
) -> Loaded:
    """One `Loaded` from several facets of one source, in `facet_id` order, with the links between them."""
    order = sorted(range(len(facets)), key=lambda i: facets[i]["facet_id"])
    for warning in warnings:
        logger.warning("%s: %s", facets[order[0]]["facet_id"], warning)
    return Loaded(
        facets=pl.concat([_facet_frame(facets[i]) for i in order], how="vertical"),
        calls=_concat([calls[i] for i in order]),
        blocks=_concat([blocks[i] for i in order]),
        links=links,
        warnings=tuple(warnings),
    )


def _chip(format_id: str, data: bytes, calls: pl.DataFrame, warnings: list[str]) -> dict:
    """The facet's `chip` and `chip_basis` (RM4), with a warning line for every answer but a statement
    or a format with no rule."""
    found = detect_chip(format_id, header_lines(data), calls)
    if found.outcome is ChipOutcome.INFERRED:
        warnings.append(f"chip inferred from the rows as {found.chip}: {found.reason}")
    elif found.outcome not in (ChipOutcome.STATED, ChipOutcome.NO_RULE):
        warnings.append(f"chip unknown: {found.reason}")
    if not found:
        return {}
    return {"chip": found.chip, "chip_basis": found.basis.value if found.basis else None}


def _sibling_build(sniffed: Sniffed) -> str | None:
    """The build a metadata member beside this one in the same archive states (deCODEme's info file)."""
    stated = sorted({m.build for m in sniffed.members if m.family is Family.METADATA and m.build})
    return stated[0] if len(stated) == 1 else None


def _array_facet(
    sniffed: Sniffed,
    calls: pl.DataFrame,
    warnings: list[str],
    *,
    build: str | None,
    options: dict,
    extra: dict,
    plink_codes: bool = True,
) -> tuple[dict, pl.LazyFrame]:
    """One facet of a genotype table: an array-like facet row and its calls, in canonical order; a warning
    on its contigs goes to `warnings`."""
    source_sha256 = file_sha256(sniffed.path)
    facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options=options)
    callset = (
        CallsetType.IMPUTED
        if sniffed.format in _IMPUTED_FORMATS
        else None
        if sniffed.format in _UNKNOWN_CALLSET_FORMATS
        else CallsetType.ARRAY
    )
    spec_vendor = get_spec(sniffed.format).vendor
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": sniffed.member,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": None if spec_vendor == "unknown" else spec_vendor,
        "assembly_label": build,
        "assembly_label_basis": AssemblyLabelBasis.STATED.value if build else None,
        "callset_type": callset.value if callset else None,
        "absence_means": AbsenceMeans.UNKNOWN.value,
        # An array export's 23 to 26 are PLINK's codes, as its rows were read (`text.chrom_columns`); a sequenced
        # table's are not (`table.SEQUENCED`).
        "contig_map": _contigs(calls["source_chrom"].unique().to_list(), warnings, plink_codes=plink_codes),
        **{name: value for name, value in extra.items() if value is not None},
    }
    return facet, canonical_order(rsid_table.to_calls_frame(calls, facet_id))


def _array_loaded(sniffed: Sniffed, facet: tuple[dict, pl.LazyFrame], warnings: list[str]) -> Loaded:
    """The three frames of a genotype table holding one facet: the facet, its calls, no blocks."""
    row, calls = facet
    for warning in warnings:
        logger.warning("%s: %s", row["facet_id"], warning)
    return Loaded(facets=_facet_frame(row), calls=calls, blocks=empty(BLOCKS), warnings=tuple(warnings))


def _contigs(source_names: list[str], warnings: list[str], *, plink_codes: bool = False, declared: Sequence[str] = ()) -> list[dict[str, str]]:
    """The facet's `contig_map` (read with `plink_codes` as the rows were), and `past_autosomes_warning`
    appended to `warnings` where a contig of the rows or of the header (`declared`, read alike) is numbered
    past 22: such a file is no human genome, and is never read as one silently (RM357, S13)."""
    return _contig_reading(source_names, warnings, plink_codes=plink_codes, declared=declared)[0]


_PLINK_VCF_WARNING = (
    "contigs 23 to 26 (chr23 to chr26 under --output-chr chr26) read as PLINK's codes for X, Y, XY and MT: the header's "
    "##source names PLINK, which numbers them so by default (PLINK 1.9) or under --output-chr 26, and declares no ##chrSet, "
    "so the chromosome set is human's"
)
"""The one warning of a VCF read with PLINK's codes (`schema.plink_numbered_vcf`): the reading is the header's, so it is
said, where a code was read (`schema.reads_plink_codes`); a PLINK 2 file that names X, Y and MT, its default, gets none."""


def _fits_human(contigs: list[dict], warnings: list[str]) -> bool:
    """Whether a PLINK header's coded contigs fit the human ones their codes number: False, with one warning, where a
    stated length is longer than any human X, Y or MT (`assembly.codes_longer_than_human`, RM368), so the set is no
    human one and every contig stays as named."""
    longer = codes_longer_than_human({contig["name"]: contig["length"] for contig in contigs})
    if longer:
        warnings.append(_NOT_HUMAN_LENGTHS.format(names=", ".join(longer)))
    return not longer


_NOT_HUMAN_LENGTHS = (
    "PLINK's codes not read: contig(s) {names} longer than any human contig the code numbers (X, Y, XY or MT), so the "
    "chromosome set is not human's and every contig stays as named"
)
"""The warning of a PLINK file whose coded contigs are too long to be human (`_fits_human`, `pgen_human`)."""


def _read_contigs(contigs: list[dict], plink_codes: bool) -> list[dict]:
    """A header's `##contig` lines named as the rows are read (`plink_codes`), for what reads a human genome's
    layout from them (`_assembly_label`); the facet's `header_contigs` keep the names as written."""
    return [{**contig, "name": canonical_chrom(contig["name"], plink_codes=True)} for contig in contigs] if plink_codes else contigs


def _inferred_type(facet_id: str, past_22: bool, classify: Callable[[], "callset.CallsetInference"]) -> CallsetType | None:
    """The callset type RM4 infers from the rows (`classify`), or None, uninferred, where a contig is numbered past 22:
    the rules count a human genome's autosomes and span, which do not describe such a file (RM357, RM364). For the
    loaders whose type only the rows give; `past_autosomes_warning` has said why."""
    if past_22:
        logger.info("%s: callset type unknown (contigs numbered past 22: not inferred)", facet_id)
        return None
    inference = classify()
    logger.info("%s: callset type %s (%s)", facet_id, inference.callset_type.value if inference else "unknown", inference.reason)
    return inference.callset_type


def _contig_reading(
    source_names: list[str], warnings: list[str], *, plink_codes: bool = False, declared: Sequence[str] = ()
) -> tuple[list[dict[str, str]], bool]:
    """`_contigs`, and whether a contig is numbered past 22: where one is, the callset type is not inferred
    (the rules count a human genome's autosomes and span), and a type the file states stands (RM357)."""
    mapping = contig_map(source_names, plink_codes=plink_codes)
    chroms = [*(entry["chrom"] for entry in mapping), *(canonical_chrom(name, plink_codes=plink_codes) for name in declared)]
    warning = past_autosomes_warning(chroms)
    if warning is not None:
        warnings.append(warning)
    return mapping, warning is not None


def _facet_frame(facet: dict) -> pl.LazyFrame:
    """One `facets` row from the columns a loader knows; every other column null."""
    return pl.LazyFrame([facet], schema={name: FACETS[name] for name in facet}).select(
        [pl.col(name) if name in facet else pl.lit(None, dtype=dtype).alias(name) for name, dtype in FACETS.items()]
    )


def vcf_samples(source: Path | str | Sniffed) -> list[str]:
    """The sample names of a VCF (or a VCF Zarr store), in file order. They can be real names: treat them
    as identifying."""
    sniffed = source if isinstance(source, Sniffed) else sniff(Path(source))
    if sniffed and sniffed.format in vcf_zarr.FORMATS:
        return vcf_zarr.samples(_zarr_store(sniffed))
    if not sniffed or sniffed.format not in vcf.FORMATS:
        raise UnsupportedFormatError(sniffed)
    if sniffed.format == vcf.BCF:
        with open_payload(sniffed) as handle:
            return vcf.read_bcf_header(handle)[0].samples
    with _vcf_text(sniffed, *_text_head(sniffed)) as handle:
        return vcf.read_header(handle)[0].samples


def _text_head(sniffed: Sniffed) -> tuple[bool, bool]:
    """Whether a text VCF's payload opens with a UTF-8 BOM (RM298), and whether what follows it was
    re-saved by a spreadsheet (F7), from the head of the payload."""
    with open_payload(sniffed) as handle:
        head = handle.read(vcf.RESAVE_HEAD_BYTES)
    return head.startswith(vcf.UTF8_BOM), vcf.is_resaved(head.removeprefix(vcf.UTF8_BOM))


@contextmanager
def _vcf_text(sniffed: Sniffed, bom: bool, resaved: bool) -> Iterator[BinaryIO]:
    """A text VCF's payload, read from past its UTF-8 BOM where `bom` (RM298), with a spreadsheet's
    re-save undone where `resaved` (F7). The undoing stream is closed before the payload, on every exit
    (RM290)."""
    with open_payload(sniffed) as handle:
        if bom:
            handle.read(len(vcf.UTF8_BOM))
        if not resaved:
            yield handle
            return
        with vcf.undo_resave(handle) as undone:
            yield undone


def table_samples(source: Path | str | Sniffed) -> list[str]:
    """The sample ids of a genotype table with a sample column (an Illumina Final Report, Color), in
    the order they first appear; `[]` for a table format without one. They can be real names: treat
    them as identifying."""
    sniffed = source if isinstance(source, Sniffed) else sniff(Path(source))
    if not sniffed or sniffed.format not in table.FORMATS:
        raise UnsupportedFormatError(sniffed)
    with open_payload(sniffed) as handle:
        data = handle.read()
    return table.samples(data, table.spec_for(sniffed.format))


def _load_vcf(sniffed: Sniffed, sample: str | None, keep: tuple[str, ...] = ()) -> Loaded:
    binary = sniffed.format == vcf.BCF
    if binary:
        with open_payload(sniffed) as handle:
            header, first_record = vcf.read_bcf_header(handle)
        data: list[bytes] = []
    else:
        bom, resaved = _text_head(sniffed)
        with _vcf_text(sniffed, bom, resaved) as handle:
            header, data = vcf.read_header(handle)
        header.bom, header.resaved = bom, resaved
        first_record = data[0] if data else None
    header.keep = tuple(vcf.header_name(name) for name in keep)
    if markers := [vcf.keep_name(name) for name in header.keep if name.startswith("INFO/") and name.split("/", 1)[1] in header.split_markers]:
        raise vcf.KeepFieldsError(f"keep_fields: {', '.join(repr(name) for name in markers)} marks a split record in this file, which calls.split_signal carries")
    warnings: list[str] = []
    if sniffed.format == vcf.FREEBAYES_VARSCAN2:
        # One person, two callers (SCHEMA Decision 8): one facet per caller, whatever the columns.
        parts = vcf.caller_parts(header, data)
    else:
        if len(header.samples) > 1 and sample is None:
            raise vcf.MultiSampleError(
                f"{sniffed.path}: {len(header.samples)} samples; pass sample= to load one "
                "(just_vcf.vcf_samples lists them)"
            )
        if sample is not None and sample not in header.samples:
            raise vcf.MultiSampleError(f"{sniffed.path}: the requested sample is not in the file")
        if not header.samples:
            raise vcf.NoSampleError(f"{sniffed.path}: a sites-only VCF, with no sample column to load")
        chosen = sample if sample is not None else header.samples[0]
        parts = [vcf.Part(sample=chosen, options={"sample_index": header.samples.index(chosen)})]

    missing = vcf.undeclared_keys(header, data)
    if missing:
        warnings.append(f"key(s) used but not declared, declared by the loader: {', '.join(missing)}")
        vcf.declare(header, missing)
    if undeclared := vcf.undeclared_kept(header):
        warnings.append(
            "keep_fields: key(s) the header does not declare, all null in extra (polars-bio reads no undeclared key, P1): "
            + ", ".join(vcf.keep_name(name) for name in undeclared)
        )
    if unfollowable := vcf.unfollowable_kept(header):
        warnings.append(
            "keep_fields: key(s) declared in a way polars-bio cannot read, not carried (null in extra, listed in dropped_fields): "
            + ", ".join(f"{vcf.keep_name(name)} ({reason})" for name, reason in unfollowable.items())
        )
    if "GT" not in header.format:
        # polars-bio drops an undeclared key (P1), so a GT first used past the rows read ahead is not read either.
        warnings.append(
            "no GT: the header declares none and the records read ahead use none, so no record's genotype is read "
            "(gt is null, unknown, on every row)"
        )
    if unfit := vcf.unfit_keys(header):
        warnings.append(
            "FORMAT key(s) declared with a Number that is not one value per allele, genotype or GT allele, not carried: "
            + ", ".join(f"{key} (Number={number})" for key, number in sorted(unfit.items()))
        )
    if refused := vcf.refused_types(header):
        version = header.version_tuple
        reserved = vcf.RESERVED_TYPES[version]
        warnings.append(
            f"key(s) declared with a Type VCF {version[0]}.{version[1]} reserves otherwise, which polars-bio refuses, not carried: "
            + ", ".join(f"{name} (Type={kind}, {version[0]}.{version[1]} reserves {reserved[name]})" for name, kind in sorted(refused.items()))
        )
    if gt_type := vcf.retyped_gt(header):
        if binary:
            # A BCF is read as stored, and polars-bio refuses its header for such a GT (under 4.3+ with an
            # "invalid record" that names nothing); no copy can declare it String without re-encoding the records.
            raise vcf.HeaderRefused(
                f"{sniffed.path}: a BCF declaring FORMAT/GT Type={gt_type}, which VCF reserves String: polars-bio "
                "refuses its header, and a BCF is read as stored, with no copy to declare it String"
            )
        warnings.append(
            f"FORMAT/GT declared Type={gt_type}, which VCF reserves String: its values are read as the genotypes "
            "they are written as, through a copy declaring Type=String"
        )
    # A BCF's Float is its stored value, read as it is; a key not carried is named by its own warning.
    if not binary and (whole_as_text := sorted(vcf.retyped_whole(header) - vcf.left_out_of_copy(header))):
        warnings.append(
            "integer key(s) declared Type=Float, which polars-bio reads as a 32-bit float that rounds a written "
            "fraction away: read as text through a copy declaring Type=String, a whole number kept and any other "
            "value left out and counted: " + ", ".join(f"{name} (Type={header.types[name]})" for name in whole_as_text)
        )
    if typed_otherwise := vcf.text_keys_typed_otherwise(header):
        warnings.append(
            "text key(s) declared with a Type other than String, which does not hold their values, not carried: "
            + ", ".join(f"{name} (Type={kind}, VCF reserves String)" for name, kind in sorted(typed_otherwise.items()))
        )
    any_number = vcf.any_number_keys(header)
    if by_allele := [key for key in any_number if header.format[key] in vcf.READ_AS_ANY_NUMBER]:
        warnings.append(
            "FORMAT key(s) declared Number=P, which polars-bio refuses (P10), read through a copy declaring "
            f"Number=. with each value's count checked against GT: {', '.join(by_allele)}"
        )
    if one_value := [key for key in any_number if key not in by_allele]:
        warnings.append(
            "phase-set-list key(s) declared Number=1, which VCF defines as one value per GT allele (Number=P), "
            f"read through a copy declaring Number=. with each value's count checked against GT and PSL: {', '.join(one_value)}"
        )
    if not header.meta:
        warnings.append(
            "no meta lines: read under a synthesised header (##fileformat=VCFv4.2 and the carried keys the "
            "rows use); the file states no VCF version, no contigs and no build"
        )
    elif not header.format_first:
        warnings.append("##fileformat was not the first line; the header was reordered for reading")
    if header.resaved:
        warnings.append(
            "the file was re-saved by a spreadsheet (quoted fields, padded meta lines or bare-CR line ends): read "
            "with the quoting undone; a value whose text the spreadsheet rewrote (a number's trailing zeros) "
            "cannot be told"
        )
    if header.hashed_column_line:
        hashed_meta = sum(1 for line in header.meta if line.startswith("###"))
        warnings.append(
            "the column line is written ##CHROM (one # too many); read as the column line. "
            f"{hashed_meta} meta line(s) starting ### are meta lines with a key starting #, kept as written "
            "and not read as declarations (no ##contig or ##FORMAT is taken from them)"
        )
    source_sha256 = file_sha256(sniffed.path)
    copy = cache_dir() / "vcf" / hashlib.sha256(f"{source_sha256}!{sniffed.member}!{vcf.REWRITE_VERSION}".encode()).hexdigest()[:32]
    origin = cache.Origin(source_sha256=source_sha256, source_path=str(sniffed.path.resolve()), member=sniffed.member)
    source = detect_source(header.meta, get_spec(sniffed.format).vendor)
    warnings += source.warnings
    gl_phred = source.caller == "CGAPipeline"
    # The caller line, not the format id: an upload that lost `##center` sniffs as `vcf` and is still
    # CGAPipeline's VCF, as the GL rule above reads it.
    omitted_called_reference = source.caller in callset.REFERENCE_BY_OMISSION_CALLERS
    if gl_phred:
        warnings.append("CGAPipeline writes GL in phred units (GQ is the gap between the two best): read as GL / 10")
    if (header.version_tuple or (0, 0)) >= (4, 4):
        warnings.append("VCF 4.4+: polars-bio drops a leading GT phase indicator (P4), so phased[0] and source_gt are withheld "
            "(phased[0] is read where PSL names the first slot's set)")
    versions = {caller.name: caller.version for caller in source.callers}
    stated = sniffed.build
    if binary:
        # `sniff` stops at a BCF's magic bytes, so the header's build lines are read here, by the same
        # hints as a text VCF's.
        stated, _, hint_warnings = build_from_hints(get_spec("vcf"), "\n".join(header.meta))
        warnings += list(hint_warnings)
    # RM364: a VCF PLINK wrote for a human genome names X, Y, XY and MT 23 to 26 (PLINK 1.9 by default).
    plink_header = plink_numbered_vcf(header.meta, [contig["name"] for contig in header.contigs]) and _fits_human(header.contigs, warnings)
    label, basis, label_warnings = _assembly_label(stated, _read_contigs(header.contigs, plink_header))
    warnings += label_warnings
    # RM332: a caller run on a hard-masked GRCh38 edition saw `N` over its masked spans, so its silence
    # there is no call, not reference. Only what the header states decides it (`masked.masking`).
    masks = masked.masking(
        source.reference, _read_contigs(header.contigs, plink_header), label, lifted=any(step.role == "lift" for step in source.steps), disputed=source.reference_disputed
    )
    warnings += masks.warnings
    stated_filters = callset.stated_content_filters(header.meta)
    # The member's own name inside an archive; the name is read for its words and never logged.
    named_filter = callset.named_content_filter(sniffed.member or sniffed.path.name)

    facets: list[dict] = []
    facet_stats: list[dict] = []
    calls_parts: list[pl.LazyFrame] = []
    blocks_parts: list[pl.LazyFrame] = []
    # Each kept key some part read, with its declaration, taken as that part's read is done: a later
    # part's retry leaves a key out of the shared header (`Header.unparsed`), not out of the parts that
    # read it before, whose rows keep its values.
    declared: dict[str, ExtraDeclaration] = {}
    for part in parts:
        part_warnings: list[str] = []
        facet_id = _facet_id(source_sha256, sniffed.member, sniffed.format, options=part.options)
        # Every read of the records (the first-record check, the stats pass, the spill) is where a
        # damaged block fails: named here, with the facet, before any lazy frame is handed out.
        with _damage_named(sniffed, facet_id, source_sha256):
            if binary:
                # A BCF declares every key it uses, and its header cannot be rewritten without re-encoding
                # the records, so a refusal from polars-bio is final here.
                path = vcf.readable_bcf_path(sniffed.path, sniffed.layers, lambda: open_payload(sniffed), copy, origin)
                records, stats = vcf.read_part(
                    path, header, part, first_record, _read_sha256(path, sniffed, source_sha256), _facet_origin(origin, facet_id)
                )
            else:
                records, stats = _read_text_records(sniffed, header, missing, data, copy, origin, part, part_warnings, facet_id)
            # A part whose rows name a contig past 26 the header did not declare is no human PLINK file either.
            plink = plink_header and plink_numbered_vcf(header.meta, stats["chroms"])
            calls, blocks, row_warnings = vcf.to_rows(
                records, header, stats, text_gt=not binary, gl_phred=gl_phred, plink_codes=plink, absent=vcf.absent_columns(header, part.info)
            )
            part_warnings += row_warnings
            for declaration in vcf.kept_declarations(header) if header.keep else ():
                declared.setdefault(declaration.name, declaration)

            calls_frame, blocks_frame = vcf.to_frames(calls, blocks, facet_id)
            # Where the facet's silence may read as reference (no blocks of its own, or a producer that
            # omits what it called reference), its masked spans become no-call blocks, spilled and sorted
            # with the rest. A gVCF's silence outside its blocks is unknown already: nothing is added.
            masked_here = bool(masks.contigs) and (not stats["any_block"] or omitted_called_reference) and source.callset_type in (None, CallsetType.WGS)
            if masked_here:
                blocks_frame = pl.concat([blocks_frame, masked.masked_blocks(masks.masks, facet_id)])
            # Spilled in canonical order a part at a time, never with a global sort (`_spill_files`).
            calls_paths, blocks_paths = _spill_files(facet_id, calls_frame, blocks_frame, origin)
        if stats.get("unsourced"):
            # The file's, not a caller's: no caller prefix (Decision 8).
            warnings.append(
                f"{stats['unsourced']} record(s) whose INFO/SF names no caller of the merge (no SF, or no "
                "##sourceFiles index) left out: they belong to no caller's facet"
            )
        spilled = pl.scan_parquet(calls_paths)
        if masked_here:
            inside = masked.rows_inside(spilled, masks.masks)
            part_warnings.append(
                f"{masks.spans} hard-masked span(s) of the {masks.edition} on {', '.join(masks.contigs)} ({masks.bases:,} bases), "
                "where the caller saw N, read as no_call blocks"
                + (f"; {inside} call row(s) reach into them and stand, since a row answers before a block" if inside else "")
            )
        flagged, marker_rows = vcf.split_groups(spilled, stats["ploidy_max"] or 1)
        part_warnings += vcf.split_warnings(flagged, marker_rows, header)
        # The filter comes first: a facet cut to its indels has a whole genome's floor of its own (RM4).
        # An array the header states gets none (RM303): a chip is mostly SNV probes, which is no cut.
        classes, class_warnings = _variant_classes(
            facet_id, spilled, stated_filters, named_filter, infer_filter=source.callset_type is not CallsetType.ARRAY
        )
        part_warnings += class_warnings
        contigs, past_22 = _contig_reading(stats["chroms"], part_warnings, plink_codes=plink, declared=[contig["name"] for contig in header.contigs])
        if plink and reads_plink_codes(contigs):
            part_warnings.append(_PLINK_VCF_WARNING)
        if source.callset_type:
            kind = source.callset_type
        elif past_22:
            # The inference counts a human genome's autosomes and spans: it does not describe a genome numbered
            # past 22, so the type is withheld, and absence with it (RM357); `_contigs`' warning says so. A type the
            # header states stands.
            kind = None
        else:
            imputed_by = callset.imputation_marker(header.meta, list(header.info))
            inference = callset.classify(spilled, list(header.format), imputed_by, _content_filter(classes))
            logger.info("%s: callset type %s (%s)", facet_id, inference.callset_type.value if inference else "unknown", inference.reason)
            kind = inference.callset_type if inference else None
        if omitted_called_reference and kind is not CallsetType.WGS:
            part_warnings.append(
                f"{source.caller} leaves out the positions it called reference, but the rows do not show a whole genome "
                f"(callset type {kind.value if kind else 'unknown'}): absence is not read as reference"
            )
        caller = part.caller if part.split else source.caller
        # After the read: a retry may have left GL or PL out (`Header.unparsed`).
        likelihoods = vcf.gl_source(header)
        facets.append(
            {
                "facet_id": facet_id,
                "source_sha256": source_sha256,
                "source_path": str(sniffed.path),
                "member": sniffed.member,
                "format_id": sniffed.format,
                "family": sniffed.family.value if sniffed.family else None,
                "vendor": source.vendor,
                "caller": caller,
                "caller_version": versions.get(caller) if part.split else source.caller_version,
                "ploidy_statements": source.ploidy_statements,
                # What the header states (array or imputed content) wins; RM4 infers the rest from the rows.
                "callset_type": kind.value if kind else None,
                "phasing_method": source.phasing_method,
                "reference": source.reference,
                "aligner": source.aligner,
                "aligner_version": source.aligner_version,
                "method_steps": [step.as_row() for step in source.steps],
                "relation": CALLER_SPLIT if part.split else None,
                "sample": part.sample,
                "assembly_label": label,
                "assembly_label_basis": basis.value if basis else None,
                "sorted_name_length_pairs_digest": sorted_name_length_pairs_digest(header.contigs),
                # A one-column merge facet holds only the sites its caller alone found: absent there is unknown.
                "absence_means": (
                    AbsenceMeans.UNKNOWN
                    if part.sf_alone
                    else callset.absence_means(kind, stats["any_block"], omitted_called_reference=omitted_called_reference)
                ).value,
                **classes,
                "contig_map": contigs,
                "header_contigs": header.contigs,
                "vcf_version": header.version,
                "sample_meta": header.sample_meta,
                "dropped_fields": vcf.dropped_fields(header, data),
                "split_marker": ",".join(sorted(header.split_markers)) if marker_rows else None,
                "gl_source": likelihoods.value if likelihoods else None,
            }
        )
        # The flagged positions join above the scan, so a filter still reaches the parquet files.
        calls_parts.append(vcf.with_split_groups(spilled, flagged))
        blocks_parts.append(pl.scan_parquet(blocks_paths))
        if part.sf_alone:
            shared = facet_stats[0].get("shared_sources", 0)
            part_warnings.append(
                f"one data column: at the {shared} site(s) another caller also found, the merge kept that caller's "
                "genotype, so this facet holds only the sites it alone found; absent here is unknown"
            )
        facet_stats.append(stats)
        warnings += [f"{part.caller or 'unnamed caller'} facet: {w}" if part.split else w for w in part_warnings]

    order = sorted(range(len(facets)), key=lambda i: facets[i]["facet_id"])
    frame = pl.LazyFrame([facets[i] for i in order], schema={name: FACETS[name] for name in facets[0]}).select(
        [pl.col(name) if name in facets[0] else pl.lit(None, dtype=dtype).alias(name) for name, dtype in FACETS.items()]
    )
    for warning in warnings:
        logger.warning("%s: %s", facets[order[0]]["facet_id"], warning)
    return Loaded(
        facets=frame,
        calls=_concat([calls_parts[i] for i in order]),
        blocks=_concat([blocks_parts[i] for i in order]),
        links=kin_links([facets[i]["facet_id"] for i in order if facets[i]["relation"] == CALLER_SPLIT], CALLER_SPLIT),
        warnings=tuple(warnings),
        # Sorted by name, as `extra`'s fields are; a key no part read has none.
        extra_declarations=tuple(declared[name] for name in sorted(declared)),
    )


def _zarr_store(sniffed: Sniffed) -> "vcf_zarr.Store":
    """The VCF Zarr store `sniff` found, opened; refused with `VcfZarrStoreError` (reason `zipped`) where it is
    zipped, since polars-bio 0.37.0 reads a store only as a directory (RM362)."""
    if sniffed.layers:
        version = sniffed.evidence[0].removeprefix("vcf_zarr_version ") if sniffed.evidence else None
        raise vcf_zarr.VcfZarrStoreError(
            f"{sniffed.path.name}: a zipped VCF Zarr store; polars-bio reads a store only as a directory (extract it and load the directory)",
            "zipped",
            version,
        )
    return vcf_zarr.open_store(sniffed.path)


def _load_vcf_zarr(sniffed: Sniffed, sample: str | None, keep: tuple[str, ...] = ()) -> Loaded:
    """A VCF Zarr store (RM359), read by polars-bio and turned into `calls` and `blocks` by the VCF
    loader's rules (`loaders.vcf_zarr`). The facet is a VCF's, from what the store says; what a store
    cannot say (the header lines it does not hold, the blocks `write_vcf_zarr` leaves out, the GT text)
    is unknown, never filled from the store's `just_vcf` attributes, which describe another facet."""
    store = _zarr_store(sniffed)
    sample_ids = vcf_zarr.samples(store)
    if len(sample_ids) > 1 and sample is None:
        raise vcf.MultiSampleError(f"{sniffed.path}: {len(sample_ids)} samples; pass sample= to load one (just_vcf.vcf_samples lists them)")
    if sample is not None and sample not in sample_ids:
        raise vcf.MultiSampleError(f"{sniffed.path}: the requested sample is not in the store")
    if not sample_ids:
        raise vcf.NoSampleError(f"{sniffed.path}: a sites-only VCF Zarr store, with no sample to load")
    chosen = sample if sample is not None else sample_ids[0]
    store_contigs = vcf_zarr.contigs(store)
    header = vcf_zarr.header(store, sample_ids, store_contigs)
    # `keep_fields` reads the store's own INFO and FORMAT arrays into `extra` as a VCF's keys are read (RM362).
    header.keep = tuple(vcf.header_name(name) for name in keep)
    if markers := [vcf.keep_name(name) for name in header.keep if name.startswith("INFO/") and name.split("/", 1)[1] in header.split_markers]:
        raise vcf.KeepFieldsError(f"keep_fields: {', '.join(repr(name) for name in markers)} marks a split record in this store, which calls.split_signal carries")
    warnings: list[str] = []
    if undeclared := vcf.undeclared_kept(header):
        warnings.append(
            "keep_fields: key(s) the store has no array for, all null in extra: " + ", ".join(vcf.keep_name(name) for name in undeclared)
        )
    if store_contigs is None:
        warnings.append(
            "contigs: the store's contig_id and contig_length arrays are in a codec just-vcf does not read, and polars-bio "
            "does not return them: header_contigs and the lengths' assembly evidence are unknown"
        )
    if "GT" not in header.format:
        warnings.append("no GT: the store has no call_genotype array, so no row's genotype is read (gt is null, unknown, on every row)")
    elif (header.version_tuple or (0, 0)) >= (4, 4):
        warnings.append(
            f"{header.version} store: call_genotype_phased is one flag per call and says nothing of VCF 4.4's leading phase "
            "indicator, so phased[0] is withheld (null) on every row"
        )
    blocks_left_out = store.just_vcf.get("blocks_not_written")
    if isinstance(blocks_left_out, int) and blocks_left_out > 0:
        warnings.append(
            f"{blocks_left_out} reference/no-call block(s) of the facet this store was written from were left out by write_vcf_zarr "
            "(VCF Zarr has no blocks): absence is unknown, not read from blocks the store does not hold"
        )
    source_sha256 = vcf_zarr.store_sha256(sniffed.path)
    facet_id = _facet_id(source_sha256, None, sniffed.format, options={"sample_index": sample_ids.index(chosen)})
    origin = cache.Origin(source_sha256=source_sha256, source_path=str(sniffed.path.resolve()), member=None)
    source = detect_source(header.meta)
    warnings += source.warnings
    stated, _, hint_warnings = build_from_hints(get_spec("vcf"), "\n".join(header.meta))
    warnings += list(hint_warnings)
    # As for a VCF (RM364): a store whose header PLINK wrote, with no `##chrSet`, numbers X to MT 23 to 26.
    plink_header = plink_numbered_vcf(header.meta, [contig["name"] for contig in header.contigs]) and _fits_human(header.contigs, warnings)
    label, basis, label_warnings = _assembly_label(stated, _read_contigs(header.contigs, plink_header))
    warnings += label_warnings
    masks = masked.masking(
        source.reference, _read_contigs(header.contigs, plink_header), label, lifted=any(step.role == "lift" for step in source.steps), disputed=source.reference_disputed
    )
    warnings += masks.warnings

    read = vcf_zarr.records(store, header, chosen)
    warnings += read.warnings
    # Cached as a VCF's pass is (F26, RM362): a store loaded again reads the counts its first load stored.
    stats = vcf.cached_stats(vcf_zarr.stats_key(source_sha256, read), origin, lambda: vcf.scan_stats(read.frame))
    plink = plink_header and plink_numbered_vcf(header.meta, stats["chroms"])
    calls, blocks, row_warnings = vcf.to_rows(read.frame, header, stats, text_gt=False, plink_codes=plink)
    warnings += row_warnings
    calls_frame, blocks_frame = vcf.to_frames(calls, blocks, facet_id)
    masked_here = bool(masks.contigs) and not stats["any_block"] and source.callset_type in (None, CallsetType.WGS)
    if masked_here:
        blocks_frame = pl.concat([blocks_frame, masked.masked_blocks(masks.masks, facet_id)])
    calls_paths, blocks_paths = _spill_files(facet_id, calls_frame, blocks_frame, origin)
    spilled = pl.scan_parquet(calls_paths)
    if masked_here:
        warnings.append(
            f"{masks.spans} hard-masked span(s) of the {masks.edition} on {', '.join(masks.contigs)} ({masks.bases:,} bases), "
            "where the caller saw N, read as no_call blocks"
        )
    flagged, marker_rows = vcf.split_groups(spilled, stats["ploidy_max"] or 1)
    warnings += vcf.split_warnings(flagged, marker_rows, header)
    classes, class_warnings = _variant_classes(
        facet_id,
        spilled,
        callset.stated_content_filters(header.meta),
        callset.named_content_filter(sniffed.path.name),
        infer_filter=source.callset_type is not CallsetType.ARRAY,
    )
    warnings += class_warnings
    # As for a VCF (RM357): contigs numbered past 22 warn once, and a type the header does not state is not
    # inferred by a human genome's counts, so absence stays unknown.
    contigs, past_22 = _contig_reading(stats["chroms"], warnings, plink_codes=plink, declared=[contig["name"] for contig in header.contigs])
    if plink and reads_plink_codes(contigs):
        warnings.append(_PLINK_VCF_WARNING)
    if source.callset_type:
        kind = source.callset_type
    elif past_22:
        kind = None
    else:
        inference = callset.classify(spilled, list(header.format), callset.imputation_marker(header.meta, list(header.info)), _content_filter(classes))
        logger.info("%s: callset type %s (%s)", facet_id, inference.callset_type.value if inference else "unknown", inference.reason)
        kind = inference.callset_type if inference else None
    absence = AbsenceMeans.UNKNOWN if blocks_left_out else callset.absence_means(kind, stats["any_block"])
    likelihoods = vcf.gl_source(header)
    facet = {
        "facet_id": facet_id,
        "source_sha256": source_sha256,
        "source_path": str(sniffed.path),
        "member": None,
        "format_id": sniffed.format,
        "family": sniffed.family.value if sniffed.family else None,
        "vendor": source.vendor,
        "caller": source.caller,
        "caller_version": source.caller_version,
        # A store keeps only the header lines its `vcf_meta_information` holds (`write_vcf_zarr` writes `fileformat`
        # alone): what no pair states is unknown, null, never the `[]` a VCF header read whole would give.
        "ploidy_statements": source.ploidy_statements or None,
        "callset_type": kind.value if kind else None,
        "phasing_method": source.phasing_method,
        "reference": source.reference,
        "aligner": source.aligner,
        "aligner_version": source.aligner_version,
        "method_steps": [step.as_row() for step in source.steps] or None,
        "relation": None,
        "sample": chosen,
        "assembly_label": label,
        "assembly_label_basis": basis.value if basis else None,
        "sorted_name_length_pairs_digest": sorted_name_length_pairs_digest(header.contigs),
        "absence_means": absence.value,
        **classes,
        "contig_map": contigs,
        "header_contigs": header.contigs if store_contigs is not None else None,
        "vcf_version": vcf_zarr.stated_version(store),
        "sample_meta": header.sample_meta or None,
        "dropped_fields": vcf_zarr.dropped_fields(header),
        "split_marker": ",".join(sorted(header.split_markers)) if marker_rows else None,
        "gl_source": likelihoods.value if likelihoods else None,
    }
    frame = pl.LazyFrame([facet], schema={name: FACETS[name] for name in facet}).select(
        [pl.col(name) if name in facet else pl.lit(None, dtype=dtype).alias(name) for name, dtype in FACETS.items()]
    )
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return Loaded(
        facets=frame,
        calls=vcf.with_split_groups(spilled, flagged),
        blocks=pl.scan_parquet(blocks_paths),
        warnings=tuple(warnings),
        extra_declarations=vcf.kept_declarations(header) if header.keep else (),
    )


def _variant_classes(
    facet_id: str,
    calls: pl.LazyFrame,
    stated: list[tuple[ContentFilter, str]],
    named: tuple[ContentFilter, str] | None,
    *,
    infer_filter: bool = True,
) -> tuple[dict, list[str]]:
    """A facet's `variant_classes`, `content_filter` and `content_filter_basis` from its spilled calls
    (`source_ref`, `alts`), the header's filtering lines and the file name's words, with the warnings.

    Every loader that writes REF and ALT fills them the same way: absence reads as reference only for
    the classes present and not cut away (Decision 4). With `infer_filter` false (a facet whose callset
    type is an array, RM303) the classes are counted and no filter is inferred: a chip is mostly SNV
    probes and its few indel probes are its design, so its rows, header and name name no cut, and each
    of its rows is read for its own probe's class (`callset.reads_per_probe`)."""
    counts = callset.variant_class_counts(calls)
    if not infer_filter:
        logger.info("%s: content filter not inferred for an array", facet_id)
        return {"variant_classes": callset.counted_classes(counts), "content_filter": None, "content_filter_basis": None}, []
    content = callset.infer_content_filter(counts, stated, named)
    logger.info("%s: content filter %s (%s)", facet_id, content.content_filter.value if content.content_filter else "none", content.reason)
    columns = {
        "variant_classes": callset.counted_classes(counts),
        "content_filter": content.content_filter.value if content.content_filter else None,
        "content_filter_basis": content.basis.value if content.basis else None,
    }
    return columns, list(content.warnings)


def _content_filter(classes: dict) -> ContentFilter | None:
    """The `content_filter` `_variant_classes` wrote, as the member `callset.classify` reads (null for a
    facet whose classes were not counted)."""
    kept = classes.get("content_filter")
    return ContentFilter(kept) if kept else None


def _concat(frames: list[pl.LazyFrame]) -> pl.LazyFrame:
    """One facet's frame as it is; several, one after another (they are already in facet order)."""
    return frames[0] if len(frames) == 1 else pl.concat(frames, how="vertical", parallel=False)


def _read_text_records(
    sniffed: Sniffed,
    header: vcf.Header,
    missing: list[str],
    data: list[bytes],
    copy: Path,
    origin: cache.Origin,
    part: "vcf.Part",
    warnings: list[str],
    facet_id: str,
) -> tuple[pl.LazyFrame, dict]:
    """A text VCF's records for one part and their stats, read once more from a structural copy if
    polars-bio refuses the first read (P7, P8). The retry is reported in `warnings`. The stats of a read
    that succeeded are cached (`vcf.read_part`); a refused read is not, so a load run again meets the
    refusal again and retries as the first did.

    Where the structural copy is refused too and polars-bio's error names a carried key holding a value
    it cannot parse (`HeaderRefused.key`), the copy is written again without that key and read again,
    the key recorded in `Header.unparsed` and warned about. Each key is left out once at most
    (`vcf.can_leave_out`), so the retries end; an error that names no key, or one already left out, is
    raised as it is: the loader never guesses which key failed."""
    opener = partial(_vcf_text, sniffed, header.bom, header.resaved)
    stats_origin = _facet_origin(origin, facet_id)
    path = vcf.readable_path(sniffed.path, sniffed.layers, opener, header, missing, copy, origin)
    read = _read_part(path, header, part, data[0] if data else None, _read_sha256(path, sniffed, origin.source_sha256), stats_origin)
    if not isinstance(read, vcf.HeaderRefused):
        return read
    warnings.append(
        f"polars-bio refused the file ({read}); read again with a header of only the carried INFO and "
        "FORMAT keys and the FILTER, ALT and contig lines"
    )
    first = next((line for line in data if line.split(b"\t", 2)[1:2] != [b"0"]), None)
    for _ in range(len(vcf.FORMAT_KEYS) + len(vcf.INFO_KEYS) + len(header.keep) + 2):
        path = vcf.readable_path(sniffed.path, sniffed.layers, opener, header, missing, copy, origin, structural_only=True)
        read = _read_part(path, header, part, first, _read_sha256(path, sniffed, origin.source_sha256), stats_origin)
        if not isinstance(read, vcf.HeaderRefused):
            break
        if read.key is None and (kept := vcf.kept_keys(header)):
            # A file that loads without keep_fields loads with them: a refusal naming no key, met with kept
            # keys declared, is read again without every one of them, never failed for an opt-in.
            for name in kept:
                header.unparsed[name] = "the copy declaring the kept keys was refused, naming no key"
            warnings.append(
                f"keep_fields: polars-bio refused the copy declaring the kept key(s) ({read}), naming no key; read again "
                f"without them, so they are null in extra and listed in dropped_fields: {', '.join(vcf.keep_name(name) for name in kept)}"
            )
            continue
        if not vcf.can_leave_out(header, read.key):
            raise vcf.named_flag_refusal(header, data, read)
        header.unparsed[read.key] = read.reason or ""
        warnings.append(
            f"{read.key} not carried: polars-bio cannot parse a value of it under its declaration "
            f"(Type={header.types.get(read.key, '')}): {read.reason}; read again without it"
        )
    else:
        raise read
    if left_out := vcf.pos_zero_left_out(copy, header):
        warnings.append(f"{left_out} record(s) at POS 0 left out: polars-bio cannot read them")
    return read


def _read_part(
    path: Path, header: vcf.Header, part: "vcf.Part", first: bytes | None, read_sha256: str, origin: cache.Origin
) -> tuple[pl.LazyFrame, dict] | vcf.HeaderRefused:
    """One part's records and their stats from `path` (`vcf.read_part`), or polars-bio's refusal of
    them, returned (not raised) so the caller decides whether to retry without a nested `try`."""
    try:
        return vcf.read_part(path, header, part, first, read_sha256, origin)
    except vcf.HeaderRefused as err:
        return err


def _read_sha256(path: Path, sniffed: Sniffed, source_sha256: str) -> str:
    """The digest of the bytes polars-bio reads at `path`: the source's when it is read as it is (no
    copy), else the copy's, hashed now (0.3 s for hu416394's 490 MB gVCF copy, against a 39 s pass it
    may save). The copy is hashed, not named by its source and `REWRITE_VERSION`, so a copy written by code
    that changed without the bump still keys its own stats."""
    return source_sha256 if path == sniffed.path else file_sha256(path)


def _facet_origin(origin: cache.Origin, facet_id: str) -> cache.Origin:
    return origin.model_copy(update={"facet_id": facet_id})


def _assembly_label(stated: str | None, contigs: list[dict]) -> tuple[str | None, AssemblyLabelBasis | None, list[str]]:
    """The facet's assembly label and its basis, plus a warning for each disagreement.

    A label the header states is kept as stated, even when the contig lengths point elsewhere: the
    disagreement is reported, never resolved here. Without a stated label, the contig lengths give
    one only when they settle it (`infer_assembly`); otherwise the label stays unknown.
    """
    inferred = infer_assembly(contigs)
    warnings = []
    if len(inferred.matched) > 1:
        warnings.append(f"##contig lengths match more than one assembly ({inferred.reason})")
    if stated and inferred and inferred.label != stated:
        warnings.append(
            f"the header states {stated}, but {inferred.matched[inferred.label]} primary chromosome length(s) "
            f"match {inferred.label}; the stated label is kept"
        )
    if stated:
        return stated, AssemblyLabelBasis.STATED, warnings
    if inferred:
        return inferred.label, AssemblyLabelBasis.INFERRED, warnings
    return None, None, warnings


def _facet_id(source_sha256: str, member: str | None, format_id: str, options: dict) -> str:
    """Deterministic facet id: the source bytes, the member, the format and the load options."""
    key = json.dumps(
        {"sha256": source_sha256, "member": member, "format": format_id, "options": options},
        sort_keys=True,
    )
    return hashlib.sha256(key.encode()).hexdigest()[:32]
