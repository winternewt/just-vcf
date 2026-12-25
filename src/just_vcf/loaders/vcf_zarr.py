"""Read a VCF Zarr 0.4 store as a VCF's records (RM359; docs/FORMATS.md, "VCF Zarr").

polars-bio reads the store (`scan_vcf_zarr`'s provider, registered under a name of the store's own, as
`loaders.vcf.scan` registers a VCF), and this module turns what it returns into the records
`loaders.vcf.shape_records`, `scan_stats` and `to_rows` read, so a store's rows become `calls` and
`blocks` by the VCF loader's rules. What differs from a VCF is said here:

- **The header is synthesised** from the store: `##fileformat` and the other `vcf_meta_information`
  pairs as written, a `##contig` per `contig_id` (with `contig_length` where the store has one), a
  `##FILTER` per `filter_id`, and an `##INFO` or `##FORMAT` per `variant_<KEY>` or `call_<KEY>` array,
  its Number read from the array's last dimension (`alt_alleles` A, `alleles` R, `genotypes` G, a
  scalar 1, anything else `.`) and its Type from its dtype. Any other header line (`##SAMPLE`, `##ALT`,
  a command line) is there only if `vcf_meta_information` holds it (`write_vcf_zarr` writes `fileformat`
  alone), so what an absent one would say is unknown, and the loader fills those facet columns as null.
- **The spec's sentinels become nulls**: an integer -1 (missing) or -2 (padding), a float NaN, a
  string `.` or `""`. A list is cut to the row's own count where its Number gives one (R, A, and G
  at the ploidy of the row's own GT, 1 to 4), and a list of nothing but missing values is null, as the writer writes
  a null list. A float's missing (`0x7F800001`) and padding (`0x7F800002`) NaNs keep their payloads
  through polars-bio, but the loader does not tell them apart: every NaN is null, and float padding is
  dropped only by that cut to the row's count.
- **`end_pos`** comes from the store's `variant_length` (polars-bio's `end`), read as INFO END
  wherever it is not REF's own extent, since the store writes no END.
- **FILTER**: polars-bio renders a row with no filter flag set as `PASS`, the way it renders a row
  with the PASS flag set. The flags are counted here (`filter_flag_counts`) where the store's codec is
  one the standard library reads: when no row lacks a flag, `PASS` is PASS; when no row has the PASS
  flag, it is FILTER `.`; when both occur, or the flags cannot be read, a `PASS` is withheld (null),
  counted, never read as either.
- **`keep_fields`** reads the store's own `variant_<KEY>` and `call_<KEY>` arrays into `extra`, by the
  declarations the header writes for them (RM362); the text reader's Type refusals do not apply
  (`Header.typed`).
- **GT** is polars-bio's rendering of the integer genotypes, not text the file wrote, so `source_gt`
  stays null (as for a BCF); a row the source had no GT for was written as missing alleles, and reads
  as `./.` at the store's ploidy.
- **Contig lengths** are read by the standard library from `contig_id` and `contig_length` where the
  codec allows (none, gzip, zlib: what `write_vcf_zarr` writes); polars-bio does not return them, and
  a store compressed otherwise (bio2zarr's Blosc) has its contigs unknown (`contigs_read` False).
"""

import gzip
import hashlib
import json
import struct
import zlib
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from threading import Lock

import polars as pl
import polars_bio as pb
from polars_bio.context import ctx
from polars_bio.polars_bio import InputFormat, ReadOptions, VcfZarrReadOptions, py_get_table_schema, py_register_table

from just_vcf.formats import VCF_ZARR_FORMAT as VCF_ZARR
from just_vcf.loaders.vcf import FORMAT_KEYS, INFO_KEYS, Header, _parse_header, kept_keys, shape_records, stats_versions
from just_vcf.schema import genotype_count
from just_vcf.sniff import vcf_zarr_attributes

FORMATS: frozenset[str] = frozenset({VCF_ZARR})

SUPPORTED_VERSION = "0.4"
"""The one `vcf_zarr_version` polars-bio reads (and `write_vcf_zarr` writes)."""

_REGISTRATION_LOCK = Lock()
_REGISTERED: set[str] = set()

_STRUCTURAL = frozenset(
    {
        "variant_contig",
        "variant_position",
        "variant_length",
        "variant_allele",
        "variant_id",
        "variant_quality",
        "variant_filter",
        "call_genotype",
        "call_genotype_phased",
    }
)
"""Arrays that are VCF's fixed columns or GT, not an INFO or FORMAT key of their own."""

_NUMBER_BY_DIMENSION = {"alt_alleles": "A", "alleles": "R", "genotypes": "G"}

NUMBER_ATTRIBUTE = "just_vcf_number"
"""The `.zattrs` key `write_vcf_zarr` records a kept field's fixed Number above 1 under (RM380): VCF Zarr gives such a
field a dimension of its own, as it does a field of `Number=.`, so the store's shape alone cannot tell them apart.
`loaders.vcf_zarr` reads the key back; another reader ignores it."""

_TYPE_BY_KIND = {"i": "Integer", "u": "Integer", "f": "Float", "O": "String", "U": "String", "S": "String", "b": "Flag"}

_STRUCT_FORMATS = {"|i1": "b", "<i2": "h", "<i4": "i", "<i8": "q", "|u1": "B", "<u2": "H", "<u4": "I", "<u8": "Q"}

_INT_SENTINELS = (-1, -2)


class VcfZarrStoreError(ValueError):
    """A VCF Zarr store polars-bio cannot read: another Zarr format than 2, another `vcf_zarr_version`
    than 0.4, a root whose metadata does not parse, or a store zipped (polars-bio reads a directory only).

    `reason` says which (`no_attributes`, `zarr_format_3`, `version`, `zipped`) and `version` is the store's
    `vcf_zarr_version` as written, so a caller can say why without printing the message, which names the
    directory."""

    def __init__(self, message: str, reason: str, version: str | None = None) -> None:
        super().__init__(message)
        self.reason = reason
        self.version = version


@dataclass
class Store:
    """A VCF Zarr store's root: its path, its attributes and its arrays' metadata."""

    path: Path
    attrs: dict
    arrays: dict[str, dict] = field(default_factory=dict)
    """Array name → its `.zarray` metadata."""
    array_attrs: dict[str, dict] = field(default_factory=dict)
    """Array name → its `.zattrs` (dimensions, description), `{}` where it has none."""
    signature: str = ""
    """A digest of every file's path, size, modification time and inode when the store was opened: what the
    polars-bio registration is keyed on, so a store rewritten at the same path is registered anew."""

    @property
    def just_vcf(self) -> dict:
        """What `write_vcf_zarr` records about the facet it wrote; `{}` for a store another tool wrote."""
        value = self.attrs.get("just_vcf")
        return value if isinstance(value, dict) else {}

    def dims(self, name: str) -> list[str]:
        return list(self.array_attrs.get(name, {}).get("_ARRAY_DIMENSIONS") or [])


def open_store(path: Path) -> Store:
    """The store at `path`, refused with `VcfZarrStoreError` where polars-bio cannot read it."""
    attrs = vcf_zarr_attributes(path)
    if attrs is None:
        raise VcfZarrStoreError(f"{path.name}: no VCF Zarr root attributes (`vcf_zarr_version`)", "no_attributes")
    version = attrs["vcf_zarr_version"]
    if not (path / ".zgroup").is_file():
        raise VcfZarrStoreError(
            f"{path.name}: a Zarr format 3 store (no `.zgroup`); polars-bio reads Zarr format 2 stores only", "zarr_format_3", version
        )
    if version != SUPPORTED_VERSION:
        raise VcfZarrStoreError(f"{path.name}: vcf_zarr_version {version!r}; polars-bio reads version {SUPPORTED_VERSION} only", "version", version)
    store = Store(path=path, attrs=attrs, signature=_signature(path))
    for child in sorted(path.iterdir()):
        meta = child / ".zarray"
        if child.is_dir() and meta.is_file():
            store.arrays[child.name] = json.loads(meta.read_text(encoding="utf-8"))
            attrs_file = child / ".zattrs"
            store.array_attrs[child.name] = json.loads(attrs_file.read_text(encoding="utf-8")) if attrs_file.is_file() else {}
    return store


def _signature(path: Path) -> str:
    digest = hashlib.sha256()
    for file in sorted((p for p in path.rglob("*") if p.is_file()), key=lambda p: p.relative_to(path).as_posix()):
        stat = file.stat()
        digest.update(f"{file.relative_to(path).as_posix()}\0{stat.st_size}\0{stat.st_mtime_ns}\0{stat.st_ino}\n".encode())
    return digest.hexdigest()


def store_sha256(path: Path) -> str:
    """The digest that stands for a store's bytes as `file_sha256` does for a file's: every file under
    `path` (dotfiles included), by its path relative to `path` and its own sha256, sorted by path. Two
    copies of a store digest alike; a changed chunk, a renamed array or a changed attribute does not."""
    digest = hashlib.sha256()
    for file in sorted((p for p in path.rglob("*") if p.is_file()), key=lambda p: p.relative_to(path).as_posix()):
        inner = hashlib.sha256()
        with file.open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                inner.update(block)
        digest.update(f"{file.relative_to(path).as_posix()}\0{inner.hexdigest()}\n".encode())
    return digest.hexdigest()


def samples(store: Store) -> list[str]:
    """The store's sample ids, in store order, as polars-bio reads them. They can be real names."""
    name = _register(store, [], [], None)
    metadata = py_get_table_schema(ctx, name).metadata or {}
    return json.loads(metadata.get(b"bio.vcf.samples", b"[]"))


# ---------------------------------------------------------------------------------------------------
# The small arrays polars-bio does not return, read by the standard library where the codec allows


def _decompress(compressor: dict | None, raw: bytes) -> bytes | None:
    if compressor is None:
        return raw
    if compressor.get("id") == "gzip":
        return gzip.decompress(raw)
    if compressor.get("id") == "zlib":
        return zlib.decompress(raw)
    return None


def _readable(meta: dict) -> bool:
    """Whether the standard library reads this array: a codec of none, gzip or zlib, row-major, a
    fixed-width integer or bool or a `vlen-utf8` string, chunked along the first dimension only."""
    dtype = meta.get("dtype")
    filters = meta.get("filters") or []
    compressor = meta.get("compressor")
    shape, chunks = meta.get("shape") or [], meta.get("chunks") or []
    return (
        (compressor is None or compressor.get("id") in ("gzip", "zlib"))
        and meta.get("order", "C") == "C"
        and len(shape) in (1, 2)
        and list(chunks[1:]) == list(shape[1:])
        and (
            (dtype == "|O" and filters == [{"id": "vlen-utf8"}])
            or (dtype in _STRUCT_FORMATS or dtype == "|b1") and not filters
        )
    )


def read_small(store: Store, name: str) -> list | None:
    """The array `name` as flat values in row-major order (`|O` as text, `|b1` as bool, integers as
    integers), or None where it is absent or its codec or layout is not one `_readable` takes. A chunk
    file that is absent is the array's `fill_value`, as Zarr writes it."""
    chunks = _chunks(store, name)
    if chunks is None:
        return None
    values: list = []
    for part in chunks:
        if part is None:
            return None
        values += part
    return values


def _chunks(store: Store, name: str) -> Iterator[list | None] | None:
    """`name`'s chunks in order, each as its flat values cut to the array's shape (None for a chunk whose
    codec cannot be read); None where the array is absent or `_readable` refuses it."""
    raw = _raw_chunks(store, name)
    if raw is None:
        return None
    dtype, fill = store.arrays[name]["dtype"], store.arrays[name].get("fill_value")
    return ([fill] * size if absent else None if part is None else _decode(dtype, part)[:size] for size, part, absent in raw)


def _raw_chunks(store: Store, name: str) -> Iterator[tuple[int, bytes | None, bool]] | None:
    """`name`'s chunks in order, each as (its value count within the array's shape, its decompressed
    bytes, whether its file is absent): None for the bytes of a chunk whose codec cannot be read, and of
    one that is absent, which is the array's `fill_value` throughout. None where the array is absent or
    `_readable` refuses it."""
    meta = store.arrays.get(name)
    if meta is None or not _readable(meta):
        return None
    shape, chunks = meta["shape"], meta["chunks"]
    width = shape[1] if len(shape) == 2 else 1
    separator = meta.get("dimension_separator", ".")

    def each() -> Iterator[tuple[int, bytes | None, bool]]:
        for index, start in enumerate(range(0, shape[0], chunks[0])):
            rows = min(chunks[0], shape[0] - start)
            chunk = store.path / name / separator.join([str(index), *("0" for _ in shape[1:])])
            if not chunk.is_file():
                yield rows * width, None, True
                continue
            yield rows * width, _decompress(meta.get("compressor"), chunk.read_bytes()), False

    return each()


def _decode(dtype: str, raw: bytes) -> list:
    if dtype == "|O":
        (count,), offset, items = struct.unpack_from("<I", raw), 4, []
        for _ in range(count):
            (size,) = struct.unpack_from("<I", raw, offset)
            items.append(raw[offset + 4 : offset + 4 + size].decode("utf-8"))
            offset += 4 + size
        return items
    if dtype == "|b1":
        return [byte != 0 for byte in raw]
    code = _STRUCT_FORMATS[dtype]
    return list(struct.unpack(f"<{len(raw) // struct.calcsize(code)}{code}", raw))


def contigs(store: Store) -> list[dict] | None:
    """The store's contigs in `contig_id` order, each with its `contig_length` where the store has one
    (a -1 or -2 there, or no array, is no length), as `Header.contigs` holds them; None where
    `contig_id` is in a codec `read_small` cannot read."""
    names = read_small(store, "contig_id")
    if names is None:
        return None
    lengths = read_small(store, "contig_length") if "contig_length" in store.arrays else [None] * len(names)
    if lengths is None:
        return None
    return [
        {"name": name, "length": length if isinstance(length, int) and length >= 0 else None, "md5": None}
        for name, length in zip(names, lengths)
    ]


@dataclass(frozen=True)
class FilterFlags:
    """What the store's `variant_filter` flags say about the rows polars-bio renders `PASS`."""

    rows_without_flag: int
    rows_with_pass: int


def filter_flag_counts(store: Store) -> FilterFlags | None:
    """The rows with no filter flag set and the rows with the PASS flag set, counted from
    `variant_filter`'s bytes a chunk at a time, one pass per filter id, never per variant (a chunk file that
    is absent is its fill value throughout); None where it or `filter_id` is in a codec `read_small` cannot
    read, or `variant_filter` is not one flag byte per filter id."""
    ids = read_small(store, "filter_id")
    chunks = _raw_chunks(store, "variant_filter")
    if ids is None or chunks is None or store.arrays["variant_filter"].get("dtype") != "|b1":
        return None
    width = len(ids)
    if not width:
        # No filter ids at all: every variant has no flag set.
        return FilterFlags(rows_without_flag=store.arrays["variant_filter"]["shape"][0], rows_with_pass=0)
    pass_index = ids.index("PASS") if "PASS" in ids else None
    without = with_pass = 0
    fill = bool(store.arrays["variant_filter"].get("fill_value"))
    for size, part, absent in chunks:
        rows = size // width
        if absent:
            # The fill value throughout: every flag set where it is true, none where it is false or null.
            without += 0 if fill else rows
            with_pass += rows if fill and pass_index is not None else 0
            continue
        if part is None:
            return None
        part = part[:size]
        # A row has a flag set where any of its bytes is not 0: OR the filter ids' columns together, as big
        # integers (one byte per row, so no carry crosses rows), and count the rows left 0.
        anyflag = 0
        for column in range(width):
            anyflag |= int.from_bytes(part[column::width], "big")
        without += anyflag.to_bytes(rows, "big").count(0)
        if pass_index is not None:
            with_pass += rows - part[pass_index::width].count(0)
    return FilterFlags(rows_without_flag=without, rows_with_pass=with_pass)


# ---------------------------------------------------------------------------------------------------
# The header


def _declaration(store: Store, name: str) -> tuple[str, str, str, str] | None:
    """(namespace, key, Number, Type) of an array that is an INFO or FORMAT key, else None."""
    if name in _STRUCTURAL or name.endswith("_mask"):
        return None
    if name.startswith("variant_"):
        namespace, key, scalar = "INFO", name.removeprefix("variant_"), ["variants"]
    elif name.startswith("call_"):
        namespace, key, scalar = "FORMAT", name.removeprefix("call_"), ["variants", "samples"]
    else:
        return None
    dtype = store.arrays[name].get("dtype", "")
    kind = _TYPE_BY_KIND.get(dtype.lstrip("<>|=")[:1], "String")
    dims = store.dims(name) or (scalar if len(store.arrays[name].get("shape", [])) == len(scalar) else [*scalar, f"{name}_dim"])
    if dims == scalar:
        number = "0" if kind == "Flag" else "1"
    else:
        # A fixed count `write_vcf_zarr` recorded (RM380); a dimension of the array's own is `.` otherwise.
        stated = store.array_attrs.get(name, {}).get(NUMBER_ATTRIBUTE)
        fixed = stated if isinstance(stated, str) and stated.isdigit() and int(stated) > 1 else None
        number = _NUMBER_BY_DIMENSION.get(dims[-1]) or fixed or "."
    return namespace, key, number, kind


def _quoted(text: str) -> str:
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def header(store: Store, sample_ids: list[str], store_contigs: list[dict] | None) -> Header:
    """A VCF header for the store (the module's docstring says from what), parsed as a VCF's is."""
    meta: list[str] = []
    # `##fileformat` first, as a VCF writes it; the other pairs in the store's order (a stable sort).
    pairs = sorted(meta_information(store), key=lambda pair: pair[0] != "fileformat")
    meta += [f"##{key}={value}" for key, value in pairs]
    for contig in store_contigs or []:
        meta.append(f"##contig=<ID={contig['name']}" + (f",length={contig['length']}" if contig["length"] is not None else "") + ">")
    for filter_id in read_small(store, "filter_id") or []:
        if filter_id:
            meta.append(f"##FILTER=<ID={filter_id},Description={_quoted('')}>")
    for name in store.arrays:
        declared = _declaration(store, name)
        if declared is None:
            continue
        namespace, key, number, kind = declared
        # One line: a description with a line break in it would cut the declaration in two.
        description = " ".join(str(store.array_attrs.get(name, {}).get("description", "")).split())
        meta.append(f"##{namespace}=<ID={key},Number={number},Type={kind},Description={_quoted(description)}>")
    if "call_genotype" in store.arrays:
        meta.append(f"##FORMAT=<ID=GT,Number=1,Type=String,Description={_quoted('Genotype')}>")
    columns = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", *(["FORMAT", *sample_ids] if sample_ids else [])]
    parsed = _parse_header(meta, columns)
    parsed.typed = True
    return parsed


def dropped_fields(parsed: Header) -> list[str]:
    """The store's INFO and FORMAT arrays the frames do not carry, namespaced as a VCF's are (`INFO/DB`,
    `FORMAT/JDP`), INFO first, each sorted; one `keep_fields` read into `extra` is carried (`kept_keys`).
    Unlike a VCF's (`loaders.vcf.dropped_fields`), no carried key is left out for a declaration polars-bio's
    text reader refuses: a store's arrays are typed, and read as they are (a VCF 4.3 store's float `call_CN`
    is carried, where a 4.3 file declaring CN Float is not)."""
    kept = set(kept_keys(parsed))
    info = [f"INFO/{key}" for key in parsed.info if key not in INFO_KEYS and key not in parsed.split_markers and f"INFO/{key}" not in kept]
    fmt = [f"FORMAT/{key}" for key in parsed.format if key not in FORMAT_KEYS and f"FORMAT/{key}" not in kept]
    return sorted(info) + sorted(fmt)


def meta_information(store: Store) -> list[tuple[str, str]]:
    """`vcf_meta_information`'s key and value pairs, as written; a malformed entry is left out."""
    value = store.attrs.get("vcf_meta_information")
    if not isinstance(value, list):
        return []
    return [(str(entry[0]), str(entry[1])) for entry in value if isinstance(entry, list) and len(entry) == 2 and entry[0]]


def stated_version(store: Store) -> str | None:
    """The store's `fileformat` meta information, or None where it states none."""
    return next((value for key, value in meta_information(store) if key == "fileformat"), None)


# ---------------------------------------------------------------------------------------------------
# The records


def _register(store: Store, info: list[str], fmt: list[str], sample: str | None) -> str:
    """The store registered with polars-bio under a name of its own, once per store path, files (their
    sizes and modification times), fields and sample: `scan_vcf_zarr` registers under the directory's
    stem, so two stores named alike (`out.vcz` in two folders), scanned from several threads, race on that
    one table name and fail with "table already exists" or "No table named" (P6(a)), though each still
    reads its own rows. A key of the path alone would read an earlier store's schema for one rewritten in
    its place."""
    key = f"{store.path.resolve()}:{store.signature}:{sorted(info)}:{sorted(fmt)}:{sample}"
    name = f"just_vcf_zarr_{hashlib.sha256(key.encode()).hexdigest()[:24]}"
    with _REGISTRATION_LOCK:
        if name not in _REGISTERED:
            options = VcfZarrReadOptions(
                info_fields=info,
                format_fields=fmt,
                samples=[sample] if sample is not None else None,
                zero_based=False,
                genotype_encoding_raw=False,
            )
            py_register_table(ctx, str(store.path), name, InputFormat.VcfZarr, ReadOptions(vcf_zarr_read_options=options))
            _REGISTERED.add(name)
    return name


def _n_alleles() -> pl.Expr:
    return pl.when(pl.col("alt") == "").then(1).otherwise(pl.col("alt").str.count_matches("|", literal=True) + 2)


def _count(number: str, has_gt: bool) -> pl.Expr | None:
    """A list's own count on its row by its Number, or None where the Number gives none: G needs the
    row's ploidy, so a store without `call_genotype` gives no count for it (`to_rows` then withholds a
    G list it cannot check, counted). The ploidy is the row's own, from the separators polars-bio renders
    in its GT (a diploid row of a triploid store reads `0/1`, its padding left out), and the count is
    `schema.genotype_count`'s, null past ploidy 4, where the list is kept uncut."""
    alleles = _n_alleles()
    if number == "R":
        return alleles
    if number == "A":
        return alleles - 1
    if number == "G" and has_gt:
        return genotype_count(alleles, pl.col("fmt_GT").str.count_matches(r"[/|]") + 1)
    return None


def _cleared(value: pl.Expr, dtype: pl.DataType, number: str, has_gt: bool) -> pl.Expr:
    """`value` with the spec's sentinels as nulls: a scalar, or a list cut to its row's count and
    null where nothing in it is a value."""
    listed = isinstance(dtype, pl.List)
    inner = dtype.inner if listed else dtype
    element = pl.element() if listed else value
    if inner.is_integer():
        kept = pl.when(element.is_in(list(_INT_SENTINELS))).then(None).otherwise(element)
        padding = element == -2
    elif inner.is_float():
        kept = pl.when(element.is_nan()).then(None).otherwise(element)
        padding = pl.lit(False)
    elif inner == pl.String:
        kept = pl.when(element.is_in([".", ""])).then(None).otherwise(element)
        padding = element == ""
    else:
        return value
    if not listed:
        return kept
    cleared = value.list.eval(element.filter(~padding.fill_null(False))).list.eval(kept)
    count = _count(number, has_gt)
    if count is not None:
        cleared = pl.when(count.is_not_null()).then(cleared.list.head(count.cast(pl.Int64))).otherwise(cleared)
    return pl.when(cleared.list.eval(pl.element().is_not_null()).list.any()).then(cleared)


@dataclass(frozen=True)
class Records:
    """A store's records for one sample, and what reading them withheld."""

    frame: pl.LazyFrame
    warnings: tuple[str, ...]
    request: dict = field(default_factory=dict)
    """What polars-bio was asked for (INFO and FORMAT keys, the sample): in the cached stats' key."""


def stats_key(store_digest: str, read: Records) -> str:
    """Everything `scan_stats` over a store's records depends on, hashed (sha256, hex), as
    `loaders.vcf.stats_key` hashes a VCF's: the store's content digest (`store_sha256`, which fixes its
    arrays, its attributes and so the header and the filter flags read from them), the request, and
    `vcf.stats_versions()`, whose code digest covers this module (`vcf._STATS_CODE`). The sample enters
    only this hash."""
    inputs = {"format": VCF_ZARR, "store": store_digest, "request": read.request, "versions": stats_versions()}
    return hashlib.sha256(json.dumps(inputs, sort_keys=True, default=str).encode()).hexdigest()


def records(store: Store, parsed: Header, sample: str) -> Records:
    """One sample's records, shaped as `loaders.vcf.read_records` shapes a VCF's (`shape_records`)."""
    kept = kept_keys(parsed)
    info = [key for key in INFO_KEYS if key in parsed.info and key != "END"] + sorted(parsed.split_markers)
    info += [name.split("/", 1)[1] for name in kept if name.startswith("INFO/")]
    info = list(dict.fromkeys(info))
    fmt = [key for key in FORMAT_KEYS if key in parsed.format] + [name.split("/", 1)[1] for name in kept if name.startswith("FORMAT/")]
    end_array = "END" in parsed.info
    if end_array:
        info.append("END")
    frame = pb.sql(f'SELECT * FROM "{_register(store, info, fmt, sample)}"')
    schema = frame.collect_schema()
    warnings: list[str] = []
    alt = pl.when(pl.col("alt") == ".").then(pl.lit("")).otherwise(pl.col("alt").str.replace_all(",", "|", literal=True))
    passed, pass_warning = _pass_reading(store)
    if pass_warning:
        warnings.append(pass_warning)
    filters = pl.when(pl.col("filter") == "PASS").then(passed).otherwise(pl.col("filter").str.replace_all(",", ";", literal=True))
    frame = frame.with_columns(
        alt.alias("alt"),
        filters.alias("filter"),
        pl.when(pl.col("qual").is_nan()).then(None).otherwise(pl.col("qual")).alias("qual"),
    )
    columns: list[pl.Expr] = []
    fields = {f.name: f.dtype for f in schema["genotypes"].fields} if "genotypes" in schema.names() else {}
    if "GT" in fields:
        columns.append(pl.col("genotypes").struct.field("GT").list.get(0, null_on_oob=True).alias("fmt_GT"))
    frame = frame.with_columns(columns)
    columns = []
    for key in fmt:
        if key == "GT" or key not in fields:
            continue
        inner = fields[key].inner
        value = pl.col("genotypes").struct.field(key).list.get(0, null_on_oob=True)
        columns.append(_cleared(value, inner, parsed.format[key], "GT" in fields).alias(f"fmt_{key}"))
    for key in info:
        if key not in schema.names():
            continue
        if key in parsed.split_markers and schema[key] == pl.Boolean:
            columns.append(pl.when(pl.col(key)).then(pl.lit("true")).alias(f"info_{key}"))
        else:
            columns.append(_cleared(pl.col(key), schema[key], parsed.info.get(key, "."), "GT" in fields).alias(f"info_{key}"))
    if not end_array:
        # No INFO END in a store: the extent is `variant_length`, read as END wherever it is not REF's own.
        ref_end = pl.col("start").cast(pl.Int64) + pl.col("ref").str.len_chars().cast(pl.Int64) - 1
        columns.append(pl.when(pl.col("end").cast(pl.Int64) != ref_end).then(pl.col("end").cast(pl.Int64)).alias("info_END"))
    frame = frame.with_columns(columns).drop([name for name in ("genotypes", *info) if name in schema.names()], strict=False)
    request = {"info": sorted(info), "format": sorted(fmt), "sample": sample}
    return Records(frame=shape_records(frame, parsed), warnings=tuple(warnings), request=request)


def _pass_reading(store: Store) -> tuple[pl.Expr, str | None]:
    """What a `PASS` polars-bio renders is read as: PASS, FILTER `.` (`""`, which `to_rows` reads as
    no filters) or withheld (null), with the warning that says why (`filter_flag_counts`)."""
    flags = filter_flag_counts(store)
    if flags is None:
        listed = read_small(store, "filter_id")
        if listed is not None and "PASS" not in listed:
            return pl.lit(""), None
        return pl.lit(None, dtype=pl.String), (
            "FILTER: the store's filter flags are in a codec just-vcf does not read, and polars-bio renders a row with no "
            "flag set as PASS, as it renders PASS: every PASS is withheld (filters null)"
        )
    if flags.rows_without_flag == 0:
        return pl.lit("PASS"), None
    if flags.rows_with_pass == 0:
        return pl.lit(""), None
    return pl.lit(None, dtype=pl.String), (
        f"FILTER: {flags.rows_with_pass} row(s) have the PASS flag and {flags.rows_without_flag} have no flag (FILTER `.`), which "
        "polars-bio renders alike as PASS: every PASS is withheld (filters null)"
    )
