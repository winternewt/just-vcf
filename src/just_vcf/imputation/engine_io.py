"""What goes into an engine and what comes back: one contig of one person as VCF, checked on both sides (B8, C2).

The adapters share this, since both engines read and write one shape. A failed check says which rows of the source, or how
many of the output, and shows no genotype and no allele.
"""

import gzip
import io
import logging
import zlib
from pathlib import Path

import polars as pl

from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.bgzf import BgzfWriter
from just_vcf.imputation.contract import ENGINE_ROWS, SAMPLE, TARGET, EngineError, FailureReason
from just_vcf.schema import canonical_chrom, canonical_chrom_expr
from just_vcf.tabix import TabixIndexer

logger = logging.getLogger(__name__)

_KEY = ["pos", "ref", "alt"]
_ROWS_NAMED = 10
"""Source rows written out in a message; `EngineError.source_rows` holds them all."""


# --- what is sent -------------------------------------------------------------------------------------


def check_target(target: pl.DataFrame, sites: pl.DataFrame) -> None:
    """Refuse a `TARGET` an engine should not see (A5). All its rows are of one contig; each is found in `sites` (the panel's
    records, of that contig or of all), once, no earlier there than the row before it, and has 0, 1 or 2 copies. Raises
    `EngineError(INPUT_INVALID)`, its `source_rows` the rows at fault."""
    if target.schema != TARGET:
        raise EngineError(FailureReason.INPUT_INVALID, "the target frame does not have the TARGET schema")
    if target.is_empty():
        raise EngineError(FailureReason.INPUT_INVALID, "no marker to send")
    if target["chrom"].n_unique() != 1 or target["chrom"].null_count():
        raise EngineError(FailureReason.INPUT_INVALID, "the target holds more than one contig, or a row without one")
    records = (
        sites.lazy().filter(pl.col("chrom") == target["chrom"][0]).select(_KEY).with_row_index("record").unique(_KEY, keep="first").collect()
    )
    found = target.join(records, on=_KEY, how="left", maintain_order="left")
    record = pl.col("record").cast(pl.Int64)
    faults = found.select(
        "source_row",
        (~pl.col("copies").is_between(0, 2)).fill_null(True).alias("without 0, 1 or 2 copies"),
        record.is_null().alias("matching no record of the panel"),
        (pl.struct(_KEY).is_duplicated() & record.is_not_null()).alias("sent more than once"),
        (record < record.cum_max().shift(1).fill_null(-1)).fill_null(False).alias("placed before a record the panel has earlier"),
    )
    kinds = faults.columns[1:]
    parts = []
    for kind in kinds:
        rows = faults.filter(pl.col(kind))["source_row"]
        if len(rows):
            named = ", ".join(str(row) for row in rows.head(_ROWS_NAMED).to_list()) + (", ..." if len(rows) > _ROWS_NAMED else "")
            parts.append(f"{len(rows)} row(s) {kind} (source rows {named})")
    if parts:
        at_fault = faults.filter(pl.any_horizontal(kinds))["source_row"].drop_nulls().unique().sort()
        raise EngineError(FailureReason.INPUT_INVALID, "; ".join(parts), source_rows=tuple(at_fault.to_list()))


def write_target(target: pl.DataFrame, path: Path, *, contig_name: str, likelihoods: bool = False) -> Path:
    """Write a checked `TARGET` as a BGZF VCF with its `.tbi`, in the order given: one sample called `sample`, `GT`
    unphased, the contig under the panel's `contig_name` with GRCh38's length. `likelihoods` adds `PL`, 0 for the
    genotype and 255 for the other two. `copies` is written as it is: 1 is `0/1`, on a one-copy region too."""
    lengths = ASSEMBLY_LENGTHS["GRCh38"].get(canonical_chrom(contig_name))
    if lengths is None:
        raise EngineError(FailureReason.INPUT_INVALID, f"{contig_name} is no primary chromosome of GRCh38")
    if not target["copies"].is_between(0, 2).fill_null(False).all():
        raise EngineError(FailureReason.INPUT_INVALID, "a row has no copy number of 0, 1 or 2")
    header = ["##fileformat=VCFv4.2", f"##contig=<ID={contig_name},length={max(lengths)}>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    if likelihoods:
        header.append('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">')
    header.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{SAMPLE}")
    head = ("\n".join(header) + "\n").encode()

    values = ("0/0:0,255,255", "0/1:255,0,255", "1/1:255,255,0") if likelihoods else ("0/0", "0/1", "1/1")
    copies = pl.col("copies")
    genotype = pl.when(copies == 0).then(pl.lit(values[0])).when(copies == 1).then(pl.lit(values[1])).otherwise(pl.lit(values[2]))
    size = pl.col("line").str.len_bytes().cast(pl.Int64) + 1
    lines = (
        target.select(
            pl.lit(contig_name).alias("name"),
            (pl.col("pos").cast(pl.Int64) - 1).alias("beg"),
            (pl.col("pos").cast(pl.Int64) - 1 + pl.col("ref").str.len_bytes()).alias("end"),
            pl.format("{}\t{}\t.\t{}\t{}\t.\tPASS\t.\t{}\t{}", pl.lit(contig_name), "pos", "ref", "alt", pl.lit("GT:PL" if likelihoods else "GT"), genotype).alias("line"),
        )
        .with_columns((len(head) + size.cum_sum()).alias("u_end"))
        .with_columns((pl.col("u_end") - size).alias("u_start"))
    )
    if lines["line"].null_count():
        raise EngineError(FailureReason.INPUT_INVALID, "a row has no position or no allele")
    body = io.BytesIO()
    lines.select("line").write_csv(body, include_header=False, quote_style="never", line_terminator="\n")
    data = body.getvalue()
    if lines.height and lines["u_end"][-1] != len(head) + len(data):
        raise RuntimeError("the written lines' sizes do not add up to the bytes written; the index would be wrong")
    indexer = TabixIndexer()
    indexer.add(lines.drop("line"))
    with path.open("wb") as raw, BgzfWriter(raw) as out:
        out.write(head)
        out.write(data)
    with path.with_name(f"{path.name}.tbi").open("wb") as raw, BgzfWriter(raw) as out_index:
        out_index.write(indexer.build(out.virtual_offset))
    return path


# --- what comes back --------------------------------------------------------------------------------------

_FIXED = ("contig", "pos", "id", "ref", "alt", "qual", "filter", "info", "format", "values")
_PROBABILITIES = ("gp0", "gp1", "gp2", "ap1", "ap2")
_OTHER_SETS = ("PSL", "HP", "PID")
"""FORMAT keys that name a phase set otherwise than `PS`: a file that fills one is not read as one long set."""
_MISSING = pl.lit(None, dtype=pl.String)


def _invalid(message: str) -> EngineError:
    return EngineError(FailureReason.ENGINE_OUTPUT_INVALID, message)


def read_engine_rows(path: Path, target: pl.DataFrame, *, chrom: str) -> tuple[pl.DataFrame, int | None]:
    """The VCF Beagle or GLIMPSE2 wrote for one contig as `ENGINE_ROWS`, line by line, and the decimals its
    genotype and haplotype probabilities are printed with: the most seen, since both engines drop trailing zeros, and
    None where the file prints none (C2). `target` is what was sent; `chrom` the canonical name every row must have.

    `phased` is true only for a genotype written with `|`: in `0/1` the order of the alleles says nothing. `starts_set` is
    true where `PS` names another phase set than it does for the ordered heterozygote before (a set taken up again after another
    is a new one here, and a missing name is a name of its own beside others). Neither engine writes `PS` as run here, and then it is
    false throughout; an adapter that knows of a break sets it. A set named in a field that is not read (`_OTHER_SETS`) is refused. `engine_r2` is INFO
    `DR2` or `INFO`, null where that is no number. Raises `EngineError(ENGINE_OUTPUT_INVALID)` for
    a file that is missing, damaged, not of the one sample, or holds a field that cannot be read. Whether the rows are
    the right ones is `check_engine_rows`'s question."""
    try:
        data = gzip.decompress(path.read_bytes())
    except FileNotFoundError:
        raise _invalid(f"the engine wrote no {path.name}") from None
    except (EOFError, gzip.BadGzipFile, zlib.error):
        raise _invalid(f"{path.name} is not a whole gzip file") from None
    start = 0 if data.startswith(b"#CHROM\t") else data.find(b"\n#CHROM\t") + 1
    if not data.startswith(b"#") or (start == 0 and not data.startswith(b"#CHROM\t")):
        raise _invalid(f"{path.name} has no VCF header")
    end = data.find(b"\n", start)
    columns = data[start : end if end >= 0 else len(data)].rstrip(b"\r").split(b"\t")
    if len(columns) != len(_FIXED) or columns[-1] != SAMPLE.encode():
        raise _invalid(f"{path.name} does not hold the one sample that was sent")
    body = data[end + 1 :] if end >= 0 else b""
    del data
    if not body.strip():
        return pl.DataFrame(schema=ENGINE_ROWS), None

    try:
        text = pl.scan_lines(body, name="line").select(
            (pl.col("line").str.count_matches("\t", literal=True) + 1).alias("width"),
            pl.col("line").str.split_exact("\t", len(_FIXED) - 1).struct.rename_fields(list(_FIXED)).alias("fields"),
        ).unnest("fields").select("width", "contig", "pos", "ref", "alt", "info", "format", "values").collect()
    except pl.exceptions.ComputeError:
        raise _invalid(f"{path.name} holds bytes that are not text") from None
    del body
    if (text["width"] != len(_FIXED)).any():
        raise _invalid(f"{(text['width'] != len(_FIXED)).sum()} line(s) without the 10 columns of a one-sample VCF")
    if text["format"].n_unique() != 1:
        raise _invalid("the records do not share one FORMAT")
    keys = text["format"][0].split(":")
    if "GT" not in keys:
        raise _invalid("the records have no GT")

    text = text.with_columns(pl.col("values").str.split_exact(":", len(keys) - 1).struct.rename_fields([f"_{i}" for i in range(len(keys))])).unnest("values")

    def value(key: str) -> pl.Expr:
        if key not in keys:
            return _MISSING
        field = pl.col(f"_{keys.index(key)}")
        return pl.when(field != ".").then(field)

    info = pl.col("info")
    text = text.select(
        canonical_chrom_expr("contig").alias("chrom"),
        "pos",
        "ref",
        "alt",
        info.str.contains(r"(?:^|;)IMP(?:;|$)").alias("imputed"),
        info.str.extract(r"(?:^|;)(?:DR2|INFO)=([^;,]+)").alias("r2"),
        value("GT").alias("gt"),
        value("GP").alias("gp"),
        value("AP1").alias("ap1"),
        value("AP2").alias("ap2"),
        value("DS").alias("dosage"),
        value("PS").alias("set"),
        pl.any_horizontal(pl.lit(False), *(value(key).str.contains(r"[^.,]").fill_null(False) for key in _OTHER_SETS)).alias("other_set"),
    ).with_columns(pl.col("gp").str.split_exact(",", 2).struct.rename_fields(["gp0", "gp1", "gp2"]).alias("_gp")).unnest("_gp")

    numbers = [*_PROBABILITIES, "dosage"]
    slot = pl.col("gt").str
    rows = text.select(
        "chrom",
        pl.col("pos").cast(pl.UInt32, strict=False),
        "ref",
        "alt",
        "imputed",
        slot.slice(0, 1).cast(pl.UInt8, strict=False).alias("hap1"),
        slot.slice(2, 1).cast(pl.UInt8, strict=False).alias("hap2"),
        (slot.slice(1, 1) == "|").fill_null(False).alias("phased"),
        "set",
        *(pl.col(name).cast(pl.Float32, strict=False) for name in numbers),
        pl.col("r2").cast(pl.Float32, strict=False).alias("engine_r2"),
    ).with_columns(pl.when(pl.col("engine_r2").is_finite()).then(pl.col("engine_r2")).alias("engine_r2"))
    rows = _with_breaks(rows)
    # `.` was made null above: a value the text has and the number lacks is one that could not be read.
    unread = [text[name].is_not_null() & ~rows[name].is_finite().fill_null(False) for name in numbers]
    counts = {
        "of another contig": (rows["chrom"] != chrom).fill_null(True).sum(),
        "without a readable position": rows["pos"].null_count(),
        "whose GT is not two copies of allele 0, 1 or unknown": (~text["gt"].str.contains(r"^[01.][/|][01.]$")).fill_null(False).sum(),
        "whose GP is not three numbers": (text["gp"].str.count_matches(",", literal=True) != 2).fill_null(False).sum(),
        "that name a phase set in a field other than PS": text["other_set"].sum(),
        "with a value that is no number": pl.select(pl.any_horizontal(unread)).to_series().sum(),
    }
    _refuse(counts, rows.height)

    known = target.lazy().filter(pl.col("chrom") == chrom).select(*_KEY, pl.lit(True).alias("sent")).unique(_KEY)
    rows = rows.lazy().join(known, on=_KEY, how="left", maintain_order="left").with_columns(pl.col("sent").fill_null(False)).select(ENGINE_ROWS.names()).collect()
    return rows.cast(dict(ENGINE_ROWS)), _decimals(text.select(_PROBABILITIES))


def _with_breaks(rows: pl.DataFrame) -> pl.DataFrame:
    """`rows` with `starts_set` in place of `set`, the phase set's name. Only a heterozygote written in order is in a set."""
    named = rows.with_row_index("row").filter((pl.col("hap1") != pl.col("hap2")) & pl.col("phased")).select("row", "set")
    starts = named.filter(pl.col("set").ne_missing(pl.col("set").shift(1)) & (pl.int_range(pl.len()) > 0))["row"]
    return rows.with_columns(pl.int_range(pl.len(), dtype=pl.UInt32).is_in(starts.to_list()).alias("starts_set")).drop("set")


def _decimals(printed: pl.DataFrame) -> int | None:
    """The most digits after the point in any value; `1.5e-4` has 5. None without a value."""
    if all(printed[name].null_count() == printed.height for name in printed.columns):
        return None
    most = 0
    for name in printed.columns:
        column = pl.col(name).str
        digits = column.len_bytes().cast(pl.Int64) - column.find(".", literal=True).cast(pl.Int64) - 1
        if printed.select(column.contains("[eE]").any()).item():
            exponent = column.extract(r"[eE]([+-]?\d+)$").str.strip_prefix("+").cast(pl.Int64).fill_null(0)
            digits = column.extract(r"\.(\d+)").str.len_bytes().cast(pl.Int64).fill_null(0) - exponent
        most = max(most, printed.select(digits.max()).item() or 0)
    return most


def _refuse(counts: dict[str, int], of: int) -> None:
    parts = [f"{count} row(s) {what}" for what, count in counts.items() if count]
    if parts:
        raise _invalid(f"{'; '.join(parts)}, of {of} returned")


_SUM_UNITS, _DOSAGE_UNITS, _HAPLOTYPE_UNITS = 1.5, 3.0, 1.5
"""How far apart printing alone can put values, in units of the last decimal. Three rounded values miss 1 by at
most 1.5, and two rounded haplotype chances miss a rounded dosage by the same. The dosage may miss `gp1 + 2 gp2` by 3:
an engine that prints two values rounded and the third as what is left puts up to 1 unit into `gp2`, which counts twice.
GLIMPSE2 does: 3 units at 51 of 130,036 real rows, its sums exact at all (Beagle: 1 unit at most in each; 2026-12-25)."""
_FLOAT_NOISE = 1e-6


def _from_haplotypes(a: pl.Expr, b: pl.Expr, half: float) -> tuple[tuple[pl.Expr, pl.Expr], ...]:
    """The chance of 0, 1 and 2 copies from the printed chances `a` and `b` of the alternate on each copy, the copies taken as
    independent, which is how Beagle's manual says it computes `GP`; each with how far a printed value may lie from it.

    `half` is half a unit of the last decimal, the most that rounding to the nearest moves a value. The printed
    probability is off by that much, and so are `a` and `b`, each of which moves a product by as much as the other factor.
    All 130,036 records of a real Beagle run keep to this (2026-12-25): the farthest is 1.28 units off, at 2 decimals."""
    c, d = 1 - a, 1 - b
    return (
        (c * d, half * (1 + c + d) + half**2),
        (a * d + b * c, half * (1 + (d - b).abs() + (c - a).abs()) + 2 * half**2),
        (a * b, half * (1 + a + b) + half**2),
    )


def check_engine_rows(
    rows: pl.DataFrame, sites: pl.DataFrame, decimals: int | None, *, need_haplotypes: bool, marks_imputed: bool = True, order_within_position: bool = True
) -> None:
    """Refuse an engine's answer that does not fit the question (B8): `ENGINE_ROWS` against `sites`, which it must match
    record for record.

    Where the engine imputed, `sites` is the table of the panel's records. An engine that only phases returns the sent places
    alone, so there `sites` is the `TARGET`; only `chrom`, `pos`, `ref` and `alt` are read. Rows of `sites` on another
    contig are left aside. `order_within_position=False` lets records of one position come in another order than the
    panel's, for GLIMPSE2, which moves them where it fills in the panel's other records (1,279 of 130,036 real rows);
    its adapter then puts them back before it hands them on.

    A row that was not sent has to carry the engine's own mark for a filled place; `marks_imputed=False` is for an engine that marks nothing
    (GLIMPSE2), whose unsent rows are then held to be the imputed ones. An imputed row must have a genotype, its three
    probabilities and dosage, and with `need_haplotypes` both haplotype ones. Wherever probabilities are printed, on a
    sent row too, they lie in 0 to 1, add up to 1 and fit the dosage as closely as `decimals` allows; with 0 decimals, exactly.
    Where both haplotype chances are printed, the three of the genotype must be the ones two independent copies with those
    chances give (`_from_haplotypes`).
    Raises `EngineError(ENGINE_OUTPUT_INVALID)` with counts."""
    chroms = rows["chrom"].unique().to_list()
    if len(chroms) != 1:
        raise _invalid("the output holds no rows" if not chroms else f"the output holds {len(chroms)} contigs")
    asked = sites.lazy().filter(pl.col("chrom") == chroms[0]).select(_KEY).collect()
    returned = rows.select(_KEY)
    if order_within_position:
        in_order = returned.equals(asked)
    else:
        in_order = returned["pos"].equals(asked["pos"]) and returned.sort(_KEY).equals(asked.sort(_KEY))
    if not in_order:
        missing, extra = asked.join(returned, on=_KEY, how="anti").height, returned.join(asked, on=_KEY, how="anti").height
        repeated = returned.height - returned.unique().height
        _refuse({"missing": missing, "that were not asked for": extra, "returned more than once": repeated}, returned.height)
        raise _invalid(f"the {returned.height} rows are the right ones in another order")

    filled = pl.col("imputed") if marks_imputed else pl.col("imputed") | ~pl.col("sent")
    gp, ap = [pl.col(name).cast(pl.Float64) for name in ("gp0", "gp1", "gp2")], [pl.col(name).cast(pl.Float64) for name in ("ap1", "ap2")]
    dosage = pl.col("dosage").cast(pl.Float64)
    unit = 10.0**-decimals if decimals else 0.0

    def differs(a: pl.Expr, b: pl.Expr | float, units: float) -> pl.Expr:
        return ((a - b).abs() > units * unit + _FLOAT_NOISE).fill_null(False)

    present = [value.is_not_null() for value in gp]
    faults = {
        "filled in without the engine's mark": ~pl.col("sent") & ~filled,
        "imputed without a genotype": filled & (pl.col("hap1").is_null() | pl.col("hap2").is_null()),
        "without all three genotype probabilities": ~pl.all_horizontal(present) & (filled | pl.any_horizontal(present)),
        "imputed without a dosage": filled & dosage.is_null(),
        "with a value outside its range": pl.any_horizontal(
            *((~value.is_between(0, 1)).fill_null(False) for value in (*gp, *ap)), (~dosage.is_between(0, 2)).fill_null(False)
        ),
        "whose genotype probabilities do not sum to 1": differs(gp[0] + gp[1] + gp[2], 1.0, _SUM_UNITS),
        "whose dosage disagrees with the genotype probabilities": differs(gp[1] + 2 * gp[2], dosage, _DOSAGE_UNITS),
        "whose dosage disagrees with the haplotype probabilities": differs(ap[0] + ap[1], dosage, _HAPLOTYPE_UNITS),
        "whose genotype probabilities do not follow from the haplotype ones": pl.any_horizontal(
            ((value - product).abs() > slack + _FLOAT_NOISE).fill_null(False) for value, (product, slack) in zip(gp, _from_haplotypes(*ap, unit / 2), strict=True)
        ),
    }
    if need_haplotypes:
        faults["imputed without both haplotype probabilities"] = filled & (ap[0].is_null() | ap[1].is_null())
    counts = rows.select(fault.fill_null(True).sum().alias(name) for name, fault in faults.items()).row(0, named=True)
    _refuse(counts, rows.height)
