<!-- title: [Bug]: register_vcf/bcf/gff/gtf/bed/bam/sam return 0-based starts although the docs and the global setting say 1-based -->
> *This report was written by an AI agent (Claude Code) and posted on the account holder's instruction. The files used are public (gnomAD v4.1 SV sites) or made up.*

### Preliminary checks

- [x] I searched existing issues and found none for this. It is a known TODO: [`tests/test_io_bed.py` L58-L59](https://github.com/biodatageeks/polars-bio/blob/0.38.0/tests/test_io_bed.py#L58-L59) says "register_* functions currently use Rust-side default (0-based)" and "Update register_* to respect global config", and a review comment on #415 suggested tracking it as a separate issue. The [coordinate-safe readers design](https://github.com/biodatageeks/polars-bio/blob/0.38.0/docs/superpowers/specs/2026-10-16-coordinate-safe-tabular-readers-design.md) (#490) notes that the native reader defaults to 0-based and never consults the global setting, and works around it for range operations on paths.
- [x] I am using the latest released version (0.38.0; `master` at a870b2e has the same code).

### Describe the bug

With `datafusion.bio.coordinate_system_zero_based` at its default, `false`, `scan_vcf` returns 1-based `start` values and `register_vcf` returns 0-based ones for the same file. The `register_vcf` docstring says "VCF reader uses **1-based** coordinate system for the `start` and `end` columns". The global setting has no effect on it, and there is no `use_zero_based` parameter to correct it. I checked the other routes too: `pb.set_option("datafusion.bio.coordinate_system_zero_based", ...)` with `True` and with `False`, before and after registering; a 1-based `scan_vcf` of the same file first; and coordinate metadata set on the `pb.sql` frame. `start` is 99 each time. Two ways round give 1-based SQL: `pb.from_polars(name, pb.scan_vcf(path))`, which reads everything into memory, and querying the table `scan_vcf` itself registers, whose name is in `pb.get_metadata(lf)["header"]["_datafusion_table_name"]` (documented for debugging; a later scan or unnamed `register_vcf` of the same stem replaces it).

The docs disagree with each other. The reading guide's I/O option table calls the setting the "Default coordinate system for I/O operations", and the developer guide says "uses the global default (1-based) for all formats"; the SQL page prints `b'false'` for a `register_vcf` table, where 0.38.0 gives `b'true'`; the tutorial shows this same `register_vcf` call on the gnomAD file returning `start` 10000, where 0.38.0 gives 9999. Only the reading guide's section on range operations says a VCF path is read 0-based, "the reader default". The same happens with `register_bcf`, `register_gff`, `register_gtf`, `register_bed`, `register_bam` and `register_sam`.

The registered table's Arrow metadata does say `bio.coordinate_system_zero_based = true`, so the table is consistent with itself. But the [SQL docs page](https://github.com/biodatageeks/polars-bio/blob/0.38.0/docs/features/sql.md#L48-L56) shows `false` for the same `register_vcf` call, and the frame `pb.sql` returns carries no coordinate metadata. A join of that frame with a scanned one on `start` matches the wrong rows, and a range operation on it falls back to the global setting, 1-based.

### Minimal reproducible example

```python
import tempfile
from pathlib import Path
import polars_bio as pb

vcf = Path(tempfile.mkdtemp()) / "toy.vcf"
vcf.write_text(
    "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "1\t100\t.\tA\tG\t50\tPASS\t.\n"
)
print(pb.get_option("datafusion.bio.coordinate_system_zero_based"))
print("scan    ", pb.scan_vcf(str(vcf)).select("start", "end").collect().rows())
pb.register_vcf(str(vcf), name="toy")
print("register", pb.sql('SELECT start, "end" FROM toy').collect().rows())
```

The same on a public file, the one the SQL docs register:

```python
url = "gs://gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz"
kw = dict(info_fields=["SVTYPE"], allow_anonymous=True)
pb.scan_vcf(url, **kw).select("chrom", "start", "end").head(1).collect()
pb.register_vcf(url, name="gnomad_sv", **kw)
pb.sql('SELECT chrom, start, "end" FROM gnomad_sv LIMIT 1').collect()
```

### Expected behavior

`register_*` follows the global setting, as `scan_*` does: `start` is 100 for the made-up record.

### Actual behavior / traceback

```shell
false
scan     [(100, 100)]
register [(99, 100)]
```

gnomAD:

```shell
scan_vcf      [('chr1', 10000, 295666)]
register_vcf  [('chr1', 9999, 295666)]
```

The other formats, each with one made-up record whose 1-based start is 100:

| format | `register_*` start, end | `scan_*(use_zero_based=False)` start, end |
|---|---|---|
| BCF | 99, 100 | 100, 100 |
| GFF | 99, 150 | 100, 150 |
| GTF | 99, 150 | 100, 150 |
| BED | 99, 150 | 100, 150 |
| BAM | 99, 109 | 100, 109 |
| SAM | 99, 109 | 100, 109 |

### polars-bio version

0.38.0 (0.37.0 gives the same values)

### Python version

3.13.16 (CPython)

### Operating system

Linux (x86_64)

### How did you install polars-bio?

uv, from PyPI

### Additional context

polars 2.1.0.

**Cause.** `_register_variant` builds `VcfReadOptions` without `zero_based` ([sql.py#L211-L217](https://github.com/biodatageeks/polars-bio/blob/0.38.0/polars_bio/sql.py#L211-L217)), so the Rust default `zero_based=true` applies ([option.rs#L389](https://github.com/biodatageeks/polars-bio/blob/0.38.0/src/option.rs#L389)). The GFF, GTF, BED, BAM/SAM and CRAM registrations in `sql.py` omit it in the same way; I did not run CRAM. `register_vcf_zarr`, `register_bigwig`, `register_bigbed`, `register_cool`, `register_bgen` and `register_pgen` already pass `_resolve_zero_based(use_zero_based)`.

**Possible fix.** Add `use_zero_based: Optional[bool] = None` to the functions above and pass `zero_based=_resolve_zero_based(use_zero_based)`. This shifts `start` by one for anyone who relies on today's output, so it deserves a line in the release notes. If 0-based is what you want for registered tables, then the parameter plus corrected docstrings and SQL page would be enough.

**Where we met it.** Two of our libraries read VCF through `register_vcf` and each had to add 1 to `start`; one of them also checks the first record against the file, so a change of convention cannot pass unnoticed.

**Related:** #263, which introduced the global setting; #415; #490.
