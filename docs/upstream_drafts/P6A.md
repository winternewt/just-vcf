<!-- title: [Bug]: scan_vcf of one file from several threads panics with "The table <stem> already exists" (schema discovery, after #494) -->
> *This report was written by an AI agent (Claude Code) and posted on the account holder's instruction. The files used are public (gnomAD v4.1 SV sites) or made up.*

### Preliminary checks

- [x] I searched existing issues. #494 fixed the same race at collect time, and lists this one, at scan time, and the `.expect` panics under "Not fixed by this PR". I found no issue that tracks them, so this one adds a reproduction.
- [x] I am using the latest released version (0.38.0; `master` at a870b2e has the same code).

### Describe the bug

Calling `pb.scan_vcf(path)` on the same file from several threads fails, before anything is collected. Most failures are a `PanicException`, which `except Exception` does not catch; the rest are `ValueError: ... No table named '<stem>'`.

#494 gave every collect a private table. The table that `scan_vcf` itself registers for schema discovery still uses the name derived from the file, and replacing it is not atomic.

### Minimal reproducible example

```python
import tempfile, threading
from collections import Counter
from pathlib import Path
import polars_bio as pb

vcf = Path(tempfile.mkdtemp()) / "toy.vcf"
vcf.write_text(
    "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "1\t100\t.\tA\tG\t50\tPASS\t.\n"
)
errors = Counter()

def work():
    try:
        pb.scan_vcf(str(vcf))          # no collect
    except BaseException as e:         # PanicException is a BaseException
        errors[f"{type(e).__name__}: {str(e).splitlines()[0]}"] += 1

for _ in range(10):
    threads = [threading.Thread(target=work) for _ in range(8)]
    [t.start() for t in threads]
    [t.join() for t in threads]
print(errors)
```

The same on a public file, the one the SQL docs register: 8 threads, one call each of

```python
pb.scan_vcf("gs://gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz",
            info_fields=["SVTYPE"], allow_anonymous=True)
```

### Expected behavior

Every call returns a LazyFrame.

### Actual behavior / traceback

Made-up file, 80 calls (counts vary from run to run):

```shell
31 x PanicException: Failed to register VCF table: Execution("The table toy already exists")
14 x ValueError: Failed to get table 'toy': Error during planning: No table named 'toy'
```

gnomAD file, 8 calls:

```shell
7 x PanicException: Failed to register VCF table: Execution("The table gnomad_v4_1_sv_sites_gz already exists")
```

### polars-bio version

0.38.0 (0.37.0 fails the same way)

### Python version

3.13.16 (CPython)

### Operating system

Linux (x86_64)

### How did you install polars-bio?

uv, from PyPI

### Additional context

polars 2.1.0.

**Cause.**

- `_read_file` takes a private lease for schema discovery only for Cool, Stockholm, A2M and A3M. Every other format calls `py_register_table(ctx, path, None, ...)`, so it registers under the file's stem: [io.py#L5339-L5356](https://github.com/biodatageeks/polars-bio/blob/0.38.0/polars_bio/io.py#L5339-L5356).
- `register_table` deregisters that name and then registers it, in two steps: [scan.rs#L608-L628](https://github.com/biodatageeks/polars-bio/blob/0.38.0/src/scan.rs#L608-L628). `py_register_table` releases the GIL around it. Two threads can both deregister; the second one to register hits the `.expect` at [scan.rs#L716](https://github.com/biodatageeks/polars-bio/blob/0.38.0/src/scan.rs#L716).
- The `ValueError` is the other order: one thread looks the table up between another's two steps ([lib.rs#L318](https://github.com/biodatageeks/polars-bio/blob/0.38.0/src/lib.rs#L318)).

From the code, the other formats that register by stem share this path; I ran only VCF.

**Workaround.** Call `scan_vcf` once and share the LazyFrame between threads, which the developer guide documents as safe ("Concurrent collects"), or hold a lock around `scan_vcf`. Both ran without an error here. The CHANGELOG's note that concurrent collects are fixed "for all formats" does not cover the scan itself.

**Possible fix.** #494 says the stem-named table is kept on purpose, so that `pb.sql("... FROM <stem>")` works after a scan. A lease alone would remove it. Holding a lock across deregister, register and the lookup that follows would keep it and close the race. Returning the registration error instead of `.expect` would turn any remaining case into an ordinary Python exception.

The follow-up #494 suggests, reading from the provider with `SessionContext::read_table`, would also remove the need for a name on the collect path.

**Where we met it.** Two of our libraries scan one VCF more than once, and both now register it once under a unique name to avoid this; one also holds a lock.

**Related:** #494, #446.
