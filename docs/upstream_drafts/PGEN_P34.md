# P34 — drafts for polars-bio (2026-12-25)

Two drafts from the ledger's P34 (the lead's RM372 work on PLINK 2 filesets). P34's ask (b), datafusion-bio-formats
testing a pushed IN by a linear scan of its list, is not drafted as its own report: its cost was measured on
synthetic filesets only, so desk #848's rule holds it behind our open datafusion-bio-formats reports (#298, #300,
#303), with P29–P33. Draft 2 names it as context.

Re-run before the gates on polars-bio 0.38.0 (the newest release, pinning datafusion-bio-formats v1.17.0), with the
same code read on polars-bio master `add203f` and datafusion-bio-formats master `27d9231` (v1.17.3). The scripts are
below; the fileset is synthetic, written byte by byte by the lead's `tests/pgen_files.py` (branch
`rm372-369-376-plink`): 1,500,000 biallelic variants on three contigs, one sample, `chrom:pos:ref:alt` ids, a 43 MB
`.pvar`. Each figure is one process, peak RSS above the process's RSS after import, at two threads
(`POLARS_MAX_THREADS`, `RAYON_NUM_THREADS`, `TOKIO_WORKER_THREADS` = 2), `nice -n 18` on a loaded machine (load
around 100), so wall times are noisy.

| polars-bio | scan built, no collect | count (`select(pl.len())`) | count, scan-time table deregistered first | unfiltered | `start.is_in` 1,000 values | 5,000 values |
|---|---|---|---|---|---|---|
| 0.37.0 | +129 MB | +227 MB | not run | 4.8 s | 12.2 s | 28.5 s |
| 0.38.0 | +129 MB | +206, +218, +202 MB | +174, +158 MB | 4.7 s | 13.5 s | 54.0 s |

So on 0.38.0 a collect still adds a second whole parsed `.pvar` beside the one the scan registered; dropping the scan's
table before the collect takes 44 MB (22%) off this fileset's peak, the lead measured 253 MB (31%) on 5M variants, and
the saving on the real fileset is not measured. The IN cost is 3 to 5 ns per variant per listed value here, 7 to 12 ns
in the lead's runs on 1.2M variants.

---

## Draft 1 — polars-bio: `scan_pgen` keeps its scan-time registration, so each collect holds a second parsed `.pvar`

**Title:** [Bug]: scan_pgen leaves its scan-time table registered, so every collect parses and holds the whole .pvar a second time

**Body:**

We (just-vcf, a library on top of polars-bio) are relaying something we met reading one sample out of a large public
PLINK 2 fileset, the PGS Catalog's HGDP+1kGP reference panel (`pgsc_HGDP+1kGP_v1`, GRCh38: about 84M variants, 3,942
samples, a 13 GB `.pgen` beside a 1.9 GB `.pvar.zst`, written by PLINK v2.00a4).

On that fileset, `pb.scan_pgen(path, genotype_fields=("GT",), samples=[one], use_zero_based=False).select(pl.len()).collect()`,
which decodes no genotype, peaked at about 9.4 GB (RSS plus swap) on polars-bio 0.37.0, some 111 bytes a variant.

Part of it is that the parsed `.pvar` is held twice. `_read_file` registers the fileset when the frame is built and
leaves it registered under the path's name (`polars_bio/io.py:5349-5356` at 0.38.0; the scan-time lease above it covers
Cool, Stockholm, A2M and A3M only, and GenBank on master). Each collect then registers it again under a lease
(`io.py:4953`, "Re-register file-backed sources on each execution"), and every registration parses the whole `.pvar`
into its own table (datafusion-bio-formats v1.17.0 `bio-format-pgen/src/fileset.rs:300`, `parse_pvar`).

Reproduction on 0.38.0, a synthetic fileset of 1.5M variants and one sample (43 MB `.pvar`), peak RSS above the
process's RSS after import, one process each:

| step | peak |
|---|---|
| `scan_pgen(path)` built, nothing collected | +129 MB |
| `.select(pl.len()).collect()` | +202 to +218 MB |
| the same, after `ctx.deregister_table("<stem>")` between the two (an experiment through a private call, not a fix) | +158 to +174 MB |

The scan-time table stays alive through the collect, while the collect builds its own. On 5M synthetic variants the
same experiment took 812 MB to 559 MB.

A possible fix: give PGEN the scan-time lease Cool and GenBank have (the schema is all the scan needs from that
registration), or let a scan and its collects share one parsed fileset. Each collect would still parse the `.pvar`
once, which is about four minutes of CPU on the fileset above; sharing would save that too.

Seen with polars-bio 0.37.0 and 0.38.0; the code read is the same on master `add203f`.

---

## Draft 2 — polars-bio (with datafusion-bio-formats): select PGEN variants by a list of sites

**Title:** [Feature]: scan_pgen: read only the variants at a list of (contig, position) sites

**Body:**

We (just-vcf, a library on top of polars-bio) read one sample of a large PLINK 2 reference panel at a list of sites: an
ancestry projection needs about 50,000 to 80,000 sites out of the PGS Catalog's HGDP+1kGP fileset (about 84M
variants). Today there is no way to tell the PGEN reader which variants those are, so every variant is decoded and
the list is met by a join after the scan.

What we found:

- A list of (contig, position) pairs cannot be pushed down. The PGEN provider takes exact filters that are an AND of
  comparisons, BETWEEN and IN on `chrom`, `id`, `start` and `end` (datafusion-bio-formats v1.17.0
  `bio-format-pgen/src/filter.rs:6-24`), with no OR (an OR is left to a filter above the scan, so every variant is still decoded), so `start IN (...)` meets a listed position on every contig.
- The IN that is pushed is tested once per variant by a linear scan of its list while the scan is planned
  (`filter.rs:127`, `evaluate_in_list`; `table_provider.rs:214-221`). On polars-bio 0.38.0, a synthetic fileset of 1.5M
  variants and one sample, `scan_pgen(path).filter(pl.col("start").is_in(positions)).select(pl.len()).collect()`
  took 4.7 s with no filter, 13.5 s with 1,000 positions and 54 s with 5,000: some 3 to 5 ns per variant per listed
  value, so 50,000 sites over 84M variants would take hours before a record is read. DataFusion's own `InListExpr`
  tests membership with a hash set.

The selection itself already exists: `table_provider.rs:224` builds `VariantSelection::from_sorted_indices`, so only the
selected records are read from the `.pgen`. What is missing is a way to reach it with a site list.

Possible shapes, whichever suits you: a `sites=` (or `variant_indices=`) argument on `scan_pgen`/`read_pgen` that
becomes the sorted index list directly; or OR-of-conjunctions pushdown (`(chrom = a AND start = x) OR ...`) with a
hashed lookup for IN. Either would let a site list skip the other variants' decoding.

Seen with polars-bio 0.37.0 and 0.38.0 (datafusion-bio-formats v1.15.0 and v1.17.0); the code read is the same on
datafusion-bio-formats master (v1.17.3).

---

## Scripts

`gen.py` (writes the fileset with the lead's `tests/pgen_files.py` beside it):

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pgen_files import Variant, write_fileset, HET, HOM_REF, HOM_ALT

n = int(sys.argv[2])
out = Path(sys.argv[1])
codes = (HET, HOM_REF, HOM_ALT)
vs = []
per = n // 3
for c in range(3):
    for i in range(per):
        pos = 10_000 + i * 37
        vs.append(Variant(str(c + 1), pos, f"{c+1}:{pos}:A:G", "A", "G", [codes[i % 3]]))
print(write_fileset(out, "syn", vs, ["S1"]))
```

`measure.py` (mode `build`, `count`, `in0`, `in1000`, `in5000`):

```python
import resource, sys, time
import polars as pl
import polars_bio as pb
from importlib.metadata import version
path, mode = sys.argv[1], sys.argv[2]
base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
t = time.time()
lf = pb.scan_pgen(path, use_zero_based=False)
if mode == "count":
    lf.select(pl.len()).collect()
elif mode.startswith("in"):
    k = int(mode[2:])
    positions = [10_000 + i * 37 for i in range(0, k * 50, 50)][:k]
    if k == 0:
        lf.select(pl.len()).collect()
    else:
        lf.filter(pl.col("start").is_in(positions)).select(pl.len()).collect()
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(f"pb {version('polars-bio')} {mode} wall {time.time()-t:.1f}s peak+{(peak-base)/1024:.0f}MB")
```

`dereg.py` is `measure.py`'s `count` with `from polars_bio.context import ctx` and `ctx.deregister_table("syn")` after
the scan is built.

## Gates (2026-12-25): neither draft is filed

**Draft 1: KILL, intended and documented.** The scan's stem-named table is kept on purpose so `pb.sql` can query it after
a scan: polars-bio `docs/features/reading.md:1406-1419` at 0.38.0 ("Using metadata for debugging", `pb.sql` on
`_datafusion_table_name`), PR #494 ("The table registered by `scan_*()` itself is untouched, so `pb.sql(...)` keeps
working"), and #541 (from our #535) kept it under a lock for that reason. A fresh provider per collect is documented
(`docs/developers.md:288`, "Concurrent collects"). The per-open parse is known and planned:
`openspec/changes/add-pgen-companion-sidecar-cache/` in both repositories (tasks unchecked), and
`refactor-pgen-companion-memory-model/design.md` names repeated opens as that change's work. The documented path avoids
the second copy: `pb.register_pgen(path, "t")` then `pb.sql(...)` peaked at +134 MB against +196 MB for the scan's
count (re-run by the seat, 0.38.0, one thread; gate 1 measured +135/+145 against +214/+213). That is a change on our
side, handed to the lead.

**Draft 2: KILL as written.** Its premise is false: an AND of `chrom = c` and `start IN (...)` is exact pushdown
(datafusion-bio-formats `bio-format-pgen/README.md:69-71` at v1.17.0, `filter.rs:8-9`), so one branch per contig selects
a site list exactly (gate 1, 1,000 sites, `UNION ALL` of per-contig branches). OR is documented as filtered client-side
(`reading.md:244`). What remains is the linear IN (`filter.rs:127-153`, per variant at plan time): the per-contig form
costs the same, so a 50,000-site list over 84M variants is still hours. That is P34(b), held under desk #848's rule.
When it is filed it cites: `add-pgen-matrix-variant-selection` (both repositories, unbuilt), whose datafusion-bio-formats
`design.md:28-30` rejects predicates on the matrix path because "the scan path already covers it"; dbf #291 (IN lists of
three or fewer arrive as OR chains) and #292 (shared filter pushdown, open).

Gate 2 found no duplicate of either in either tracker (556 of 557 polars-bio numbers dumped; #473 returns 404; closed
pull requests' file lists and review bodies not dumped). Neither gate checked that DataFusion's `InListExpr` hashes.
