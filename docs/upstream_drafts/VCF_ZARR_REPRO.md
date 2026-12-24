# VCF Zarr repro (P30–P33, P6's note)

Not a draft for upstream: the scripts and the output behind the ledger's P30–P33 and P6's VCF Zarr note, kept so a draft can
be written from them when those entries are filed. Run from the repo root on the lock (polars-bio 0.37.0), and under
`uv run --with polars-bio==0.38.0` for 0.38.0. The base store is datafusion-bio-formats' own bio2zarr fixture, read from the
mirror (`data/interim/datafusion-bio-formats` at `v1.15.0`); each changed array is rewritten uncompressed, so its bytes are
known without a Zarr library.

```bash
FX=data/interim/datafusion-bio-formats/datafusion/bio-format-vcf/tests/data/vcf_zarr/multi_chrom.vcz
nice -n 18 uv run python zarr_repro.py "$FX" "$TMPDIR"
nice -n 18 uv run python zarr_race.py "$FX" "$TMPDIR"     # imports zarr_repro_lib.py: zarr_repro.py up to its first print
nice -n 18 uv run python vcf_controls.py "$TMPDIR"
```

## Output, 2026-12-24 (the same on 0.37.0 and 0.38.0, polars 2.1.0, but the race's counts)

```
(1) FILTER, by what variant_filter holds (row % 3: PASS set / no flag / q10 set):
  0 -> ["PASS"], 1 -> ["PASS"], 2 -> ["q10"]
(4) missing vs fill sentinels (row 0 missing, row 1 fill):
  AF values: [[nan], [nan]] bits: ['0x7f800001', '0x7f800002']
  AF dtype: List(Float32)  null count in rows 0-1: [[False], [False]]
  DP values: [-1, -2, 7] dtype: Int8
(5) version reported, with and without vcf_meta_information:
  with [fileformat, VCFv4.3]: VCFv4.3 / with VCFv4.2: VCFv4.2 / with no vcf_meta_information: VCFv4.3
(3) contigs in the frame's metadata (the store has contig_id and contig_length):
  contigs: []
  the same from scan_vcf on a VCF with one ##contig: [{'id': 'chr1', 'length': 248956422}]
(2) two stores named out.vcz in two folders, DP 7 in a/ and 9 in b/:
  a scanned, b scanned, then collect a: 7  b: 9
  read_vcf_zarr a then b, eager: 7 9
  control, scan_vcf a/out.vcf then b/out.vcf, collect a: 7  b: 9
race, 80 scans from 8 threads: 0.37.0: 46 ok, 24 "table out_vcz already exists", 10 "No table named 'out_vcz'";
  0.38.0: 55 ok, 16 and 9; no cross-read in either
VCF controls (read_vcf): PASS / "" / q10 for FILTER PASS / . / q10; DP=. and AF=. read as null
```

## zarr_repro.py

```python
"""Repro of the five VCF Zarr gaps RM359 met, on datafusion-bio-formats' own bio2zarr fixture.

Each changed array is rewritten uncompressed, so its bytes are known without a Zarr library.
Usage: uv run python zarr_repro.py FIXTURE_DIR WORK_DIR
"""

import json
import shutil
import struct
import sys
import tempfile
from importlib.metadata import version
from pathlib import Path

import polars as pl
import polars_bio as pb
import pyarrow as pa

FIXTURE = Path(sys.argv[1])
WORK = Path(tempfile.mkdtemp(dir=sys.argv[2]))
N = 1000
MISSING_F32 = struct.pack("<I", 0x7F800001)
FILL_F32 = struct.pack("<I", 0x7F800002)


def array(store: Path, name: str, shape: list[int], dtype: str, raw: bytes, filters: list | None = None) -> None:
    """Replace array `name` with one uncompressed chunk holding `raw`."""
    d = store / name
    for f in d.iterdir():
        if not f.name.startswith("."):
            f.unlink()
    meta = json.loads((d / ".zarray").read_text())
    meta.update(shape=shape, chunks=shape, dtype=dtype, compressor=None, filters=filters, fill_value=None if dtype != "|O" else "")
    (d / ".zarray").write_text(json.dumps(meta))
    (d / ".".join("0" for _ in shape)).write_bytes(raw)


def vlen(items: list[str]) -> bytes:
    out = struct.pack("<I", len(items))
    for s in items:
        b = s.encode()
        out += struct.pack("<I", len(b)) + b
    return out


def store(where: Path, dp: int = 7) -> Path:
    s = where / "out.vcz"
    shutil.copytree(FIXTURE, s)
    array(s, "filter_id", [2], "|O", vlen(["PASS", "q10"]), [{"id": "vlen-utf8"}])
    # row % 3: 0 -> PASS set, 1 -> no flag set (VCF FILTER "."), 2 -> q10 set
    flags = b"".join({0: b"\x01\x00", 1: b"\x00\x00", 2: b"\x00\x01"}[i % 3] for i in range(N))
    array(s, "variant_filter", [N, 2], "|b1", flags)
    # AF: row 0 missing NaN, row 1 fill NaN, the rest 0.25
    af = MISSING_F32 + FILL_F32 + struct.pack("<f", 0.25) * (N - 2)
    array(s, "variant_AF", [N, 1], "<f4", af)
    # DP: row 0 missing (-1), row 1 fill (-2), the rest `dp`
    array(s, "variant_DP", [N], "|i1", struct.pack("<bb", -1, -2) + struct.pack("<b", dp) * (N - 2))
    return s


print(f"polars-bio {version('polars-bio')}, polars {pl.__version__}")
main = store(WORK)
df = pb.read_vcf_zarr(str(main), use_zero_based=False)

print("\n(1) FILTER, by what variant_filter holds (row % 3: PASS set / no flag / q10 set):")
print(df.with_row_index().group_by(pl.col("index") % 3).agg(pl.col("filter").unique().sort()).sort("index"))

print("\n(4) missing vs fill sentinels (row 0 missing, row 1 fill):")
af = df["AF"].head(2).to_arrow()
flat = pa.concat_arrays([c.flatten() for c in af.chunks]) if isinstance(af, pa.ChunkedArray) else af.flatten()
print("  AF values:", df["AF"].head(2).to_list(), "bits:", [hex(b) for b in flat.view(pa.uint32()).to_pylist()])
print("  AF dtype:", df.schema["AF"], " null count in rows 0-1:", df["AF"].head(2).list.eval(pl.element().is_null()).to_list())
print("  DP values:", df["DP"].head(3).to_list(), "dtype:", df.schema["DP"])

print("\n(5) version reported, with and without vcf_meta_information:")
print("  with [fileformat, VCFv4.3]:", pb.get_metadata(pb.scan_vcf_zarr(str(main))).get("header", {}).get("version"))
for fmt in ("VCFv4.2", None):
    w = WORK / f"v{fmt}"
    w.mkdir()
    s = store(w)
    attrs = json.loads((s / ".zattrs").read_text())
    if fmt is None:
        attrs.pop("vcf_meta_information")
    else:
        attrs["vcf_meta_information"] = [["fileformat", fmt]]
    (s / ".zattrs").write_text(json.dumps(attrs))
    print(f"  with {'no vcf_meta_information' if fmt is None else fmt}:", pb.get_metadata(pb.scan_vcf_zarr(str(s))).get("header", {}).get("version"))

print("\n(3) contigs in the frame's metadata (the store has contig_id and contig_length):")
md = pb.get_metadata(pb.scan_vcf_zarr(str(main)))
print("  header keys:", sorted((md.get("header") or {}).keys()))
print("  contigs:", (md.get("header") or {}).get("contigs"))
vcf = WORK / "c.vcf"
vcf.write_text("##fileformat=VCFv4.3\n##contig=<ID=chr1,length=248956422>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n")
print("  the same from scan_vcf on a VCF with one ##contig:", (pb.get_metadata(pb.scan_vcf(str(vcf))).get("header") or {}).get("contigs"))

print("\n(2) two stores named out.vcz in two folders, DP 7 in a/ and 9 in b/:")
a, b = WORK / "a", WORK / "b"
a.mkdir(), b.mkdir()
sa, sb = store(a, 7), store(b, 9)
la = pb.scan_vcf_zarr(str(sa))
lb = pb.scan_vcf_zarr(str(sb))
print("  a scanned, b scanned, then collect a:", la.select(pl.col("DP").tail(1)).collect().item(), " b:", lb.select(pl.col("DP").tail(1)).collect().item())
print("  read_vcf_zarr a then b, eager:", pb.read_vcf_zarr(str(sa))["DP"][-1], pb.read_vcf_zarr(str(sb))["DP"][-1])
# Control: the same with two VCFs named out.vcf
for d, dp in ((a, 7), (b, 9)):
    (d / "out.vcf").write_text(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t.\tPASS\tDP={dp}\n"
    )
va = pb.scan_vcf(str(a / "out.vcf"), info_fields=["DP"])
vb = pb.scan_vcf(str(b / "out.vcf"), info_fields=["DP"])
print("  control, scan_vcf a/out.vcf then b/out.vcf, collect a:", va.collect()["DP"].item(), " b:", vb.collect()["DP"].item())
shutil.rmtree(WORK)
```

## zarr_race.py

```python
"""Do two stores named out.vcz cross-read when scanned from several threads? Usage: zarr_race.py FIXTURE WORK"""
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from zarr_repro_lib import WORK, store  # noqa: E402
import polars_bio as pb  # noqa: E402

a, b = WORK / "a", WORK / "b"
a.mkdir(), b.mkdir()
paths = {7: str(store(a, 7)), 9: str(store(b, 9))}

def job(i: int) -> str:
    want = 7 if i % 2 else 9
    try:
        got = pb.scan_vcf_zarr(paths[want]).collect()["DP"][-1]
        return "ok" if got == want else f"CROSS-READ want {want} got {got}"
    except Exception as e:
        return f"{type(e).__name__}: {str(e)[:90]}"

tally = Counter()
for _ in range(10):
    with ThreadPoolExecutor(8) as ex:
        tally.update(ex.map(job, range(8)))
for k, v in tally.most_common():
    print(v, k)
```

## vcf_controls.py

```python
"""The VCF side of P30/P31: FILTER '.' vs PASS, and an INFO/FORMAT '.' value. Usage: vcf_controls.py WORKDIR"""
import sys
from importlib.metadata import version
from pathlib import Path
import polars_bio as pb
p = Path(sys.argv[1]) / "controls.vcf"
p.write_text(
    "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n##FILTER=<ID=q10,Description=\"q\">\n"
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr1\t100\t.\tA\tG\t.\tPASS\tDP=7;AF=0.25\n"
    "chr1\t200\t.\tA\tG\t.\t.\tDP=.;AF=.\n"
    "chr1\t300\t.\tA\tG\t.\tq10\tDP=7;AF=0.25\n"
)
df = pb.read_vcf(str(p), info_fields=["DP", "AF"], use_zero_based=False)
print("polars-bio", version("polars-bio"))
print(df.select("start", "filter", "DP", "AF").to_dicts())
p.unlink()
```
