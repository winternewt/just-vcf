"""Measure the karyotype lines on 1000 Genomes samples joint-called on T2T-CHM13v2.0 (RM286).

The callset: the 1000 Genomes Project's 3,202 high-coverage samples joint-called on T2T-CHM13v2.0 by
the T2T consortium (its header records GATK 4.1.9.0 GenomicsDBImport, SelectVariants and ApplyVQSR, then bcftools 1.9 keeping PASS), one VCF per chromosome
with a `.tbi`, public at `BASE`. The pipeline is sex-aware by the reported sex: a reported male's
non-PAR X is called haploid, and chrY is called for reported males only (its file has 1,599 columns,
chrX's 3,202). Sex and population come from the high-coverage release's two sample sheets (`SHEETS`),
which disagree on one sample's sex (HG02300).

A per-sample load of a 3,202-sample, 54 GB chromosome file reads every sample's columns of every record
(docs/DOGFOODING.md F36), so the files are cut here first, once, with the standard library and HTTP
range reads, and each sample's cut is then loaded and measured by just-vcf itself:

1. `select`: the calibration set, a fixed number of founders (no parent in the pedigree sheet) per
   reported sex and superpopulation, the first by SHA-256 of the sample id, plus any `--add` sample.
2. `fetch`: each window of `WINDOWS` cut from the remote file through its `.tbi` (the linear index's
   16 kb windows, so a few records just outside a window come along), every sample kept, the records'
   bytes as published. chr20 and chrX are windows spread along the chromosome, chrY is taken whole.
3. `split`: one pass over each window writes, for every selected sample, the nine fixed columns and
   that sample's own column, picked by name in each file's own `#CHROM` line, to one BGZF VCF per
   sample under the chrX file's header (`bcftools view -s` without recomputing INFO does the same). A
   sample absent from a file (a reported female in chrY) gets no rows from it.
4. `measure`: `just_vcf.load` and `sex_chromosome_evidence` on each sample's file, and the same
   measurement on the odd and the even windows alone (`karyotype.measure`), written to `results.tsv`.
5. `summary`: the distributions per group.

    uv run python scripts/t2t_1kgp_karyotype.py select ROOT --per-group 20 --add HG02300
    uv run python scripts/t2t_1kgp_karyotype.py fetch ROOT
    uv run python scripts/t2t_1kgp_karyotype.py split ROOT
    uv run python scripts/t2t_1kgp_karyotype.py measure ROOT
    uv run python scripts/t2t_1kgp_karyotype.py summary ROOT

ROOT then holds `samples.tsv`, `slices/`, `samples/<id>.vcf.gz` and `results.tsv`; point
`JUST_VCF_T2T_1KGP_DIR` at it for the opt-in test (tests/test_t2t_karyotype.py).
"""

import concurrent.futures
import csv
import gzip
import hashlib
import logging
import multiprocessing
import struct
import subprocess
import zlib
from pathlib import Path
from statistics import median
from typing import Annotated

import httpx
import polars as pl
import typer

from just_vcf import load, sex_chromosome_evidence
from just_vcf.bgzf import BgzfWriter
from just_vcf.karyotype import estimate, measure
from just_vcf.schema import CallsetType

log = logging.getLogger("t2t_1kgp_karyotype")

BASE = "https://human-pangenomics.s3.amazonaws.com/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/all_samples_3202"
FILE = "1KGP.CHM13v2.0.{chrom}.recalibrated.snp_indel.pass.vcf.gz"
SHEETS = {
    "pedigree": "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt",
    "population": "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt",
}

WINDOWS: tuple[tuple[str, int, int], ...] = (
    *(("chr20", start, start + 499_999) for start in (3_000_001, 10_000_001, 17_000_001, 23_000_001, 33_000_001, 40_000_001, 50_000_001, 60_000_001)),
    *(("chrX", start, start + 999_999) for start in (6_000_001, 18_000_001, 30_000_001, 42_000_001, 52_000_001, 66_000_001, 78_000_001, 90_000_001, 102_000_001, 114_000_001, 126_000_001, 140_000_001)),
    ("chrY", 1, 62_460_029),
)
"""chr20: eight 0.5 Mb windows off its centromere (4 Mb of 66.2). chrX: twelve 1 Mb windows between the
PARs, off the centromere (12 Mb of 151.5). chrY: whole, so the library places the X-degenerate Y itself.
1-based closed."""

EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")

app = typer.Typer(add_completion=False, help=__doc__.split("\n\n")[0])


def _get(url: str, start: int, end: int) -> bytes:
    """One byte range, through curl: httpx read these ranges at about a tenth of curl's speed here."""
    body = subprocess.run(["curl", "-sf", "--retry", "5", "-r", f"{start}-{end}", url], check=True, capture_output=True).stdout
    if len(body) != end - start + 1:
        raise RuntimeError(f"{url}: short read at {start}")
    return body


def _fetch(url: str, start: int, end: int, chunk: int = 32 << 20, workers: int = 6) -> bytes:
    ranges = [(s, min(s + chunk - 1, end)) for s in range(start, end + 1, chunk)]
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        return b"".join(pool.map(lambda r: _get(url, *r), ranges))


def _length(url: str) -> int:
    response = httpx.head(url, timeout=60)
    response.raise_for_status()
    return int(response.headers["content-length"])


def _linear_index(tbi: bytes, chrom: str) -> list[int]:
    """The contig's tabix linear index: per 16 kb window, the smallest virtual offset of a record in it."""
    raw = gzip.decompress(tbi)
    if raw[:4] != b"TBI\x01":
        raise ValueError("not a tabix index")
    n_ref, *_, l_nm = struct.unpack_from("<8i", raw, 4)
    names = [name.decode() for name in raw[36 : 36 + l_nm].rstrip(b"\0").split(b"\0")]
    offset = 36 + l_nm
    for ref in range(n_ref):
        (n_bin,) = struct.unpack_from("<i", raw, offset)
        offset += 4
        for _ in range(n_bin):
            _bin, n_chunk = struct.unpack_from("<Ii", raw, offset)
            offset += 8 + 16 * n_chunk
        (n_intv,) = struct.unpack_from("<i", raw, offset)
        offset += 4
        if names[ref] == chrom:
            return list(struct.unpack_from(f"<{n_intv}Q", raw, offset))
        offset += 8 * n_intv
    raise KeyError(chrom)


def _block_length(data: bytes, pos: int) -> int:
    if data[pos : pos + 4] != b"\x1f\x8b\x08\x04":
        raise ValueError(f"no BGZF block at {pos}")
    (xlen,) = struct.unpack_from("<H", data, pos + 10)
    extra, i = data[pos + 12 : pos + 12 + xlen], 0
    while i < len(extra):
        (slen,) = struct.unpack_from("<H", extra, i + 2)
        if extra[i : i + 2] == b"BC":
            return struct.unpack_from("<H", extra, i + 4)[0] + 1
        i += 4 + slen
    raise ValueError("BGZF block without BSIZE")


def _deflate(payload: bytes) -> bytes:
    out = []
    for i in range(0, len(payload), 0xFF00):
        piece = payload[i : i + 0xFF00]
        compressor = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = compressor.compress(piece) + compressor.flush()
        head = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(body) + 25)
        out.append(head + body + struct.pack("<II", zlib.crc32(piece), len(piece)))
    return b"".join(out)


def slice_window(chrom: str, start: int, end: int, out: Path) -> None:
    """The header and the records of one window, cut from the remote file at its index's virtual offsets."""
    url = f"{BASE}/{FILE.format(chrom=chrom)}"
    size = _length(url)
    linear = _linear_index(_fetch(url + ".tbi", 0, _length(url + ".tbi") - 1), chrom)
    first_record = min(v for v in linear if v)
    head = _fetch(url, 0, (first_record >> 16) + 0x10000)
    header_tail = zlib.decompress(head[first_record >> 16 : (first_record >> 16) + _block_length(head, first_record >> 16)], 31)
    w0, w1 = (start - 1) >> 14, (end - 1) >> 14
    begin = next(v for v in linear[min(w0, len(linear) - 1) :] if v)
    stop = next((v for v in linear[w1 + 1 :] if v), None)
    last_block = (stop >> 16) if stop is not None else size - len(EOF)
    data = _fetch(url, begin >> 16, min(last_block + 0x10000, size) - 1)
    part = out.with_suffix(".part")
    with part.open("wb") as handle:
        handle.write(head[: first_record >> 16])
        handle.write(_deflate(header_tail[: first_record & 0xFFFF]))
        pos = 0
        while (begin >> 16) + pos < last_block:
            length = _block_length(data, pos)
            block = data[pos : pos + length]
            handle.write(_deflate(zlib.decompress(block, 31)[begin & 0xFFFF :]) if pos == 0 else block)
            pos += length
        if stop is not None:
            text = zlib.decompress(data[pos : pos + _block_length(data, pos)], 31)
            cut = text[(begin & 0xFFFF) if pos == 0 else 0 : stop & 0xFFFF]
            if cut:
                handle.write(_deflate(cut))
        handle.write(EOF)
    part.rename(out)


def window_path(root: Path, chrom: str, start: int) -> Path:
    return root / "slices" / f"{chrom}_{start}.vcf.gz"


def read_samples(root: Path) -> list[dict[str, str]]:
    with (root / "samples.tsv").open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@app.command()
def select(root: Path, per_group: int = 20, add: Annotated[list[str] | None, typer.Option(help="Samples to add to the set")] = None) -> None:
    """Write samples.tsv: `per_group` founders per reported sex and superpopulation, plus `--add`."""
    root.mkdir(parents=True, exist_ok=True)
    sheets = {}
    for name, url in SHEETS.items():
        path = root / Path(url).name
        if not path.exists():
            path.write_bytes(httpx.get(url, timeout=120).raise_for_status().content)
        with path.open() as handle:
            header, *lines = handle.read().splitlines()
        key = header.split().index("sampleID" if name == "pedigree" else "SampleID")
        sheets[name] = {row[key]: row for row in (line.split() for line in lines) if row}
    pedigree, population = sheets["pedigree"], sheets["population"]
    rows = []
    for sample, (_, father, mother, sex) in pedigree.items():
        _family, _id, _father, _mother, sex_2013, pop, superpop = population[sample]
        rows.append({"sample": sample, "sex": sex, "sex_2013_sheet": sex_2013, "population": pop, "superpopulation": superpop, "founder": father == "0" and mother == "0"})
    chosen = []
    for superpop in sorted({row["superpopulation"] for row in rows}):
        for sex in ("1", "2"):
            group = sorted((r for r in rows if r["founder"] and r["superpopulation"] == superpop and r["sex"] == sex), key=lambda r: hashlib.sha256(r["sample"].encode()).hexdigest())
            chosen += group[:per_group]
    chosen += [r for r in rows if r["sample"] in (add or []) and r not in chosen]
    with (root / "samples.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, ["sample", "sex", "sex_2013_sheet", "population", "superpopulation"], delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(chosen)
    log.info("%d samples", len(chosen))


@app.command()
def fetch(root: Path) -> None:
    """Cut every window of WINDOWS from the remote files into ROOT/slices/."""
    (root / "slices").mkdir(parents=True, exist_ok=True)
    for chrom, start, end in WINDOWS:
        out = window_path(root, chrom, start)
        if not out.exists():
            log.info("fetching %s:%d-%d", chrom, start, end)
            slice_window(chrom, start, end, out)


@app.command()
def split(root: Path) -> None:
    """One BGZF VCF per selected sample: the nine fixed columns and its own, from every window."""
    samples = [row["sample"] for row in read_samples(root)]
    out_dir = root / "samples"
    out_dir.mkdir(exist_ok=True)
    meta: list[bytes] = []
    with gzip.open(window_path(root, "chrX", WINDOWS[8][1]), "rb") as handle:
        for line in handle:
            if not line.startswith(b"##"):
                break
            meta.append(line)
    files = {sample: (out_dir / f"{sample}.vcf.gz.part").open("wb") for sample in samples}
    writers = {sample: BgzfWriter(files[sample], threads=1) for sample in samples}
    for sample, writer in writers.items():
        writer.write(b"".join(meta) + b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample.encode() + b"\n")
    for chrom, start, _end in WINDOWS:
        log.info("splitting %s:%d", chrom, start)
        with gzip.open(window_path(root, chrom, start), "rb") as handle:
            columns: dict[str, int] = {}
            for line in handle:
                if line.startswith(b"##"):
                    continue
                if line.startswith(b"#CHROM"):
                    names = line.rstrip(b"\n").decode().split("\t")
                    columns = {sample: names.index(sample) for sample in samples if sample in names}
                    continue
                fields = line.rstrip(b"\n").split(b"\t")
                fixed = b"\t".join(fields[:9])
                for sample, column in columns.items():
                    writers[sample].write(fixed + b"\t" + fields[column] + b"\n")
    for sample in samples:
        writers[sample].close()
        files[sample].close()
        (out_dir / f"{sample}.vcf.gz.part").rename(out_dir / f"{sample}.vcf.gz")


def _half(chrom_windows: list[tuple[str, int, int]]) -> pl.Expr:
    """Rows inside the given windows (the library's canonical `chrom` drops `chr`)."""
    return pl.any_horizontal([(pl.col("chrom") == chrom.removeprefix("chr")) & pl.col("pos").is_between(start - 16_384, end + 16_384) for chrom, start, end in chrom_windows])


def measure_sample(path: Path) -> dict[str, object]:
    loaded = load(path)
    evidence = sex_chromosome_evidence(loaded)[0]
    facet = loaded.facets.select("callset_type", "assembly_label", "caller").collect().row(0, named=True)
    row: dict[str, object] = {
        "sample": path.name.removesuffix(".vcf.gz"),
        "callset_type": facet["callset_type"],
        "assembly_label": facet["assembly_label"],
        "reason": evidence.reason,
        "x_diploid_alt": evidence.x_heterozygosity.diploid_alt_sites,
        "x_haploid_alt": evidence.x_heterozygosity.haploid_alt_sites,
        "x_het_share": evidence.x_heterozygosity.het_share,
        "x_balance": evidence.x_heterozygosity.median_het_allele_balance,
        "chr20_sites": evidence.depth.reference_sites,
        "chr20_median_dp": evidence.depth.reference_median_dp,
        "x_sites": evidence.depth.x_sites,
        "x_median_dp": evidence.depth.x_median_dp,
        "x_ratio": evidence.depth.x_ratio,
        "y_sites": evidence.depth.y_sites,
        "y_median_dp": evidence.depth.y_median_dp,
        "y_ratio": evidence.depth.y_ratio,
    }
    # Split-half: the odd and the even windows of chr20 and chrX each measured alone, chrY whole in both.
    paired = [w for w in WINDOWS if w[0] != "chrY"]
    for name, windows in (("odd", paired[0::2]), ("even", paired[1::2])):
        calls = loaded.calls.filter(_half(windows) | (pl.col("chrom") == "Y"))
        half = estimate(measure(calls, facet["assembly_label"]), "half", facet["assembly_label"], CallsetType.WGS)
        row[f"x_ratio_{name}"] = half.depth.x_ratio
        row[f"x_het_share_{name}"] = half.x_heterozygosity.het_share
        row[f"y_ratio_{name}"] = half.depth.y_ratio
    return row


@app.command(name="measure")
def measure_all(root: Path, workers: int = 3) -> None:
    """Load and measure every sample's file with just-vcf; write ROOT/results.tsv."""
    samples = read_samples(root)
    paths = [root / "samples" / f"{row['sample']}.vcf.gz" for row in samples]
    # Spawned, not forked: a worker forked after polars has started its thread pool deadlocks.
    with concurrent.futures.ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        results = list(pool.map(measure_sample, paths))
    labels = {row["sample"]: row for row in samples}
    with (root / "results.tsv").open("w") as handle:
        fields = ["sample", "sex", "sex_2013_sheet", "population", "superpopulation", *[k for k in results[0] if k != "sample"]]
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        for result in results:
            writer.writerow({**labels[result["sample"]], **result})


def _range(values: list[float]) -> str:
    return f"{min(values):.3f}-{max(values):.3f} (median {median(values):.3f}, n={len(values)})" if values else "none"


@app.command()
def summary(root: Path) -> None:
    """The measured distributions per reported sex (and per superpopulation for the X depth ratio)."""
    with (root / "results.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    number = lambda value: float(value) if value not in ("", "None") else None
    for sex, label in (("1", "male"), ("2", "female")):
        group = [r for r in rows if r["sex"] == sex]
        print(f"{label}: {len(group)}")
        for key in ("x_het_share", "x_ratio", "y_ratio", "x_balance", "chr20_median_dp"):
            print(f"  {key}: {_range([v for r in group if (v := number(r[key])) is not None])}  missing {sum(number(r[key]) is None for r in group)}")
        for key in ("x_diploid_alt", "x_haploid_alt", "x_sites", "y_sites", "chr20_sites"):
            print(f"  {key}: {_range([float(r[key]) for r in group])}")
        for key in ("x_ratio", "y_ratio"):
            drift = [abs(number(r[f"{key}_odd"]) - number(r[f"{key}_even"])) for r in group if number(r[f"{key}_odd"]) and number(r[f"{key}_even"])]
            print(f"  {key} split-half |odd-even|: {_range(drift)}")
            halves = [v for r in group for half in ("odd", "even") if (v := number(r[f"{key}_{half}"])) is not None]
            print(f"  {key} over either half alone: {_range(halves)}")
        for superpop in sorted({r["superpopulation"] for r in group}):
            print(f"    {superpop} x_ratio: {_range([v for r in group if r['superpopulation'] == superpop and (v := number(r['x_ratio'])) is not None])}")
    print("reasons:", sorted({(r["sex"], r["reason"], r["callset_type"], r["assembly_label"]) for r in rows}))


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING, format="%(asctime)s %(message)s")
    log.setLevel(logging.INFO)
    app()
