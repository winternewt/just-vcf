# just-vcf

Turn consumer and personal genomics files into VCF, and say how sure each step is.

just-vcf reads what another tool already called (a 23andMe or AncestryDNA raw data download, a
genotype table, a VCF or gVCF from a sequencing pipeline) and loads it into lazy
[polars](https://pola.rs) frames on top of [polars-bio](https://github.com/biodatageeks/polars-bio).
From there it can read REF from a reference, normalize, lift over to another assembly, mint GA4GH VRS
ids, and write VCF, gVCF or VCF Zarr. It does not call variants, does not impute genotypes, and its
output is not clinical-grade.

**Pre-1.0.** The Python API, the frames and the command line may change between minor releases. Every
break is recorded in the changelog.

## What it does

- **Loads** the file's format, recognised from its content (compression and archive layers peeled by
  magic bytes, never by extension). Array and table exports: 23andMe (every chip version, and a copy
  re-saved as CSV), AncestryDNA, FamilyTreeDNA (Family Finder and Big Y), Living DNA, Genes for Good,
  deCODEme, SelfDecode, Genos, Color, Illumina GenomeStudio final reports, PLINK `--recode 23`, PLINK 2
  filesets (`.pgen`, `.pvar`, `.psam`; a PLINK 1 `.bed`/`.bim`/`.fam` set converts with
  `plink2 --bfile <prefix> --make-pgen --out <prefix>`, docs/FORMATS.md) and bare rsid tables. Sequencing
  outputs: VCF, BCF and gVCF, a VCF Zarr store (a directory, version 0.4), Complete Genomics `var` and
  `masterVar`, Illumina CASAVA SNP and indel tables, Nirvana JSON, SOAPsnp and GET-Evidence GFF.
  `LOADABLE_FORMATS` lists them all.
- **Takes rows you already hold** (`load_rows`): a frame of positions and genotypes becomes a facet like a
  loaded file's. You state the assembly, what an absent site means and which variant classes were kept; what you leave out is unknown.
- **Describes each facet** it loads: the genome build (stated by the file or inferred from it, and
  unknown when it cannot tell, never a default), the callset type (whole genome, exome, panel, array
  or imputed), the vendor and caller, and for arrays the chip. A chip's absent site is unknown, not
  reference. An imputation server's output keeps its per-site quality (minimac's R2 and ER2, Beagle's
  DR2), and `state_imputed_from` records which chip it was made from, so the two count once.
- **Reads REF from a reference** (`resolve_ref`) kept in a local [refget](https://ga4gh.github.io/refget/)
  store; a FASTA is added to it once. The source's own REF is checked against it, never trusted, and
  never written from the genotype.
- **Normalizes** (`normalize`): splits multi-allelic sites, left-aligns and trims indels.
- **Lifts over** (`liftover`) through a UCSC chain file, checked against both assemblies first, with
  a report row for every row that did not lift. `lift_positions` lifts coordinates that carry no alleles (a
  chip's manifest) through the chain alone, unchecked, with the strand and a reason for each that did not lift.
- **Mints VRS allele ids** (`mint_vrs_ids`) with [gtars](https://github.com/databio/gtars).
- **Writes** VCF 4.3, or 4.5 where a row holds a phase set (`write_vcf`, BGZF with a tabix index),
  gVCF with the reference blocks (`blocks=True`), and VCF Zarr (`write_vcf_zarr`).
- **Compares** facets: `concordance` allele by allele, `readings` for every facet of a person at once (what
  each says at every allele, one row per allele and facet), `relatedness` (KING-robust) and `same_person`,
  and `people` to group one person's files and check they agree. Structural variants take part: each
  allele's stated length is kept, and a symbolic `<DEL>`, `<DUP>` or `<INV>` meets the breakends
  another caller wrote for the same junction, as truvari's `decompose` does. `query` answers counts
  and presence questions about a genome without returning a row.
- **Grades each genotype** instead of calling it present or absent: `genotype_evidence` gives one graded
  value per call and per reference block, `callable_sites` says whether a site could have been called,
  and `just_vcf.consensus` combines one person's facets into a posterior per allele.
- **Keeps one person's facets** in a parquet directory (`Store`); `migrate_store` rewrites one written
  under an older schema version.
- **Reads coverage** as a facet of its own: `read_coverage` takes what mosdepth or `samtools depth` /
  `samtools coverage` already wrote, and `alignment_coverage` measures depth over a BAM or CRAM with
  polars-bio's `depth()`, in fixed windows.
- **Estimates sex-chromosome karyotype**: `sex_chromosome_evidence` per facet, and `person_karyotype`
  for one answer per person across their files, where a liftover of a file counts once and files that
  disagree withhold the answer.

## Install

```bash
pip install just-vcf
# or
uv add just-vcf
```

On x86-64, a CPU with AVX2: polars-bio's published wheels are built for Intel Skylake, so on an older
CPU `import just_vcf` ends the process with an illegal instruction (exit code 132 on Linux) and no Python
error.

Python 3.13 or later. Ancestry estimation (`just_vcf.ancestry`: PCA projection onto a reference
panel with a block-jackknife standard error on each estimate, and `consensus` across several
estimates, where one panel's methods count as one witness)
needs numpy and threadpoolctl, which come with the `ancestry` extra:

```bash
pip install "just-vcf[ancestry]"
```

Liftover (`liftover` for a facet's calls and blocks, `lift_positions` for bare positions) needs nothing extra: it
reads the chain file itself. Its positions are checked in the test suite against pyliftover's reading of the same
chains.

## Use it from Python

```python
import just_vcf

loaded = just_vcf.load("23andme_export.txt")
print(loaded.facets.select("format_id", "assembly_label", "callset_type", "chip").collect())

store = just_vcf.ReferenceStore.open()   # the local store, under the user cache directory
store.add_fasta("GRCh37.fa")             # read once; later calls find it there

loaded = just_vcf.resolve_ref(loaded, store)
loaded = just_vcf.normalize(loaded, store)
loaded = just_vcf.mint_vrs_ids(loaded, store)
written = just_vcf.write_vcf(loaded, "genome.vcf.gz", resolved_only=True)
print(written.rows_written, written.rows_skipped)
```

`load` returns the facets, calls, reference blocks and links as lazy frames, and `loaded.warnings`
counts every row it could not read, by reason. INFO and FORMAT keys the frames do not carry are listed
in `facets.dropped_fields`; a VCF or VCF Zarr load can opt in to them, `just_vcf.load(path, keep_fields=["info.DP",
"format.JDP"])`, which adds a `calls.extra` struct with one field per key and keeps each key's header
declaration in `loaded.extra_declarations`. `write_vcf` and `write_vcf_zarr` write the kept keys back
out under those declarations, and `normalize`, `rejoin_split` and `liftover` carry a per-ALT or
per-allele list (Number A or R) with its allele. Rows that cannot be valid VCF (an array call whose REF
could not be read, say) raise `UnwritableRowsError` unless `resolved_only=True` writes the rest. A whole
genome's no-call blocks, and a whole-genome gVCF's positions outside every block, raise `NoCallSpansError` where
the file would hold no block (a load of it would read them as weak reference): `blocks=True` writes the blocks,
`drop_no_calls=True` leaves them out.

## Command line

The command line prints counts and aggregates only, never rows, sample names or paths:

```bash
just-vcf sniff FILE                      # format, family, container layers, stated build
just-vcf load FILE [--sample NAME] [--keep-field info.KEY ...]  # each facet: assembly, callset type, caller, chip, row counts
just-vcf check FILE --reference REF      # REF read from the reference; ref_check and VRS counts
just-vcf convert FILE OUT.vcf.gz [--keep-field format.KEY ...] [--reference REF] [--normalize] [--lift CHAIN --target-reference FASTA] [--vrs] [--gvcf | --drop-no-calls]
just-vcf verify-reference [STORE]       # every sequence read back against the digests the store recorded; outcome counts
```

`--keep-field` (repeatable, VCF, gVCF and VCF Zarr only) passes `keep_fields` through: `load` counts the rows
holding each kept key, never a value, and `convert` writes them back out. `FILE` may be a VCF Zarr
store's directory; any other directory is a usage error.

Every command takes `--json`. Exit codes: 0 done, 1 crash, 2 usage, 3 unsupported format, 4 several
samples (or `--sample` not in the file), 5 no sample, 6 reference mismatch, 7 damaged BGZF, 8 table
layout, 9 rows that cannot be VCF, 10 unsorted rows, 11 several facets without `--facet`, 12 a
`--keep-field` naming a key the file uses to mark split records, 13 a PLINK 2 fileset that cannot be read
as one (not a plain `.pgen`, a companion missing, or repeated IIDs), 14 a VCF Zarr store polars-bio cannot
read (another version, or Zarr format 3), 15 a damaged reference store (`verify-reference` found a sequence
whose bases no longer hash to what the store recorded, or `check` or `convert` was refused a contig so), 16 a
whole genome's no-call blocks that `convert` without `--gvcf` would leave out (`--drop-no-calls` leaves them out).

## Configuration

| Variable | Default | Meaning |
|---|---|---|
| `JUST_VCF_CACHE_DIR` | the platform's user cache | rewritten inputs, spills and counts the lazy frames read; `just_vcf.clear_cache` removes them |
| `JUST_VCF_CACHE_GRACE_DAYS` | `7` | days an entry written by an older just-vcf version is kept after its last use, since another install sharing the cache may still read it; `0` removes such entries at once |
| `JUST_VCF_CACHE_HEADROOM_BYTES` | `8589934592` (8 GiB) | how much free space the cache's filesystem should have; under it, a warning names what the cache holds and how to free it, once per cache per session. `0` turns the warning off |
| `JUST_VCF_REFERENCE_DIR` | `reference/` under the cache | the refget store REF is read from |
| `JUST_VCF_MANIFESTS_DIR` | unset | Illumina manifest zips, used to resolve an array's `I`/`D` indel codes; unset, those rows stay unread, with a warning |

The command line also reads them from a `.env` file in the working directory or the nearest one above it.

### Reading many genomes in one run

Every `load` leaves a rewritten copy of the input and its parquet spills in the cache, so that coming back to
the same file is cheap. A batch does not come back: it reads each genome once, and every entry is dead weight
from the moment that genome's answer is written. Nothing else drops them — `JUST_VCF_CACHE_GRACE_DAYS` sweeps
only what an *older* version wrote — so the footprint is the sum of every file read, and a run over 195 genomes
filled a 60 GB disk after 85 of them. Sweep each file as you finish with it:

```python
import just_vcf

for path in genomes:
    answer = measure(just_vcf.load(path))
    record(answer)
    just_vcf.clear_cache(source=path)   # this genome's copy and spills, nothing else
```

That keeps the footprint flat at one genome's. Flat is not small: one load can write about twice its compressed
input — 4.1 GiB for a 2.13 GB VCF — so a disk with a few GB free has room for one genome, whatever you sweep.
When the filesystem drops under `JUST_VCF_CACHE_HEADROOM_BYTES`, just-vcf says so once, with what the cache is
holding.

## License

MIT.
