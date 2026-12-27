# Digests of the data on /data (RM379, 2026-12-25)

On 2026-12-24 data was copied onto `/data` from the old NTFS disk, and one file came through damaged: GRCh37 chr7
in the refget store at `/data/just-dna-cache/rm327/reference` (RM374). `/data`'s own Btrfs scrub is clean
(desk #1313), so the copy is the suspect. This is the check of everything under `/data/just-dna-cache` that
just-vcf or its tests read. Each file was compared with a digest kept apart from it: the publisher's, or
one recorded when the file was written. This check wrote nothing on `/data`. The default cache is live, though:
another session created `just-vcf/reference_checks/` at 17:08 CET while the check ran, so its entry counts
below are a snapshot. Files were hashed one at a time at
`nice -n 18`. Refget stores were read by `just-vcf verify-reference` with `JUST_VCF_CACHE_DIR` pointed
elsewhere, and a `find -newer` afterwards showed nothing written under the stores.

**Result: 36 match, 1 mismatch (already fetched again), no digest for 5 files and 3 caches.** The one
mismatch is RM374's known chr7. RM374 rebuilt that store at `/cache/just-dna-cache/rm374/reference`, which
`verify-reference` read today as 265 of 265, and the tests and PROVENANCE already name the `/cache` copy, so
nothing was fetched again and no path moved. Since RM389 (2026-12-27) the tests read the same two collections,
byte for byte, from `/cache/just-dna-cache/rm381/reference` ("One GRCh37 and GRCh38 store on `/cache`", below).

Which files came over in the copy cannot be told for every file. The rm327 files (273, born on `/data`
2026-12-24 13:46) and the rm351 files (20, born 18:43) have modification times older than their birth, so they
were copied with their times kept. Every other file has a birth time equal to its modification time. That
does not prove it was written on `/data`. The rm337 chain is dated 2026-12-24, yet it holds UCSC's edition
from before 2026-12-15 (below), so it came from an older copy.

For the files with no digest, birth times are the only evidence. RM322's store files were born on `/data` 34 to
464 seconds before the manifest records each facet as added, which is when the add wrote them. Every file in
the 107 entries of the default cache and RM322's cache was born between its manifest's `created` and `last_used`.
So both were written in place on `/data`, not copied there (the two empty `pgen/` entries hold no file to date).

## The table

GIAB publishes no md5 beside the v4.2.1 benchmark files: the release's `md5.in` lists only the README and the
`phasetransfer` files. Its S3 mirror's ETags stand in. A one-part ETag is the file's md5, and a multipart one
is checked by hashing the file in the same parts.

| File (under `/data/just-dna-cache/`) | Source of truth | Result |
|---|---|---|
| `rm337/giab/HG002_GRCh37_1_22_v4.2.1_benchmark.vcf.gz` | GIAB's S3 mirror (`giab.s3.amazonaws.com/release/...`): multipart ETag `61b5d4ee…-12` (15 MiB parts) and 176,274,136 bytes, equal to NCBI's `Content-Length`; PROVENANCE's md5 `ca24fb39…` | match |
| `rm351/giab/HG002_GRCh37_1_22_v4.2.1_benchmark.vcf.gz` (a copy of the above) | as above | match |
| `rm351/giab/HG002_GRCh37_1_22_v4.2.1_benchmark_noinconsistent.bed` | GIAB's S3 ETag (one part, so the md5) `03de38ff…`, equal to PROVENANCE's | match |
| `rm351/giab/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` | GIAB's S3 ETag `97265e92…`, equal to PROVENANCE's | match |
| `rm351/giab/HG002_GRCh38_1_22_v4.2.1_benchmark.chr21_22.vcf.gz` | a cut, so nothing is published for it: read again from GIAB's GRCh38 benchmark by a remote tabix query on 2026-12-25 (header, chr21, chr22). The decompressed text has the same md5 (`7a9d8a28…`) and the same 105,494 records | match (read again) |
| `rm355/giab/HG002_hg19_chr21_22.genome.vcf.gz` | PROVENANCE's sha256 `255d0425…`, recorded when the cut was made | match |
| `rm355/giab/HG002_hg19_chr21_22.genome.vcf.gz.tbi` | rebuilt from the file above with pysam's `tabix_index`: the same md5, `e0a8ef72…` | match (rebuilt) |
| `rm355/giab/`'s four links | they point at the rm351 files above | (counted there) |
| `rm327/giab/GRCh37_alldifficultregions.bed.gz` | GIAB's `genome-stratifications/v3.6/genome-stratifications-md5s.txt`, `7bf8805c…` | match |
| `rm327/giab/GRCh37_notinalldifficultregions.bed.gz` | the same list, `91b7515b…` | match |
| `giab_stratifications/v3.6/GRCh38_alllowmapandsegdupregions.bed.gz` | the same list, `b1b8a7e3…` | match |
| `rm337/ref/hg19ToHg38.over.chain.gz` | UCSC's `hg19/liftOver/md5sum.txt` as the Wayback Machine archived it on 2024-12-09, 2026-02-13 and 2026-02-14: `35887f73…`, equal to PROVENANCE's. UCSC replaced the file on 2026-12-15 (now 225,277 bytes, md5 `b98bdc3f…`), so today's `md5sum.txt` names the new edition | match (superseded upstream) |
| `rm351/ref/hg19ToHg38.over.chain.gz` | as above | match (superseded upstream) |
| `rm337/ref/hg19.chr21.fa.gz`, `hg19.chr22.fa.gz` | UCSC's `hg19/chromosomes/md5sum.txt` | match (2) |
| `rm337/ref/hg38.chr21.fa.gz`, `hg38.chr22.fa.gz` | UCSC's `hg38/chromosomes/md5sum.txt` | match (2) |
| `rm351/ref/hg19.chr21_22.fa`, `hg38.chr21_22.fa` | the two UCSC files of each build above, decompressed and concatenated: the same md5 (`99231019…`, `c9ba4025…`) | match (2, derived) |
| `rm322/gvcf/`: `dv100_wgs.g.vcf.gz`, `dt110_wgs.g.vcf.gz`, `dt110_wgs.vcf.gz`, `dv100_pacbio.g.vcf.gz`, `dt110_pacbio.g.vcf.gz`, `cgt7_pdv.g.vcf.gz`, `hprc21.g.vcf.gz`, `coolmps30.g.vcf.gz` | Google Cloud Storage's `x-goog-hash` md5 and size, read from each URL in `rm322/sizes.tsv`; and the `source_sha256` that `rm322/store_hg002`'s `facets.parquet` recorded when each file was loaded on 2026-12-24 | match (8, on both) |
| `rm322/gvcf/`: `dragen_graph.gvcf.gz`, `dragen_linear.gvcf.gz`, `pb_revio.g.vcf.gz`, `clair3_ont.vcf.gz` | the S3 multipart ETag and size at each URL (5 MiB parts for the two DRAGEN files, 64 MiB for PacBio's, 8 MiB for ONT's); and the facets' `source_sha256` | match (4, on both) |
| `rm322/ref/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz` | NCBI's `md5checksums.txt` beside it, `a08035b6…` | match |
| `rm322/ref/unmasked_cognates_of_masked_CEN_PAR.txt` | the same list, `0e290b09…` | match |
| `rm322/ref/Homo_sapiens_assembly38.fasta` | Broad's bucket (`gcp-public-data--broad-references/hg38/v0/`), GCS md5 `7ff13495…` | match |
| `rm322/refstore` | `verify-reference`: 3,384 of 3,384 sequences match (collections `Cs-_YD8a…`, `EiFob05a…`, `oLfPx0NO…`) | match |
| `rm337/store` | `verify-reference`: 24 of 24 (`JCJDEkvc…`, GRCh37) | match |
| `rm351/ref/store` | `verify-reference`: 4 of 4 | match |
| `rm327/reference` | `verify-reference`: 264 of 265. GRCh37 chr7 does not match (4,133 letters outside IUPAC), as RM374 found | **mismatch**: rebuilt by RM374 at `/cache/just-dna-cache/rm374/reference`, 265 of 265 today; since RM389 read from `rm381/reference`, the same files by sha256 |
| `rm322/ref/README_analysis_sets.txt` | not in NCBI's `md5checksums.txt` | no digest |
| `rm322/ref/*.rgsi`, `rm351/ref/*.rgsi` (4) | gtars' index of a FASTA, written here; nothing records its digest | no digest (4) |
| `rm322/store_hg002/` (`manifest.json` and 12 facets of 4 parquet files each) | the store's manifest keeps each facet's id, time and warnings, and no digest of its files | no digest |
| `just-vcf/` (the default cache, `~/.cache/just-vcf`): `frames/` 52 entries (25 `frames_spill`, 13 `resolve_spill`, 13 `lift_spill`, 1 `normalize_spill`), `pgen/` 2 `work_copy` (empty), `stats/` 17 `scan_stats` | each manifest keeps its input's sha256 and the entry's total size; the size equals the size on disk for all 71. No digest of the entry's own files | no digest (sizes equal) |
| `rm322/jvcache/` (RM322's own cache: 12 `frames_spill`, 14 `resolve_spill`, 12 `scan_stats`) | as above; sizes equal for all 38 | no digest (sizes equal) |

The finding that the store's and the cache's manifests kept no digest of their own files was F45, resolved by
RM381: both now record each file's size and sha256 and check them before reuse ([PREVIOUS_ISSUES.md](PREVIOUS_ISSUES.md)).

## Not checked, and why

- **Read by neither just-vcf nor its tests:**
  - `test_data/antonkulaga.vcf` is just-dna-lite's test cache, written on 2026-12-25 over about 100 seconds,
    after the copy. It is 7,226,152 bytes of Zenodo 18370498's 482,783,972-byte file of that name, which looks
    like a download cut short. Its md5 (`1a8a71a7…`) equals that of the same byte range fetched from Zenodo, so
    the head is intact and the rest is missing. just-vcf's `JUST_VCF_PUBLIC_GENOMES_DIR` needs the whole file.
  - `ensembl_variations/` and `module_cache.version` are just-dna-lite's.
  - `imputation-extra/` and `pm-trials/` are the PM's imputation trials. Their binaries carry their own `SHA256SUMS`.
  - The working files: `rm322/{scripts,results,logs,uvcache}`, `rm322/sizes.tsv`, `rm337/scripts`.
- **Not on /data:** `hgdp1kgp` is a link to `/cache/just-dna-cache/hgdp1kgp`. PROVENANCE records that the
  sysadmin seat checked every file's sha256 when it moved there.
- **Named in PROVENANCE or the docs, and gone from /data:** `reference/` (`store`, `store-ncbi36`,
  `store-chm13`, `hg18/`, `chm13/`), `liftover/`, `manifests/`, `t2t-1kgp/`, `zenodo/` and
  `just-vcf/dogfood-chm13/`. With nothing there, there is nothing to check. The opt-in tests that read them skip
  until they are fetched again. docs/seats/LEAD_NOTES.md (2026-12-16) lists them among what `/data`'s reformat
  removed, to be fetched or built again. RM381 (2026-12-25) fetched onto `/cache/just-dna-cache/rm381/` what an
  opt-in test reads from them, each file checked against its publisher's digest, and built the stores again
  (`verify-reference`: 352 of 352 sequences). `t2t-1kgp/` and `dogfood-chm13/` are not on this machine
  (docs/PROVENANCE.md, "Locations gone from `/data`").

## The chain's edition

The chain the opt-in liftover tests read (`JUST_VCF_TEST_CHAIN_DIR` at `rm351/ref`, and RM367's copy on `/cache`)
is UCSC's hg19ToHg38 as published until 2026-12-15. It is intact. UCSC has since replaced it with a file 2,421
bytes smaller. RM351's, RM352's, RM355's and RM367's counts were measured on the earlier edition. RM381 compared
the two: every base maps alike, the new edition joins 121 chains into 29 on ten autosomes, X and Y, chr21 and chr22
are untouched, and the HG002 lifts and the opt-in tests' figures are the same on both. The opt-in runs now read the
new edition from `/cache/just-dna-cache/rm381/liftover` (docs/PROVENANCE.md, RM381's row).

## One GRCh37 and GRCh38 store on `/cache` (RM389, 2026-12-27)

RM381 built `/cache/just-dna-cache/rm381/reference` from a copy of RM374's store, `/cache/just-dna-cache/rm374/reference`,
and added GRCh36 and T2T-CHM13 to it, so `/cache` held GRCh37 and GRCh38 twice. Every file of both stores was hashed
(sha256, at `nice -n 18`) and the two lists paired by each file's path inside its store:

- rm374's store holds 271 files and rm381's 346. **No file is in rm374's alone.**
- **267 are identical**: the 265 sequence files (`sequences/*/*.seq`) and the two collections' indexes,
  `collections/fOP7cqLAXIU31eAMrGsK0WN_Htp__AcH.rgsi` (GRCh37) and `collections/oLfPx0NOBKKXMIngGeQ4YewtU4Ge_wKz.rgsi`
  (GRCh38).
- 4 differ, each a store-wide index that adding two collections rewrites: `rgstore.json` (its `modified` time, its
  three digests, its alias namespaces and its sequence bytes), `sequences.rgsi`, `collections.rgci` and
  `aliases/collections/just_vcf_fasta.tsv`. Every line of rm374's copy of the last three is in rm381's.
- 75 are in rm381's alone: 72 sequence files, GRCh36's and T2T-CHM13's two collection indexes, and
  `aliases/collections/just_vcf_assembly.tsv`.

The opt-in tests that read a whole GRCh37 and GRCh38 store then ran once on each store, one file at a time, with
`JUST_VCF_TEST_CHAIN_DIR=/cache/just-dna-cache/rm381/liftover` and `JUST_VCF_GIAB_DIR=/cache/just-dna-cache/rm367/giab`.
Compared test by test from each run's JUnit report, **every test had the same outcome on both**:
`test_liftover_chain_edge.py` 1 passed, `test_liftover_chain.py` 3, `test_masked_reference.py` 63,
`test_pyliftover_oracle.py` 57, and `test_vrs.py` 13 passed and 1 skipped (`test_pgp_hms_slices_equal_vrs_python`, which
needs `JUST_VCF_SAMPLES_DIR`), on each store. No test skipped on rm381's store for finding GRCh36 or T2T-CHM13 beside
GRCh37 and GRCh38: the ones that pick a collection by its label and skip unless there is exactly one
(`test_masked_reference.py`'s real GRCh38 round trip, `test_vrs.py`'s real-store ids) ran there too. Their output was captured, so the comparison is of outcomes only (`test_pyliftover_oracle.py` prints one
line of block counts, not compared). Neither run wrote into either store (`find -newer` on both afterwards).

So the extra assemblies change no answer, and the docs name `rm381/reference` for these tests (docs/PROVENANCE.md).
rm374's folder is handed to the person for removal. Its `src/` held the two GRCh37 FASTAs, Ensembl's and NCBI's (1.7 GB),
which PROVENANCE's RM374 row names with their URLs and digests, to fetch again if they are wanted. The small files beside
them, the md5s computed from each FASTA, Ensembl's `CHECKSUMS`, NCBI's deflines, ENA's registry answers, the md5s the
damaged store recorded, and RM374's `verify` reports, are copied to `/cache/just-dna-cache/rm381/src/rm374/` (96 KB,
each sha256 checked against its original).

## How to repeat it

Hash one file at a time: `nice -n 18 md5sum FILE`. For the S3 sources, compute the multipart ETag at the part size
the ETag's part count implies: the md5 of each part, concatenated, md5'd again, then `-<parts>`. The GCS md5 is
the base64 `md5=` value of the object's `x-goog-hash` header. For a store, run `nice -n 18 env
JUST_VCF_CACHE_DIR=<a scratch dir> uv run just-vcf verify-reference <store>`, which exits 0 only when every
sequence matches.
