**just-vcf: where it stands** (updated 2026-12-27)

just-vcf reads 23andMe-style array exports, other genotype tables and VCF/gVCF into one set of tables, compares callsets of one person, and writes VCF from them. Version 0.2.2 is the newest on PyPI, uploaded 2026-12-25; `main` already holds the first pieces of 0.3.0.

**Headline results**
- ✅ **0.2.0 and 0.2.1 are published**, tested on both supported versions of polars.
- ⚠️ **Liftover in 0.1.0 and 0.2.0 can state a wrong genotype for some insertions and deletions in repeats**; fixed in 0.2.1, so upgrade. Found on public data: 203 such rows on two chromosomes of HG002.
- ✅ **A caller's own genotype rows and bare positions are accepted** (in 0.2.0): just-prs asked for both and can drop its own copies.
- ✅ **Fields the library does not know can be kept and written back**: on a public whole genome, 5.06 million calls came back equal.
- ✅ **On `main`, not yet released:** many callsets of one genome are compared all at once, one row per variant and callset, tried on single chromosomes of twelve public callsets of HG002 (chromosome 1 now takes under 2 GB of memory, down from 29); PLINK 2 filesets, VCF Zarr stores and ten more consumer file layouts load; a non-human file's contigs 23 to 26 are no longer read as X, Y and MT; an ancestry answer says when a person fits none of the panel's groups; a damaged reference genome file is refused instead of read (one was found on this machine's failing disk); writing a whole genome to VCF no longer drops its unread stretches silently, so code that relied on it must now choose; a merged call always agrees with its own stated probabilities; tables kept in a store or the cache are checked for disk damage before they are read again; loading a large PLINK 2 fileset takes about half the memory.
- ✅ **0.2.2 fixes ancestry for files that miss many panel positions**, as DNA-chip files do: upgrade. On public panels 0.2.1 named the exact population right 80% of the time with nothing missing and 23% with 40% missing; the fix keeps it at 77% to 79%. A second check on 19 real people from outside the panel: 84% with nothing missing, 74% with 70 to 90% missing, and the broad group right every time.
- ⚠️ **Loading can freeze on polars 1.x with only 1 or 2 processor threads**, in 0.2.1 and 0.2.2; `POLARS_MAX_THREADS=4` avoids it. Fixed on `main`, at the price of slower loads on polars 1.x (18% to 49% in most test runs); whether it goes out as 0.2.3 or with 0.3.0 is asked on the desk.
- ✅ **Phasing from a reference panel works in a first trial**, on one public person and one region: GLIMPSE2 joined 0.44% of neighbouring variants wrongly, and none of the 5,965 joins on which all 12 repeat runs agreed.

**Next**
1. 🚧 0.3.0, one genome as many callsets: lead. The planned pieces are on `main`; what is left is the rest of the ancestry check (built, in its final tests) and a repair of the somalier relatedness check, which fails today on whole-genome VCFs (how to repair it is asked on the desk).
2. ✅ Liftover, on `main`: the four things from bcftools, and variants recovered from a gVCF's reference blocks where the two assemblies differ, marked as derived (decision D9). On two chromosomes of HG002, 341 of 341 such rows were right where the published benchmark could judge them. Single reference calls are no longer turned into variants: too many were false (decision D17). The same from a plain VCF is there too, off by default: 11 of 353 rows that could be judged were false, and more are likely elsewhere (decision D13; two questions on the desk).
3. ⏳ A build for older processors: waits on polars-bio's answer, looked at 2026-12-29.
4. ⏳ Version 1.0, a stable interface: after the new variant-identifier standard is in (decisions D7, D8); looked at again 2027-01-15.
5. ⏳ Imputation and phasing, an optional extra (decisions D10, D12): being built on a branch of its own, apart from the lead's work; its accuracy tests come before any merge.
