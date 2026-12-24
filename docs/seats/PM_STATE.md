**just-vcf: where it stands** (updated 2026-12-24)

just-vcf reads 23andMe-style array exports, other genotype tables and VCF/gVCF into one set of tables, compares callsets of one person, and writes VCF from them. Version 0.2.1 is the newest on PyPI, uploaded with 0.2.0 after both were cut on 2026-12-23; `main` already holds the first pieces of 0.3.0.

**Headline results**
- ✅ **0.2.0 and 0.2.1 are published**, tested on both supported versions of polars.
- ⚠️ **Liftover in 0.1.0 and 0.2.0 can state a wrong genotype for some insertions and deletions in repeats**; fixed in 0.2.1, so upgrade. Found on public data: 203 such rows on two chromosomes of HG002.
- ✅ **A caller's own genotype rows and bare positions are accepted** (in 0.2.0): just-prs asked for both and can drop its own copies.
- ✅ **Fields the library does not know can be kept and written back**: on a public whole genome, 5.06 million calls came back equal.
- ⚠️ **Many callsets of one genome can be loaded and compared in pairs, but not yet told apart or compared all at once.** Tried on made-up files, not a real set. A plan to close that is proposed for 0.3.0.

**Next**
1. 🚧 0.3.0, one genome as many callsets: lead. On `main`: a caller can state library, aligner and route, and the many-way comparison warns when two callsets share a library, so are not independent. It also reads a deletion over its whole length and checks references contig by contig. Next: the trial on public genomes, running (RM322), then the comparison given out as rows (RM323).
2. 🚧 Liftover: our own stays in the main library, and pyliftover is now only a test tool (decision D8). Four things from bcftools are being brought over; the first is on `main`: a position the two assemblies differ at by one base is lifted, not dropped. Beyond it, variants will be recovered from reference calls where the assemblies differ, marked as derived (decision D9).
3. ⏳ A build for older processors: waits on polars-bio's answer, looked at 2026-12-29.
4. ⏳ Version 1.0, a stable interface: after the new variant-identifier standard is in (decisions D7, D8); looked at again 2027-01-15.
