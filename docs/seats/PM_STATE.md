**just-vcf: where it stands** (updated 2026-12-23)

just-vcf reads 23andMe-style array exports, other genotype tables and VCF/gVCF into one set of tables, compares callsets of one person, and writes VCF from them. Version 0.1.0 is on PyPI since 2026-12-14. Versions 0.2.0 and 0.2.1 were cut and tagged on 2026-12-23 and wait for their upload; `main` already holds the first pieces of 0.3.0.

**Headline results**
- ✅ **0.1.0 is published**, the first release.
- ✅ **0.2.0 and 0.2.1 are cut**, tested on both supported versions of polars, not yet on PyPI.
- ⚠️ **Liftover in 0.1.0 and 0.2.0 can state a wrong genotype for some insertions and deletions in repeats**; fixed in 0.2.1. Found on public data: 203 such rows on two chromosomes of HG002.
- ✅ **A caller's own genotype rows and bare positions are accepted** (in 0.2.0): just-prs asked for both and can drop its own copies.
- ✅ **Fields the library does not know can be kept and written back**: on a public whole genome, 5.06 million calls came back equal.
- ⚠️ **Many callsets of one genome can be loaded and compared in pairs, but not yet told apart or compared all at once.** Tried on made-up files, not a real set. A plan to close that is proposed for 0.3.0.

**Next**
1. ⏳ Upload 0.2.0 and 0.2.1 to PyPI: the person ([desk #967](https://github.com/fogbank-isles/desk/issues/967)). 0.1.1 is no longer needed; 0.2.0 carries its fix.
2. 🚧 0.3.0, one genome as many callsets: lead. On `main`: a caller can state library, aligner and route, and the many-way comparison warns when two callsets share a library, so are not independent. Being built: two fixes to the many-way comparison (RM329, RM330); then its trial on public genomes (RM322) and the comparison given out as rows (RM323).
3. 🚧 Liftover in an optional `conversions` part, from pyliftover (decision D4): the first version is on `main`; its gaps (RM336) come before the old one can leave.
4. ⏳ A build for older processors: waits on polars-bio's answer, looked at 2026-12-29.
5. ⏳ When the interface is promised stable: the person ([desk #962](https://github.com/fogbank-isles/desk/issues/962)); until then, after the new variant-identifier standard and the new liftover are in.
