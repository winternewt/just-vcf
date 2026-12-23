**just-vcf: where it stands** (updated 2026-12-23)

just-vcf reads 23andMe-style array exports, other genotype tables and VCF/gVCF into one set of tables, compares callsets of one person, and writes VCF from them. Version 0.1.0 is on PyPI since 2026-12-14. The next version, 0.2.0, is what `main` holds: reviewed, fixed and tested; it waits on the person's word.

**Headline results**
- ✅ **0.1.0 is published**, the first release.
- ✅ **A caller's own genotype rows and bare positions are accepted** (on `main`, for 0.2.0): just-prs asked for both and can drop its own copies.
- ✅ **Fields the library does not know can be kept and written back**: on a public whole genome, 5.06 million calls came back equal.
- ⚠️ **Many callsets of one genome can be loaded and compared in pairs, but not yet told apart or compared all at once.** Tried on made-up files, not a real set. A plan to close that is proposed for 0.3.0.

**Next**
1. ⏳ 0.2.0: cut it now, or fold it into 0.3.0: the person ([desk #961](https://github.com/fogbank-isles/desk/issues/961)).
2. ⏳ Upload 0.1.1, a fix for programs that fork after importing the library: the person.
3. 🚧 0.3.0, one genome as many callsets (RM320 to RM324): lead. Strelka2 is now recognised as a caller; the next pieces are on branches, merged after 0.2.0 is settled.
4. 🚧 Liftover in an optional `conversions` part, starting from pyliftover (decision D4): being built on a branch (RM328).
5. ⏳ A build for older processors: waits on polars-bio's answer, looked at 2026-12-29.
6. ⏳ When the interface is promised stable: the person ([desk #962](https://github.com/fogbank-isles/desk/issues/962)); until then, after the new variant-identifier standard and the new liftover are in.
