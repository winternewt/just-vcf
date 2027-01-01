# Landscape: what exists, what we take, what is missing

Surveyed 2026-09-28 by two research agents against primary sources (repos, docs, PyPI and GitHub API
metadata). gtars was re-checked first-hand afterwards. Versions and dates are as of that day. Re-check
before depending on anything here.

**Re-checked 2026-12-23** (the pm seat): a roster search on GitHub and the web, the rows below marked with that date read at
their source. Not re-checked: the design references, vrs-python's speed, PLINK's `--23file`; most of "Considered and set
aside" by date only. "Not found" rests on searches that can miss. The verdict stands.

**Verdict: nothing makes just-vcf redundant.** The substrate exists (polars-bio), and so do most of the
algorithms, as subprocesses or Rust crates. What does not exist is a lazy Arrow model of one person's
genome across facets, keyed by VRS and seqcol.

## Take rather than make

| Piece | Tool | How | Why |
|---|---|---|---|
| Readers, interval ops, VCF export, depth | **polars-bio** 0.38.0 on 2026-12-23 (Apache-2.0) + datafusion-bio-formats/-functions | core dependency | VCF/BCF/VCF-Zarr/BGEN/PGEN scans, `sink_vcf`, overlap/merge/subtract, and mosdepth-compatible `depth()` from BAM for the coverage facet. Lacks normalization, gVCF block semantics, liftover, VRS and array readers |
| VRS ids, allele normalization, seqcol | **gtars** 0.10 (BSD-2, Rust + Python) and **refget** (0.14.0 on 2026-12-23, BSD-2) | dependency; bulk path as a Rust UDF beside polars-bio | `gtars-vrs` does digests, normalization and parallel VCF→VRS, tested against the VRS spec and vrs-python vectors. **Corrected 2026-10-22 (RM271):** in gtars 0.10 `normalize_allele` never returns a `ReferenceLengthExpression` and the Python API digests only literal sequences, so its own ids disagree with vrs-python 2.x on deletions, repeat insertions and reference alleles; just-vcf used gtars for rolling and sha512t24u and wrote the VRS state itself (`just_vcf.vrs`). **Fixed in gtars 0.12.1** (databio/gtars#282, ours): `normalize_allele` returns the repeat unit under VRS 2.0 or 2.1, and just-vcf takes the state from it (RM319, floor `gtars>=0.12.1`). `gtars-refget` builds a refget store from FASTA and computes seqcol digests and comparisons |
| VRS conformance, Cat-VRS and CisPhasedBlock models | **vrs-python** 2.3.3, **ga4gh.cat_vrs** 0.7.2 (Apache-2.0) | dev/test only | Reference implementation as test oracle. About 6k variants/s, too slow for the hot path (vrs-python issue #534) |
| Allele-aware liftover with provenance | **bcftools +liftover** (MIT, freeseek/score) | design reference; opt-in comparison when on PATH | Only tool that handles indel REF/ALT swaps. `--write-src` and SWAP/FLIP tags give what a `liftover_to` edge needs. T2T works through UCSC hs1 chains. **Since 2026-10-22 (RM6) just-vcf lifts in Polars itself** (`just_vcf.liftover`): the SWAP and FLIP cases and the report of rejects and source positions are taken from it; not yet its indel re-anchoring on minus-strand blocks, its anchoring across small gaps of one chain, or adding a target REF that matches no allele (SWAP=-1), which we leave unlifted |
| Left-align, split multi-allelic sites | **bcftools norm** | subprocess | **Since RM6 `normalize` does both in Polars.** Outside, DuckHTS (below) has a bcftools-style norm in DuckDB |
| N-caller same-sample merge and regional concordance | **aardvark** 1.3.0 on 2026-12-23 (MIT, PacBio) | subprocess | Haplotype-aware merge with per-row `SOURCES`, plus agree/disagree region BEDs. Scores hard GT only |
| Consumer array sniffing, build markers, chip clusters | **snps** 2.12 (BSD-3) | vendor selected modules | Covers 23andMe, Ancestry, FTDNA, LivingDNA, MyHeritage and more. Its pandas frame, REF handling, symbolic I/D alleles and REST remap are not taken |
| Ancestry, sex, relatedness | **somalier** 0.3.7 on 2026-12-23 (MIT) | subprocess | Maintained. Light pure-Python alternatives: fraposa-pgsc; ezancestry's release needs Python below 3.12. just-prs `ancestry/` is the in-house option |
| Ancestry for polygenic scores | **GenoPred** 278467b, read 2026-12-24 (GPL-3.0) | no code; one idea | Leaves a person who fits no group unassigned; ours always names one: `docs/proposals/PROPOSAL_ANCESTRY_NO_GROUP.md` |
| Coordinate-only lifts (array rows) | **liftover** (MIT) or agct | dependency | Positions only. pyliftover (a dev dependency) is the test oracle for `just_vcf.liftover`'s and `lift_positions`' positions (`tests/pyliftover_oracle.py`, RM328, D8); the library reads chains itself, since pyliftover lifts one position per Python call and does not say which block it used |
| SVs, phasing comparison | **truvari** 5.5 as mirrored, 5.6.0 out on 2026-12-21 (MIT), **whatshap compare** | design reference (truvari); subprocess (whatshap) | **Since 2026-10-26 (RM282) `concordance` matches SV calls in Polars by truvari's rules and defaults** (`refdist`, `pctsize`, `pctovl`, type, `--pick single`; docs/SCHEMA.md lists where it differs). Its breakend matching (`bnd_match`) since 2026-10-26 and its decomposition of a symbolic `<DEL>`/`<DUP>`/`<INV>` into breakends (`decompose`) since 2026-11-05, likewise. Not taken: its sequence similarity (no symbolic allele carries sequence), `truvari refine`. whatshap compare is for later facets |
| Durable per-facet store | **VCF Zarr** via bio2zarr | option | polars-bio reads it natively. The spec has no gVCF reference blocks. just-vcf writes 0.4, the version polars-bio reads; bio2zarr 0.2.1 writes 0.5 by its release note, and whether polars-bio 0.38.0 reads a 0.5 store is untried, so ours stays 0.4 until someone tries it |

Design references, not dependencies:
- **Hail VDS** for reference blocks plus local alleles (LA/LGT/LPL).
- **Glow** for liftover status columns.
- **gnomAD's `VRS_*` parallel arrays** as the column convention for VRS in tables.

## Found since, to read or watch (2026-12-23)

| Project | What it has that touches us | For us |
|---|---|---|
| **DuckHTS** 2.1.0 (RGenomicsETL/duckhts, extension MIT) | VCF/BCF reading, bcftools-style norm and liftover, relatedness, in DuckDB SQL; no VRS or refget | the closest neighbour, code read 2026-12-23: its norm and liftover port bcftools', so bcftools is the nearer second opinion. Its liftover takes no genotype, and a position with several targets gets one of them with a note. Its test cases exposed two faults in our lift (`docs/proposals/PROPOSAL_SURVEY_FINDINGS.md`, section 5) |
| **refbook** 0.1.0 (abdenlab/refbook, MIT) | a catalogue of human reference editions, and naming one from a file's header | code read and catalogue queried 2026-12-23: it names what each edition masks or rewrites (docs/proposals/PROPOSAL_FACET_GRID.md has the GRCh38 counts). Not a dependency (Python 3.13 or later); its tables are CC-BY-4.0 |
| **snps**, unreleased work since 2.12.1 (BSD-3) | new vendor readers and build detection | compared 2026-12-23 over its sample inputs: `sniff` refuses layouts from nine sources (23andMe with two allele columns, FTDNA Family Finder, tellmeGen, Mapmygenome, ADNTRO, Diagnomics, Sano, CircleDNA, a PLINK text table); with the lead for RM2 |
| **MOSAIC** (Sentieon/mosaic, BSD-2) | gVCF into Parquet tables, reference blocks with depth and likelihoods | compared 2026-12-23: a cohort store; its block table has no no-call kind, and its optional banding drops evidence. Nothing to take |
| **pedigree-ga4gh** 1.0.0 (MIT and Apache-2.0) | GA4GH Pedigree in Python | a check for `read_pedigree` |

## Absent elsewhere

What no other project was found to have. just-vcf has built all but the graph over alleles.

- A per-person store of facets across assemblies, callers and phasings, with links between them.
- Arrow-native VRS computation (gtars is the closest, Rust, with `list[dict]` Python output).
- Allele-by-allele concordance of one person's callsets on graded evidence (GL/PL/GP). Two tools use such evidence for other
  questions (reported): `bcftools gtcheck` for sample identity, GLIMPSE2 for imputed dosage.
- `liftover_to` edges or CisPhasedBlock in the tabular stack.
- Resolving 23andMe I/D codes to real alleles from chip manifests.

No longer absent elsewhere, checked 2026-12-23: gVCF reference blocks as tables (MOSAIC), GA4GH Pedigree in Python
(pedigree-ga4gh), a Genotek reader (glebis/genome-toolkit, MIT), left-align outside Spark (DuckHTS).

## Considered and set aside

- **Stale or dead:** biobear/exon, GLnexus, hap.py, GA4GH benchmarking-tools, SURVIVOR/Jasmine, peddy,
  rye.
- **Own storage or runtime:** TileDB-VCF (own storage, Python ≤3.12), GenomicsDB, Hail (JVM/Spark),
  Glow (Spark).
- **GPL, subprocess at most:** CrossMap, vcfdist, transanno.
- **Wrong scope:** leviosam2 lifts alignments, not VCF. For us it is provenance metadata on a facet.
  anyvar is a multi-person registry service.
- **Converters that drop I/D rows or leave REF provisional:** bcftools `--tsv2vcf`, PLINK 1.9
  `--23file`. PLINK 2 takes `--23file` as well, and drops nothing silently: it says on load that a
  file carries 23andMe indel calls and `--list-23-indels` writes those variants to a `.indel` file, which
  names them rather than resolving them (its input page, read 2027-01-01).
