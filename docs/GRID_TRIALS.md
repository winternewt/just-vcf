# Grid trials: twelve public callsets of one genome (RM322)

Run by a builder for the lead seat, 2026-12-23 to 2026-12-24, on `main` at 319a358 (just-vcf 0.2.0, schema
0.0.28). Every number here is a count or an aggregate read from the library's own outputs; no row of any file
is shown. All twelve files are public HG002 (GIAB's Ashkenazi son) callsets. The scripts, the results as JSON,
the logs and the timing files are kept outside the repository, under `/data/just-dna-cache/rm322/`
(`scripts/`, `results/`); `scripts/summarize.py` and `scripts/masked_table.py` rebuild the tables below from
`results/`.

**Machine and conditions.** Every run was at `nice -n 18`, confined to four cores (`taskset -c 0-3`) with
`POLARS_MAX_THREADS` set, because polars-bio's own pool ignores that variable and started 34 threads on the
first load. Up to four trial processes ran at once. The machine's load average stayed between 60 and 340 on
16 cores for the whole run, and `/data` (btrfs on one SSD) was saturated with writes, so wall times are
three to ten times the CPU times. **Read the CPU seconds; the wall seconds say what this machine gave a niced
job that night.** `/usr/bin/time` is not installed: a stand-in (`scripts/timev.py`) records wall, CPU and the
peak RSS of the process tree, and each script records wall, CPU and peak RSS per step from inside, so a
step's numbers leave out the interpreter's start and uv. A watcher stopped any trial process past 24 GB of
RSS, since the machine is shared; it stopped two, both in the trials' own reading after `concordance` had
finished (below).

## The facets

All are GRCh38. Ten were read against NCBI's no-alt analysis set, two (DRAGEN) against Broad's hg38 v0, by
`resolve_ref(collection=...)` (the reference section says why it had to be named).

| Name | Source | Caller, version (as the facet records it) | Sequencing (read off the source's path) | Kind | Size |
|---|---|---|---|---|---|
| clair3_ont | `ont-open-data.s3.amazonaws.com/giab_2023.05/analysis/variant_calling/hg002_sup_60x/hg002.wf_snp.vcf.gz` | Clair3 1.0.0 | ONT, 60x | VCF | 67 MB |
| dt110_wgs_vcf | `storage.googleapis.com/deepvariant/case-study-outputs/1.10.0/deeptrio/wgs/HG002.child.vcf.gz` | DeepVariant 1.10.0 (DeepTrio) | Illumina | VCF | 171 MB |
| cgt7_pdv | `…/deepvariant/case-study-outputs/1.10.0/pangenome-aware-deepvariant/complete_genomics_dnbseq_t7_plus/complete-cgt7-40x-pangenome/complete-cgt7-40x-pangenome_HG002.deepvariant.g.vcf.gz` | DeepVariant 1.10.0 (pangenome-aware) | Complete Genomics T7, 40x | gVCF | 512 MB |
| hprc21 | `storage.googleapis.com/brain-genomics-public/research/pangenome_aware_dv_paper/sept_2026/hg002_wgs_dv/HG002-year2-hprc_v2.1-hap32-exp_dbg_HG002.deepvariant.g.vcf.gz` | DeepVariant 1.11.0 | Illumina, HPRC 2.1 graph | gVCF | 532 MB |
| dv100_pacbio | `…/deepvariant/case-study-outputs/1.0.0/PacBio/output/HG002.output.g.vcf.gz` | DeepVariant 1.0.0 | PacBio HiFi | gVCF | 558 MB |
| dt110_pacbio | `…/deepvariant/case-study-outputs/1.10.0/deeptrio/pacbio/HG002.child.g.vcf.gz` | DeepVariant 1.10.0 (DeepTrio) | PacBio HiFi | gVCF | 634 MB |
| pb_revio | `downloads.pacbcloud.com/public/revio/2022Q4/WGS-variant-pipeline-analysis/deepvariant/HG002.GRCh38.deepvariant.g.vcf.gz` | DeepVariant 1.5.0 | PacBio Revio | gVCF | 711 MB |
| dv100_wgs | `…/deepvariant/case-study-outputs/1.0.0/WGS/output/HG002.output.g.vcf.gz` | DeepVariant 1.0.0 | Illumina | gVCF | 1,013 MB |
| dt110_wgs | `…/deepvariant/case-study-outputs/1.10.0/deeptrio/wgs/HG002.child.g.vcf.gz` | DeepVariant 1.10.0 (DeepTrio) | Illumina | gVCF | 1,032 MB |
| coolmps30 | `storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/vcf/coolmps/coolmps-hg2-SL100000290-30x_HG002.deepvariant.g.vcf.gz` | DeepVariant 1.10.0 | MGI CoolMPS, 30x | gVCF | 1,889 MB |
| dragen_linear | `1000genomes-dragen.s3.amazonaws.com/data/precisionFDA/hg38_altaware_nohla-cnv-anchored/HG002/HG002.hard-filtered.gvcf.gz` | DRAGEN 05.021.595.3.7.4 (DRAGEN 3.7.4) | Illumina, alt-aware linear | gVCF | 3,792 MB |
| dragen_graph | `1000genomes-dragen.s3.amazonaws.com/data/precisionFDA/hg38-graph-based/HG002/HG002.hard-filtered.gvcf.gz` | DRAGEN 05.021.595.3.7.4 (DRAGEN 3.7.4) | Illumina, graph | gVCF | 3,789 MB |

(`…` is `storage.googleapis.com`.) dt110_wgs_vcf is the VCF of the same DeepTrio run as dt110_wgs: both carry
8,501,072 SNV, 1,830 MNV and 1,473,264 indel alleles, so the two loaders agree on one run's calls. Every file
was sized with a HEAD request first; source files, references, store and cache together came to about 43 GB on `/data`.

## Time, memory and disk

Load is `load(path, subject="HG002")` the first time, which spills the facet to the cache. Resolve is
`resolve_ref` against the named collection; it needs the `Loaded`, so each resolve started with a second
`load` of the same file (the reload column). Store is `Store.add` of the resolved facet. CPU in seconds,
peak RSS in MB, sizes in MB.

| Facet | File | Calls | Ref blocks | No-call blocks | Load CPU | Load wall | Load RSS | Load spill | Reload CPU | Resolve CPU | Resolve RSS | Store add CPU | In store |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| clair3_ont | 67 | 5,307,502 | 0 | 0 | 161 | 1,495 | 1,354 | 76 | 70 | 60 | 2,135 | 12 | 76 |
| dt110_wgs_vcf | 171 | 9,884,001 | 0 | 0 | 330 | 2,267 | 2,055 | 187 | 155 | 122 | 2,677 | 27 | 184 |
| cgt7_pdv | 512 | 6,538,964 | 37,569,243 | 1,537,430 | 1,145 | 3,890 | 1,850 | 460 | 490 | 90 | 2,719 | 37 | 442 |
| hprc21 | 532 | 8,008,337 | 34,457,447 | 3,286,949 | 1,171 | 4,712 | 1,754 | 497 | 520 | 105 | 2,865 | 41 | 480 |
| dv100_pacbio | 558 | 6,458,634 | 42,274,217 | 1,641,696 | 1,288 | 6,659 | 1,590 | 505 | 541 | 87 | 2,838 | 39 | 486 |
| dt110_pacbio | 634 | 10,435,130 | 44,526,706 | 1,677,315 | 1,471 | 5,926 | 2,246 | 583 | 630 | 138 | 2,690 | 51 | 562 |
| pb_revio | 711 | 9,244,013 | 55,202,835 | 2,501,949 | 1,659 | 8,625 | 1,895 | 652 | 714 | 124 | 2,923 | 53 | 628 |
| dv100_wgs | 1,013 | 7,753,721 | 79,416,937 | 4,544,319 | 2,241 | 10,521 | 2,682 | 881 | 944 | 106 | 2,735 | 61 | 845 |
| dt110_wgs | 1,032 | 9,884,001 | 78,662,446 | 3,559,274 | 2,305 | 10,938 | 2,585 | 899 | 976 | 134 | 2,434 | 66 | 863 |
| coolmps30 | 1,889 | 6,753,700 | 188,620,312 | 3,170,080 | 4,690 | 19,938 | 3,157 | 1,684 | 1,951 | 89 | 2,817 | 99 | 1,610 |
| dragen_linear | 3,792 | 5,530,353 | 184,843,196 | 1,369,650 | 5,447 | 18,788 | 3,379 | 2,023 | 2,707 | 93 | 2,636 | 112 | 1,932 |
| dragen_graph | 3,789 | 5,517,239 | 184,773,230 | 1,343,438 | 5,474 | 19,167 | 3,372 | 2,021 | 2,781 | 93 | 2,645 | 112 | 1,931 |

What the table says:

- **A load costs about 2.2 CPU seconds per MB of gzipped DeepVariant gVCF** (2.1 to 2.5; a plain VCF 1.9 to
  2.4) and 1.4 for DRAGEN's, and its peak RSS stays between 1.6 and 3.4 GB whatever the size: F26's streaming
  holds. A WGS gVCF of 1 GB is about 40 CPU minutes; coolmps30, which writes a block for almost every base
  (189 M ref blocks), 78; each DRAGEN file (185 M ref blocks) 91. Each DRAGEN facet warns of about 75,000 PL
  values that are not one per genotype, set to null.
- **A reload costs about 42% of the first load** (0.95 CPU seconds per MB). The rows are read and sunk again
  and only the sort is skipped, as `loading._spill_files` documents (reuse by `facet_id` was rejected so a
  loader fix never hands back old rows). Every step that starts from the file, not from the store, pays it.
- **A load reads several times its file's size.** The five loads that recorded their process I/O read 5.5 to
  6.8 times the gzipped file's size through `read` calls (`rchar`: dv100_pacbio 3.8 GB for 558 MB, coolmps30
  12.3 GB for 1.9 GB, each DRAGEN file 20.7 GB for 3.8 GB), its spill's re-read for the sort included, and wrote
  twice the spill. The disk counter (`read_bytes`) is higher still, 5.8 to 10 times, since pages evicted on this
  memory-starved machine were read again. On a busy disk that, not the CPU, set the wall time: several loads
  sat in uninterruptible disk wait for minutes at a time (F43).
- **`resolve_ref` itself is cheap**: 60 to 140 CPU seconds and under 3 GB at any size, since it reads REF
  only for `calls`, never for blocks.
- **The store holds a facet in 0.5 to 1.1 times its gzipped size** (DeepVariant 0.85 to 0.95, DRAGEN 0.5):
  the twelve facets take 10.0 GB. The cache beside it held about 12 GB when measured (load spills plus resolve
  spills), and is only needed until a facet is in the store. The source files came to 14.7 GB and the
  reference store of three editions to 2.3 GB.

### Concordance, timed

`concordance(a, b)` on two facets taken from the store (`scripts/concord.py`), then its sites collected.

| Pair | Kind | CPU s | Wall s | Peak RSS MB | Sites | Sites frame MB | Both state the allele | One side only |
|---|---|---|---|---|---|---|---|---|
| clair3_ont × dt110_wgs_vcf | VCF × VCF, ONT and Illumina | 172 | 633 | 12,459 | 10,773,915 | 866 | 4,670,355 | 6,103,560 |
| cgt7_pdv × dv100_pacbio | gVCF × gVCF | 261 | 771 | 11,593 | 8,172,400 | 684 | 5,169,206 | 3,003,194 |
| dv100_wgs × dt110_wgs | gVCF × gVCF, both Illumina | 422 | 2,080 | 14,998 | 10,135,615 | 850 | 7,813,667 | 2,321,948 |
| dt110_wgs × dt110_wgs_vcf | one run, gVCF × VCF | 328 | 1,820 | 14,823 | 9,976,166 | 824 | 9,976,166 | 0 |
| dragen_graph × dt110_wgs | two collections | 480 | 1,866 | 21,937 | 10,480,026 | 860 | 5,262,071 | 5,217,955 |
| dragen_linear × dt110_wgs | two collections | 453 | 990 | 23,417 | (not kept) | | | |
| dragen_graph × dragen_linear | DRAGEN × DRAGEN | 512 | 1,143 | 21,496 | (not kept) | | | |

In the last two, `concordance` finished, and the trial's own RM329 read after it (which collects the other
facet's 185 million blocks) passed the 24 GB guard the trials ran under and was stopped, so their sites were not
counted. The one-run pair is a control: 9,639,483 alleles match, 336,461 are uncalled in both, 222 unreadable,
none mismatch and none is one-sided, so the gVCF and the VCF of one run read alike. "One side only" includes
the alleles a caller filtered (DeepVariant's `RefCall` rows), which `concordance` keeps; these counts say how big
the frames are, not how good the callers are.

**Memory is the limit, not time.** A pair of DeepVariant facets peaked at 11.6 to 15.0 GB of RSS and any pair
with a DRAGEN facet at 21.5 to 23.4 GB, while the sites frame it returns is 0.7 to 0.9 GB: `concordance`
collects each side's alleles eagerly, with the parents' list columns, before pairing (F42). With 18 to 29 GB
free on this 62 GB machine, two pairs never ran side by side.

**All pairs, extrapolated.** 12 facets make 66 pairs: 45 among the ten facets on the analysis set (measured 172
to 422 CPU seconds, about 300 on average), 20 of a DRAGEN facet against one of them (453 and 480) and the one
DRAGEN pair (512). No pair with coolmps30 was run, and its 189 million blocks are DRAGEN's order, so its nine
pairs may sit nearer DRAGEN's cost and memory than DeepVariant's. That is about 23,400 CPU seconds, 6.5 CPU hours, and since memory allows one pair at a time,
6.5 hours or more of wall time on an idle machine of this size; on this one, at the load the trials met, about a
day.

### Consensus, timed

`consensus(atlas=None, default_rate=0.01)` over facets taken from the store (`scripts/consensus_all.py`).

- **All twelve: refused in 0.4 s**, "the facets' REF was read from 2 collections; lift them onto one assembly
  first". The DRAGEN facets are read against hg38 v0, the rest against the analysis set; the primaries are the
  same, `concordance` compares them, and `consensus` does not (RM330).
- **The ten on the analysis set: 4,632 CPU seconds, 23,106 s wall, 7.6 GB peak RSS.** 7,101,622 rows (5,640,066
  SNV, 6,313 MNV, 1,455,243 indel alleles that some facet states in a passing row), each read in all ten facets:
  71,016,220 per-facet readings, of which 60,571,218 support the allele, 4,707,363 contradict it and 5,737,639
  are silent. Silence by reason, per facet: 253,636 to 674,146 alleles in a filtered row, up to 171,992 in a
  no-call block, 58,017 to 88,008 in a row over another span (`other_span`), 48,520 to 100,287 `covered`.
- It wrote nothing to the cache: `consensus` holds each contig's result in memory and returns it, no spill.
- It weighed dt110_wgs and dt110_wgs_vcf, one run read twice, as two independent facets, without a word:
  neither states a library, and RM324's warning needs one stated.

One consensus over ten facets cost a third of the CPU and half the memory of the 45 pairs among them, and
already reads every allele in every facet: the rows RM323 wants exist inside it, per contig.

## Which GRCh38 each caller used

**What the headers say.** Nothing, for the ten non-DRAGEN files: each has the 195 `##contig` lines of
NCBI's no-alt analysis set with `ID` and `length` only, no `md5`, no `assembly=`, and no `##reference`.
`reference` is null on all ten facets (RM331's `assembly=` reading has nothing to read here). The two DRAGEN
headers carry `##reference=file:///ephemeral/reference/index/reference.bin`, the name of DRAGEN's hash table,
and in their `##DRAGENCommandLine` the FASTA the table was built from: `hg38.fa` with 3,366 contigs (Broad's
hg38 v0 layout, 525 HLA contigs included) for the graph run, `hg38_alt_aware_nohla.fa` with 2,841 (the same
without HLA) for the linear one, both with `bwa-kit_hs38DH_liftover.sam`. The DRAGEN facets' `reference` reads
`<file>`: the `##reference` path cut to its base name, `reference.bin`, and withheld since it names no known
reference. `caller_version` is DRAGEN's software string `05.021.595.3.7.4`. The FASTA named in the command line
is not read.

**The three editions in the store.** One reference store holds Ensembl's primary assembly (the local copy
under `/just-dna-cache/reference/grch38/`, 194 sequences), NCBI's no-alt analysis set (195) and Broad's hg38
v0 (3,366). Compared contig by contig (`ReferenceStore.contigs_by_chrom`, by digest):

- NCBI's no-alt set and Broad's hg38 v0 have the same 25 primary sequences, MT included.
- Ensembl's differs from both on 18 primary contigs (1, 2, 3, 5, 6, 7, 9, 10, 12, 13, 14, 16, 17, 19, 21,
  22, X, Y), as the pm counted from refbook. Read letter by letter (`scripts/refletters.py`, whole contigs
  fetched from the store, since the store has no call that says how two collections differ, F41):
  - **IUPAC codes**: the analysis set and hg38 keep 94 codes other than A, C, G, T, N on 14 contigs (chr10
    has 36, chr17 12, chr2 9); Ensembl writes each as `N`. The pm's count was 99 on 15; the difference was not
    traced.
  - **Hard masks**: the analysis set and hg38 have `N` over exactly NCBI's 49 masked spans, 14,245,431
    bases (chr5 2,282,185; chr14 2,050,048; chr19 2,674,361; chr21 2,050,048; chr22 2,087,797; chrY
    3,100,992), where Ensembl has sequence. The local Ensembl copy's chrY equals its chrX base for base over
    both PARs, 322,304 `N` included, and chrX holds the same `N` over the PAR cognates in all three editions
    (322,299 in the analysis set, whose chrX keeps 5 IUPAC codes there): those are assembly gaps, not a mask.
    So the local copy is an unmasked edition, as the pm's survey says of release 110 and later; its release
    was not recorded when it was fetched.

**`resolve_ref` cannot choose.** Asked without `collection=`, it refused clair3_ont and hprc21 alike: "3
collections fit equally (…); pass collection= to choose". With lengths only, all three fit every non-DRAGEN
header. For dragen_linear, whose header lists hg38's alt and decoy contigs, it chose hg38 v0 by itself and read
all 5,530,353 rows' REF with no mismatch: a contig only one collection holds settles it.

**The rows cannot choose either.** REF checks see only where a facet wrote a row. clair3_ont against the
analysis set: 5,307,501 match, 1 mismatch (on chr3); against Ensembl: all 5,307,502 match. hprc21 matches all
8,008,337 rows against both. No facet writes a row inside a masked span (next section), so the masks never
show in a REF check. The one mismatch is a 5-base REF in which clair3 wrote `N` where the analysis set has an
IUPAC code, so it fits Ensembl's `N`. On these files the content points, weakly, at the wrong edition (F40).

**Every facet was therefore read against the edition its contig layout names**, by hand: the analysis set for
the ten 195-contig files, hg38 v0 for DRAGEN. All twelve resolved with every row's REF read and no mismatch
but clair3_ont's one.

**Two editions in one comparison** (`scripts/cross_edition.py`: clair3_ont read against Ensembl,
dt110_wgs_vcf against the analysis set):

- `concordance` refused: "REF read from two editions of one assembly (primary contig(s) 1, 10, 12, 13, 14,
  16, 17, 19, 2, 21, 22, 3, 5, 6, 7, 9, X, Y differ in sequence at equal lengths); read both facets' REF
  against one collection first (resolve_ref on each facet as loaded, collection=… or …)". That is RM326's
  hint, and it is right here.
- `consensus` refused: "the facets' REF was read from 2 collections; lift them onto one assembly first". The
  advice is wrong for two editions of one assembly, where nothing needs lifting (RM330, whose brief takes
  RM326's hint with it).
- **The two collections the grid really uses** (the analysis set for DeepVariant and Clair3, hg38 v0 for
  DRAGEN) share all 25 primary sequences, so `concordance` compares them, with the warning "collections … differ;
  531 contigs share one sequence and are compared, the rest are not", and leaves out each DRAGEN facet's
  alleles on contigs the analysis set lacks (201,026 for dragen_graph, `contig_not_shared`). `consensus`
  refuses the same two facets (below), which is RM330.

## The pm's question: what do real gVCFs write in the masked spans?

`scripts/masked.py`, per stored facet: the rows of `calls` and `blocks` overlapping NCBI's 49 masked spans,
and `reference_support(variant_class="snv")` at every 1,000th base of them (14,275 positions). As a control,
the same over their unmasked cognates on chr1, chr5, chr13 and chr14 (20 distinct spans, 4,762,158 bases, 4,774 positions;
the chrX PARs are left out, since a male's X there is not comparable).

| Facet | Absence | Masked: call rows | Masked: blocks | Masked: `reference_support` at 14,275 positions | Cognates: bases in ref / no-call blocks | Cognates: call rows | Cognates: `reference_support` at 4,774 positions |
|---|---|---|---|---|---|---|---|
| clair3_ont | weak_reference | 0 | 0 | absence / whole_genome_silence 14,275 | none (no blocks) | 178,438 | absence 4,594, call 180 |
| dt110_wgs_vcf | weak_reference | 0 | 0 | absence / whole_genome_silence 14,275 | none (no blocks) | 114,806 | absence 4,646, call 128 |
| cgt7_pdv | blocks | 0 | 0 | none / outside_blocks 14,275 | 95% / 2% | 136,138 | block 4,642, call 132 |
| hprc21 | blocks | 0 | 0 | none / outside_blocks 14,275 | 95% / 2% | 145,848 | block 4,611, call 163 |
| dv100_pacbio | blocks | 0 | 0 | none / outside_blocks 14,275 | 96% / 1% | 79,130 | block 4,669, call 105 |
| dt110_pacbio | blocks | 0 | 0 | none / outside_blocks 14,275 | 86% / 1% | 543,122 | block 4,179, call 595 |
| pb_revio | blocks | 0 | 0 | none / outside_blocks 14,275 | 88% / 1% | 446,772 | block 4,276, call 498 |
| dv100_wgs | blocks | 0 | 0 | none / outside_blocks 14,275 | 96% / 3% | 79,794 | block 4,695, call 79 |
| dt110_wgs | blocks | 0 | 0 | none / outside_blocks 14,275 | 95% / 2% | 114,806 | block 4,646, call 128 |
| coolmps30 | blocks | 0 | 0 | none / outside_blocks 14,275 | 93% / 3% | 163,824 | block 4,598, call 176 |
| dragen_linear | blocks | 0 | 0 | none / outside_blocks 14,275 | 77% / 18% | 68,254 | block 4,507, call 85, none 182 |
| dragen_graph | blocks | 0 | 0 | none / outside_blocks 14,275 | 76% / 18% | 67,383 | block 4,483, call 80, none 211 |

**The answer.**

- **No caller wrote anything inside a masked span**: not one call and not one block, in any of the twelve
  files. Over the unmasked cognates the same gVCFs write blocks over 87 to 99% of the bases (76 to 77% ref
  and 18% no-call for DRAGEN), so the silence is the masks, not low coverage.
- **A gVCF's silence is read as unknown.** `reference_support` answers `none` / `outside_blocks` at all 14,275
  positions of every gVCF facet, and `absence_support` says `reads_reference: None` (`outside_blocks`). Right.
- **A plain VCF's silence is read as reference.** For clair3_ont and dt110_wgs_vcf, `absence_means` is
  `weak_reference`, and `reference_support` answers `absence` / `whole_genome_silence`, genotype index 0, at
  all 14,275 positions: 14.2 Mb the caller never saw are reported as hom-ref, without a number. This is RM332's
  case on real files. dt110_wgs_vcf is the VCF of the same run as dt110_wgs, whose gVCF says nothing there.
- **`concordance` never meets the masks on these files.** Since no facet states an allele inside them, no
  concordance site falls there (zero in each of the five pairs whose sites were counted), and `absence` there cannot be observed. A plain VCF would
  still read as `reference` against an allele another facet carried inside a span, if a facet called on an
  unmasked edition were in the grid; none is.
- **What RM332 has to work from.** On these files nothing tells the library a facet was called on a masked
  edition: no header names it, `resolve_ref` cannot choose, and the rows fit the unmasked edition at least as
  well. It is known only when the caller names the collection, as was done here.

## RM329's case: how often a deletion meets a ref block at its first base only

`scripts/concord.py`, after each pair: every deletion one facet carries alone whose other facet reads
`ref_block` at the deletion's position (so `concordance`, and `consensus`, read the other facet as having
looked at the whole deletion), then the other facet's `blocks` and `calls` frames over the rest of the REF
span, base by base. A span counts as RM329's case when some later base is in a `no_call` block, is covered by
nothing, or is covered only by a call whose genotype is a no-call. Spans longer than 1,000 bases were not
read (580 in one direction of one pair). It reads the frames by hand, since the library has no read over a
span (F41).

| Deletion carried alone by | Read against | One-sided deletions | Other facet `ref_block` at the first base | RM329's case | Share | of which: no-call block / no-call row / nothing (a span can have more than one) | Not the case, but some later base in a GQ-0 ref block |
|---|---|---|---|---|---|---|---|
| cgt7_pdv (CG T7) | dv100_pacbio | 171,991 | 126,714 | 7,635 | 6.0% | 3,280 / 4,766 / 0 | 0 |
| dv100_pacbio | cgt7_pdv | 285,802 | 235,801 | 13,706 | 5.8% | 8,932 / 8,355 / 0 | 0 |
| dv100_wgs | dt110_wgs | 32,466 | 15,946 | 2,288 | 14.3% | 1,931 / 494 / 0 | 0 |
| dt110_wgs | dv100_wgs | 112,389 | 67,754 | 10,766 | 15.9% | 9,357 / 1,715 / 0 | 0 |
| dragen_graph | dt110_wgs | 62,277 | 18,575 | 5,457 | 29.4% | 3,470 / 3,167 / 0 | 0 |
| dt110_wgs | dragen_graph | 330,031 | 279,934 | 13,466 | 4.8% | 13,465 / 0 / 3 | 155,845 (55.7%) |
| cgt7_pdv, carried and PASS | dv100_pacbio | 36,563 | 14,436 | 1,267 | 8.8% | 303 / 1,025 / 0 | 0 |
| dv100_pacbio, carried and PASS | cgt7_pdv | 35,401 | 16,785 | 3,055 | 18.2% | 1,591 / 1,836 / 0 | 0 |
| dragen_graph, carried and PASS | dt110_wgs | 34,647 | 13,047 | 4,167 | 31.9% | 2,631 / 2,533 / 0 | 0 |
| dt110_wgs, carried and PASS | dragen_graph | 24,773 | 7,999 | 674 | 8.4% | 673 / 0 / 2 | 4,593 (57.4%) |
(The share is RM329's case over the deletions read as `ref_block`. The first six rows count every one-sided
deletion row, the carrier's filtered candidates included, as `concordance` keeps them; DeepVariant's `RefCall`
rows are most of them. The "carried and PASS" rows count only deletions the carrier states with at least one
copy in a passing row, the population `consensus(pass_only=True)` and the atlas's `carried_pass` read; they were
run again for that, on one DeepVariant pair and the DRAGEN pair.)

**How often.** Among the DeepVariant pairs, 5.8 to 15.9% of the one-sided deletions that `concordance` reads as
`ref_block` have a no-call later in the REF span: 34,395 alleles over four directions. Counted over the deletions
the carrier calls and passes, the share is higher, 8.8 and 18.2% on the PacBio / Complete Genomics pair (4,322
alleles), since a called deletion is likelier than a `RefCall` candidate to sit where the other caller saw little.
RM329's rule moves each from `ref_block` to unknown. Against DRAGEN the plain count is lower (4.8%), because DRAGEN often covers
the bases a deletion removes with **ref blocks of GQ 0** where DeepVariant writes a no-call: for 155,845 of the
279,934 DeepTrio deletions DRAGEN read as `ref_block` (55.7%; 57.4% of the called, passing ones), some later
base of the span sits in a GQ-0 ref block and none in a no-call. DRAGEN's ref blocks carry a GQ on every row
(7,324,171 of dragen_graph's 184,773,230 have GQ 0, none null), so these are stated zeros, not lost values. No DeepVariant facet had such a span in any pair. Whether a GQ-0 ref block over
the deleted bases should withhold `ref_block` as a no-call does is a question RM329's rule, as written, does not
answer; on DRAGEN facets it decides whether RM329 touches 5 to 8% of such readings or 60 to 66%. No case fell inside a
masked span. The two pairs with dragen_linear were not counted (the read was stopped at 24 GB, above).

Neither plain VCF has blocks, so the clair3_ont / dt110_wgs_vcf pair has no such case: its one-sided
deletions read `reference` (by the absence rule) or `other_alleles`, never `ref_block`.

## Capabilities the library lacked

Filed in docs/DOGFOODING.md:

- **F39** — No call gives one facet of a store, or of a many-facet `Loaded`, as its own `Loaded`, which
  `concordance` requires. Done here by filtering the store's frames by `facet_id`.
- **F40** — Nothing in these headers or rows tells which GRCh38 edition a facet was called on, and nothing in
  the library records it from outside: `resolve_ref` cannot choose among three collections, and REF checks
  cannot see the masks.
- **F41** — No read over spans: what a facet holds over a set of intervals (rows, block bases by kind), and
  what it holds over a deletion's REF span past its first base, both done here on the frames by hand; and no
  call that says how two collections differ.
- **F42** — `concordance` peaks at 11.6 to 23.4 GB on two WGS facets whose sites frame is under 1 GB.
- **F43** — A gVCF load reads 5.5 to 6.8 times its file's size.

Also seen, not filed: a `concordance` run under a systemd memory limit (`MemoryMax=22G`, swap off) stopped
using CPU after 3 minutes 46 seconds with every thread waiting, its Polars streaming engine having spilled
to `/var/tmp` on the root disk; killed after 25 minutes, the same pair without the limit ran through. Seen
once, not reproduced, and more likely Polars' memory manager meeting the cgroup than anything in just-vcf.

## What RM323 should take from it

These trials ran on 319a358. Since then RM329, RM330, RM331 and RM332 have landed on `main` (b64ccd4, c8fe7af,
df93e57), and RM339 grades a deletion's span reading by its weakest block; the items below say what the trials
measured before them, and what each landed change still leaves to RM323.

1. **The long frame is feasible if it is built per contig and sunk, never collected whole.** Ten facets on one
   collection gave 7.1 million alleles some facet states in a passing row, so 71 million allele × facet rows;
   twelve would give at least 85 million. `consensus` already builds those readings one contig at a time and
   peaked at 7.6 GB doing it for ten facets. Publish them from there, contig by contig, as RM323's brief and the
   pm's survey say.
2. **Do not build it on `concordance`.** A pair holds 11.6 to 23.4 GB (F42), and the 66 pairs of twelve facets are
   about 6.5 CPU hours run one at a time; one `consensus` pass over ten facets was 1.3 CPU hours. The same holds
   for the brief's test, "agreement with `concordance` on every pair": on this machine that is a day of pairs. Run
   it on a contig or two (chr21, chr22, X) and on the one-run control pair (dt110_wgs against dt110_wgs_vcf, which
   must come out identical).
3. **There is no spill to copy.** The brief says the frame is spilled to parquet in the cache "like
   `consensus`'s"; `consensus` spills nothing and returns its result from memory. RM323 needs its own sink,
   keyed by the facets' ids and the library version, written per contig.
4. **The real grid needs RM330.** DeepVariant and Clair3 cells are read against the analysis set, DRAGEN against
   hg38 v0, with the same primaries. At 319a358 `consensus` refused the twelve together and `concordance` compared
   them; RM330 (landed) makes `consensus` compare contigs too. The twelve were not run again on it.
5. **Every plain VCF needs RM332, and RM332 needs the edition stated.** At 319a358 a plain VCF's silence over the
   14.2 Mb of masked spans read as reference (14,275 of 14,275 positions in both plain VCFs here); in an N-way
   frame those would be rows saying "called reference" where the caller saw `N`. RM332 (landed) reads them as
   no-call once the facet's reference is known to be masked, by RM331's header tag or the store's collection.
   Nothing in these files says it (F40), so the grid's builder must name the collection, as was done here.
6. **RM329's `ref_block` states are settled; GQ-0 ref blocks are not.** RM329's no-call rule moves 5.8 to 15.9%
   of the one-sided deletions read as `ref_block` among DeepVariant pairs (8.8 to 18.2% of the called, passing
   ones). Against DRAGEN, 55.7% more (57.4% of the called, passing ones) have a GQ-0 ref block over a later base and
no no-call. On `main`, RM339 grades
   such a reading by its weakest block, so they would read `ref_block` at GQ 0 rather than unknown; whether a
   GQ-0 ref block over deleted bases should withhold the reading instead is still open, and decides whether a
   DRAGEN cell's `ref_block` rows mean anything.
7. **The summary by library means nothing until libraries are stated.** Two facets of one run (the DeepTrio gVCF
   and VCF) were weighed as independent with no warning; RM320's stated library and RM324's warning are what
   tell them apart.
8. **Sizes for planning.** Twelve public WGS callsets: 14.7 GB to fetch, 10.0 GB in the store, about 12 GB of
   cache while loading, 2.3 GB of references. Getting them into the store cost about 11.6 CPU hours (loads 7.6,
   reloads for `resolve_ref` 3.4, resolves and adds under 1); a load that resolves and adds in one process would
   save the reload, 42% of a load.

## RM323's reading, measured (2026-12-24)

`readings` over the twelve stored facets, one contig at a time (each facet cut to the contig from the store,
VRS ids minted first), by a builder for the lead, at `nice -n 18` on four cores. CPU seconds; the machine was
busy, so wall time was four to five times longer. The script and its JSON are in the builder's worktree
(`data/interim/hg002/`), not kept.

| Contig | Alleles | Rows (alleles × 12) | `readings` CPU s | Process peak RSS MB | Spill MB | Patterns | `mint_vrs_ids` CPU s, 12 facets |
|---|---|---|---|---|---|---|---|
| 21 | 335,335 | 4,024,020 | 168 | 5,393 | 54 | 13,324 | 47 |
| 22 | 388,501 | 4,662,012 | 185 | 6,086 | 63 | 14,059 | 49 |

- About 40 CPU µs per row against `consensus`'s 65 (4,632 s for 71 M readings, above). The universe is larger
  than `consensus`'s: every allele any facet states, DeepVariant's `RefCall` candidates included, so 17% of the
  rows on chr22 are `filtered`. The peak RSS is the process's, minting and the store's scans included; the
  reading holds one contig's frame, so it grows with the contig (chr22 is under 2% of the genome); RM371 measured
  its own peak on chr1, below.
- **The one-run pair is flagged**: dt110_wgs and dt110_wgs_vcf state the same 194,439 alleles on chr22 (160,678 on
  chr21) with the same copies, the only such pair, warned of and named in `reads_alike`.
- **GQ-0 blocks read `reference`** at 86,169 (dragen_graph) and 88,907 (dragen_linear) of chr22's 388,501
  alleles, about 22% of each DRAGEN cell (chr21: 66,107 and 66,438 of 335,335, with `block_gq` the least GQ over
  a span). Each is counted in a warning and set apart by `block_gq`; patterns count them as reference.
- **Agreement with `concordance`** on chr22, by VRS id: the one-run pair agreed on all 194,439 sites. dv100_wgs ×
  dt110_wgs differed on 1,349 of 198,377: 1,323 `covered` (`concordance` read `unknown`), 20 where a silent
  facet's reading depends on the spelling it is read at, 6 alleles dv100_wgs states in two rows. dragen_graph ×
  dt110_wgs differed on 2,476 of 205,599: 2,370 `covered` (`concordance` read `ref_block` 968, `no_call_block`
  1,163, `unknown` 239) and 106 spelling cases, most where DRAGEN pads an SNV or an insertion with a REF base.

## RM371: the N-way reading and `consensus` on chr1, and the repeat shifts left (2026-12-26)

Measured by a builder for the lead on `main` at 9786916, the twelve facets of RM322's store read once from `/data`
(schema 0.0.28, layout 1, no digests; migrated in memory by `store_migration.migration_chain`, as `migrate_store`
applies it, since the store is read-only; `Store.loaded()` refuses it with `StoreVersionError`) and cut to chr1,
chr12 and chr22 on `/cache`, then minted per contig (`mint_vrs_ids` on RM322's reference store). The cut's chr22
gives RM323's 388,501 alleles. Each run alone among this builder's, at `nice -n 18`, four threads, with 15 GB or
more free when it started, except the minted `consensus` below, whose first ten minutes the item (2) grade runs
shared (a pacing slip; the grade runs were then repeated alone). Peaks are the call's own: RSS plus swap sampled every 0.2 s from a reset made with the
facets ready (0.2 to 0.5 GB held then); no run touched swap. The scripts and JSON are under
`/cache/just-dna-cache/rm371/`, not kept.

| Contig | Alleles | Rows | `readings` CPU s | `readings` own peak GB | Spill MB | Patterns |
|---|---|---|---|---|---|---|
| 22 | 388,501 | 4,662,012 | 283 (280) | 6.6 (6.6) | 67 | 13,201 |
| 12 | 925,066 | 11,100,792 | 1,026 (1,026) | 15.3 (15.4) | 166 | 16,438 |
| 1 | 1,766,498 | 21,197,976 | 3,219 (3,040) | 28.6 (28.7) | 345 | 25,200 |

In brackets, the run of the same call patched to read each allele at its greatest minimal spelling (below); it
differs from the shipped call at 36 to 104 alleles, so it stands as a second run of the same size.

- **`readings` on chr1 holds 28.6 GB**, about 1.35 KB per row on every contig, linear in the contig's rows and 80
  times its spill (F46). A first chr1 run stopped at a 26 GB guard. Its CPU grows faster than the rows: 61 µs
  per row on chr22, 92 on chr12, 152 on chr1. RM323 measured 40 on chr22 on 2026-12-24 (its process peak, minting
  included, 6.1 GB), at an earlier commit and on another load; the two were not run side by side.
- **`consensus` on chr1, the same twelve facets, `atlas=None, default_rate=0.01`**: 14.1 GB own peak and 4,063 CPU
  s with the facets minted (670,859 alleles; it reads passing rows only), against 11.7 GB and 3,885 CPU s for the
  same facets unminted, met by spelling (670,929 alleles). Holding VRS ids for every row of every facet per contig
  costs 2.2 GB, a fifth, on the largest contig (13.7 GB against 11.5 GB above what each process held first).
  Neither compares with the 7.6 GB above: that was a whole-genome process peak over the ten facets on the analysis
  set, no DRAGEN facet, at an earlier commit; the unminted control alone holds 11.7 GB on chr1 here.
- **Repeat shifts left under RM361's minimal spelling**: alleles whose stating rows, trimmed, still spell one VRS id
  at two places of a repeat: 104 of 1,766,498 on chr1, 59 of 925,066 on chr12, 36 of 388,501 on chr22, every one an
  indel with exactly two spellings, stated by 2 to 12 facets. To see which readings that moves, `readings` ran again
  with the one change that an allele is read at the greatest minimal spelling instead of the least, and the two
  runs' rows were compared by VRS id and facet. On chr1, 295 of the 1,248 cells of those alleles read otherwise
  (249 of them in another state), in 72 of the 104 alleles; on chr12, 143 cells (124) in 34 of 59; on chr22, 103
  cells (103) in 24 of 36. The commonest moves: `site` (`other`) to `ref_block` (57 cells on chr1), `other_span` to
  `covered` (33), `ref_block` to `unknown` (24), `no_call_block` to `ref_block` (16). So about two in three such
  alleles move a silent facet's reading, and they are about 0.006% of a contig's alleles.

## RM385: `readings` in windows of a contig (2026-12-26)

Measured by a builder for the lead on RM371's cut (the twelve facets cut to one contig and minted, RM371's mint spills
reused; chr12 cut again from RM322's store, byte for byte the size RM371's was), `main` at f714932 against the
branch, at `nice -n 18`, four threads. The branch's runs were alone among this builder's (but chr22's second, below);
`main`'s ran beside a `pytest -n 4` of `tests/test_readings.py` (once on chr22 and chr12, twice on chr1), and agree
with RM371's alone runs within 3% (6.6, 15.3 and 28.6 GB; 283, 1,026 and 3,219 CPU s). No run held swap; `main`'s
chr1 peak pushed 0.7 GB of other processes' pages out. Peaks as RM371 gives them: RSS plus swap sampled every 0.2 s
from a reset made with the facets ready (0.3 to 0.5 GB held then). The scripts and JSON are under
`/cache/just-dna-cache/rm385/`, not kept.

**Where `main`'s memory sat** (chr22, the helpers `_contig` calls wrapped, RSS plus swap sampled every 0.05 s): 0.4 GB
held at the start, 1.1 GB once the twelve facets' graded rows were read (`_evidence`, 0.43 GB estimated), 2.2 GB
once their stated alleles were (`_stated_alleles`, 0.35 GB estimated), 3.1 GB after the twelve `_readings` frames
(0.04 to 0.05 GB estimated each), 4.5 GB after the concatenation and the join to the sites, 6.65 GB after the
genotype read, the state columns and the sort, and 6.77 GB at `_count_pairs`. Every stage grew with the contig, and
RSS ran about three times the frames' estimated size. Writing each facet's slot as read and joining at the end would
have left the graded rows and the final join whole, and moved the sort into the spill's reader, so it was not built.

| Contig | Rows | `main` peak GB | windows peak GB | `main` CPU s | windows CPU s | Windows | Largest window, rows | Working copy MB | Spill MB, `main` / windows |
|---|---|---|---|---|---|---|---|---|---|
| 22 | 4,662,012 | 6.78 | 1.47 | 278 | 233 | 9 | 547,896 | 239 | 67 / 57 |
| 12 | 11,100,792 | 15.70 | 1.68 | 1,017 | 656 | 21 | 550,608 | 654 | 166 / 131 |
| 1 | 21,197,976 | 28.97 | 1.71 | 3,143 | 1,373 | 40 | 553,284 | 1,163 | 345 / 252 |

chr22's windows, largest window and working copy are from a second run of the branch, made beside the `consensus`
run below (1.59 GB, 244 CPU s); the rest of its row is the first, alone.

- **The peak no longer grows with the contig**: 1.5 to 1.7 GB on contigs of 4.7 to 21.2 million rows, where `main`
  held about 1.35 KB a row. What still grows with a contig is one facet's graded rows, read whole before they are
  written to the working copy, and the cut's pass over every record's span and VRS id; on chr1 the peak sits 0.2 GB
  above chr22's, but which of the two terms or the windows it falls in was not traced. A record spanning a long stretch makes its window as long, since no cut falls inside it.
- **The CPU fell too**, and stopped growing faster than the rows: 50, 59 and 65 µs a row on chr22, chr12 and chr1,
  against `main`'s 60, 92 and 148. Where `main`'s superlinear term came from was not measured; work over the whole
  contig at once (the minimal spelling's loops in `_allele_sites`, the final sort) is the likely part, read from the
  code. On `main`'s chr22 profile `_allele_sites` and the per-facet keying between the `_readings` calls took about
  45% of the run's 284 s.
- **The same frame**: on chr22, chr12 and chr1 the windows' spill holds the same rows as `main`'s in the same order,
  compared in slices of 500,000 rows, and the summary, pairs and warnings are equal. The parts differ (one per
  contig against one per window or two, so the spill is smaller), and so does the generation's key.
- **The working copy** (each facet's graded rows and blocks on the contig, in the spill's stage until the contig is
  done) is the run's transient disk cost: 0.65 GB on chr12, 1.16 GB on chr1.
- **`consensus` did not move**: on chr1, minted, `atlas=None, default_rate=0.01`, it held 14.26 GB and took 3,849 CPU s
  for 670,859 alleles on the branch, against RM371's 14.07 GB and 4,063 s at 9786916. It reads the same facets through
  the same helpers but in its own loop, a contig at a time, so the windows do not reach it. The same cut rule fits its
  loop (it meets alleles by VRS id as the N-way reading does, and its per-site posterior and tallies are per allele),
  with two differences: the window helpers would move out of `readings`, which imports `consensus`, and `consensus`
  keeps its `calls` and `support` in memory to the end, so windows would bound its working set, not its result.

## RM386: `consensus` in windows of a contig, and long records handed on (2026-12-26)

Measured by a builder for the lead on RM371's cut (the twelve HG002 facets cut to chr22 and chr1 and minted, RM371's
mint spills reused; RM385's chr12 cut is gone), `main` at 8ac604f (its `src/` that of 7cf79e9) against the branch at
a553c08, at `nice -n 18`, four threads, `atlas=None, default_rate=0.01`. Peaks as RM371 gives them: RSS plus swap
sampled every 0.2 s from a reset made with the facets ready (0.3 to 0.4 GB held then). The working copy was sampled
every 2 s as the parquet bytes under the cache's `readings/`. `main`'s chr22 run and the branch's chr22 runs ran
beside this builder's `pytest -n 4` runs; `main`'s chr1 run ran beside them too and ended with 2.43 GB of its own
pages in swap, so its CPU is not comparable (its peak stands, and agrees with RM385's 14.26 GB); the branch's chr1
run ran alone among this builder's (it too ended with 0.16 GB of its own in swap, 33 GB available). The scripts
and JSON are under `/cache/just-dna-cache/rm386/`, not kept. chr22's working copy is the sampled 0.51 GB less the
0.25 GB spill of a stopped `readings` run that sat in the same directory.

| Contig | Alleles | `main` peak GB | windows peak GB | `main` CPU s | windows CPU s | Windows | Working copy GB | `calls` + `support` MB |
|---|---|---|---|---|---|---|---|---|
| 22 | 117,887 | 3.35 | 1.20 | 249 | 214 | 9 | 0.26 | 9.0 + 5.9 |
| 1 | 670,859 | 14.06 | 1.53 | (4,098, swapped) | 1,335 | 40 | 1.22 | 49.6 + 33.1 |

- **What the windows bound**: everything a contig's reading builds, per window: each parent's graded rows there, the
  stated alleles, the sites, the per-facet readings, the posterior and the tallies. What still grows with a contig:
  one parent's graded rows, collected whole before they are written to the working copy (`_evidence`), the cut's pass
  over every record's span and VRS id, and the result, `calls` and `support`, held whole until the facet is returned
  (83 MB estimated on chr1, against a peak of 1.53 GB). Which of these sets the windowed peak was not traced.
- **The same facet, but for the last bit of `confidence`**: on chr22 the windows' `calls`, `rates`, facet row and
  warnings equal `main`'s, and so does `support` but for `confidence` at 25 of 117,887 alleles, within 3.7e-14
  (relative 2.3e-15 at most, all at `confidence` 3 to 16). The same code read in one window (`_WINDOW_READINGS` past
  the contig) equals `main` bit for bit, in every frame. Traced through the posterior's inputs, every one of the 25
  differs first in a stated row's copy probabilities (`_vector_copies`), by 2.2e-16. Its `group_by` sums move them: the
  twelve frames it was given on chr22 read in one window (754,885 rows), read again in 72 slices of themselves, gave
  20 cells of 2.3 million otherwise at four threads and 26 at one, and sorted by site 56,535; with the two sums taken
  by `list.sum` instead, 0 and 0 (CLAUDE.md §5). A window's frames hold other rows in another order than the whole
  contig's, so they read a few copies otherwise. `main` read at one thread equals `main` at four on chr22. On chr1 the
  windows' facet equals `main`'s likewise but for `confidence` at 116 of 670,859 alleles, within 1.4e-13 (relative
  6.4e-15 at most).
- **Not fixed: adding in a set order.** Each sum taken by `list.sum` instead (each vector's entries, each allele's
  readings in the facets' order) reads a frame alike whatever its size and order (above), and against `main` flipped
  the most probable copies at 29 chr22 alleles (26 votes moved with them, `confidence` at 2,633): exact ties between
  two numbers of copies that the group sums read as ties and another order does not. Its run with other windows was
  stopped before it read, so two window sizes were not compared under it. That is a change of the consensus, not of
  how it is read, so it was not kept.
- **A one-site window divided otherwise**: `_vector_copies` divided each copy's sum by the vector's total joined beside
  it; from a frame of one site polars broadcasts the total and multiplies by its reciprocal, a last bit off the
  division. It moved nothing measurable here (the same 25 chr22 alleles differ before and after it); the division
  now happens on each site's own row (`tests/test_consensus.py` reads a vector alone and among thousands; the step
  before fails it).
- **Long records** (`_LONG_RECORD`, 1,000 positions): the cut holds 65 records of 1,000 positions or more on chr22 and
  153 on chr1, all from the three PacBio facets (pb_revio, dv100_pacbio, dt110_pacbio), the longest 8,757 and 12,913;
  1,837 and 4,799 of 50 or more. At the default windows none crossed a cut on chr22 (9 windows); on chr1 (40
  windows) 4 were carried into later windows, in the run above. Read with `_LONG_RECORD = 50` and `_WINDOW_READINGS =
  60,000` (72 windows on chr22), 11 records were carried into later windows: `readings` gave `main`'s frame (in slices of 500,000 rows), summary, pairs
  and warnings exactly (peak 1.03 GB, 402 CPU s, beside the tests), and `consensus` `main`'s calls, rates, facet row and
  warnings, `confidence` differing at 40 alleles (within 3.4e-13; at 33 from the default windows), the group sums again.
- **`readings` after the helpers moved**: on chr22 its frame, summary, pairs and warnings equal `main`'s (peak 1.42
  GB against 1.42, CPU 246 s against 248; 9 windows, the largest 547,896 rows, as RM385's).

## RM387: `consensus`'s sums correctly rounded, and its ties to the fewer copies (2026-12-26)

Measured by a builder for the lead on RM371's cut (the twelve HG002 facets cut to chr22 and chr1 and minted, RM371's mint
spills reused), `main` at 252f5f7 (`CONSENSUS_VERSION` 14) against the branch's final build (15: every sum `math.fsum`
of a site's own values, a tie to the fewer copies), at `nice -n 18`, `atlas=None, default_rate=0.01`, RM386's run script
with each window's log posterior kept beside the result. Peaks as RM371 gives them. The runs shared the machine with
another builder's and this builder's test runs, so CPU times are not compared. The scripts and JSON are under
`/cache/just-dna-cache/rm387/`, not kept.

| Contig | Alleles | Calls moved | of them 1 → 0, 2 → 0 | Votes moved | `confidence` differing | beyond 1e-12 | largest | Exact ties, `main` / branch |
|---|---|---|---|---|---|---|---|---|
| 22 | 117,887 | 72 | 62, 10 | 9 | 1,401 | 3 | 3.9e-12 | 555 / 644 |
| 1 | 670,859 | 233 | 177, 56 | 16 | 6,250 | 29 | 3.8e-11 | 393 / 652 |

- **Every moved call is a tie the branch reads and `main`'s sums broke**: under the branch's sums each moved allele's
  two log posteriors are the same float and the call is the fewer copies (72 of 72, 233 of 233); under `main`'s
  `group_by` sums none of them was equal, every one within 1.8e-15 (relative 1.8e-16 at most), and `main` called the
  side its summation order rounded up. No call moved toward more copies. The moved alleles' `confidence` is 2.69 to
  3.01, a tie's, on both sides, within 1e-14. Votes moved at 9 and 16 alleles.
- **`confidence` beyond 1e-12 in absolute terms** at 3 and 29 alleles, all with the same copies, each under 1e-12
  relative to its value (large confidences, where a last bit is past 1e-12); `main` read 71,034 and 418,704 alleles at
  infinite confidence, and the branch the same.
- **Determinism**: on chr22 the branch's calls, support, rates, facet row and warnings are equal to the bit at four
  threads and at one, in its default 9 windows, in one window (`_WINDOW_READINGS` past the contig; peak 3.21 GB) and in
  72 (`_WINDOW_READINGS = 60,000`, `_LONG_RECORD = 50`, 11 records carried; peak 0.61 GB). RM386 measured `main`
  differing between windows at 25 chr22 alleles. chr1 read at 40 windows, peak 1.64 GB against `main`'s 1.63.
- **The first build, rejected**: each sum added in ascending order (`list.sum` over the sorted values) was the same at
  every window and thread count too (chr22, the same four reads), but moved 87 chr22 calls against `main`, 16 of them
  from none to one copy. Those 16 (and one 2 → 0) have unlike terms on the two sides that add to the same correctly
  rounded sum, each beside a graded reference block among its readings; the ascending sum rounded them one way. In
  the one inspected (an absence and the block reading none, two stated rows reading one, one rate), the block's
  likelihoods put a share on a het too small to show in its copies, and its term for one copy was one unit in the
  last place above a hard call's. RM386's in-order `list.sum` flipped 29 chr22 alleles: another fixed order.
- **Left as found**: the call is the argmax of the Float64 posterior, while `gp` is Float32. Where two entries differ
  in Float64 but round to one Float32, `gp`'s own top, the first on a tie as `genotype_evidence` reads it, is another
  genotype than `gt`: at 100 chr22 and 44 chr1 alleles on the branch, against 172 and 277 on `main` (the moved calls
  were among them).

## RM388: `consensus`'s call is the top of its `gp` as written (2026-12-27)

Measured by a builder for the lead on RM371's cut (the twelve HG002 facets cut to chr22 and chr1 and minted, RM371's mint
spills reused), `main` at c646413 (`CONSENSUS_VERSION` 15) against the branch's build (16: the most probable copies
taken from the Float32 probabilities `gp` writes, the fewer on a tie), at `nice -n 18`, four threads,
`atlas=None, default_rate=0.01`, RM387's run script with each allele's log posterior and Float64 probabilities kept
beside the result. Peaks as RM371 gives them: 1.17 and 1.19 GB on chr22, 1.53 and 1.72 GB on chr1 (`main`, branch), on
a machine shared with other builders' runs, so wall times (584 to 3,714 s) are not compared. The scripts and JSON are
under `/cache/just-dna-cache/rm388/`, not kept.

| Contig | Alleles | `gt` moved | of them 1 → 0, 2 → 0 | `gp` values changed | Votes moved | `confidence` changed | `gt` not `gp`'s top, `main` / branch |
|---|---|---|---|---|---|---|---|
| 22 | 117,887 | 100 | 85, 15 | 0 of 353,661 | 6 | 100 | 100 / 0 |
| 1 | 670,859 | 44 | 43, 1 | 0 of 2,012,577 | 13 | 44 | 44 / 0 |

- **Agreement is total on the branch**: at every allele of both contigs `gt`'s copies are `gp`'s top, read with
  `list.arg_max` (the first on a tie, as `genotype_evidence` reads it), and the support's `copies`. On `main` they
  disagreed at 100 and 44 alleles, the counts RM387 left as found.
- **Every moved call went to the fewer copies, and only those moved**: each is an allele whose two top Float64
  probabilities round to one Float32 value (their gap 9e-16 to 2.5e-8, the top probability 0.4947 to 0.49999994;
  log posteriors 1.8e-15 to 5.0e-8 apart). No three entries tied in Float32. `gp` is bit for bit `main`'s, `gt_alleles`
  moved with `gt`, and `confidence` changed at the moved alleles only, by at most 2.2e-7 (2.96 to 3.01, a near-tie's,
  on both sides).
- **The options, counted on `main`'s kept posterior before building**: `gp` in Float64 would have agreed with the call
  at every allele of both contigs (its top, the first on a tie, was `main`'s call throughout), at the cost of
  retyping the `calls` column every facet shares; rounding `gp` so its top is the call would have moved one entry by
  one Float32 step at the same 144 alleles (137 the call's entry up, 7 the entries tied with it down), each within a
  unit of its Float64 value, moving no call. docs/SCHEMA.md ("The call is `gp`'s own top") says why both were
  turned down; neither was built.
