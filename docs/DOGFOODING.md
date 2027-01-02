# Dogfooding findings — open

Quirks, bugs and gaps found by using just-vcf on real genomes. Each carries a stable `F#` id and
moves to [PREVIOUS_ISSUES.md](PREVIOUS_ISSUES.md) when resolved here, or to
`<UPSTREAM>_PENDING_FIXES.md` when it needs an upstream change first.

## F17 — Living DNA indel calls need the chip's site alleles for REF

Severity: low · Found 2026-10-22 resolving F4 on the one real Living DNA file.

`resolve_ref` now splits Living DNA's run-together indel genotypes against the reference (F4, in
[PREVIOUS_ISSUES.md](PREVIOUS_ISSUES.md)). Of the 83 rows, 4 get REF and ALT. 54 are split with REF
unread: 38 homozygous calls, where the text shows one of the site's two alleles and so cannot say
whether the site is `CA>C` (the call is hom-ref) or `C>CA` (hom-alt), and 16 hets whose two alleles
both equal the reference over their own spans (an insertion and a deletion fit alike; every het
deletion is one). 25 stay unsplit: 24 fit the reference at several splits (repeats), 1 at none. These
rows cannot be written to a VCF or minted. What would settle them is the site's own two alleles, from
the Sirius chip's manifest (LANDSCAPE: chip manifests), which the library does not read. Why each
repair from the text alone is wrong:

- *Read a homozygous call whose allele equals the reference as hom-ref:* it picks one of two sites the
  text fits, which is the genotype the row is about.
- *Take the shortest allele as REF on a het:* it calls every ambiguous het an insertion.
- *Split a repeat at the anchored point nearest the middle:* it chooses among splits the reference
  fits equally.

Checked 2026-10-23 for RM281 (chip manifests), on the same file, counts only: no public manifest
describes the Sirius chip. It is not a GSA: 14,360 of its 691,603 rows carry Affymetrix Axiom ids
(`AX-…`, and one `AFFX-…`), and 405,273 rows sit at a GSA-24v3-0 A1 probe position. Of the 83 indel
rows, 2 carry an rsid that names a GSA indel probe; the other 81 match none by name, and 2 by position
one base off. So the GSA manifest settles at most 2 rows, and those only by assuming Living DNA's
probe tests GSA's allele. A learned probe set cannot settle it either: PGP-HMS holds one Living DNA
export, and learning its site alleles from the same person's WGS would make the array agree with that
WGS by construction (a value filled from the source that checks it). Stays open until a second
source of the Sirius chip's site alleles appears.

## F25 — UCSC scaffold names written without `chr` are not matched to the store

Severity: low · Found 2026-10-26 dogfooding RM6's SV lift on hu416394's Manta file.

Sequencing.com's GRCh38 header names the scaffolds `1_KI270706v1_random` and `Un_KI270302v1`: UCSC's
names with `chr` cut off. F19's alias table carries the names NCBI's assembly reports give
(`chr1_KI270706v1_random`, `KI270706.1`, `NT_187361.1`), and this spelling is none of them, so 275
rows (96 on `_random` scaffolds, 179 on unplaced `Un_` ones) stay `ref_unread` and cannot lift, though
the store holds the sequences. Repairs: add the `chr`-less spelling of each UCSC name to the alias
table, which is the name-pattern rule F19 rejected (its reasons are in PREVIOUS_ISSUES.md);
or match a header contig by its stated length when exactly one scaffold of the
assembly has it, which is a new matching rule. Low: 3% of this file, and only its breakends and SVs
touching scaffolds.

*Updated 2026-10-26 (breakends in a lift):* the same names hold breakends back on both ends: 163
breakend records on these scaffolds stay `ref_unread`, and 20 records elsewhere whose mate lies on one
stay `breakend_mate_not_lifted` (the mate's contig is read with `canonical_chrom`, which does not know
this spelling either, so the chain's `chr`-named scaffold is not found; whether the chain would place
those mates once the name matched was not checked).

## F31 — A lift can name one target contig two ways in one facet

Severity: low · Found 2026-10-26 writing hu1C1368's PGP-HMS Manta file lifted to GRCh38 (F30's repair).

The lifted facet has rows on `chrUn_KI270742v1`, the name UCSC's chain gives the scaffold, while a
breakend lifted onto that scaffold names its mate `KI270742.1`, the target collection's `Contig.name`
(RM6's "Lifting breakends" names mates that way), which `canonical_chrom` keeps as it is. So one
contig carries two canonical names in one facet. `write_vcf` copes since F30: both names are declared
under `stored` and `chr`, merged into one `##contig` line under `source`. What does not cope:
`concordance` matching a mate against another facet's `chrom` misses a mate on that contig, and if rows
ever stood on both names, a `source` body would show one contig in two separate runs, which tabix
refuses. It predates F30; the lift's rows take the chain's name and its mates the collection's.
Repairs: name lifted rows by the collection too, which renames every lifted scaffold row; or map the
chain's name to the collection's through F19's alias table before either is written, which is the
table's job. Not fixed: which name a lifted facet should carry is a naming rule for the whole lift.

## F33 — `write_vcf(resolved_only=True)` keeps a phase set whose member it skipped

Severity: low · Found 2026-10-31 by the builder making phase blocks follow F23's rule (merge c94251f).

`resolved_only=True` skips each unwritable row and writes the rest, phase sets included. When a skipped
row sat inside a phase set (`PS`, or a VCF 4.5 `PSL`), the set's other rows are written with the same
set and phase, so on reload `cis_phased_blocks` builds that haplotype's block from fewer alleles than the
source had, and a block the source facet withholds (for the skipped row's allele) comes back stated. It
predates F23 and holds for every unwritable reason, `ref_mismatch` and `ref_unstated` alike. Repairs,
none made: write the set's remaining rows unphased, which drops phase the source did state for them; cut
the set at the skipped row into two sets, which states a break the source did not; or refuse a set with
a skipped member and count it, which loses rows `resolved_only` promises to write. Which of the three is
a judgement on what a written set may claim.
Desk #170 put the three to the person; it ended on its default on 2026-11-30: none is made, and the
finding stays open as written.

## F34 — `rejoin_split` on a facet whose REF was read loses the joined rows' REF for good

Severity: low · Found 2026-11-03 by the builder fixing merge audit 14's finding 4 (`rejoin_split` and
the `unstated` rule).

`rejoin_split` builds each joined row from its split rows' `source_ref` alone: `ref` null, `ref_check =
not_run`, no VRS ids. On a facet straight from `load` that is what every row has, and `resolve_ref` reads
it next. On a facet already through `resolve_ref`, the facet keeps its `ref_seqcol_digest`, so a second
`resolve_ref` refuses it ("already read"), and the joined rows can never be read: measured on a synthetic
split site whose two rows were both `match`, the joined row came back `ref` null, `ref_check = not_run`,
and `mint_vrs_ids` withheld all three of its alleles as `ref_unchecked`, while the unsplit row beside it
kept `match` and its ids. `liftover` leaves such a row behind (`ref_unread`) and `normalize` does not
align it. Nothing is wrong in what is stated: `not_run` is the honest value for a REF no step compared.
The order "rejoin before `resolve_ref`" is written in `normalize`'s docstring, not enforced. (A group
with a row spelled against an `N`, `ref_check = unstated`, is no longer joined at all, audit 14: there
`not_run` would have made its sequence ALT readable again.)

Repairs, none made:

- Carry `ref` and `match` over when every row of the group is `match` and the joined REF is the
  longest row's own `ref`. A joined row's `ref` then comes from the split rows' reads, not a read of the
  joined span; that holds where the REFs are prefixes of one another (the join requires it), but the
  row's `ref_check = match` would describe a comparison made on other rows, which is a check reported
  for a representation it never saw. VRS ids would still need minting again.
- Let `resolve_ref` read the `not_run` rows of a facet already read, against its own collection. It
  breaks the rule that a facet is read once, the guard against reading one facet against two
  collections, and needs a rule for which rows a second pass may touch.
- Make `rejoin_split` refuse a facet whose REF was read, as `resolve_ref` refuses one twice, naming the
  order. The cheapest and the most honest, but a caller holding only a resolved facet (a store's) has no
  way back to the split rows' parent short of reloading the file.

## F35 — The somalier wrapper passes `--unknown` to `somalier extract`, which does not take it

Severity: low · Found 2026-10-31 by a merge audit's review; recorded as a finding 2026-12-03, when desk #178
ended on its default.

`just_vcf.somalier` appends `--unknown` ("a missing site matches the reference") to `somalier extract` for a
facet whose `absence_means` is `weak_reference` and whose silent SNVs read as reference, so for a whole-genome
facet the extract step would stop with an error. The flag belongs to `somalier relate`, where it applies to
every sample of the run at once: a chip's absent site, or a site just-vcf withholds (an `N`-only REF), would
there count as reference. Chip facets run as written. It has never run here on a real file: somalier is not
installed (desk #88), and the wrapper is tested on synthetic files only.

Repairs, none made (desk #178 ended on its default, 2026-12-03): hand somalier just-vcf's own genotype per
panel site (branch `fix/audit14`, eb575f8, kept unmerged), which makes somalier read just-vcf's genotypes and no
longer an independent check of them; or hand it the file's own rows with their depths and drop the flag, which
keeps it independent but gives whole-genome files fewer known sites; or both behind a switch. Also unchecked:
somalier's site list names `chr1` where just-vcf writes `1` for GRCh38.

## F36 — A sample of a large cohort VCF costs a pass over every sample, and a per-chromosome callset is no one facet

Severity: medium · Found 2026-12-06 calibrating the karyotype lines on the 1000 Genomes T2T-CHM13 callset (RM286).

The callset is 3,202 samples joint-called, one BGZF VCF per chromosome (chrX 54 GB, chr20 36 GB). Three
things kept the library from reading it as it is:

- **`load(path, sample=…)` costs a pass over every sample's bytes.** The loader hands polars-bio the one
  sample (P7's mitigation), but a load's cost follows the file, not the sample. On a 200 kb chr20 window
  of 8,950 records (113 MB BGZF, 784 MB of text): 9.2 s cold and 1.8 s warm for one sample out of 3,202,
  against 0.6 s and 0.3 s for the same records cut to that one sample. Measuring N samples is N passes;
  at the cold rate, which includes writing the copy below once, chrX alone is over an hour for the
  first sample, and each one after it at least the warm rate's 15 minutes (the warm figure is the
  same sample loaded again, its warning counts already cached).
- **The structural copy holds every sample.** The files carry two `##GATKCommandLine=<ID=ApplyVQSR,…>`
  lines (VQSR run for indels, then for SNPs), and polars-bio refuses a header with two such lines
  sharing an ID (`IO error: invalid record value`; either line alone reads, checked on the one-sample
  cut). The loader then reads a structural copy (P8's mitigation), which it writes with every sample:
  167 MB for the 113 MB window, so on the whole chrX file a copy larger than the 54 GB source before
  the first read. This half is independent of the sample count (the one-sample cut is refused too) and
  is polars-bio's to fix; it is not yet in docs/POLARS_BIO_PENDING_FIXES.md (the upstream-liaison
  seat's file).
- **The karyotype needs chr20, X and Y in one facet**, and a facet is one file: the library has no way
  to read a callset split by chromosome as one, so its sex chromosomes cannot be measured without
  joining files outside it.

What RM286 did instead: `scripts/t2t_1kgp_karyotype.py` cuts windows from the remote files through
their `.tbi` (HTTP range reads, records byte for byte as published), writes one single-sample VCF per
chosen sample in one pass over each window (the nine fixed columns and that sample's own, as
`bcftools view -s` without recomputing INFO does), and loads each with `just_vcf.load`. Candidate
repairs, none made here, and why each is not right for this item:

- *`load` taking several samples in one pass, one result each:* a new public surface with a cache
  identity per sample out of one read; out of proportion to a measurement RM286 needs once.
- *A structural copy cut to the selected sample:* the copy is keyed by the source's SHA-256 (`loading.py`, `_load_vcf`) and shared by every
  sample's load; cut per sample, the cache grows by a full pass and a copy per sample loaded, and the
  pass over the whole file stays.
- *A `region=` argument read through the `.tbi`:* it changes what a facet is, a whole callset or an
  extract, which `callset_type` cannot tell from a panel (RM4); a decision for the lead, not a side
  effect of a calibration.
- *Loading several files as one facet:* the same question for files, plus how their headers combine.

## F37 — A Strelka2 gVCF block loses its confidence and its FILTER

Severity: medium · Found 2026-12-23 checking RM321 on a real Strelka2 2.9.10 genome VCF (Galaxy's Strelka test output,
Strelka's demo BAMs; docs/PROVENANCE.md).

Strelka2 writes a reference block as `ALT .` with INFO END and `BLOCKAVG_min30p3a`, FORMAT `GT:GQX:DP:DPF:MIN_DP`,
and a record FILTER (`PASS`, `LowGQX`, `LowGQX;LowDepth`). The loader reads the extent, the kind and `dp_min` right.
Two things it does not carry:

- **No grade.** The block has no GQ and no PL, only GQX ("minimum of GQ assuming variant, GQ assuming non-variant"), so
  `blocks.gq` and `blocks.gl` are null on all 32 blocks of the file. `genotype_evidence` on it, under each of the three
  block rules, with and without `gq_on_reference`, grades the 30 `ref` blocks `block` (reference asserted, its number
  withheld), the 2 `no_call` blocks `no_call`, 19 variant records `gl` from PL, and the 2 one-site non-variant records
  (`ALT .` with no END, also GQX only: one after a variant, one a haploid `GT 0` inside a het deletion) `gt_only`. Isaac/starling gVCFs share the
  block spelling (`formats/vcf.py`); whether their blocks carry GQ was not checked here.
- **The block's FILTER is dropped.** `blocks` has no filter column, so the block at 900–906 (`LowGQX;LowDepth`, MIN_DP 2,
  GQX 5) reads as plain `ref`, the same as a PASS block of depth 30. Strelka filtered it; the library asserts it.

Not fixed here: each repair is a contract choice. Why each candidate is not obviously right:

- *GQX into `blocks.gq`:* GQX is not GQ. On a block it is the lower of two GQs, so it states no more than GQ would, but
  filling `gq` from it makes a Strelka2 block look graded the way a GATK block is, under a column whose meaning is GQ;
  a `gqx` column of its own, or a rule that names it, is a schema change, and it may move Isaac facets too.
- *A `filters` column on `blocks`:* additive, but then every reader (evidence, consensus, concordance, query,
  `write_vcf`, the store, liftover) must decide what a filtered reference block says; read as `no_call` it throws away
  the weak reference evidence a LowGQX block still carries, read as `ref` it changes nothing.
- *Dropping filtered blocks at load:* their span would then read `outside_blocks`, unknown, which is honest but loses
  the depth and extent, and the choice is silent.
## F38 — A VCF's REF of letters that are no base loads, and `write_vcf` writes it back

Severity: low · Found 2026-12-23 by audit 21 (`load_rows` took a `source_ref` of `Z`); probed the same day on the VCF path.

A synthetic VCF with `REF=Z` at one record loads with `source_ref` `Z`: the VCF loader checks each ALT
against VCF's allele grammar (`loaders/vcf.py`, `_VCF_ALLELE_OR_DASH`), never REF. `write_vcf` writes REF as
`coalesce(ref, source_ref)` (`writing._written_ref`), so a row `resolve_ref` did not read (not run, or a
contig its store lacks) goes out as `REF=Z`. Once `resolve_ref` reads the row, `Z` is a `ref_mismatch` and
the writer refuses it. VCF 4.5 allows only A, C, G, T and N in REF, an IUPAC code reduced to its first base.

`load_rows` refuses such a `source_ref` since audit 21's fix, counted. Not changed here: the VCF loader
(count such a REF as unreadable, `source_ref_read` false, as the site tables do for unreadable REF text) and
the writer (refuse a REF outside the alphabet, `UnwritableRowsError`). Either changes what a file's facet
holds, so it is the lead's call which one carries the rule.

## F39 — No call gives one facet of a store as its own `Loaded`

Severity: low · Found 2026-12-24 running RM322's grid trials (docs/GRID_TRIALS.md) on twelve public HG002 callsets.

`concordance` takes one facet per side and refuses a `Loaded` holding several. `Store.loaded()` returns every
facet of the store as one `Loaded`, and neither `Store` nor `Loaded` has a call that hands back one facet of it.
The trials built it by hand, filtering `facets`, `calls` and `blocks` by `facet_id` and passing `links`
whole. Every grid comparison starts from the store, so every caller of `concordance` writes that filter, and
gets the links and warnings question wrong in its own way (here: the store's links whole, no warnings). A
`Store.facet(facet_id)` (or `Loaded.facet`) that returns the scans of that facet's own files, with its links
and its own warnings, is the plain repair; reading only that facet's parquet files also saves a filter over
every facet's scan.

## F40 — Nothing tells which GRCh38 edition a facet was called on

Severity: medium · Found 2026-12-24 running RM322's grid trials; bears on RM332 and RM330.

The ten non-DRAGEN HG002 files (DeepVariant 1.0 to 1.11, DeepTrio, Clair3) declare the 195 contigs of NCBI's no-alt
analysis set with `ID` and `length` only: no `md5`, no `assembly=`, no `##reference`. `resolve_ref` without
`collection=` refused both it was asked about ("3 collections fit equally"), with Ensembl's primary assembly,
the analysis set and Broad's hg38 v0 in the store. The rows cannot settle it either: no caller writes a row in
the 49 masked spans, so the masks never reach a REF check, and the one IUPAC site clair3_ont wrote a row over
matched Ensembl's `N` and mismatched the analysis set's code (a 5-base REF where the file has `N` and the
analysis set an IUPAC code: 5,307,501 of 5,307,502 rows match the analysis set, all match Ensembl). So the content leans to the unmasked edition, the wrong one.

RM332 makes a facet's masked spans `no_call` once its reference is known to be masked; on files like these it
is known only when the caller names the collection. What the library could do, each with why it is not
simply right:

- *Choose the collection whose contig set equals the header's (195 names) over a superset or a near match:*
  it would pick the analysis set here, rightly, but by the scaffold list and EBV, which says which edition's
  contig list the header copied, not which sequence the caller read; a header written from another dictionary
  would mislead it.
- *Read silence over a masked span as evidence of a masked edition:* a gVCF's silence there is also what a
  file restricted to callable regions writes, and a plain VCF is silent there on any edition.
- *Leave it to `collection=` and record that it was stated, not detected:* honest, but the store keeps no note
  of how the collection was chosen, so a later reader cannot tell a stated edition from a guessed one.

## F41 — No read over spans, and no account of how two collections differ

Severity: low · Found 2026-12-24 running RM322's grid trials.

Three questions the trials had to answer by reading the frames by hand:

- What a facet holds over a set of intervals (call rows, block rows and block bases by kind): asked of NCBI's 49
  masked spans and their cognates. `reference_support` answers per position only, so the trials also sampled
  every 1,000th base and asked it there.
- What a facet holds over a deletion's REF span past its first base (RM329's case): `concordance` reads the
  other facet at the position only, and nothing reads the rest of the span. Done with an as-of join of the
  span's bases against the other facet's `blocks` and `calls`.
- How two collections of one assembly differ: `ReferenceStore` compares digests per contig, and saying which
  bases differ (IUPAC codes against `N`, the hard masks) took fetching whole chromosomes from the store and
  counting letters.

The first two are one capability, a facet's evidence over an interval, graded as `reference_support` grades a
position. Since these trials ran (on 319a358), `main` has `intervals.span_blocks` for RM329's span read inside
`concordance` and `consensus`; it is internal, and no public call answers either question.

## F42 — `concordance` holds 11 to 23 GB for two whole-genome facets

Severity: medium · Found 2026-12-24 running RM322's grid trials; bears on RM323.

Seven pairs of public HG002 facets, each `concordance(a, b)` on facets taken from the store, peaked at 11.6 to
15.0 GB of RSS for two DeepVariant facets and 21.5 to 23.4 GB where a DRAGEN facet (185 million blocks) took part,
while the sites frame it returns is 0.7 to 0.9 GB. `_alleles` collects each side's exploded alleles eagerly with the
parents' list columns, and the one-sided reads collect again per side. On a 62 GB machine with other work two
pairs cannot run at once, and a grid of 66 pairs runs one at a time. RM323's N-way reading must not be built as
pairwise eager collects; `consensus` over ten of the same facets peaked at 7.6 GB, half of one pair.

## F43 — A gVCF load reads 5.5 to 6.8 times its file's size

Severity: low · Found 2026-12-24 running RM322's grid trials on a shared, slow disk.

Five loads recorded their process I/O. Through `read` calls (`rchar`) they read 5.5 to 6.8 times the gzipped
file's size: 558 MB, 3.8 GB; 1,013 MB, 6.7 GB; 1,889 MB, 12.3 GB; each 3.8 GB DRAGEN file, 20.7 GB. They wrote
twice the spill (`write_bytes`: the unsorted sink and the sorted parts), and the re-read of the unsorted sink for
the sort is about one spill of the reads; the rest, four to five times the file, are passes over the source
(sniffing, the header, the warning counts, the sink). The disk counter (`read_bytes`) was higher than `rchar`
on the DeepVariant files (9.2 to 10 times the file), since pages evicted on this memory-starved machine were
read again, so on an idle machine the page cache would hide part of it. On a busy disk the loads sat in
uninterruptible disk wait for minutes at a time, and the wall time was three to ten times the CPU time. Which
passes could share one read was not traced.

A reload of the same file (as `resolve_ref` in another process needs) costs about 42% of the first load's CPU
by design (`loading._spill_files`: reuse by `facet_id` was rejected), so a grid that starts every step from the
file pays it again each time; starting from the store does not.

## F47 — A batch of loads fills the cache until the disk stops the machine, with no warning and an illegible error

Severity: medium · Found 2027-01-02 measuring the exon share of 195 PGP-HMS uploads (RM412).

Each `load` of a genome leaves a rewritten copy and its parquet spills in the cache, keyed by the source and
kept for reuse. That is right for a session that comes back to a file. A batch reads each file once and never
returns, so every entry is dead weight from the moment its answer is written, and nothing drops it or says it is
there. The run over 195 uploads reached 100% of a 60 GB `/cache` after 85 files — 8.31 GiB in 360 entries, 6.04
GiB of `frames_spill`, 2.27 GiB of `rewrite_copy` — and the last 35 files failed. `JUST_VCF_CACHE_GRACE_DAYS`
does not cover this: it sweeps what an *older version* wrote, and every entry here was current.

Two things beyond the growth itself:

- **The error does not name the cause.** The 35 failures read
  `ComputeError: parquet: File out of specification: underlying IO error: No space left on device` and
  `OSError: [Errno 28]`. Nothing in them says that the library's own cache is what filled the disk, so a
  caller's first guess is a corrupt input or a bad share mount.
- **It takes out work that is not the caller's.** `/cache` is shared with every other tool and seat on this
  machine, and at zero bytes free their writes failed too. A library filling a shared disk silently is worse
  than one that is merely wasteful.

The mitigation a caller can write today, and what this script now does (`scripts/exome_share.py`, `0337e4c`):
call `clear_cache(source=path)` once each file's answer is taken. It keeps a batch's footprint flat, and it is
two lines — but nothing in the API, the docstrings or docs/ points a batch caller at it.

**Flat is not small.** With the sweep in, the run holds one file's entries at a time, as intended — and that
one file can be most of a disk's headroom. Measured on the restarted run (2027-01-02): reading hu2BA77F, a
2.13 GB gzipped VCF, left **4.1 GiB** in three entries, a 2,964 MiB `rewrite_copy`, a 1,238 MiB `frames_spill`
and a `scan_stats`. A load can write about twice its compressed input, so a caller with a few GB free has room
for one genome, not for a batch, whatever they sweep. That is the figure RM415's threshold is built on, and it
is also why this run was moved off the shared `/cache` onto a disk with room.

**Surfaced, not fixed here.** Three repairs suggest themselves and each is a decision rather than an edit:

- *A size cap with eviction* (keep the cache under N GB, drop least-recently-used). It is the real answer, and
  it is a design decision with a default to choose and a failure mode of its own — evicting an entry another
  process is about to reuse. Not something to slip into a script's commit.
- *Refusing to write when free space is low.* It would turn this failure into a clear one, but it makes every
  load depend on the filesystem's free space, which changes behaviour for every caller to fix a batch's problem.
- *A load option that does not cache at all.* Narrow and safe, but it only helps a caller who already knows
  the growth is there, which is the part that was missing.

What is cheap and has no case against it, and so is an item rather than a question: a warning when the cache
passes a threshold, and a line in the docs naming the per-source sweep as the batch pattern.
