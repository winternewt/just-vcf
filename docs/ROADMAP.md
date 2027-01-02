# Roadmap

Active items only, newest decisions first. Shipped items move to
[ROADMAP_HISTORY.md](ROADMAP_HISTORY.md). Claim a new id with
`ITEM_PREFIX=RM sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/item-next.py" --note "…"`; `CLAUDE.md` §8 says where `$BLUEPRINTS_KIT` comes from.

## Items

- ✖ **RM338** — reserved and released without an item being written. The id is spent rather than free: ids are never reused, so a later reference to RM338 can only mean this.
- ✖ **RM308** — reserved and released without an item being written. The id is spent rather than free: ids are never reused, so a later reference to RM308 can only mean this.

## RM415 — Warn as the cache grows, and name the per-source sweep as the batch pattern

**State:** building · **Owner:** lead

Severity: medium · Status: built on `rm415-cache-headroom` (`7137266`, 2027-01-02), waiting for the next merge
batch; the full suite on both majors runs at that merge. Filed 2027-01-02 from F47, measured the same night. Scope:
`src/just_vcf/cache.py`, its docstrings, and one paragraph of docs wherever a batch caller is likely to read it.
Size: half a day, estimated and not measured.

F47 (docs/DOGFOODING.md) is the finding: a batch of loads fills the cache until the disk stops, with no warning
on the way and an error that names parquet rather than the cache. A run over 195 PGP-HMS uploads took a 60 GB
`/cache` to 100% after 85 files — 8.31 GiB in 360 entries — and the failures read
`ComputeError: parquet: File out of specification: underlying IO error: No space left on device`, which points a
caller at their input or their mount, never at us. The disk is shared, so it also failed work belonging to other
tools on the machine.

This item is only the half of F47 that has nothing against it. The other half — a size cap with eviction, a
refusal to write when free space is low, a load that does not cache — each changes behaviour for every caller to
fix a batch's problem, or needs a default chosen; F47 says why each is a decision rather than an edit, and none
of them is in scope here.

What to build:

- A warning, aggregated by reason and never one line per entry (CLAUDE.md §5), when the cache passes a
  threshold. The threshold is a question the build answers with a measurement, not a guess: a figure in bytes
  and a figure as a share of the filesystem's free space are both defensible, and the one to take is whichever
  still fires in time on this machine's 60 GB `/cache` when one load writes what a load really writes: measured
  2027-01-02, reading hu2BA77F, a 2.13 GB gzipped VCF, left **4.1 GiB** behind in three entries — a 2,964 MiB
  `rewrite_copy`, a 1,238 MiB `frames_spill` and a `scan_stats`. A single load can write twice its input, so a
  threshold set from a few hundred megabytes fires far too late.
  Whatever it is, it is named in the environment table in `CLAUDE.md` if it is configurable, and it fires once
  per session, not per load.
- The error path: when a write fails with `ENOSPC`, say that the cache holds N entries and M bytes and that
  `clear_cache` frees them, instead of letting a parquet error stand alone. This is the part a caller actually
  needs, and it costs nothing to get right.
- The docs: `clear_cache(source=path)` after each file is the pattern for reading many genomes once.
  `scripts/exome_share.py` does it (`0337e4c`) and is the worked example. Nothing in the API, the docstrings or
  `docs/` points a batch caller at it today, which is the whole of why the run died.

A test for the warning needs a cache whose entries are large enough to cross the threshold without writing
gigabytes: build it from entries whose recorded `bytes` are set, not from real spills, and keep the control that
a cache below the threshold stays silent.

## RM365 — The imputation extra, part C: phasing a sequenced genome from a panel, each join with a confidence
**State:** unattended: gate C1 passed (the pm, 2026-12-25); the person builds it with an agent of their own · **Owner:** the person

Severity: medium · Status: not started; D10, D12; the pm's plan on the private overlay (branch `pm/surveys`,
`imputation-branch-2026-12-24/PROPOSAL.md`, sections 4 and 7), not public yet

The first part of the `[imputation]` extra, for NGP: a person's called genotypes go in, heterozygous places the panel holds
come back phased, no genotype changes, and every other place keeps a reason. Each join in a phase set carries a confidence
measured on people whose phase is known, and filtering by it cuts the set at a weak join, never joins on a guess. Steps 1
(reference panel), 1a (the adapter's core: a program run without network, its output checked, a run record) and 1b (the
phasing itself), with gate C2 (the measured error at each stated confidence, on more than one person) before anything is
public. Built by a fresh session that has read no array-imputation pipeline (the plan's section 2); the lead plans and
merges. Engines only as `docs/TRUST.md` allows them (Beagle 5.5, GLIMPSE2; public data, no network).

## RM366 — The imputation extra, parts A and B: array genotypes to probabilities, with a PHRED-like confidence
**State:** after RM365 · **Owner:** the person

Severity: medium · Status: not started; D10; the pm's plan (as RM365), sections 1, 3, 5 and 7, over the clean-room
specification it names

Every place of a chip file comes back measured, imputed with the chance of each genotype, or not visible; each imputed
place carries a PHRED-like confidence from those chances, capped by what the engine prints; a filter by it never deletes and
never turns a place into reference. The spec's steps 2 to 7 on RM365's adapter, with its go-or-stop test (the added marks at
99% and 99.9%, and 23andMe v4 as a third test chip from the learned probe set). Its cost is timed on one person at step 3
before the full test starts; weeks on this machine go back to the person with the figure. Same builder rule as RM365.

## RM414 — Reading and writing a just-dna-compiler ancestry module
**State:** after RM397 · **Owner:** lead

Severity: medium · Status: not started; 0.4.0's first item (the pm, 2026-12-30, who sizes scopes here; filed as an item of
its own 2027-01-01, when the pm said the "after the module reader" line in RM412 and RM413 had been its ranking and never a
dependency). Scope: docs/proposals/PROPOSAL_ANCESTRY_SUPERSET.md, "The module shape" and its PCA half. Size: four days,
estimated and not measured.

A module is just-dna-compiler's published form of an ancestry panel: one row per site with each group's counts in a list,
a second table saying what each list position means, and, from section 5 of their PROPOSAL_0_16, axes, loadings and
published reference people (the person allowed those, their D43 on desk #1402). Read it into our layout and write ours back
out. Their groups table's column names are the ones ours takes (`population_index`, `population`, `source_label`,
`ancestry`), so the converter only splits lists into columns; an empty `ancestry` means the group folds onto none, and the
keyword rule in `continental_of` is for a panel with no groups table at all, never for an empty cell in one that has it.
Sites are sorted by chromosome, position, `ref`, `alt` before blocks are drawn, since a module's signature ignores row order
and the file's order carries no meaning. A fitted number belongs to a panel and a method together and is stored with the
method's name; `DEFAULT_DISTANCE_CUT` is of that kind, and so are the floors on sites read, some of them chosen rather than
measured.

**The one open call is this item's to make**: their `ref` and `alt` are plain bases that differ, so insertions and deletions
spelled in bases are legal and a position may carry two rows, where our layout version 1 is narrower — one base each
(`allele_not_a_base`) and one row per position (`duplicate_site`). A module may therefore hold a panel our reader cannot
store, Privé's reference among them. Either the layout widens or the reader refuses such a panel by name; it never drops the
sites silently.

Two changes to our layout before version 1 freezes, both read against version 0 and the two real panels on 2026-12-29:
`source_group` on each group, optional, the source's own broader label verbatim, set on every group of a panel or on none
(`hgdp_1kg`'s `MID`, 157 people in 4 populations, folds onto none of our five, and a version 1 loader refuses unknown keys,
so adding the field later is a new version); and, where a panel carries reference people, each axis's loadings are of unit
length over the panel's sites and the people's numbers over the people, the loader refusing a panel where they are not.
Measured: the sum of squares is 1 within 4e-15 on all 40 axes of `1000g` and `hgdp_1kg`, loadings and people alike; the
proposed tolerance of 1e-6 is chosen, not measured. A panel without people (Privé's method) is not held to it. `correction`
multiplies the placed genome's coordinate on that axis, never a centroid or a reference person's position, as
`prive._solve` does; its further division by 2 is no part of the correction, our dosages counting two alleles and the
centroids' frequencies one.

**Nothing outside this repository holds it.** just-dna-compiler agreed to our layout version 0 unchanged on 2026-12-28, on
the one condition that 0.4.0's scope take the reader before they cut 0.16; it did, and 0.16.0 was cut on 2027-01-01 at
701589e0 on their `main` with both panel tables in (their docs/INTEGRATION_0_16.md). It is not on PyPI yet, and reading the
tables needs no package of theirs. Our own panel builders write the two tables from the same run as the local file.
Publishing a module is not part of this item, and a panel derived from gnomAD or the PGS Catalog is published by nobody
before its source's terms are read.

## RM412 — An exome told by its exon share, the spread detector only confirming
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; D26 (2026-12-30), the pm's trial in
[proposals/PROPOSAL_EXOME_AND_ARRAY_FILL.md](proposals/PROPOSAL_EXOME_AND_ARRAY_FILL.md) section 1. For 0.4.0. Size: two days.

`callset.classify` reads an exome from how its sites spread, and the trial showed that the falser of the two readings: genomes
thinned at random to 20,000 and 100,000 sites read as `wes` in 4 of 4 cases, and an exome cut to its indels or to one
chromosome is missed. Counting calls near exons separates every plain file tried, with none between 15 and 63 % of variant
sites within 500 bp of an exon. Build the share as the authority and the spread as confirmation, on D26's table: 50 % or more
with the spread agreeing is `wes` confirmed, 50 % or more otherwise is `wes` or `panel` by the genome reached and marked
unconfirmed, under 20 % never `wes`, and 20 to 50 % is null with the share in the reason. The two cuts sit in an empty gap and
are chosen, not measured: 17 exomes from few laboratories do not fix them, and the last row turns today's `wgs` answer into
null for a file like the trial's 732,000-variant one, so widen the file set before it lands. With no build known, or on a build
with no exon table, the spread answers alone and is marked unconfirmed; a floor on sites for small files is unmeasured.
The exon table must be one we may ship, for GRCh37 and GRCh38, versioned and hashed, and
the facet guard gets the new reason. **Its terms are read (2027-01-01), and the source is NCBI, not UCSC.** NCBI's policies
page says of the molecular databases that "NCBI itself places no restrictions on the use or distribution of the data contained
therein" and that it does not accept data whose submitter asked for reuse or redistribution restrictions; it names no licence,
and it says plainly that submitters "may claim patent, copyright, or other intellectual property rights", that NCBI "is not in
a position to assess the validity of such claims" and "cannot provide comment or unrestricted permission concerning the use,
copying, or distribution". Neither FTP readme (genomes, refseq/release) states any terms at all. The residual risk is therefore
stated, not resolved: no warranty of third-party rights comes with the data, and what we would ship is exon coordinates from
NCBI's own human annotation pipeline rather than submitted sequence. UCSC's `refGene` is the easier route and the worse one:
its licence page is free for commercial use but adds a citation request for the Genome Browser, points at per-assembly
provider restrictions, and makes liftOver chains non-commercial — conditions NCBI's pages do not carry. Ship with NCBI named
in the table's metadata, and record release, file and hash in docs/PROVENANCE.md.

**The table is measured (2027-01-01) and small enough to commit.** From NCBI RefSeq `GCF_000001405.40-RS_2026_11`
(GRCh38.p14, annotated 2026-11-07, `_genomic.gff.gz` sha256 `90945e3f8d13`) and `GCF_000001405.25-RS_2024_09` (GRCh37.p13,
2024-09-02, sha256 `5fcadac26be5`), `exon` features on the 25 primary contigs alone, merged: GRCh38 258,999 intervals over
98,248,120 bases, GRCh37 255,640 over 96,612,973. As parquet (contig a string, start and end `Int32`, zstd level 22) that is
1.84 MB and 1.82 MB, 2.08 and 2.05 MB under snappy, so both builds together are about 3.7 MB: under the 5 MB rule, and
committed rather than fetched. Padded by 500 bp before merging, the same tables are 163,574 and 161,524 intervals, 1.22 and
1.20 MB.

**The two builds' annotations are not the same kind of table, and GRCh38's must be cut to the curated sources.** RS_2026_11
carries 1,095,100 Gnomon (model-predicted) exon rows beside 1,029,211 BestRefSeq ones; RS_2024_09 carries no Gnomon row at
all. Taken whole, GRCh38 gives 309,712 merged intervals over 151,424,548 bases against GRCh37's 96,612,973 — a 57 % gap in
exonic bases that is annotation, not biology, and would move every share computed on one build against the other. Dropping
Gnomon brings the two within 1.7 % (98.2 against 96.6 Mb), so what ships is BestRefSeq, Curated Genomic, RefSeq, tRNAscan-SE
and cmsearch, with the exclusion named in the metadata.

**The 500 bp window covers about a tenth of the genome**: 300,559,921 bases of GRCh38's 3,088,286,401 (9.73 %) and
296,219,601 of GRCh37's 3,095,693,981 (9.57 %). D26's "under 20 % is never `wes`" therefore sits at about twice the share a
file scattered at random would reach — a narrower margin than the 15-to-63 % gap suggests, and one the widened file set has
to hold.

The merge was checked on chr22 against a per-base bitmask built straight from the GFF, which shares no code with it: 20,545
raw curated exon rows to 5,654 merged intervals, 2,075,984 bases either way, nothing left overlapping and no base added.
Dropping one raw exon does not move the total, since transcripts cover each other, so the control takes out every raw exon
under the longest merged interval instead; the bitmask then falls by exactly its 17,425 bases. What an exome's silence may mean (the proposal's section 2) waits on this: only a
confirmed `wes` could ever have coding silence read as graded reference evidence, and the two kits measured differ by a factor
of two, so no one figure serves.

## RM413 — A population-frequency fill for arrays: an expected dose, never a genotype
**State:** after RM412 · **Owner:** lead

Severity: medium · Status: not started; D25 (2026-12-30), the proposal's section 3. For 0.4.0.
Size: three days.

For a site an array did not read, an expected dose from allele frequencies weighted by the person's own ancestry proportions:
`p` the sum over groups of proportion times frequency, the row carrying `gp` = `(1-p)^2, 2p(1-p), p^2`, no GT, in a derived
facet of its own with the basis `population_prior`, linked to the array so the measured rows are untouched (charter 5, 6, 7).
Arrays only: in a variants-only file silence often means reference, so a fill there would add alleles the person does not
have, and exomes are out too. It refuses when the ancestry is unknown or fits no group unless the caller names one, never
falling back to a world average; a group with no frequency at a site leaves it unfilled and counted; and the filled facet is
refused as input by ancestry (circular), relatedness, `concordance`, `consensus` and `query`'s presence answers. The
frequencies come from the caller, a local panel or, from 0.4.0, a module, and none is shipped: our built panels hold about
250,000 sites where a score needs millions, so the denser table is the first open question. Ships only if, on held-out people
of known ancestry with genotyped sites hidden, the weighted mix's squared error beats both a world average and one named
group, mixed people counted apart; those same figures are the baseline RM366 must beat. just-prs has the simple form
(`maf_fill`, twice the score file's frequency) and would take ours as an alternative, still counting what was filled.

## RM383 — After RM382: a gVCF's gaps on write, an end-to-end CLI refusal, and somalier over masked spans
**State:** blocked: desk #1336 (item 3, somalier); items 1 and 2 on main as 5cbcd52 · **Owner:** lead

Severity: medium · Status: not started; RM382's residuals

(1) A whole-genome gVCF's position outside every block reads `none` on first load, but after a write without blocks it
reloads as `absence` / `weak_reference` with no no-call block involved, so RM382's guard does not cover it (measured on
the synthetic genome, SCHEMA names it): extend the guard, or write the gaps, by the same reasoning RM382 used. (2) No test
runs `just-vcf convert` on a whole genome to see exit 16 (`NO_CALL_SPANS`) and `--drop-no-calls`: add one at a cost that
holds up (a smaller whole genome, if the classifier allows one). (3) `somalier_relate` adds `--unknown` for
`weak_reference` facets, and its writes pass `drop_no_calls=True`, so panel sites inside hard-masked spans may read
hom-ref to somalier (read from the code, not run): run it on a masked facet and fix what it shows.
Item 3 is built on branch `rm383-gaps-cli-somalier` (head 5829a7a) as desk #1336's option 1, the input desk #178's default
turned down: it merges only if #1336 is answered 1; if #1336 ends on its default (option 2, drop `--unknown` from extract and
keep somalier independent), item 3 is rebuilt that way and the branch is left unmerged.

## RM384 — PLINK leftovers judged not worth building yet (after RM380)
**State:** waits until 2027-01-27 (reread then: build any leftover a real file has met since, cancel the rest) · **Owner:** lead

Severity: low · Status: not started; RM380's not-built items, each with the reason it gave (9ba490c)

Build each only when a real file or consumer shows the case: RM369's (3) ploidy of an unknown-SEX facet in `evidence` and
`writing` (touches the evidence-vector and writer contracts; `karyotype` already withholds), (4) a non-human set's PARs
under `##chrSet` (no source of them exists), (7) a three-ALT record in the test writer (needs a new patch-track encoding;
no defect seen); RM376's (1) PLINK 1.9 VCF contig lengths as lower bounds (changes `resolve_ref`'s contig check; no real
PLINK 1.9 VCF to test against) and (4) a facet field for how PLINK codes were read (a schema bump, a store migration and a
facet-guard entry for two edge cases). Until one shows up, this item is the record that they are known and why they wait.

## RM410 — The held-out folds rest on KING's within-family form, where the library computes the other one
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; RM397's outside review found it (2026-12-30). Size: half a day, plus about
an hour of runs.

`scripts/ancestry_lite_held_out.py`'s `king_kinship` computes `(N_AaAa - 2 N_AAaa) / (N_Aa^i + N_Aa^j)`, Manichaikul
et al. 2010's within-family estimator, as just-dna-lite did; the library's own `relatedness.king_robust` computes the
between-family form, `1/2 - (H_a + H_b) / (4 H_min) + (H_ab - 2 O) / (2 H_min)`, which is what the 0.0884 cut belongs
to. The two part company where the two people are of unlike ancestry: for a person heterozygous at ten of ten shared
sites against one heterozygous at two, the script gives 0.167 and the library's form refuses the pair. The script's
is never the smaller, so it can only propose more pairs than the library would, which is the safe direction for a
fold — a pair wrongly joined costs balance, a pair wrongly split lets a relative train on the person being scored —
but it means the run's 42 pairs are not the library's answer, and the 42-against-35 difference with lite is left
with one explanation nobody has excluded.

Recompute the pairs with `relatedness.king_robust` over the same 51,802 sites, say how many of the 42 survive and
whether any new pair appears, and rerun the folds and the five vote folds if the components change. Report the
fine-vote table under both, or say that it did not move. If the library's form finds pairs the within-family one
missed, that is a finding about the fold rule, not only about this script.

## RM411 — The European held-out figures use a prior chosen on people they score
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; RM397's outside review found it (2026-12-30). Size: half a day, plus about
an hour of runs.

`stage_europe` scores the five folds at a hardcoded `EUROPE_PRIOR = 100.0`. RM396 picked 100 from a grid of eleven by
the loss it gave on its held-out people, and those people are among the 667 this run scores, so the prior is not held
out of the reading the way the temperature is. The run also takes the constant rather than reading the prior the
panel states, so a panel fitted to a different number would still be scored at 100.

Fit the prior inside each fold's training people, as the temperature already is, and report top-1, the loss and the
calibration error beside today's 0.897, 0.365 and 0.020. docs/ANCESTRY_PANELS.md records that top-1 did not move with
the prior on either panel (RM396), so the expected movement is in the loss and the calibration; measure it rather
than assume it. Read the panel's own `fitted` prior where it states one, instead of the constant, whatever the fit
shows.

## RM409 — The counted vote's smoothing is this script's, and its calibration was read as the library's
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; RM397's review found it (2026-12-30). Size: half a day.

`scripts/ancestry_lite_held_out.py` scores the counted vote (`knn_vote`, `infer_ancestry`'s rule) by giving every
group `vote.VOTE_SMOOTHING`, 0.01, before taking logs. The two are not the same quantity: `weighted_votes` adds 0.01
to raw weights of `1 / (1 + d²)`, while `knn_vote` returns each group's fraction of k, which sums to 1. Over the 72
populations of that run the smoothing is then 0.72 against 1.00 of signal, and a unanimous vote reads 0.587. So the
counted vote's mean log loss (0.561 against just-dna-lite's 0.52) and calibration error (0.039 against 0.028) are
this script's constant as much as the library's reading, and the held-out section said so only after calling the
counted vote the worse calibrated. Its top-1, top-3 and broad-group figures do not move with a smoothing and stand.

Score it again with a smoothing on `knn_vote`'s own scale (0.01 of one vote is `0.01 / k`, or a count-scaled
constant), report the loss and the calibration error at both, and say in docs/ANCESTRY_PANELS.md which part of the
0.039 was the constant. If the counted vote is still the worse calibrated on its own scale, that is a finding about
the library worth its own line; if it is not, the sentence goes. Nothing in `src/` changes either way: this is a
measurement the script got wrong, not a defect in `knn_vote`.

## RM408 — One "fits none" distance for the whole world lets Europeans pass who fit no group
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; RM397's finding (2026-12-30). Size: half a day.

`vote_ancestry` compares a genome's distance to the nearest population with one cut a panel states, the 95th percentile over
held-out people of every region (7.01 on `hgdp_1kgp_pca`). The regions do not spread alike: of the held-out people, Europeans
lie at a median of 4.56 and at most 6.14 (66 people), Americans at 5.44 with 5 of 40 past the cut. So the two public genomes,
a Ukrainian at 6.49 and a Romanian at 5.60 whose populations the panel lacks, read as fitting, where just-dna-lite's panel flags
both. Measure a cut for each broad group, on the fitting half and reported on the other: how many people whose population is held
it wrongly flags, and how many it catches when a population is left out of the panel, beside the one cut. The groups are small (33 Europeans
a half, 15 Middle Easterners in all), so a cut for a group may be too rough to state; the five-fold distances of RM397's held-out run, on
3,330 people, may serve better. If the cut for each group catches more at the same false-flag rate, a panel states it in `fitted` and the vote
reads the leading population's group's; else keep one cut and say in the result's text what it misses.

## RM397 — just-dna-lite gives the same ancestry answers through ours
**State:** blocked: desk #1615 · **Owner:** lead

Severity: medium · Status: built and merged on `merge-0.3.0-rm397` (`9797c8a`, 19 commits over `main`), together with
RM409, RM410 and RM411; the landing itself is held on the person's word, asked on desk #1615. What is left at that
word, and nothing before it: merge `24a7ff0` in, merge the newer trunk, run the full suite on both polars majors
(`uv sync --all-extras` first, a `--basetemp` each), push `main`, post the counts on #1615. D21's done-when
(2026-12-27). Size: half a day, of which the build is done; two hours of machine work remain.

Every estimator of RM394 to RM396 is checked against lite's published results on the two public genomes; where ours
answers otherwise (D24: the distance-weighted vote names the group, a distance cut says "fits none", the frequency
likelihood tells close groups apart, Europeans first), ours stands and each difference is in docs/ANCESTRY_PANELS.md with
its reason, listed for lite; no fallback to a broader group (D23); lite's held-out accuracy tables reproduced where the reference people are public; both polars
majors pass and `import just_vcf` still works without numpy. Then tell lite's pm which of our names replace each of its
estimators; its retirement is theirs to schedule, after 0.3.0 is on PyPI.

## RM399 — Rows whose FILTER is not PASS in an ancestry reading: measure, then decide
**State:** blocked: desk #1505 (measured on four public files, branch rm399-filter-rows; default: the reading stays as it is) · **Owner:** lead

Severity: low · Status: not started; RM392's residual (2026-12-28). Size: half a day.

Ours reads a non-PASS row as written (a DeepVariant `RefCall` 0/0 counts 0, a `LowQual` 0/1 counts 1); just-dna-lite drops
them. Dropping loses a caller's reference calls; keeping takes weak hets at face value. Measure on the two public genomes
(Zenodo 18370498, 19487816) and on HG002 at the panels' sites: how many sites are non-PASS, by FILTER value, and how far the
PCA placement, the vote and Privé's proportions move under each of keep, drop, and read `RefCall` as reference while leaving
other non-PASS rows unknown. If no estimate moves past its own error, keep ours and write the numbers in
docs/ANCESTRY_PANELS.md; if one does, put the measured choice to the person on the desk, keep-as-now its default.

## RM316 — VRS 2.1 takes the smallest repeat unit; our insertion ids are VRS 2.0's
**State:** waits until 2027-01-15: the vrs-python release cut from its `v3` branch, which https://github.com/ga4gh/vrs-python/pull/690 (open 2026-12-16) targets, not `main` (the pm, 2026-12-23), so a 2.4.0 may come without VRS 2.1; looked at again then · **Owner:** lead

Severity: medium · Status: not started; filed by the correspondence seat, found by the tracker gate on G1 (`docs/GTARS_PENDING_FIXES.md`)

VRS 2.1 (2026-09-01) changed one step of allele normalization: for a reference-derived insertion, `repeatSubunitLength` is
the smallest factor of the inserted length that works, where VRS 2.0 took the greatest (ga4gh/vrs#700). The unit is
hashed, so the id changes wherever a smaller unit is valid, `AA` into a run of As for one. Deletions, reference alleles and
substitutions keep their ids. `_justify` asks gtars for 2.0's unit, the largest (`src/just_vcf/vrs.py`, `_VRS_VERSION`, since RM319), as
vrs-python 2.3.3, our oracle, does. On 20 kb of gnomAD v4.1.1's chromosome 21
(VRS 2.0.1), 23 of 111 reference-derived insertions, of 9,380 alleles, would change.

Today our ids equal gnomAD v4.1.1's and the released oracle's, so nothing is wrong against either. When vrs-python ships
2.1, the lock's bump makes the oracle tests fail on those insertions, and ids stored before and after a switch do not join.
To decide then: follow 2.1 (the ids stop matching gnomAD v4.1.1's for those insertions) or stay on 2.0
(they stop matching a current vrs-python's). #690 adds `as_version=PrevVrsVersion.V2_0`, so the oracle could check either. gtars 0.12.1
already computes both (`vrs_version`), 2.0 by default (RM319).
Done with RM319: SCHEMA and `just_vcf.vrs` name the Allele ids' version, 2.0, instead of "2.x".

## RM315 — just-vcf on a CPU without AVX2
**State:** waits until 2027-01-12: polars-bio to answer our comment of 2026-12-27 on https://github.com/biodatageeks/polars-bio/issues/533 (P27); looked at 2026-12-29, open; looked at again then · **Owner:** lead

Severity: high for that hardware, none elsewhere · Status: not started, no workaround built

polars-bio's PyPI x86_64 wheels are built with `-Ctarget-cpu=skylake` (`publish_to_pypi.yml`, tags 0.37.0 and 0.38.0), so
`import polars_bio` ends the process with an illegal instruction on an older CPU, and `import just_vcf` with it
(`loaders/vcf.py`, `coverage.py`). Reported as S8 by just-dna-lite, from a Xeon E5-1620 v2.

The person, 2026-12-15, first suggested a workaround here with the request based on it, then: "Ok then, submit upstream,
wait for them to accept/reject, do not build WA". If they accept, the floor moves to the release that carries the wheel.
If they reject, whether to build a workaround is the person's decision again. What was learned for it: the process dies,
so a guard must run before the import; every VCF read passes `loaders/vcf.py` `scan`, so a lazy import alone leaves VCF
loading dead there; just-prs and reflex-mui-datagrid import `polars_bio` by name too.

## RM274 — Relatedness and families
**State:** waits until 2027-01-04: a pedigree measured on real relatives, once docs/LIVE_SAMPLES.md names some, looked at again then; somalier's input stays as it is (desk #178 ended on its default, F35) · **Owner:** lead

Severity: medium · Status: in progress (shipped 2026-10-23: KING-robust relatedness, `same_person` as RM273's default check, the somalier wrapper and GA4GH Pedigree reading, merge 6dd3591; a pedigree checked against measured bands (`expected_kinship`, `check_pedigree`, `people(..., pedigree=...)`) and the Genos exome's offset settled as site selection (`variant_sites_only`), merge f43768e. Left: somalier is never run here: desk #88 ended on its default (2026-11-22), so its binary gets no docs/TRUST.md row and the wrapper ships untested on real files; the first-degree split by IBS0 (`parent_child`, `full_siblings`, KING's 0.005/0.008, `first_degree` when not told) shipped 2026-10-26, merge 323bf7f; a pedigree measured on real relatives waits for data, since docs/LIVE_SAMPLES.md names no related people, and with it the split's behaviour on real facets, whose error can read a parent and child as siblings)

The person chose both (E6): somalier (MIT) as an optional subprocess, skipped cleanly when absent, and just-vcf's own relatedness on the frames (IBS/KING-style over a validated site panel, so arrays work too). Pedigrees as supplied GA4GH Pedigree data. Feeds RM273's check.

## RM281 — Chip manifests
**State:** waits until 2027-03-07: v4's internal-id I/D rows need a probe source of their own; looked for on the web 2026-12-07, none public (23andMe's archived 2014 API site list has ids and positions only, no sequences; SNPedia says 23andMe never published what the codes mean; the snps package and GenomePrep's Zenodo tables hold none; learning them from paired PGP people, tried on all 20 on 2026-12-24, yields about 20 of 15,142 sites, too few for a table: docs/RESEARCH.md, 8dadf2b) · **Owner:** lead

Severity: medium · Status: in progress (shipped 2026-10-23: I/D codes resolved against Illumina's indel probes, a mixed-strand array's withheld rows read by their probe's allele pair, absence with a cause from manifest or learned probe sets, merge 5b6ec3b; I/D codes only on chips whose calibration passed (`probes.ID_CALIBRATION`) and a written no-call as `no_call`, merge 9641c70; the v3/v4 hom-alt question answered against the same people's CGI `var` (13 v4 and 23 v3 people, 2026-11-07: the orientation is per probe, 41 v4 and 45 v3 probes flipped) and 23andMe v3/v4 codes read per probe by a table learned from whole genomes (`probes.id_orientation`, `scripts/id_orientation.py`), built 2026-11-07, its table shipped empty until the lead learns it on PGP-HMS at merge. Left: 23andMe v4's internal-id I/D rows, about 15,000 of each export's, which match no Illumina probe by rsid and stay unread; F17 waits for a source of the Sirius chip's site alleles (docs/LAYERS.md, layer 1: no public manifest); the Final Report with only Forward/Design alleles waits for its manifest, HumanOmni2.5-8v1_A, not on disk; exact-manifest absence on real data waits for an export whose chip's own manifest is on disk)

The person chose both sources (E9): public vendor manifests (Illumina GSA/OmniExpress are on disk) and probe sets learned from PGP people with an array and a WGS. Resolves I/D codes, strand per probe, and which sites a chip has (absence with a cause). Closes F17.

**Shipped 2026-10-23** (`just_vcf.probes`; rules in docs/SCHEMA.md Decision 2 and Decision 4). The
manifests are read at run time from `JUST_VCF_MANIFESTS_DIR`, each once into a probe table in the cache.

- **I/D codes** (`resolve_ref`): matched with a manifest indel probe by rsid; the site located in the
  reference by the probe's flanks (GSA-24v3-0 A1: 9,618 of its 10,118 indel probes found at exactly one
  place against GRCh37, on the strand `SourceStrand` gives for all but 4); spelled with REF at the
  export's own position, read from the reference. Measured on PGP-HMS GRCh37 exports (counts only):

  | Chip | Exports | I/D rows each | Resolved | Resolved homozygous rows read hom-ref |
  |---|---|---|---|---|
  | `23andme_v5` | 2 | 4,815–5,166 | 46.6–48.6% | 98.7% |
  | `ancestrydna_v2` | 1 | 7,631 | 43.0% | 98.4% |
  | `23andme_v3` | 2 | 1,032–1,038 | 17.1–17.6% | 76% |
  | `23andme_v4` | 2 | 4,840–4,866 | 3.6–3.7% | 76% |
  | `23andme_v1_v2` (build 37 re-export) | 1 | 121 | 6.6% | 6 of 6 |
  | `ancestrydna_v1` | 2 | 0 | | |
  | `living_dna_sirius` | 1 | 0 codes (83 concatenated indels, F17) | | |

  Most unresolved rows carry no rsid a GSA indel probe names (in two other v4 exports, 94% of about
  15,200 I/D rows each carry internal `i…` ids); about 2% have flanks not found, under 1% a site no shift brings to the export's position.
  Build-36 exports get none: the manifests map to GRCh37. **Open:** on 23andMe v3 and v4 the same sites
  read hom-alt in every export (43 of 179 v3 sites and 40 of 156 v4 sites in all of four exports each,
  against 21 of 2,313 on v5), with hardly a het. REF agrees with Ensembl's GRCh38 REF on long or short
  for all 154 biallelic v3 sites checked, so the reference read is right; whether those sites are ones
  where the reference carries the rare allele or where 23andMe's I/D mean the other way round needs the
  same person's WGS (left, below). **Checked on one v3 person** (2026-10-23, hu0E7AAF, the export's
  codes resolved with the gate lifted in memory, against the same person's CGI `var` on GRCh37): of
  171 resolved homozygous sites, the 44 the export reads hom-alt and the 127 it reads hom-ref all lie
  inside a CGI reference block with no variant within 2 bases. The join does find CGI indels: the
  export's only 2 resolved het sites both meet a het indel in the `var` (58,864 indel calls on the
  contigs read); a small control, but not an empty one. So on those probes 23andMe's I/D is the
  other way round from Illumina's, not a rare reference allele; v3 stays withheld (now with that
  evidence in `ID_CALIBRATION`), and a per-probe flip waits for more people. v4 is not checked yet:
  loading one CGI `var` from Krypton took about 25 minutes.
- **Strand per probe** (`resolve_ref`, mixed facets only): a withheld row is read by its probe's two
  alleles on the plus strand (`SNP` as written for `RefStrand` `+`, complemented for `-`; the GRCh37 base
  at `MapInfo` is in that pair for all but 2 of 20,000 sampled SNV probes of each manifest). Where the
  pair holds the row's reference base and is not `A/T` or `C/G`, the row reads forward or minus by its
  alleles alone. This is not the repair F13 rejected: F13 showed that no strand column predicts which
  probes FTDNA flipped; the pair decides each row whatever the vendor flipped by.
- **Absence with a cause** (`chip_absence`, `probe_set`, `learn_probe_sets`): `in_export`, `no_call`
  or `not_on_chip` per asked site (a written `--` is `no_call`, not `in_export`: the lead's call,
  2026-10-23; rejected: a fourth member for a written no-call, since both say the chip looked and saw
  nothing, and the row is there for a caller who needs to know it was written), from the chip's own manifest (`illumina:<manifest>`, configured) or a
  set learned from its exports. Learned from every loadable 23andMe and AncestryDNA export under PGP-HMS
  (sites carried by at least half of a chip's exports; every file counts, so a participant's copies of
  one upload count more than once):

  | Chip, assembly | Exports | Sites on the chip | Positions any export carries |
  |---|---|---|---|
  | `23andme_v1_v2`, GRCh36 | 81 | 576,342 | 1,175,160 |
  | `23andme_v1_v2`, GRCh37 | 10 | 574,476 | 594,753 |
  | `23andme_v3`, GRCh36 | 164 | 966,581 | 1,003,300 |
  | `23andme_v3`, GRCh37 | 107 | 960,586 | 1,001,149 |
  | `23andme_v4`, GRCh37 | 77 | 610,326 | 614,508 |
  | `23andme_v5`, GRCh37 | 28 | 635,966 | 654,063 |
  | `ancestrydna_v1`, GRCh37 | 25 | 701,478 | 944,173 |
  | `ancestrydna_v2`, GRCh37 | 16 | 797,008 | 828,658 |

  AncestryDNA's `V2.0` covers two contents (its exports have 664,429 rows; 797,008 sites are in half
  of them or more), and `V1.0` likewise (425,316 sites in every export): the stated version does not
  pin the probe set. A learned set is the cache's, never shipped: at 0.6–1.0 million positions per
  chip it is several MB, past the few hundred KB a packaged constant may take.

Decisions, each with what was rejected:

- The manifests' indel probes serve every array on their build, matched by rsid. Rejected: only the
  chip's own manifest, which resolves nothing on PGP-HMS (no export's chip has its manifest on disk).
  Risk kept: a vendor's probe for a multi-allelic rsid may test another allele than Illumina's; the
  hom-ref share above is the check, and v3/v4's is answered per probe (next bullet but one).
- I/D codes resolve only on a chip whose calibration passed (`probes.ID_CALIBRATION`, the lead's
  call 2026-10-23): `23andme_v5` and `ancestrydna_v2`; the rest withheld, counted
  `id_orientation_unverified`. Rejected: resolving every chip (v3 and v4 would ship a quarter of their
  homozygous rows possibly backwards), and flipping v3/v4's codes (nothing yet said which way is
  wrong; since 2026-11-07 v3 and v4 read per probe, below). An `illumina:` Final Report is withheld too, though its own manifest defines its `I`: no
  Final Report with I/D rows has been measured, and the catalog matches rsids across every configured
  manifest, not only the chip's own.
- 23andMe v3 and v4 read their I/D codes per probe (the lead's design, built 2026-11-07): an rsid in
  the chip's orientation table (`probes.id_orientation`, the package's `id_orientation.json`) resolves,
  `same` as written, `flipped` with `I` and `D` swapped first; any other row stays unread, counted
  `id_orientation_unverified`. The table is learned by `scripts/id_orientation.py` from people with an
  export and a CGI `var`: `same` where at least 3 people (`MIN_ORIENTATION_PEOPLE`) read the probe
  hom-ref over a CGI reference block with no ALT-carrying call within 10 bp, and none hom-alt over one;
  `flipped` the mirror; anything else unlisted. Its orientations are folded into `resolve_inputs`;
  `RESOLVE_VERSION` 14. The table is learned 2026-11-07 on 36 PGP-HMS pairs (23 v3 and 13 v4 people, listed in docs/PROVENANCE.md): v3 128 probes `same` and 45 `flipped`, v4 142 and 40. Over those exports 3,912 of v3's 23,057 I/D rows resolve (1,005 swapped) and 2,194 of v4's 144,375 (503 swapped); the rest are unlisted, on v4 mostly internal ids no probe carries. Measured by the lead
  (2026-11-07, gate lifted in a scratch process): v4, 13 people, 1,268 homozygous rows hom-ref over a
  reference block, 433 hom-alt over one on 41 probes hom-alt in every export carrying them, 1 probe both
  ways, 11 hom-alt over a CGI variant (real indels, ABO's rs8176719 among them); v3, 23 people, 131
  probes `same`, 45 `flipped`, none contradicting; 39 probes flipped on both chips, none flipped on one
  and `same` on the other. Rejected: counting a hom-alt row over a CGI variant as `same` evidence (the
  10 bp window is coarse, and a nearby variant need not be the probe's allele); pooling evidence across
  chips, although they agree on all 39 shared probes (one chip's probe design is not the other's); and a
  chip-wide flip (most probes read right). A row whose rsids the table lists both ways is withheld
  under its own reason (`orientation_ambiguous`), not resolved by either (the builder's call).
- A site is located by its flanks, not by `MapInfo`, which is not the anchor (the gap is one base
  before it for 5,594 GSA probes, at or after it for the rest). REF comes from the reference; the
  manifest gives the inserted bases and the locator only.
- REF starts at the export's own position, the site shifted along a repeat to get there, padded on the
  right where nothing lies between. Rejected: moving `pos` (it is what the source wrote) and the empty
  allele (VCF has none, and an empty REF reads as an insertion after `pos`).
- `gt_alleles` of a resolved row becomes the two sequences, `source_gt` keeping the codes. Rejected:
  leaving `I`/`D` there, which would break `gt` indexing `[ref] + alts`.
- Strand by pair only in mixed facets. Rejected: reading forward facets by it too, which would rewrite
  rows of every export whose rsids a manifest shares, on evidence the strand check found sound.
- A learned site needs half of the chip's exports. Rejected: the union, which took 578,794 positions
  from one of 81 `23andme_v1_v2` build-36 exports into the set.
- A platform family (`illumina_gsa`, `illumina_omniexpress`) has no probe set. Rejected: the family's
  manifest, which would put another version's probes on the chip.

Left: the I/D codes no manifest names (23andMe v4's internal `i` ids, about 15,000 of each v4
export's I/D rows), which match no Illumina probe by rsid and stay unread; v4's check against WGS is
done (above, per probe); F17 (DOGFOODING: no public Sirius manifest, one export); the Final Report with only
Forward/Design alleles (its manifest, HumanOmni2.5-8v1_A, is not on disk); exact-manifest absence on
real data (no PGP-HMS export's chip has its own manifest on disk).

## RM282 — Structural-variant facets
**State:** waits until 2027-01-04: a DELLY, Sniffles or second breakend file of one person, to check the SV comparison against real callers, looked for again then (`calls.svlen` merged 2026-12-05, merge deb9264; desk #208 ended on its default, copy-number alleles stay strict) · **Owner:** lead

Severity: low · Status: in progress (decided by the person in the Part 2 interview, 2026-10-23; loading and the `write_vcf` round trip shipped 2026-10-23, merge 04c5db3, schema 0.0.14; `concordance` compares symbolic SV alleles by type and extent under truvari's matching, 2026-10-26, merged; breakends in `concordance` by truvari's `bnd_match`, one row per adjacency, 2026-10-26, merge 43dd717; a symbolic `<DEL>`/`<DUP>`/`<INV>` meeting the breakends another caller writes for it, truvari's default `decompose`, the lead's judgement, 2026-11-05. Left: whether a copy-number allele (`<CN0>`, `<CN3>`) should meet a `<DEL>` or `<DUP>` as a loss or a gain, the person's call (below); a check against a DELLY or Sniffles file waits for one (none on disk, synthetic tests only); VRS 2 `CopyNumberCount`/`CopyNumberChange` and `Adjacency` are not minted: desk #89 ended on its default (2026-11-22), so a structural variant keeps no VRS id, withheld as `sv_no_vrs_model`)

The person chose load with ids withheld (E11): SV calls load as rows with type and `end_pos`, VRS ids withheld with a reason (VRS 2.x has no SV model; charter: never a non-conforming GA4GH value).

**Built:** the SV columns `sv_type`, `cipos`, `ciend`, `copy_number`, `alt_copy_numbers`, `<CNn>`
extents, copy-number segments kept out of `blocks` (F18), `sv_no_vrs_model`, and the `write_vcf`
round trip (docs/SCHEMA.md, "Structural variants"). All five PGP-HMS SV and CNV files load.

**Built 2026-10-26:** `concordance` pairs symbolic SV alleles by type and extent (`SvMatching`,
truvari bench's `refdist` 500, `pctsize` 0.7, `pctovl` 0.0, `--pick single`; docs/SCHEMA.md,
"Concordance between two facets", lists where it differs from truvari and why), with genotypes
compared as for sequence alleles and a one-sided SV `unknown` wherever the silent facet cannot speak
for SVs. Checked on hu416394, the one PGP-HMS person with SV facets (a Manta `.sv.` file, a Canvas
`.cnv.` file and a bcftools gVCF from one Sequencing.com run; aggregates only): Manta against Canvas
meets nothing at the defaults, since every Canvas allele is a `<CNn>` and every Manta one a `<DEL>`,
`<DUP>` or `<INS>` (1,782 SV alleles, 1,657 Manta and 125 Canvas; 1,530 `unknown`, 172 Manta and
80 Canvas alleles `other_alleles`, near one of the other's); with `typeignore` 35 pairs meet,
among them 10 `<INS>` against copy-number alleles that have no size to compare, so that switch is
not a fix. Against the gVCF (chr22) every SV is `only_a` with absence `unknown`, never a
disagreement. The only other public
SV facet (docs/LIVE_SAMPLES.md) is hu6ABACE's one DRAGEN `.cnv.` file, so no two SV callers of one
person were available to compare.

**Built 2026-10-26, breakends:** `concordance` meets breakends as truvari 5.5's `bnd_match` does
(`SvMatching.bnddist` 100; both positions, the mate's contig and the bracket form; docs/SCHEMA.md,
"Breakends", lists where it differs and why). The unit is the adjacency, so a pair of mates is one
row; mates are found by the ends they state, Manta's within each other's CIPOS (F28), since the frame
carries no MATEID. Single breakends and ALTs that do not parse are counted apart. Checked on the two
PGP-HMS Manta files (aggregates): hu416394's 3,350 breakend records are 1,675 adjacencies and
hu1C1368's 1,228 are 614 (DRAGEN's SV caller, Manta's GenerateSVCandidates 1.5.1, a file this entry
had missed), every one meeting itself; hu1C1368's against itself with half its records dropped meets
exactly the 467 adjacencies that kept one. No person has two
breakend facets, so no two callers were compared. The dogfood ran into F29, resolved the same day (`concordance` against
hu416394's Manta file with one-sided sequence alleles exhausts memory), which is not RM282's.

**Built 2026-11-05, decompose:** the lead judged that a symbolic `<DEL>`, `<DUP>` or `<INV>` and the
breakends another caller writes for the same junction describe one adjacency, as truvari's default
`decompose` reads them; refusing the match counted one event as an `only_a` and an `only_b` row.
`concordance` now turns the symbolic allele into the breakend records truvari's
`VariantRecord.decompose` writes and meets them with the other facet's by `bnd_match` (key
`decomposed`, `sv_kind` the symbolic type; docs/SCHEMA.md, "Symbolic alleles against breakends"). A
lone breakend near an implied one reads `other_alleles`, and so does a lone symbolic allele whose
implied breakend lies near the other facet's breakend. The junctions are pinned by tests to the VCF
4.3 inversion example and VCF 4.5's split deletion; the tandem duplication's follows 4.5's prose (no
spec writes one as breakends). The builder's calls, for the person's veto: like meets like first and
decomposition takes only what is left (truvari picks in one matrix, where a symbolic pair's score
caps at 66.7 against a breakend pair's 100); a record whose SVTYPE names another type (DRAGEN's CNV
`<DEL>`) and a duplication subtype other than TANDEM are not decomposed; an `<INV>` is taken once,
with one of its two adjacencies, the other left `other_alleles`; each implied record carries the
symbolic record's CIPOS and CIEND as truvari's copies do; the mirror of the lone-breakend rule, a
lone symbolic allele near the other's breakends, was added beside the one asked for. Synthetic tests
only: no person here has a symbolic SV facet beside another caller's breakends.

**Left:** no DELLY, Sniffles or second breakend file exists to check against (synthetic tests only);
*built 2026-11-07:* VCF 4.5's SVCLAIM is kept per ALT (`calls.sv_claim`, schema 0.0.24, written back
only under VCF 4.5), and the decompose no longer turns an allele claiming abundance only (`D`) into
breakends, counting it in the not-decomposed warning under a reason of its own, beside a separate one
for an allele without END (docs/SCHEMA.md, "Symbolic alleles against breakends"); whether a
copy-number allele should meet a deletion or duplication as a loss or a gain (it
needs the expected copy number at the locus, which differs on X and Y, and is the person's call:
built is the strict reading, type from the ALT's name, reversible by adding a mapping in
`concordance._sv_side`); whether the frame should keep SVLEN, without which an `<INS>` pair meets by
type and distance only (*built 2026-12-05*, below); and the question whether VRS 2's
`CopyNumberCount`/`CopyNumberChange` and `Adjacency` should be minted for CNVs and breakends (desk #89
ended on its default, 2026-11-22: not minted, the reason `sv_no_vrs_model` stands).

*2026-12-05:* desk #208 ended on its default: a copy-number allele meets only a copy-number allele of the
same count, as built. The SVLEN question is the lead's, not the person's: an `svlen` column is an
additive, nullable field filling a gap the loaders exposed, which the schema's v0.0.1 sign-off
(2026-09-30) leaves to the build. Next: `calls.svlen`, each ALT's own length as the source stated it
(an `<INS>`'s inserted length included), `concordance` sizing an `<INS>` pair by it under truvari's
`pctsize`, `write_vcf` writing it where the frame holds it. After that RM282 waits only for a DELLY,
Sniffles or second breakend file to check against.

*Built 2026-12-05 (branch `rm282-svlen`, merge deb9264):* schema 0.0.25's `calls.svlen`, each ALT's
`abs(SVLEN)` as stated on the alleles VCF 4.5 defines it for, never filled from END (docs/SCHEMA.md,
"Structural variants"). `write_vcf` writes it, falling back to END restated where it is null;
`write_vcf_zarr` writes `variant_SVLEN`; `concordance` sizes each side by it first, else by its
extent, as truvari's `var_size` does; `liftover` carries an `<INS>`'s length and a length-type
allele's only where the extent kept its length (withheld, counted, where it changed); `normalize`,
`rejoin_split` and `migrate_store` follow. Found on the way: neither PGP-HMS Manta file states SVLEN
on any `<INS>` (hu416394's 251, hu1C1368's 1,049; Manta leaves an imprecise insertion's length
unstated), so on both public Manta facets insertions still meet unsized; the gap closes only for
callers that state it (Sniffles, DELLY, VCF 4.5 writers). Not built: truvari's insertion inflation for `pctovl`
(docs/SCHEMA.md, "Concordance between two facets").

## RM286 — T2T-CHM13
**State:** waits until 2027-03-06: a public T2T-CHM13 callset with FORMAT DP that calls chrY in two-X genomes too (1000 Genomes, SGDP and HPRC_PLUS all skip it for reported women); desk #597 closed unanswered 2026-12-13, its default stands: no X-only T2T estimate, T2T stays `uncalibrated_build`. Measured on 1000 Genomes 2026-12-06, merged · **Owner:** lead

Severity: low · Status: in progress (shipped 2026-10-23, merge 795874f, with the UCSC scaffold aliases it met as F19, merge cec1831. Measured 2026-12-06 on 201 samples of the 1000 Genomes T2T callset (merged 2026-12-06): the X depth separates the reported sexes, the Y line has no two-X side to calibrate against, so `ESTIMATE_BUILDS` does not take T2T-CHM13. Left: a T2T callset whose two-X genomes have chrY rows with DP; an X-only T2T estimate, desk #597; making store-chm13 the default test store or adding CHM13 to `store` is the lead's own call, no desk; made 2026-11-06: neither, store-chm13 stays its own opt-in store, since the default suite reads no store and `store` serves the GRCh37 and GRCh38 files nearly every input is)

The person chose after GRCh37/38 (E10): CHM13 in the reference store, the assembly table, liftover chains and the sex-chromosome regions.

**Built 2026-10-23.** Most of the assembly side was already there: `ASSEMBLY_LENGTHS` and
`CHR1_LENGTHS` carried T2T-CHM13 v2.0's lengths, so a `chr1`… header was labelled and a store could
name a CHM13 collection. Added:

- T2T-CHM13v2.0's GenBank (`CP068277.2`…) and RefSeq (`NC_060925.1`…) accessions map to canonical
  `chrom` (`schema.CHM13_ACCESSIONS`, from the NCBI assembly report carried in `assets/`), so an
  accession-named header is labelled too. VCF build hints state T2T-CHM13 from `chm13`, `t2t`, `hs1`
  and the assembly accession. The `T2T-CHM13` label cannot vouch for MT: `chm13v2.0.fa` carries the
  CHM13 mitochondrion, the analysis set's `_maskedY_rCRS` variant rCRS, both 16,569 bases.
- `PAR_BOUNDS` and `X_DEGENERATE_Y` for T2T-CHM13 (docs/PROVENANCE.md). A T2T facet's sex chromosomes
  are grouped and measured; the estimate answers `uncalibrated_build`.
- A store with all three assemblies, built as a new directory from the public FASTAs:
  `/cache/just-dna-cache/rm381/reference` (T2T-CHM13 `YsDEAoUZA7_uLIT_YwqS3SUWV03NtbOY`, GRCh38
  `oLfPx0NOBKKXMIngGeQ4YewtU4Ge_wKz`, GRCh37 `fOP7cqLAXIU31eAMrGsK0WN_Htp__AcH`; the last two equal
  `store`'s). UCSC's `hg38ToHs1` and `hs1ToHg38` chains are in `/cache/just-dna-cache/rm381/liftover/`.
  `tests/test_chm13.py` runs against them with `JUST_VCF_TEST_REFERENCE_DIR=…/store-chm13` and
  `JUST_VCF_TEST_CHAIN_DIR=/cache/just-dna-cache/rm381/liftover` (about 2.5 minutes), and skips otherwise.

Decisions, each with what was rejected:

- The CHM13 X-degenerate Y is the T2T consortium's `X-DEG` class less GIAB's XTR and PAR. Rejected:
  GIAB's nonPAR minus XTR as for GRCh37/38. GIAB's CHM13 set has no ampliconic file, and on a gapless Y
  that difference keeps the ampliconic, heterochromatic, centromeric and satellite classes.
- T2T-CHM13 is measured but not estimated (`uncalibrated_build`). Rejected: the GRCh37/38 bands
  applied unmeasured; its Y region set differs and no T2T genome was among the calibration files.
- Accessions are matched with their versions, verbatim. Rejected: version-insensitive matching, which
  would let a later accession version (another sequence) pass as this one.
- Opt-in tests skip on a store without a T2T collection, through the existing
  `JUST_VCF_TEST_REFERENCE_DIR`. Rejected: a second store variable.

**Dogfood, 2026-10-23: GIAB's HG002 Q100 v5.0q small-variant benchmark on CHM13v2.0** (public;
docs/PROVENANCE.md), with the library only. Load: 5,829,374 rows, labelled `T2T-CHM13` (inferred from
its `chr1`… lengths; the file states no build), `wgs`. `resolve_ref` against store-chm13: 5,829,374 of
5,829,374 match. Sex-chromosome evidence: `uncalibrated_build`; the file could not have been
estimated anyway, since dipcall writes non-PAR X and Y haploid (119,112 and 430 rows, all one allele)
and no DP. Lifted to GRCh38 through `hs1ToHg38`: 4,502,840 lifted (1,644,705 with REF and an ALT
swapped, 85,844 on minus-strand blocks), and not lifted: 917,871 `no_chain_block`, 167,650
`allele_not_sequence` (`*`), 142,505 `split_across_blocks`, 75,001 `target_contig_unmatched`, 23,507
`ref_mismatch_after_lift`.

The 75,001 are a finding: 34,178 of the chain's 856,832 blocks target UCSC's scaffold names
(`chr1_KI270706v1_random`, `chrUn_…`, and `_fix` patches), which the Ensembl GRCh38 primary assembly
names `KI270706.1` or does not hold (patches). The rows are counted, not lost silently, but they cannot
lift onto an Ensembl-named GRCh38 store. A UCSC↔GenBank scaffold alias table would fix the first kind.
It does since 2026-10-23 (F19, docs/PREVIOUS_ISSUES.md): 40,099 left, all on `_fix` patches.

**Measured 2026-12-06: the karyotype lines on the 1000 Genomes T2T callset** (merged 2026-12-06). The data: the 1000 Genomes Project's 3,202 high-coverage samples joint-called on
T2T-CHM13v2.0 by the T2T consortium (the header records GATK 4.1.9.0 GenomicsDBImport, SelectVariants and ApplyVQSR, then bcftools 1.9 `view -f PASS`), one
VCF per chromosome at `human-pangenomics.s3.amazonaws.com/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/all_samples_3202/`,
FORMAT `GT:AD:DP:GQ:MIN_DP:PL:RGQ:SB`. Sex and population from the high-coverage release's
`1kGP.3202_samples.pedigree_info.txt` and `20130606_g1k_3202_samples_ped_population.txt` (IGSR FTP,
`data_collections/1000G_2504_high_coverage/`).

**What the callset can calibrate.** Its pipeline is sex-aware by the reported sex, as Byrska-Bishop et
al. 2022 (Cell, the high-coverage release) describe for the GRCh38 calls and the T2T files show: X
diploid in women and in men's PARs, haploid in men's non-PAR X, chrY called haploid in men and skipped
in women (the chrY file has 1,599 columns, chrX's 3,202). So of the three lines:

- the X depth ratio is measured in both groups;
- the X het share only in the two-X group: a man's X is written haploid, which the share sets aside
  (the caller's assertion, never evidence);
- the X-degenerate Y depth only in the one-X group: no woman has a chrY row. SGDP's T2T calls in the
  same bucket (279 samples on chrX, 175 on chrY, the 175 exactly those written haploid on X) and
  HPRC_PLUS's (8 and 5, likewise) are split the same way, and the CHM13 self-calls there are on
  v0.9/v1.0, which have no Y.

**The calibration set** (`scripts/t2t_1kgp_karyotype.py select --per-group 20 --add HG02300`): 20
founders (no parent in the pedigree sheet) per reported sex and superpopulation, the first by SHA-256 of
the sample id: 100 men and 100 women over AFR, AMR, EAS, EUR and SAS, plus HG02300 (PEL), the one sample
the two sheets disagree on (the 2013 sheet says male, the high-coverage pedigree sheet female; the T2T
pipeline called it as a man). The list is the script's `samples.tsv`, reproducible from the two sheets.

**How it was read.** The library cannot read the callset as published (docs/DOGFOODING.md F36: one
sample of a 3,202-sample file costs a pass over every sample, a header refusal makes a full-size
structural copy, and chr20, X and Y sit in three files), so the script cuts windows through each
file's `.tbi` with HTTP range reads through curl, records byte for byte: chr20 eight 0.5 Mb windows (4 Mb), chrX
twelve 1 Mb windows between the PARs, off the centromere (12 Mb), chrY whole; 6.9 GB downloaded. One
pass per window writes each sample's single-sample VCF (the nine fixed columns and its own, picked by
name in each file's `#CHROM` line, under the chrX file's header). Each is then loaded with `load` and
read with `sex_chromosome_evidence`. The cut is three chromosomes, so the facet is no genome
(`callset_type` null, `reason = not_wgs`); the measurements are reported all the same, and the same
measurement estimated as the whole genome the source is answers `uncalibrated_build`. Per sample:
5,432-9,958 chr20 ALT calls with DP (1,000 needed), 6,298-19,663 X ALT calls with DP (1,000),
256-1,733 X-degenerate Y ALT calls with DP in men (300). A split-half check, the odd and the even
windows of chr20 and X measured alone, moved a sample's X depth ratio by 0.032 at the median and 0.100
at most, and a man's Y depth ratio (chrY whole in both, over either half's chr20 median) by 0.016 at
most: over either half alone the men's Y ratios still lie within 0.424-0.500.

**Measured** (`scripts/t2t_1kgp_karyotype.py summary`; the GRCh37/38 calibration beside it):

| Line | One X (100 reported men) | Two X (101 reported women, HG02300 among them) | GRCh37/38 (RM269) |
|---|---|---|---|
| X depth ratio | 0.419-0.484 (median 0.455) | 0.774-1.000 (median 0.933) | 0.42-0.50 against 0.89-1.00 |
| X het share | none: written haploid | 0.464-0.791 (median 0.671, 100; HG02300 written haploid) | 0.009-0.115 against 0.580-0.626 |
| X-degenerate Y depth ratio | 0.424-0.500 (median 0.467, 99) | none: no chrY rows | one X 0.56-0.82 (local), 0.433-1.970 (PGP-HMS men); two X 0.35-0.40 (local), 0.125 and 0.222 (PGP-HMS women) |

By superpopulation the X depth ratio sits alike: men 0.441-0.469 (AFR), 0.433-0.469 (AMR), 0.438-0.484
(EAS), 0.419-0.471 (EUR), 0.438-0.484 (SAS); women 0.897-0.969, 0.844-1.000, 0.774-0.968, 0.889-0.968,
0.900-0.969. The extremes: men HG01694 (IBS, X 0.419) and NA18745 (CHB, 0.484); women NA18963 (JPT,
0.774) and HG01968 (PEL, 0.844) at the low end. Y: NA20787 (TSI) lowest at 0.424; HG01130 (CLM) has 256
Y sites, under the 300 a ratio needs.

**Samples that read off their group** (measurements, not karyotypes):

- **HG02300** (PEL): written haploid on X and given a chrY column, as a man, but its X depth ratio is
  0.909 (odd windows 0.939, even 0.879), inside the two-X group and 0.42 above every man, and its chrY
  column holds 79 X-degenerate Y ALT calls with DP at a median DP of 4 against chr20's 33 (every man:
  256-1,733 sites at a median DP of 13-23). Its depth shows two X, and no Y is shown (call-site depth
  never shows a Y absent; 79 sites at DP 4, under a third of any man's depth there, fit mismapped reads): the
  high-coverage sheet's female fits, and the callset's male calls for it are the pipeline's, made by
  the 2013 sheet.
  Its X het share cannot be read: the caller wrote every X call haploid.
- **NA18963** (JPT, a woman): X depth ratio 0.774 in both halves and het share 0.464, each the lowest
  of the women. On GRCh38's bands it would sit in the unknown X depth band (0.60-0.79), its het share
  0.004 above the two-X edge. It fits part of the cell line having lost one X (Byrska-Bishop et al.
  report allosome aneuploidy in 0.94% of the 3,202 lymphoblastoid lines, without naming the samples in
  the text); nothing here shows that it is so. No other sample read off its group, and no sex
  chromosome aneuploidy is named.

**Decision: T2T-CHM13 stays out of `ESTIMATE_BUILDS`** (`uncalibrated_build`). The X depth ratio
separates as cleanly as on GRCh38: a gap of 0.290 (0.484-0.774) against GRCh38's 0.39 (0.50-0.89), 0.360
without NA18963. By RM269's rule its bands would be the gap's central half: one X at most 0.557, two
X from 0.702, which puts NA18963 at the two-X edge; or, with NA18963 left out as a probable mosaic,
one X at most 0.574 and two from 0.754, which leaves it in the unknown band. The het share has no
one-X side here (the men are written haploid), so only the depth line could be banded. But the Y line, which every named karyotype needs, cannot be placed by that
rule: its two-X side is in no T2T callset with DP this item found. And the one-X side it does show
sits wholly under GRCh37/38's present edge of 0.52 (0.424-0.500, the top 0.020 under it, about one DP
unit of a chr20 median near 31; the same over either split half), so those bands applied unmeasured
would answer every T2T man `y_not_shown`; the T2T men's Y ratios lie where one GRCh37 GATK man read
0.433 and the local two-X genomes 0.35-0.40. Rejected: a T2T Y edge placed off the men alone (nothing
on the two-X side checks it); the GRCh37/38 edge (measured on another region set, every T2T man under
it); an X-only estimate built here (`uncalibrated_build` withholds both lines today, and splitting it
is a rule the lead has not made, put to the lead in the State line).

Tests: `tests/test_t2t_karyotype.py`, opt-in through `JUST_VCF_T2T_1KGP_DIR` (the script's output
directory), on the first two samples of each reported sex and superpopulation plus HG02300: the cut
is labelled `T2T-CHM13` and set aside as `not_wgs`; as a genome it answers `uncalibrated_build` with
its measurements; the X depth ratio separates the reported sexes; men are written haploid and women
diploid on X; women have no Y rows; HG02300's X depth sits with the women's despite its haploid X, and its Y sites and Y depth are under every man's.
Every expectation is a relation between the groups, computed from the files (about 15 minutes). No band code changed,
so no default-suite test was added.

**Left:**
- A T2T callset with FORMAT DP whose two-X genomes carry chrY rows (one not split by the reported sex:
  a per-sample DeepVariant or DRAGEN run on CHM13v2.0, for instance), to place the Y edge by RM269's
  rule; then `ESTIMATE_BUILDS` takes T2T-CHM13 with its own bands.
- The lead's call on estimating `x_copies` on T2T from the X depth line alone, the Y line withheld,
  on one of the two band pairs above (with NA18963, 0.557/0.702; without, 0.574/0.754): for it,
  just-prs gets X dosage on T2T now; against it, a per-line calibration state that does not exist
  yet, a het share left uncalibrated on T2T, and a choice about a probable mosaic in the calibration.
- Making store-chm13 the default test store, or adding CHM13 to `store`, is the lead's call.

*2026-12-06, looked again:* the 1000 Genomes Project's 3,202 high-coverage samples, joint-called again on
T2T-CHM13v2.0 (GATK HaplotypeCaller, GenomicsDB, VQSR), are public on the human-pangenomics S3 bucket under
`T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/`, one VCF per chromosome (chrX 54 GB, chrY 0.86 GB,
chr21 25 GB), with FORMAT `GT:AD:DP:GQ:MIN_DP:PL:RGQ:SB`. Each sample's reported sex (the project's pedigree)
gives callsets of known XX and XY karyotype carrying DP, which is what the calibration waited for. Consented
public data, so aggregates and per-sample figures may be shown.

## RM1 — Final shape and plan
**State:** waits until 2027-01-12: the charter is signed when the person chooses; looked at 2026-12-29, still a draft, looked at again then · **Owner:** user

Severity: blocker · Status: charter drafted, not signed

The shape as the user described it on 2026-09-28 is written into the draft
`docs/CHARTER_DRAFT.md`, committed so work can build against it and edited directly until signed off. The frame is the product (Arrow/Polars, CompoSeq-style). There is a minimal
many-in/one-out shape and an extended shape of per-person facets (assemblies, callers, phasings,
coverage) with graded evidence, provenance, concordance and a graph. It is GA4GH first: VRS through
gtars, seqcol through refget. The user keeps it as a draft; planning of RM2–RM6 follows from it.
Surveys: docs/SIBLING_SURVEY.md, docs/LANDSCAPE.md.

## RM2 — Loading consumer formats
**State:** waits until 2027-01-07: Geno 2.0's chip manifest with alleles; looked for on the web 2026-12-07: Illumina publishes none; the GenoChip paper's Table S2 (Elhaik et al. 2013, GBE, PMC3673633) lists 160,833 sites with GRCh37 positions only, no alleles or strand, under CC BY-NC 3.0, so nothing derived from it may ship in the MIT package; Geno 2.0 Next Generation has no public list. The headerless Final Report is Geno 2.0's (`NGS_iSelect_v1_15030891_2012_B`) · **Owner:** lead

Severity: high · Status: in progress (32 of the 39 declared formats load since 2026-10-23: the array side, merge 53600af, and the VCF side, merge bd5c02e, 2026-10-22; CGI `var`/masterVarBeta and PGP's key=value table, merge aa095fd; the CGI leftovers, merge 01fca0b; the CASAVA SNP and indel tables, SOAPsnp, FTDNA Big Y, Color's variant set, GET-Evidence GFF and Nirvana JSON, merge 98a476e. Settled by default: `oxford_gen` stays refused (desk #93, 2026-11-22); Deflate64 zips stay refused (desk #83, 2026-11-21); a build CASAVA, SOAPsnp, Big Y and Nirvana do not state is not asserted by the caller (desk #92, 2026-11-22), so they load but get no REF check or VRS ids. Waiting for data: Geno 2.0 and the headerless Final Report need chip manifests not on disk (HumanOmni2.5-8v1_A for the one PGP Final Report). Not loadable by nature: `promethease_tab_genotype` (no positions), `cgi_summary` and `decodeme_info` (not facets). GET-Evidence copies named `<assembly>.tsv.bz2` checked 2026-10-31: all 12 sniff and the 4 loaded load as `cgi_var`, GRCh37 from the header)

**Shipped 2026-10-23: the site tables** (`loaders/site_tables.py`): CASAVA SNP and indel tables,
SOAPsnp, Big Y, Color's variant set and GET-Evidence GFFs; then Nirvana JSON (`loaders/nirvana.py`),
32 of 39 formats now. What still does not load, and why, is
in docs/FORMATS.md ("Not loadable yet"); the `oxford_gen` chromosome question waits for the
person. Builder's choices, each with what was rejected:

- A one-letter call is one `gt_alleles` entry (CASAVA `Diff`, a plain SOAPsnp base, GET-Evidence
  `alleles G`). Rejected: doubling it to a homozygous pair, which asserts a diploid call on male X and
  Y, where the same files write one letter too; the ploidy is the karyotype work's.
- CASAVA `dp` is `Total Bases`, and `ad` the base counts of `[source_ref] + alts` (the four counts sum
  to `Bases Used`). Rejected: `dp = Bases Used`, which is the filtered depth GATK calls the AD sum.
- `Sample Name` is not `facets.sample`: it is free text, in real files a person's name, not a sample
  column. Rejected: carrying it as the identifying sample, which the spec says to drop.
- No build is inferred for CASAVA, SOAPsnp or Big Y, and `caller` stays null for all five: neither is
  stated. Rejected: CASAVA or SOAPsnp as the caller from the layout, which the file does not name.

**Shipped:** content-based detection. `just_vcf.sniff` and the declarative registry in
`just_vcf.formats` (docs/FORMATS.md). Over the PGP-HMS participants, 8 of about 1,740 files stay unknown,
all prose or empty.

**Next: per-format loaders on polars-bio**, emitting the frames in docs/SCHEMA.md (schema v0.0.1), driven by each `FormatSpec`. Start from the
contract gaps listed at the end of docs/FORMATS.md (versioned columns, section headers, 0-based CGI
conversion, half-calls, chromosome outside the row) and from polars-bio pending fixes P1/P2. Port from
just-prs `arrays.py`, `io_utils.py` and `vcf.py`; leave out the observed-allele-as-REF encoding (charter
invariant 3). Living DNA writes indels as run-together alleles (`CCA`); Color positions are 0-based.
*Corrected 2026-10-26:* this "Next" is done. The per-format loaders shipped 2026-10-22 and 2026-10-23
(the merges in the status line), and the sections above and below record each; what does not load yet
is in the status line and docs/FORMATS.md ("Not loadable yet").

The multi-facet participants in docs/PGP_HMS.md are the convergence tests: one person's facets, loaded
independently, must agree where they overlap.

**Shipped 2026-10-22: the `source` detector** (`just_vcf/source.py`), naming the caller or vendor from
VCF headers, because `Family` cannot say "array or imputed content inside a VCF" and that decides
whether absent means unknown. It fills `facets.vendor`, `caller`, `caller_version`, `phasing_method`
(Eagle), the new `ploidy_statements` (RM269 half 1) and, where the header states array or imputed
content, `callset_type`. Every row of the table below is a rule, plus `##bcftools_callVersion` and
`##DRAGENVersion`; `##workflow_type=Illumina_WGS_CLIA`, `##source_version` and `##content` (Isaac and
starling) were added from the PGP-HMS headers. Decisions:

- `callset_type` takes only what the header states (`array`, `imputed`); rejected: inferring it from
  the rows, which is RM4's. RM4's inference should not override a stated value.
- `vendor` is the party the header names as delivering the file; a caller's maker is not a vendor
  (DRAGEN and CASAVA lines do not make Illumina the vendor; `##workflow_type=Illumina_*` does). Rejected:
  a vendor per caller, which would call a Sequencing.com delivery an Illumina one.
- Post-processing tools (GATK SelectVariants, ApplyVQSR, VariantFiltration, bcftools view and concat)
  are not caller evidence, and GenotypeGVCFs is HaplotypeCaller's own pipeline. Rejected: GATK as the
  caller whenever a GATK line exists, which names GATK for a DeepVariant file run through SelectVariants.
- Two callers, or two versions of one, leave the field null with one warning naming each line
  (charter 8: no winner picked). A `vcf-merge` header is not a conflict; the merged file's facets
  carry one caller each (Decision 8).
- `ploidy_statements` keeps lines verbatim with no vocabulary, as RM269's critique recommends; an
  option's path value is written `<path>`.

**Shipped 2026-10-23: the method chain** (layer 2, charter 6), `source.method_chain`: `facets.method_steps`,
`reference`, `aligner`, `aligner_version`, and `phasing_method` from the chain. Measured over 392
PGP-HMS VCF headers and 52 local ones (the Krypton copy of `/data/genomes`, ancestry panels left out):
`reference` 95% and 38% (DeepVariant writes no `##reference`), at least one step 80% and 83%, a step
after the call 76% and 48%, `phasing_method` 34% and 38%, `aligner` 2% and 2% (DRAGEN only; no header
on disk copies a BAM's `@PG` lines). Decisions, each with what was rejected:

- Step order is header order, except dated steps (GATK, DRAGEN, bcftools), sorted by their stated
  date among the places they hold: every GATK pipeline header on disk lists ApplyRecalibration before
  HaplotypeCaller, because htsjdk sorts meta lines by text. Rejected: header order alone, which is
  wrong for every GATK header; and a sort of all steps by date, which has nowhere to put the undated.
- `reference` is `##reference=`, the coordinate system the rows are on, with the caller's reference
  only as a fallback. Rejected: the caller's reference first, which for a file lifted by a tool that
  records nothing (Picard) names the reference the rows are no longer on. When the two differ and no
  `lift` step is recorded, a warning says so (four local headers, the Picard lifts). With neither, every
  `##contig` line's one `assembly=` fills it (RM331).
- A caller phased its own calls only where FORMAT `PS` is declared in the caller's own words
  (`_CALLER_PHASE_SETS`). Rejected: any `PS` declaration, which credits the caller with a phaser's work.
  HaplotypeCaller's PGT/PID alone is not a phase step: no `calls` column carries it.
- Phasers with no header on disk get a rule only where their source code shows the line they write
  (WhatsHap, SHAPEIT4, HapCUT2). SHAPEIT5 and DRAGEN's `--vc-enable-phasing` without a `PS`
  declaration have no rule: no header on disk, no source read. Beagle's `##source` is read as its
  caller (2026-11-07, from its source: `vcf/VcfWriter.java`), with no `phase` step: every record Beagle
  5.x writes is phased (`VcfWriter.appendRecords` refuses unphased genotypes), so a phase step after
  its call would be true to the source, but whether a caller that always phases gets one without a
  `PS` line is the lead's call, and `phasing_method` stays null for a Beagle file meanwhile.
- `options` come from a list kept per tool, never the whole command: GATK writes forty defaults, and a
  command carries inputs, outputs and sample names. Rejected: every option with paths redacted, which
  still keeps `--vc-sample-name`.
- One call step per caller name, at its first line, collecting its command lines' options; every
  other line is its own step. Rejected: one step per caller line, which repeats a caller run per
  chromosome.
- The role vocabulary is open (`schema.STEP_ROLES`, a string column): `other` holds a conversion or a
  gvcftools pass, and a new role is additive.

**Open from `vcf_cgi` (2026-10-22):** a vcfBeta lists its no-called spans and half-calls but, in the
rows counted, never a reference-called record, which suggests an absent position was called
reference. The loader keeps `absence_means = blocks` (absent is not reference) until CGI's own
documentation or a comparison with the same genome's `var` file settles it; `weak_reference` or a
stronger value would be the change. **Settled by the comparison, the value not yet chosen
(2026-10-22):** on the smallest PGP-HMS assembly, vcfBeta covers every base its `var` does not call
reference (0 bases missed of 317.7M) and touches 904,739 of the 2.78G bases `var` calls reference,
the anchor bases of its indels and no-calls. So a position absent from a vcfBeta is one CGI called
reference, as explicitly as a `var` ref block. The test is `test_real_var_converges_with_its_vcf_beta`.
**Value chosen 2026-10-23 (the lead):** a new member, `AbsenceMeans.REFERENCE` (`reference`), just-vcf's
own (SCHEMA Decision 4); the native files keep `blocks`. Builder's choices, each with what was rejected:

- Keyed on the caller line (`##source=CGAPipeline_*`, `callset.REFERENCE_BY_OMISSION_CALLERS`), not on
  `format_id = vcf_cgi`: an upload that lost `##center` sniffs as `vcf` and is still CGI's VCF, as the
  GL-scale rule already reads it. Rejected: the format id alone, which would give the same file two
  readings of its silence.
- Only where RM4 types the rows `wgs`. A region cut from a CGI VCF (RM4's `panel`, or nothing it can
  name) keeps `blocks`, with a warning. Rejected: the caller alone, which would claim reference for the
  regions a cut took away; RM4's `content_filter` covers only cuts by class.
- `absence_is_reference` applies the same class and content-filter gates to `reference` as to
  `weak_reference`. Rejected: True for every class, which would read the absence of SVs, which
  CGAPipeline's small-variant VCF never writes, as their absence.
- Ancestry's absent-site rule (`ancestry/sites.py`) reads `reference` as reference outside any block,
  where it read the member as unknown.

**CGI native files, built 2026-10-22** (`loaders/cgi.py`). Decisions, each with what was rejected:

- Indels stay unpadded: a deleted allele is `""`, an insertion point sits at `pos = begin` with
  `end_pos` null (the Genos rule). Rejected: an anchor base, which needs the sequence (RM3); and
  `pos = begin + 1` with `end_pos = pos - 1` for an insertion, which keeps one interbase rule but puts
  an `end_pos` below `pos` in the frame.
- An uncalled insertion point (a zero-length no-call, 346,474 in one genome) is a `calls` row with
  every haplotype null. Rejected: dropping it with a count, which loses "looked and could not tell"
  (Decision 2); and a block on the anchor base, as vcfBeta writes it, which overlaps a `ref` block.
- `alts` sorted by string, slots as each file wrote them. Neither file's slot order is a phase (the
  two files of one assembly order the slots differently).
- `hapLink` is a phase set of its own kind, `cgi_haplink` (since 2026-10-23): an id per haplotype,
  one molecule, keyed per chromosome; a linked slot is `phased` with the id, an unlinked one null.
  CGI's documentation was not at hand; the reading rests on a PGP-HMS assembly, where no id leaves
  its chromosome, both haplotypes of a locus never share one, and CGI's own VCF writes the same
  phasing as 25,696 PS sets of two ids each (51,392 ids; 2,708,191 linked loci, 2,707,622 `|`
  records). `cis_phased_blocks` gives one block per id. Rejected: kind `psl`, which would name a VCF
  field the file does not have and key the set per file; kind `ps` with the slot as the haplotype,
  which is wrong because the slot is no phase.
- `gq`, `gl` null; the allele scores in `dropped_fields`. Rejected: `gq` as the lower
  allele score, the convention CGI's VCF writer uses, which is a derivation, not a value the file
  states.
- `varQuality` values kept verbatim (VQHIGH). Rejected: mapping VQHIGH to PASS without a CGI document
  that says so.
- `callset_type = wgs` only where `#TITLE` says whole-genome sequencing. Rejected: `wgs` from the
  format id alone.
- `masterVarBeta`'s `totalReadCount` fills `dp`. Since 2026-10-23 its read counts fill `ad` over
  `[source_ref] + alts`: REF from `referenceAlleleReadCount`, each ALT from the slot that carries it
  (measured: a reference slot always counts what `referenceAlleleReadCount` does, both slots of a hom
  ALT alike). Withheld, counted by reason, where a count is empty, an allele is partly called, or the
  counts contradict that. Rejected: summing a hom ALT's two slots, which counts the same reads twice
  (the sum passes `totalReadCount`); `ad` per slot, which is CGI's VCF AD and not VCF's.

The 1.x layout (formats 1.6 and 1.7: `totalScore`, no filter column) loads as it is, since the loader
takes columns by name; two PGP-HMS files have it (GET-Evidence collections), and a whole 1.6 file
loads as a `wgs` genome with no row dropped (tested, opt-in).

**Checked 2026-10-31: GET-Evidence copies named `<assembly>.tsv.bz2`.** The name is CGI's assembly id
(`GS…-ASM`, or `GS00253-DNA_<well>_200_37`), not a build. 12 are on disk (Krypton copy), one per
participant: the two 1.x files above (1.6, 1.7) and ten at format 2.0 (CGA 2.0.1.5 on nine, 2.0.2.11
on one), none with a `#TITLE`. All 12 sniff as `cgi_var` under one `bz2` layer, GRCh37 from
`#GENOME_REFERENCE\tNCBI build 37`; nothing reads the file name, so the build is the header's, and it
agrees with the `_37` that the nine `DNA_<well>` names end in (whether that suffix is CGI's build marker was
not checked). Four loaded whole under a 16 GB cap (1.7, 2.0.2.11, two 2.0.1.5; 137 to 236 s, peaks
3.3 to 4.6 GB, no kill): each a `wgs` facet from its rows' spread, `absence_means = blocks`, 25
contigs, 4.7M to 7.0M calls, both block kinds, no row dropped. The warnings are the known ones by
reason: 2 chrY stretches called on chrX kept as no-call blocks on every file, and on the 2.0 files
the haplotypes whose varScoreVAF differs from the EAF read into `hq` (3.8M to 4.6M) and scores outside
0..65535 left out (70K to 115K). Tested opt-in on the smallest 2.0 copy
(`test_a_real_get_evidence_copy_named_by_its_assembly_loads`). Nothing is left for CGI. Memory is done
(2026-10-26): a file is read one locus range of about 2M rows at a time (`cgi.locus_ranges`), each
range's haplotypes made once in memory. Measured on hu1B2689's GS000039664 (233 MB `var`, 18.9M rows,
and its 243 MB `masterVarBeta`) under a 30 GB cap: `var` 17.3 GB peak, 493 s → 3.3 GB, 85 to 120 s;
`masterVarBeta` 22.3 GB, 631 s → 4.3 GB, 147 s; frames, facet and warnings identical. The 8.9 GB
noted before was the whole-file plan alone; the warning counts ran seven such plans side by side, and
the spill ran it again. What is left of the time is bz2 (31 to 97 s for `copy_body`) and the
parquet copy of the rows (about 25 s).

**Answered 2026-10-22: the HumanOmni2.5 Final Report that RM4's chip sweep could not load.** Its
columns are SNP Name, Sample ID, Allele1/Allele2 - Forward, Allele1/Allele2 - Design and GC Score:
no chromosome, no position, no plus-strand allele (2,379,855 rows of one sample; the header counts
38). No reading of it is not a guess. A position cannot come from the row, and an rsid lookup would
be another source standing in for the file's. Forward is dbSNP's orientation of the probe when the
manifest was built and Design the probe's own strand, so neither is the genomic plus strand. Loading
them as `gt_alleles` and leaving F13's strand check to catch the minus probes was rejected: a
consumer that never runs `resolve_ref` reads every minus-strand probe as the complement call, and the
strand check only withholds rows, it does not place them. The manifest the header names
(`HumanOmni2.5-8v1_A`) gives both the positions and the strand, which is RM4's manifest work. The
`TableLayoutError` now names that manifest, from the `Content` line.

Header evidence found while declaring the VCF formats:

| Header line | Caller / vendor |
|---|---|
| `##source=freeBayes…` + `##source=VarScan2` + `vcf-merge` | PGP freeBayes+VarScan2 merge |
| `##center=Complete Genomics`, `##source=CGAPipeline_*` | Complete Genomics |
| `##source=IsaacVariantCaller`, `##source=starling` | Illumina Isaac/starling (Veritas) |
| `##source=…CASAVA…makeConsensusVcf.pl` | Illumina CASAVA |
| `##workflow_type=Illumina_GenotypingToVCF` | Illumina array as VCF |
| `##DRAGENCommandLine`, `##source=DRAGEN_SNV` | DRAGEN |
| `##GATKCommandLine*`, `##source=HaplotypeCaller…`, `##UnifiedGenotyper=` | GATK |
| `##DeepVariant_version=` | DeepVariant |
| `##clair3_version=` | Clair3 |
| `##source=strelka` + `##content=strelka germline small-variant calls` | Strelka2 (germline; the source line alone is either generation) |
| `##source=Platypus_Version_*` | Platypus |
| `##source=GenerateSVCandidates` | Manta |
| `##source=aengine` | FamilyTreeDNA Big Y |
| `##source=loimpute`, `##generatedby=Gencove` | Gencove low-pass imputation |
| `##source=Minimac3`, `##eagleVersion=` | Minimac3 + Eagle imputation |
| `##source="beagle.22Jul22.46e.jar"`, `"beagle.27Jul16.86a.jar (version 4.1)"`, `"beagle.jar (r1399)"` | Beagle 5.x, 4.1, 4.0 (caller only: Beagle phases without imputing too) |
| `##Genes_for_Good_version=` | Genes for Good |
| `##source=open_humans_data_processing.twenty_three_and_me` | Open Humans 23andMe conversion |
| `##source=intersection_dbSNP_23andme` | DNA.Land 23andMe conversion |
| `##pipeline=helix-*` | Helix |
| `##dataAnalysisProvider=Sequencing.com` | Sequencing.com |
| `##AnnotationEngineVersion=` + FORMAT `CGIANN_*` | Genos exome |

Not identifiable from the header: 23andMe's exome VCF, the Dante- and Nebula-named uploads (generic GATK).

## RM3 — REF lookup and padding
**State:** waits until 2027-01-07: the Sirius chip's site alleles, for Living DNA's run-together indels (F17); looked for on the web 2026-12-07, none public; Sirius is an Affymetrix Axiom design (Living DNA, 2018), and UK Biobank's public Axiom annotation (`Array_UKB_34.zip`) may share some of its AX- probes, unchecked; desk #92 ended on its default, 2026-11-22: a facet whose file states no build gets no REF check · **Owner:** lead

Severity: high · Status: in progress (the FASTA tier shipped 2026-10-22 as `resolve_ref` on a gtars refget store, for VCF and array rows, merge db67f83; an array without a stated build inferred from its rows and GRCh36 in the store (F9), merge 2ff9b00; UCSC scaffold names met through NCBI's assembly reports (F19), merge cec1831; a facet refused only on an autosome mismatch (F20), merge eeaf293; the 2026-10-23 reading of I/D codes is RM281's; the anchor base of a CGI, CASAVA or Genos insertion point and REF over a Genos row's span, with a deletion at a contig's first base anchored on the base after, 2026-10-26 (below); reference-supported positions, `reference_support`, 2026-10-26 (below). Waiting: Living DNA's run-together indels past the 4 of 83 resolved need the Sirius chip's alleles (F17, no source); a facet whose file states no build gets no REF check until desk #92)

Port just-prs `reference_allele.py` (reference-panel tier, FASTA tier, FASTA build check). New work:
ALT derivation from genotype against REF, indel anchor bases, chr-prefixed FASTA support, emitting
reference-supported positions.

**Shipped 2026-10-22: `resolve_ref` (`just_vcf.reference`).** The rules are in docs/SCHEMA.md
(Decision 2, "How RM3 fills these slots"). Choices made, each with the alternative rejected:

- **Same facet, filled, not a derived facet.** Every column it writes is one the schema defines as
  "not read yet", and the result is fixed by the facet and its assembly's sequence. A derived facet
  (`relation = ref_checked`) would leave every loaded facet `not_run` for ever beside a checked twin
  with a second id. The consequence: a resolved and an unresolved frame of one `facet_id` can both
  exist in a session, so a consumer must not join a resolved `facets` with an unresolved `calls`;
  `ref_seqcol_digest` (null before) and `ref` tell them apart. The lead may still prefer the derived
  facet; nothing else depends on the choice.
- **The reference is a gtars `RefgetStore` on disk** (`JUST_VCF_REFERENCE_DIR`, default
  `reference/` under the cache dir), over pysam faidx: it is a core dependency, exact, and gives the
  seqcol digest the facet records. A FASTA is added once; a fingerprint alias (path, size, mtime)
  keeps it from being digested again.
- **Assembly matching per contig, by stated length and md5, else by label.** The reference's label
  comes from its contig 1 length (the just-prs fingerprint idea), or a label the caller asserts when
  adding a FASTA, which its lengths must not contradict. Rejected: matching by label alone (hg19 and
  GRCh37 share it and differ on MT), and refusing a facet over any one unmatched contig (an hg19 VCF
  would lose every autosome over chrM). Since 2026-10-23 (F20) only an autosome that differs refuses
  the facet; a differing X or Y is left unread like MT, because CGI's vcfBeta states a GRCh37 chrY of
  the right length and another md5, and refusing on it cost every CGI facet its REF check and VRS ids.
- **Array ALTs sorted by allele string**, not in genotype order, so two exports of one chip agree.
- **A store holding several collections** picks the one matching the most rows; a tie is refused
  unless `collection=` names one.

**Dogfooded 2026-10-22** against Ensembl GRCh37 and GRCh38 primary assemblies in one store (built
from the gzipped FASTAs in 103 s and 25 s, 2.2 GB; each assembly named by its own contig 1 length),
on PGP-HMS files read from the Krypton share, aggregates only:

- Six plain VCFs (73–142 MB). Five resolved: 34.1M rows read, all but 2 matching their source REF, and
  both of those against an IUPAC code in the reference. One stated lengths for 194 GRCh38 contigs in
  UCSC names; its `chr*_random` and `chrUn_*` contigs (44,594 rows, 1%) stayed unread, because
  Ensembl names them by accession (`KI270721.1`) and `canonical_chrom` does not map the two. One VCF
  with neither `##contig` lines nor a build hint was refused. A sixth failed to load (not RM3's).
- Four build-37 23andMe exports (1.0–1.4M rows): 97.5–99.4% of rows read; the rest are I/D codes,
  no-calls and MT. 14.7–19.4% of the rows read carry no REF allele, the range expected for
  homozygous non-reference calls on a chip, not for a wrong build or strand. Four build-36 exports
  were refused: no GRCh36 reference in the store.
- `resolve_ref` on the 1.4M-row export: 11.4 s (load 1.3 s), of which 1.3 s reading bases.

Order with `rejoin_split`: re-join first, then `resolve_ref`. The other way round, the re-joined rows
carry no `ref` while the facet keeps `ref_seqcol_digest`, and `resolve_ref` refuses it as already read.

**Shipped 2026-10-26: insertion points and Genos spans** (`RESOLVE_VERSION` 10, `NORMALIZE_VERSION` 9;
docs/SCHEMA.md, "How RM3 fills these slots"). CGI's native files and Genos write indels without VCF's
anchor base, as the empty allele `""` (checked 2026-10-23). `resolve_ref` now reads an insertion
point's anchor, the base at `pos` where every loader placed it, as `ref`, and writes it before every
allele; before a contig's first base it takes the base after, at POS 1 (VCF's rule). A Genos row gets
REF over its stated span, whatever its length. `normalize` aligns the anchored rows, and anchors a
deletion at POS 1 on the base after its span (it was left unanchored). Choices, each with the
alternative rejected:

- **`ref_check` null on an anchored point**, not `match`: the file wrote no REF base, and `match`
  would be the anchor compared with the sequence it was read from. `normalize`'s gate takes such a row
  as one whose REF was read with nothing to check, as an array row.
- **The alleles rewritten with the anchor in `resolve_ref`**, not left unanchored beside `ref` = the
  anchor: every reader of `[ref] + alts` (VRS, `write_vcf`, concordance, `genotype_evidence`) would read
  `G` against `GG` as an SNV. `source_ref = ""` keeps what the file wrote.
- **Deletions are still anchored by `normalize`**, not `resolve_ref`: anchoring one moves `pos`, which
  is a derivation, while an insertion point's `pos` already is the anchor's. The one `pos` that
  `resolve_ref` writes is 0, a zero-length locus before the first base, which becomes 1.
- **An insertion point where nothing was called stays unread**, counted: REF with no ALT would state a
  no-call at the anchor base.

*Corrected 2026-10-26 (audit 8):* a point whose every called haplotype is the empty allele (`""/""`, Genos `-/-`) was anchored as a hom-ref call at the base before, a genotype no source stated; since `RESOLVE_VERSION` 11 it is left unread and counted (`point_no_insertion`), and facets record `resolve_version` (schema 0.0.20).

Measured 2026-10-26 on PGP-HMS hu1B2689 (consented-public, read from the Krypton share through the
library, aggregates only) against the GRCh37 store: the `var` holds 628,682 insertion points; 272,697
anchored, 355,984 left unread with nothing called, 1 on a contig not read. Of the 263,690 anchored
points carrying an ALT, 263,689 have a record at the same POS in CGI's own vcfBeta of the assembly with
the same REF and the same ALT set; the other has none there. Shifted one base either way, at most 18
agree, so the loaders' `pos = begin` is the anchor and CGI's `var` coordinates are read as CGI
writes them. A CASAVA indel table's points take the same rule, but such a facet states no build and
has no SNV rows to infer one from (F9), so `resolve_ref` refuses it before reading a row; that gap is
not this item's.

**Shipped 2026-10-26: reference-supported positions** (`reference_support`, `just_vcf.evidence`;
docs/SCHEMA.md, "Graded genotype evidence"). Per asked position, one row: `support` `call`, `block`,
`absence` or `none`, the grade `genotype_evidence` gives a covering record, `records`, and a `reason`;
an absence reads as reference only where `absence_support` (new, the reason-bearing form of
`absence_is_reference`, Decision 4) says so, `force` included. Choices, each with the alternative
rejected:

- **One row per position, a call before the block and a variant before a reference**, not one row
  per covering record (`genotype_evidence_at` gives that): a consumer restoring hom-ref should not have
  to pick, each by its own rule. `records` keeps the overlap visible.
- **No number for an absence.** It is `absent_reference`, asserted, with `absence_means` beside it to
  tell `reference` from `weak_reference`. Rejected: a fixed phred for a whole genome's silence (a
  caller's sensitivity times a heterozygosity prior), which is the made-up number Decision 3 refuses
  and would read the same in a mappable exon and a segmental duplication. The person may want one;
  where it would come from is RM279's per-method, per-region false-negative rate.
- **A filtered genome without `force` answers `none`** (`content_filter_held`), not an error: the
  answer is unknown per position with its reason, as `genotype_evidence_at` answers.
- **Lazy, sorted canonically.** The matching is `genotype_evidence_at`'s, factored out and shared.

*Corrected 2026-10-26:* lazy over the grading and the answer only. The records that can cover the asked
sites are read when `reference_support` is called, one pass over each frame (the Measured line below
says why).

Not measured on real data yet: no PGP-HMS facet was asked in this change.

*Measured 2026-10-26* (`reference_support` and `genotype_evidence_at` at whole-genome scale, through the
library, counts only; seeded random positions on the 24 primary contigs, 1k, 100k and 1M, and the
15,289 somalier sites the package carries; per-phase peak RSS sampled in one process after `load`, on a
62 GB machine another session shared). On hu416394's loaded gVCF neither the block lookup 6750e05
brought in nor the one before it could run, so the matching was rewritten (`_covering` reads each frame once,
`intervals.covering` sorts the blocks once for both of its joins):

- hu416394's bcftools gVCF (GRCh38, 9,651,143 calls, 9,473,303 blocks, loaded as 2,179 per-contig parts,
  `load` 88 s at 7.8 GB). For 1,000 sites the code before 6750e05 ran past 30 GB and was killed, with
  the sites on chr21 and chr22 alone too; 6750e05's ran past 55 GB, its block range joins alone past
  45 GB, where the as-of join they replaced took 21.7 s at 6.1 GB. Now: 1k in 107 s, 100k in 115 s,
  1M in 235 s, the somalier sites in 108 s, every one within 5.6 GB. Nearly all of it is reading the
  frames, which costs per part (F27): over the same frames collected into memory, the code before
  6750e05 against this one takes 1.16 against 1.20 s for 1k, 1.15 against 1.41 s for 100k and 2.41
  against 2.94 s for 1M. The answers are the same at every site except those inside a block that
  reaches the next block's start, where every covering block is now found: this file has 927 such
  blocks, and 2 of the 100k sites and 4 of the 1M fall in one. At 1M: 937,774 `ref_block`, 587
  `no_call_block`, 2,934 `call_at_position`, 2,670 `call_spans_position`, 55,884 `none`
  (`outside_blocks`); 2,865 sites with more than one record.
- The same file lifted to GRCh37 through `hg38ToHg19` (`resolve_ref` 220 s, `liftover` 218 s; 8,422,871
  blocks, 129,993 reaching the next one's start). Code before 6750e05, 6750e05 and now: 1.6, 2.2 and
  1.6 s for 1k; 2.9, 3.5 and 4.1 s for 1M; peaks near 8.7 GB for the older two (9.5 GB for
  6750e05 at 1M), 5.4 GB for 1k and 5.9 GB for 1M now.
  Now equals 6750e05 on every set; the code before it differs at 5,047 of the 6,825 1M sites inside a
  reaching block, the overlaps 6750e05 was written for. At 1M: 914,139 `ref_block`, 371
  `no_call_block`, 2,560 and 2,628 calls at and spanning the position, 80,143 `none`
  (`absence_not_carried`); 5,898 sites with more than one record.
- hu80855C's Isaac gVCF (GRCh37, 45,242,155 calls, 138,019,217 blocks, 25 parts): `load` 751 s at a
  53 GB peak (F26). Now: 1k in 20 s, 100k in 19 s, 1M in 24 s, the somalier sites in 19 s, peaks
  between 33 and 34.5 GB with the process holding 24 to 31 GB from `load` going in. On 100k sites on chr21 and chr22 the
  three versions give the same answers (1.3, 1.6 and 1.4 s); the whole-genome sets were not run on
  the older two, whose memory would have sat on top of that load. At 1M: 894,217 `ref_block`, 90,792
  `no_call_block`, 14,563 and 269 calls at and spanning the position, no `none`; 534 sites with more
  than one record.

*Measured 2026-10-26, after F27's repair* (`load` writes its spill in canonical order; same library-only
bench, counts, timings and digests only, a fresh cache per run, on the 62 GB machine shared with
other sessions). hu416394's bcftools gVCF, before → after: the frames' plan 2,179 scans and 2,179
sorts → one scan of 12 call parts (11 for the blocks) and no sort; `select(pl.len())` over both frames
15.7 s at 8.2 GB → 0.3 s at 4.0 GB; `reference_support` at 1k seeded sites 107 s → 1.9 s and at 1M
249 s → 4.0 s; `genotype_evidence_at` 111 s → 1.9 s and 249 s → 3.7 s; peaks 7.2–7.6 GB → 5.2–5.5 GB.
The answers at both sizes, and both frames collected whole, hash the same row for row before and after.
`load` on a fresh cache peaks at 7.7–7.9 GB either way (three runs each); its time
varied more between runs than between versions (97–165 s before, 110–151 s after), the sort pass
itself taking 15 s (11 s for the calls, 4.5 s for the blocks). A load whose frames are cached takes
87 s before and 86 s after, at 7.7 and 7.9 GB. hu80855C's Isaac gVCF was not re-run: its `load`
peaked at 54 GB, more than the machine had free.

*Measured 2026-10-26, after F26's repair* (the canonical `chrom` mapped a batch at a time, so the
spill's sink streams; same bench, RSS sampled every 50 ms, under a 40 GB cap; docs/PREVIOUS_ISSUES.md
has the phase table). hu416394's bcftools gVCF: `load` peak 8.1 → 3.9 GB fresh and 8.1 → 2.1 GB
cached, 139 → 116 s and 107 → 88 s; frames, facet and warnings hash the same. hu80855C's Isaac gVCF
now loads on this machine: 9.4 GB fresh (1,035 s), 6.8 GB cached (804 s). A cached load still costs
two polars-bio passes over the VCF (the warning counts and the sink the spill key hashes), 83 of
hu416394's 88 s; making it a lookup is a design call for the lead (F26's resolution lists the options).
*Re-measured 2026-10-31, after the warning counts were cached* (`cache/stats/`, so a reload reads the
records once, to spill them; same file, a fresh cache dir, each load its own process under a 20 GB
cap, peak from the process's own `ru_maxrss`). hu80855C's Isaac gVCF: fresh 782 s at 6.8 GB, cached
401 s at 6.5 GB (was 1,035 s and 804 s); 45,242,155 calls, 138,019,217 blocks and 3 warnings both
times. The cached load's remaining cost is the one pass the spill key hashes.

*Measured 2026-10-26, `resolve_ref` a group of contigs at a time* (F24, docs/PREVIOUS_ISSUES.md; same
library-only bench). hu416394's bcftools gVCF: `resolve_ref` 110.5 s with 2,057 part files → 27.8–29.7
s with 12, 4.6 → 4.7–5.0 GB above its start; its Manta file 4.6–4.9 s → 0.3 s, 942 files → 1. The
resolved calls hash the same before and after.

UCSC's scaffold names meet
Ensembl's accessions since 2026-10-23, through NCBI's assembly reports rather than the accession inside
the name (F19, docs/PREVIOUS_ISSUES.md). A VCF with neither
`##contig` lengths nor a build hint is refused: nothing can show which assembly it is on. An array
without a stated build has it inferred from its rows (F9, below).
*Corrected 2026-10-26:* the opt-in test against a real assembly exists. `resolve_ref` runs on the store
`JUST_VCF_TEST_REFERENCE_DIR` names (GRCh37 and GRCh38) in `tests/test_normalize.py`
(`test_real_upload_agrees_with_bcftools_on_one_contig`, since 7c18ec8, 2026-10-22),
`tests/test_concordance.py`, `tests/test_phasing.py` and, on T2T-CHM13, `tests/test_chm13.py`; none of
them is in `tests/test_reference.py`.

**Shipped 2026-10-22: an array's build from its own rows (F9).** `resolve_ref` scores a facet that
states neither a label nor contig lengths against every collection it considers
(`just_vcf.assembly.infer_assembly_from_rows`, called from `reference._infer_from_rows`); the rule
is in docs/SCHEMA.md Decision 2. Choices, each with the alternative rejected:

- **The scores go in a warning line**, and the label into the existing `assembly_label` with basis
  `inferred`. Rejected: a `facets` column for the scores, which is a schema change for a value only a
  reader of the inference needs; and a new `AssemblyLabelBasis` member (`rows`), which retypes the
  `pl.Enum` dtype, when `header_contigs` already tells the two `inferred` sources apart.
- **Inside `resolve_ref`, not at load.** Scoring needs the reference's bases, and loading reads no
  reference. Rejected: a separate public `infer_build(loaded, store)` step before a consumer asks for
  one; the function stays internal, as RM4's inference does.
- **Margin against another label, not another collection.** hg19 and Ensembl GRCh37 score alike, and
  are one assembly. An unlabelled collection counts as a rival (it could be another build). With one
  collection, chance is the rival: the mean number of distinct called alleles over four.
- **Arrays only.** A VCF without lengths or a build hint could be scored by its source REF, and would
  then pass a `ref_check` chosen by that same comparison. It stays refused.
- **MT is never scored**: the GRCh37 and GRCh36 labels each cover two mitochondrial sequences (the
  Yoruba chrM of hg19, hg18 and NCBI36, and rCRS).
- **A sample, not every row**: at most 2,000 rows per chromosome, every k-th by position, so the
  same file always scores the same rows.

**GRCh36 in the store (2026-10-22).** A reference with contig 1 of 247,249,719 bases is labelled
`GRCh36`, and that label, like `GRCh37`'s, cannot vouch for MT (NCBI36 and hg18 carry the Yoruba
chrM, 16,571 bases; an array labelled build 36 does not say which MT it used). Where to get it: UCSC
`https://hgdownload.soe.ucsc.edu/goldenPath/hg18/bigZips/hg18.fa.gz` (943 MB, md5
`5cf361b2f92d01691ee7d555ffca721f` per the `md5sum.txt` beside it, checked), then
`ReferenceStore.open(…).add_fasta("hg18.fa.gz")`: 176 s, 49 sequences (`chr*_random` and the
haplotypes included). Not Ensembl release 54's `Homo_sapiens.NCBI36.54.dna.chromosome.*.fa.gz`: its
Y is a sub-range (`chromosome:NCBI36:Y:2709521:57443437`, the PARs cut off), so every Y position in it
is offset by 2,709,520, and the release publishes no checksums.

**Measured 2026-09-30: gtars RefgetStore as the sequence source** (gtars 0.10, Ensembl GRCh38
primary-assembly FASTA, 3.15 GB, 194 sequences):

- Build: `RefgetStore.on_disk` + `add_sequence_collection_from_fasta`, 25 s. Encoded store 1.1 GB; the
  25 primary contigs are 1.16 GB of it (2-bit, or 3-bit where a contig holds `N`). chr1 is 93 MB and
  gzips only to 67.5 MB, so compressing a hosted store buys little.
- Local lookups: about 8 µs each, for 1 base or a 100-bp window. The OS cache was warm (the store had
  just been written). 200 lookups checked against the FASTA: 0 mismatches.
- Remote (`open_remote` against a local HTTP range server, so no real network latency): opening
  fetches 57 KB of metadata. A single `get_substring` is one HTTP range request of about 20 bytes,
  1.2 ms on localhost; over the internet each one costs a round trip. `get_substrings` with many ranges
  downloads the whole contig once (chr1: one 93 MB GET) and serves every later lookup locally (3 ms
  for 500). Both modes wrote the contig into the cache directory, even after `disable_persistence()`.
- No public hosted store was found (gtars docs use placeholder URLs; searched 2026-09-30). A remote
  tier means hosting the store's static files ourselves.
- just-dna-format has no sequence access except seqrepo REST, and mints SNV ids offline from a committed
  GRCh38 accession table: a substitution's VRS id does not encode REF. Their RM267 shows a variant
  table used as the REF/position source producing wrong events that a REF check passes, which rules out
  a reference panel as the REF value here.

## RM4 — Input type inference
**State:** waits until 2027-01-07: the 2010 FTDNA layout's Affymetrix Axiom annotation, behind a Thermo Fisher sign-in · **Owner:** lead

Severity: medium · Status: in progress (a VCF facet's `callset_type` (`wgs`, `wes`, `panel`, `imputed`, or null), the `absence_means` that follows, and `assembly_label` from its contig lengths, merge ee4d5d1, 2026-10-22; an array's build from its rows in `resolve_ref` (F9, RM3), merge 2ff9b00, its row sample limited to rows over one base so a Genos insertion site is not scored as an SNV at its anchor, 2026-10-26; chip from the header or, for 23andMe, the rows, with F13, merge 9d18bcb; variant classes and `content_filter`, merge 3dfeaad; chip by marker overlap for FTDNA, MyHeritage and unstated Final Reports, merge 7451089, 2026-10-23; RefSeq and GenBank accessions as contig names, merge cec1831; GRCh36 in `assembly.ASSEMBLY_LENGTHS` from NCBI's NCBI36 assembly report, so a build-36 VCF's `##contig` lengths name it, 2026-10-26; NCBI36's RefSeq accessions (`NC_000001.9`) as contig names, from the same report through `scripts/contig_names.py`, 2026-10-26, merged. Not built, the lead's call 2026-10-26: a genotype table's variant classes stay null, since an array writes no REF or ALT at load, its `AA` is hom-ref or hom-alt until `resolve_ref`, and counting after it would put carried alleles in a column that counts written ones (rejected: counting after `resolve_ref`, and counting probe shapes at load, a new meaning or column). an FTDNA X-only export's chip from its own rows: recall is measured over the chromosomes an export carries (`chip.MIN_CARRIED_SHARE`, 0.5% of its rows), the sampled-rsid floor is 200, and `chip_markers.json` carries each sampled marker's chromosome, merge ec5d2d7, 2026-11-07. Every GSA and OmniExpress version in the marker overlap, merge 444769d, 2026-12-07 (below). Waiting for data: an Affymetrix annotation for the 2010 FTDNA layout. An indel-only genome half reads `wgs` at a floor of its own, the lead's call, 2026-11-06)

Port just-dna-lite `detect_callset_scope` (WGS vs targeted), gVCF detection, and just-prs chip
generation detection. New work: WES vs WGS vs panel, and expanding gVCF `END` blocks.

**Shipped 2026-10-22** (`just_vcf.callset`, `just_vcf.assembly`; rules in docs/SCHEMA.md Decision 5):
the WGS rule is just-dna-lite's, unchanged; exome and panel bands were added with unknown between
every pair of classes. Decisions taken, each with what was rejected:

- gVCF stays out of `callset_type`: a gVCF can be a genome or an exome, so its blocks set
  `absence_means = blocks` and its calls set the type. Rejected: a `gvcf` member, which would change
  the `pl.Enum` dtype and answer a question the blocks frame already answers.
- A region extract reads as `panel`. Rejected: a separate "extract" outcome, which the calls cannot
  tell from a panel; either way absence outside the regions means nothing was looked at.
- The WGS band asks calls on every autosome, as the WES band does (since 2026-11-07, audit 16):
  breadth is measured over the span the sites spread over per contig, so a dense extract of one
  chromosome (116,000 indels 100 bp apart on chromosome 1, or a million SNVs) read `wgs`. Rejected:
  breadth over the assembly's length, which would move just-dna-lite's calibrated breadth, ported
  unchanged.
- Sequencing classes need a read-evidence FORMAT key, and rows whose ALTs are all symbolic do not
  count as sites. Rejected: reading GP/DS as imputation (DRAGEN writes GP), and counting SV records
  (a 5-sample DELLY merge in PGP-HMS had 1.04M SV sites at 93.5% breadth and read as `wgs`).
- `sorted_name_length_pairs_digest` is its own column; `seqcol_digest` stays null without bases.
  Rejected: filling `seqcol_digest` from a names-and-lengths lookup (the public seqcol server holds
  two collections for each of UCSC hg19's and hg38's coordinate systems).
- The classifier and the inference stay internal (`just_vcf.callset`, `just_vcf.assembly`, not in
  `__all__`); the facet columns are the contract. Rejected: exporting them before a consumer asks.

**Shipped 2026-10-22: chip detection** (`just_vcf.chip`; `facets.chip`, `chip_basis`; rules in
docs/SCHEMA.md Decision 5). Stated where the header names a chip: AncestryDNA's `array version`
(V1.0, V2.0), a Final Report's `Content` manifest (kept as `illumina:<manifest>`), Living DNA's
`Genotype chip`. Inferred for 23andMe exports from two features of the rows, each read alone: the row
count and the internal-id profile (share of rows with an `i…` id, and the share of those numbered
below `i1000000`). Measured on 341 PGP-HMS 23andMe exports, by generation:

| Generation | Exports | Rows | Internal ids, share of rows | Ids below i1000000 | rsids in GSA-24v3 / OmniExpress-24 v1.2 |
|---|---|---|---|---|---|
| v1/v2 | 61 | 571,676–595,526 | 0.30–0.56% | none | 0.20 / 0.55–0.56 |
| v4 | 77 | 598,897–612,647 | 7.71–9.72% | few | 0.20–0.22 / 0.55–0.56 |
| v5 | 28 | 631,455–643,535 | 2.69–2.80% | nearly all | 0.92–0.94 / 0.26–0.27 |
| v3 | 166 (2 read unknown, below) | 960,520–1,003,773 | 1.02–1.37% | few | 0.20 / 0.70–0.72 |
| none (1.41M rows, v5-style ids; 1,764–2,459-row extracts) | 9 | | | | |

The overlap columns are an independent check, not part of the rule: only the cluster named v5 is on
the GSA, consistent with 23andMe's v5 being its GSA chip, and the v3 cluster carries the most OmniExpress content.
The gaps the bands sit in are thin in two places: rows 595,526 (v1/v2) against 598,897 (v4), split at
597,000; internal-id share 0.56% (v1/v2) against 1.02% (v3), split at 0.8%. Measured on public files
only; a v1/v2 or v4 export outside them reads unknown, never the neighbour.

Decisions, each with what was rejected:

- Two features must agree. Rejected: the row count alone (just-prs), which cannot tell v1/v2 from v4
  (just-prs put both in one band and named it v4), and its fallback that names any unknown count
  "GSA v3 (estimated)".
- v1 and v2 are one value, `23andme_v1_v2`. Rejected: splitting them on the highest internal id
  (`i4001526` or `i4990307` in build-36 exports), which reflects the download date as much as the chip.
- FTDNA and MyHeritage get no row-count rule. Every FTDNA export of 548,000 rows or more in PGP-HMS is
  either the 2010 Affymetrix layout (548,011 rows, `ftdna_space` and three comma exports) or on
  OmniExpress (98–99% of sampled rsids in its manifest, 680,544–720,449 rows); none is on a later chip,
  so nothing here says what one looks like. Rejected: naming them by row count. *Superseded the same
  day by marker overlap (below), which reads the probe set rather than its size.*
- AncestryDNA is taken as stated. Its V2.0 exports are not on the GSA, where just-prs's chip table puts
  them: 0.26–0.28 of their sampled rsids are in the GSA-24v3 manifest and 0.64–0.67 in OmniExpress-24's
  (V1.0: 0.24–0.26 and 0.64–0.99).
- The chip is a facet column, not a computed function like `vrs_withheld`: it is read once at load,
  from the header and the rows, and does not change as the facet is processed.
- An open vocabulary (`CHIPS` + `is_chip`), stored as `str`. Rejected: a `pl.Enum`, whose dtype would
  change with every vendor release.

Dogfooded through `load` on the 522 PGP-HMS array uploads that sniff as a loadable table (one Final
Report did not load: `TableLayoutError`, its manifest `HumanOmni2.5-8v1_A` therefore unread):

| Chip | Basis | Exports |
|---|---|---|
| `23andme_v3` | inferred | 164 23andMe, 1 rsid table |
| `23andme_v4` | inferred | 77 23andMe |
| `23andme_v1_v2` | inferred | 61 23andMe, 1 headerless rsid table |
| `23andme_v5` | inferred | 28 23andMe, 1 headerless rsid table |
| `ancestrydna_v1` | stated | 24 AncestryDNA |
| `ancestrydna_v2` | stated | 16 AncestryDNA |
| `illumina:GSA-24v2-0_A1` | stated | 1 Final Report |
| `living_dna_sirius` | stated | 1 Living DNA |
| unknown | | 12 23andMe-shaped: 4 of 1.41M rows and 5 extracts (no band), 2 v3-sized whose internal ids are a v3/v5 mix (the features disagree), 1 spreadsheet re-save of 70,000 rows; 103 FTDNA, 2 FTDNA space-separated, 4 deCODEme, 15 Genes for Good, 4 Genos, 2 rsid tables without 23andMe ids, and one each of Color, PLINK, SelfDecode and the rsid CSV (no rule) |

**Shipped 2026-10-22: chip by marker overlap** (`just_vcf.chip.overlap_chip`; SCHEMA.md Decision 5,
`chip`). For `ftdna`, `ftdna_space`, `rsid_result_csv` and a Final Report whose header names no
manifest, the export's rsids are compared with a sample of the rsids of Illumina's GSA-24v3-0 A1 and
OmniExpress-24 v1.2 A1 manifests (every rsid whose number is divisible by 61, applied alike to both
sides; `just_vcf/chip_markers.json`, 187 KB, derived by `scripts/chip_markers.py`, sources in
docs/PROVENANCE.md). Per manifest: coverage, the share of the export's sampled rsids in the manifest,
and recall, the share of the manifest's sampled rsids in the export. A chip family is named, basis
`inferred`, when the export has at least 1,000 sampled rsids, the best manifest's coverage is at least
0.90 and 0.30 above the other's, and its recall at least 0.40; otherwise the chip is unknown and a
warning gives both shares per manifest. *Since 2026-11-07:* recall is over the chromosomes the export
carries and the floor is 200 sampled rsids (the lead's call in the decisions below); the measurements
that follow were taken under the rule above.

Measured through `load` on every loadable array export under the Krypton copy's
`pgp-hms/participants/`, duplicates as uploaded (660 facets; 606 with 61,000 rsids or more, where the
sampled shares are within 0.011 of the full sets'). That corpus is larger than the 341 23andMe exports
the generation bands above were measured on, so the 23andMe counts below are not the same measurement
as that table's. Coverage / recall, sampled:

| Exports | GSA-24v3 | OmniExpress-24 v1.2 |
|---|---|---|
| 57 FTDNA, 680,544–720,449 rows | 0.24–0.25 / 0.26–0.28 | 0.98–0.99 / 0.94–0.99 |
| 3 FTDNA + 2 `ftdna_space`, 548,011 rows (2010 Affymetrix) | 0.15 / 0.13 | 0.33 / 0.26 |
| 43 FTDNA, 15,789–18,091 rows (X chromosome only; 245–270 sampled rsids) | 0.22–0.52 / ≤0.01 | 0.22–0.99 / ≤0.02 |
| 1 rsid CSV (`rsid_result_csv`, vendor unstated), 631,369 rows | 0.84 / 0.84 | 0.36 / 0.32 |
| 1 Final Report, stated `GSA-24v2-0_A1` (half its probes named by position) | 0.97 / 0.52 | 0.41 / 0.19 |
| 28 23andMe v5 (a custom GSA) | 0.93 / 0.92 | 0.28 / 0.24 |
| 271 23andMe v3 | 0.20 / 0.31 | 0.71–0.72 / 0.96–0.98 |
| 25 AncestryDNA V1; 16 V2 | 0.25–0.26 / 0.28; 0.26–0.28 / 0.27–0.30 | 0.64–0.99 / 0.60–0.97; 0.64–0.67 / 0.59–0.63 |
| F3's appended export (`appended_export` facet) | 0.28 / 0.30 | 0.66 / 0.63 |

Outcome on the formats in scope, through `load`: 57 FTDNA `illumina_omniexpress` (inferred); 43 FTDNA
unknown, too few sampled rsids; 3 FTDNA, 2 `ftdna_space` and the rsid CSV unknown, no manifest clearly
holds them; the Final Report keeps its stated chip, and the Omni2.5 one still does not load. No
Final Report on disk names no manifest, so that branch is tested on synthetic rows only. No file on
disk states MyHeritage (the rsid CSV states no vendor).

Decisions, each with what was rejected:

- The value names the family (`illumina_omniexpress`, `illumina_gsa`), not the manifest compared with.
  Rejected: `illumina:InfiniumOmniExpress-24v1-2_A1`, the Final Report spelling: the GSA Final Report
  above states GSA v2 and reaches 0.97 against the v3 manifest, so the overlap does not tell a
  manifest's version from its neighbour's; naming the one compared with would be a statement the
  export never made.
- Coverage, margin and recall all have to hold, recall over the chromosomes the export carries (since
  2026-11-07, below). Rejected: coverage alone, which an extract of a chip passes (a curated list of the
  chip's rsids holds a small part of it on every chromosome it carries); and a
  recall floor of 0.8, which would refuse a report like the GSA one that names half its probes by
  position. The coverage floor sits between 0.72 (23andMe v3 against OmniExpress, a custom chip around
  it) and 0.98 (the FTDNA exports named); the rsid CSV at 0.84 and SelfDecode at 0.80 against GSA sit
  in that gap and read unknown.
- **The lead's call, 2026-11-07: an FTDNA X-only export reads its chip from its own rows.** FTDNA splits
  a Family Finder download into an autosomal file and an X file. The 43 X files on PGP-HMS (15,789–18,091
  rows, every row on X, 245–270 sampled rsids) were refused twice over: by the floor of 1,000 sampled
  rsids, and by recall, since an X file holds about 2% of the whole chip. 39 of them have 0.96–0.98 of
  their sampled rsids in the OmniExpress sample; 4 have their best share under 0.90 (GSA at most 0.52)
  and stay unknown. Measured at merge (ec5d2d7), through `load` on every FTDNA export on PGP-HMS: the 39
  read `illumina_omniexpress`, the 4 stay unknown, and the whole exports' outcomes are unchanged (57
  `illumina_omniexpress`; 3 FTDNA and 2 `ftdna_space` unknown). Recall is now measured over the chromosomes the export carries: a chromosome holding
  at least 0.5% of the export's rows (`chip.MIN_CARRIED_SHARE`; an autosomal FTDNA file's few hundred X
  rows, about 0.14%, do not make X carried, and the smallest autosomes hold about 1.4% of a whole
  export), with each sampled marker's chromosome from the manifest's `Chr` column (`sample_chrom` in
  `chip_markers.json`; `XY` written `X`, unplaced written null and counted in no recall). The floor is
  200 sampled rsids: a binomial 95% interval around a coverage of 0.97 is then about ±0.024, still above
  the 0.90 floor. A reason names the carried chromosomes when they are not every autosome ("recall over
  X, the chromosomes the export carries"). `chip_basis` stays `inferred`. Accepted with it: an export of
  whole chromosomes of a chip now reads as that chip (it did come from it); a curated list of rsids
  across chromosomes is still refused by recall. Rejected: taking the chip of the same subject's
  autosomal export (the earlier plan in the "Left" paragraph below, dropped from it), which writes into
  one facet a value read from another file, a statement the X file never made, and one person's FTDNA
  files can come from two chips (the 2010 Affymetrix layout and OmniExpress); and an X-specific branch
  in the rule: the carried-chromosome recall is one rule for every export.
- A sampled marker list ships in the package. Rejected: reading the manifests at run time from a
  configured path (every consumer would have to fetch 150 MB of Illumina files for one column); and
  the full lists, 1.3M rsids, above what a source tree should carry. 1 in 61 keeps about 10,000 rsids
  of each manifest; the sampled shares stay within 0.011 of the full ones.
- 23andMe stays on its own rule. Rejected: the overlap for every array format: 23andMe's v5 would read
  `illumina_gsa`, hiding the generation the vendor rule names, and AncestryDNA states its version.
  The F3 appended export is not read either (no vendor stated; its shares match AncestryDNA V2's and no
  rule names that).

**Built 2026-12-07, merge 444769d: every GSA and OmniExpress version in the marker overlap** (a builder
for the lead; `just_vcf.chip`, docs/SCHEMA.md "Changes since sign-off"). The nine further manifests on
Illumina's product-files pages, all public with no sign-in, are in `/cache/just-dna-cache/rm381/manifests/`
(docs/PROVENANCE.md), and `chip_markers.json` holds a sample of ten, one per version on GRCh37: GSA v1.0
C1, v2.0 A1, v3.0 A1; OmniExpress-12 v1.0 K, v1.1 C; OmniExpress-24 v1.0 B, v1.1 A, v1.2 A1, v1.3 A1,
v1.4 A1 (1.45 MB, 285 KB before). GSA v3.0 A2 (GRCh38) was fetched and not packaged: its sampled rsids
are A1's. Each family is read through its best manifest (highest coverage, then recall), coverage and
recall from that one manifest, and the margin stands between families. The value stays the family.
What changes: an export within the coverage floor of any version is named, where only GSA v3.0's
and OmniExpress-24 v1.2's counted (`test_an_export_at_the_floor_of_a_later_version_is_its_family`,
unknown on the code before for all eight versions added).
Measured, 1 in 61 rsids: a family's versions share 92-100% of their sampled rsids (GSA v1.0 holds 92%
of v3.0's, v2.0 98%; every OmniExpress version's lie within OmniExpress-12 v1.0's, and the -24
versions share 98-99%), so a margin between manifests would refuse every export.

Measured through `load` on the 108 PGP-HMS exports in the formats the overlap reads (103 FTDNA, 2
`ftdna_space`, the rsid CSV, 2 Final Reports), before and after: **no chip moved**. 96 FTDNA stay
`illumina_omniexpress`: the 57 whole exports are held 99.9-100% by OmniExpress-12 v1.0 (98-99% by v1.2,
the one compared with before), recall 0.96-1.00; the 39 X files 100%, recall 0.89-0.94 over X. Their
best manifest, as the warnings name it, is OmniExpress-12 v1.0 for 84, OmniExpress-24 v1.0 for 7,
OmniExpress-12 v1.1 for 4 and OmniExpress-24 v1.1 for 1: mostly the largest manifest, which holds every
OmniExpress version's sampled rsids, so no statement of version. 7 FTDNA, the 2 `ftdna_space` and the rsid CSV stay unknown: the 2010
Affymetrix layout at 0.34 at best, the 4 X files at 0.23-0.24 against either family, the rsid CSV at 0.85
against GSA v1.0 (0.84 against v3.0 before), under the 0.90 floor. The stated GSA-24v2-0_A1 Final Report
keeps its statement; its rsids are held 100% by GSA v2.0, 97% by v3.0 and 93% by v1.0, the one export
here whose version the overlap does tell apart; the Omni2.5 report still does not load. *Corrected
2026-12-07:* that report's recall against GSA v3.0 is 0.98, not the 0.52 in the table above, under the
code before this change too, so the loader's ids for it changed since 2026-10-22;
`MIN_RECALL`'s docstring says so.

Decisions, each with what was rejected:

- The chip value stays the family. Rejected: naming the best manifest as `illumina:<manifest>`, which
  `probes.probe_set` would read as the chip's own probe set and so mark sites `not_on_chip` from a
  guessed version; and a version vocabulary for inferred chips, which the measurement does not carry
  (the FTDNA exports' best manifest is mostly the largest one, not their chip). Whether the Final Report's
  1.00 against 0.97 is worth a version rule is a question for the lead, with one export to measure it on.
- One marker set per version, not a union per family. Rejected: the union, which raises coverage and
  lowers recall against the thresholds measured on single manifests.
- OmniExpressExome-8 (v1.0-v1.6, public) is left out, not fetched: no chip value names it, and Illumina
  describes it as OmniExpress content plus exome content, so in either family it would likely hold
  OmniExpress exports' rsids; unmeasured. Left with it: GSA v1.0 C2 and v2.0 A2, the GRCh38 copies, not needed for rsids.
- `just_vcf.probes` reads every `*.zip` under `JUST_VCF_MANIFESTS_DIR`, so the GSA v1.0 C1, v2.0 A1, v3.0
  A2 and OmniExpress-24 v1.3 and v1.4 zips now join `resolve_ref`'s indel and SNV catalogs where that
  directory is configured, changing their digest (the bare CSVs do not). Not changed here; reported.

**Left:** more manifests (an Affymetrix one that might place the 2010 FTDNA exports, whatever the rsid
CSV's chip is; *the other OmniExpress and GSA versions are in since 2026-12-07, above*), which could name more of the unknowns above; GRCh36 in
`ASSEMBLY_LENGTHS`, so a build-36 VCF's `##contig` lengths name it (the reference side knows GRCh36's
contig 1 since F9; the header side reads those lengths as matching no assembly); contigs named by RefSeq accession (`NC_000001.11`), which the label
inference does not read yet; gVCF `END` expansion. *Corrected 2026-10-26:* gVCF `END` is read: every
reference block is a `blocks` row with its `INFO/END` extent (docs/SCHEMA.md), and `reference_support` /
`genotype_evidence_at` answer a position from the block covering it, so nothing is left to expand. Unmarked imputation output with read-evidence keys
would read as `wgs`.
*Corrected 2026-10-26:* contigs named by RefSeq or GenBank accession are read. GRCh37's and GRCh38's
primary accessions map to canonical `chrom` (`contig_names.PRIMARY_ACCESSIONS` in
`schema.CONTIG_ALIASES`, 33b44d9, merge cec1831, 2026-10-23), so `infer_assembly` reads their lengths.
*Corrected 2026-10-26:* GRCh36 is in `ASSEMBLY_LENGTHS`: NCBI36's 24 chromosome lengths from NCBI's assembly
report for GCF_000001405.12 and hg18's chrM (16,571; the report lists no mitochondrion), both carried in
`assets/` (docs/PROVENANCE.md). No primary length is shared with GRCh37, GRCh38 or T2T-CHM13; the only
shared length is the Yoruba chrM, which never supports a label, so a header with only chrM, or with two
build-36 chromosomes, stays unknown. A build-36 header carrying rCRS reads as conflicting, unknown.

**Answered 2026-10-22: an SNV-only or indel-only split of a genome.** The person: "it can [be
treated as WGS], but with a caveat that ref restoration is additionally gated (needs force)". It
stays `wgs`; `facets.variant_classes` and `content_filter` say what it carries, and
`absence_is_reference` holds its absences back (SCHEMA.md Decision 4). Decisions, each with what was
rejected:

- The assay class stays `wgs` and the cut is its own column. Rejected: a new `callset_type` member
  (`wgs_snv`), which mixes what was sequenced with what was kept and changes the `pl.Enum` dtype.
- The rows decide first, with a residue allowed. Rejected: zero tolerance, which `bcftools view -v
  snps` defeats (it keeps a multi-allelic site with an indel ALT); and the file name first, which a
  renamed or concatenated file defeats.
- `##source=DRAGEN_SNV` is not a filter statement. Rejected: reading it as `snv_only`, as first
  proposed; a PGP-HMS DRAGEN `hard-filtered` upload carries indels under that very line.
- `variant_classes` counts alleles per class rather than listing the classes, so a residue stays
  visible. Rejected: a bare list of names, where one stray indel and a million look the same.
- `sv` is a symbolic ALT or a breakend; a deletion written out base by base is an `indel` at any
  length. Rejected: a 50 bp cut-off, which would split one caller's indels across two classes.
- The helper answers at facet level and says `None` for `blocks`. Rejected: answering per position
  here, which belongs with the materialising function that does not exist yet.

Dogfooded 2026-10-22 on PGP-HMS (hu1C1368, hu6ABACE, huBE0518) and one local DeepVariant genome:
each `.snp.` half is `wgs` + `snv_only` (rows), `absence_is_reference` `None` for `snv` until forced
and `None` for `indel` either way; the unsplit DRAGEN and DeepVariant genomes have no filter and
answer `True` for `snv` and `indel`, `None` for `sv`; a `.snp.` half reached under a name saying
`.indel.` keeps `snv_only` from the rows, with one warning quoting the word.

**Built 2026-11-06: an indel-only genome half reads `wgs`** (the lead's call, for the person's veto;
`just_vcf.callset.classify`, docs/SCHEMA.md Decisions 4 and 5). It read `callset_type` null: four
PGP-HMS indel halves of 0.32M–1.05M ALT alleles did, and the two DRAGEN ones reach 91% of the span
with 953,506 and 958,046 sites, just under `MIN_WGS_SITES`. A facet whose `content_filter` is
`indel_only` now reads `wgs` at `MIN_WGS_INDEL_SITES` = 116,000 sites and the usual 75% breadth. The
floor keeps the ported one's ratio: 1,000,000 is 4.3x below the smallest genome just-dna-lite measured
(4.3M sites), and a genome carries 0.5–0.6M indels (1000 Genomes), so 500,000 / 4.3 = 116,279, rounded
down. The reason for the person's veto: the label says what was sequenced, the filter says what was
kept, and only the filter gates absence, so the label adds information without letting absence read
as reference. `absence_is_reference` stays `None` for its indels without `force=True` and for `snv`
and `sv` with it. Decisions, each with what was rejected:

- The filter is decided before the type, in every loader (the VCF and key=value loaders decided it
  after), and `classify` takes the facet's own `content_filter`. Rejected: reading the indel share
  from the class counts inside `classify`, a second rule beside the filter's that could disagree
  with it.
- Breadth is unchanged and keeps an exome cut to its indels out (it reads as its sites and
  clusters, never `wgs`). Rejected: a breadth of its own, which nothing measured asks for (91% on the DRAGEN halves).
- An SNV-only or SV-only facet keeps the 1,000,000 floor. Rejected: one floor for every filtered
  facet, which would move an SNV half's reading.
- The panel reads that took `absence_means = weak_reference` (and `reference`) as reference at every
  absent SNV site, `site_genotypes` and somalier's `--unknown`, now ask `absence_is_reference(facet,
  "snv", force=True)`, so an indel half's silence at an SNV site, a class it cut, stays unknown.
  Rejected: leaving them on `absence_means`, which would have read every absent panel site of an
  indel half as hom-ref the moment the half read `wgs`; and dropping `force`, which would change an
  SNV half's ancestry and relatedness, a separate question.

Not changed: `person_karyotype` runs its whole-genome thresholds on a facet that reads `wgs`, an
indel half now included, though they were measured on unsplit genomes. A genotype table's classes are
not counted.

