# Changelog

What shipped, newest first. Cross-repo integration changes made on our side are recorded here too.

## Unreleased

- **The changelog is assembled from fragments, so branches never edit it** (the lead's scaffolding work).
  A change's entry goes to `docs/changelog.d/<ITEM>.md`, and `scripts/changelog_fold.py fold` inserts every
  fragment at the top of `## Unreleased` on `main` and removes the fragments it folded. Measured before the
  change: of the 156 merges in the three weeks to 2027-01-01, 79 had both sides editing `docs/CHANGELOG.md`.
  Shown on a throwaway repository: two branches that each add an entry the old way conflict on that one file,
  while the same two branches' fragments merge clean. Repository machinery only; nothing in the package changes.

- **just-dna-lite's ancestry answers for the two public genomes, beside ours** (RM397, first part). `scripts/ancestry_lite_comparison.py`
  runs every method on one genome; docs/ANCESTRY_PANELS.md has the table, each difference with its reason, and which of our
  functions replaces which of just-dna-lite's. The leading group agrees everywhere but one: our European panel has no
  Ukrainian reference people, so that genome falls between two groups. Our own panel's "fits none" cut lets both people
  pass where just-dna-lite's flags them (RM408); on its panel, with its numbers, ours flags them too. Documents and a script only.

- **`f4_ratio` refuses a file that lacks many of the person's reference sites, where it answered** (RM406). Its check for a
  variants-only file (RM404) predicted the reference sites from the mean of the four groups, three of which are archaic people
  and a chimpanzee: AADR's living people read whole gave 1.56 times the prediction and more, so a file lacking half still
  passed. It now predicts from the baseline group alone. On two public genomes written as gVCFs with a quarter and with half of
  their reference sites, both are refused, where the ratio had moved by 0.007 to 0.016; whole files and files lacking sites
  whatever the genotype answer as before. The other side of it: a complete gVCF with a few silent sites, of a person with a
  large share of the source's ancestry, can be refused too, and the detail says so. Patch.

- **A VCF whose header declares `INFO/END` or `INFO/SVTYPE` as a list loads, and a record writing several values there has
  them left out** (RM407). Under `Number=.` polars-bio gives such a key as a list, and `load` ended in polars' own
  `InvalidOperationError` for END. A list of one is now read as its value, as `Number=1` would give it, for each INFO key
  the loader reads as one value (END, SVTYPE and just-vcf's own `JUST_VCF_EVIDENCE`). A list of several is no single value:
  it is unread, with a warning counting the records. For SVTYPE that changes a reading: `SVTYPE=DEL,CNV` gave
  `sv_type` `DEL` without a word and now gives null. The specification reserves both as `Number=1`, and no real file
  with either shape has been met. Patch.

- **A VCF load reads its file twice where it read it three times, and looks for nothing in columns the header does not
  declare** (RM403). A mixture over a whole genome took 33 minutes on a busy machine, and three quarters of that was
  `load`, not the mixture. Two things in it did no work. The blocks frame's sink parsed the whole file again to write
  no row, for a file whose first pass had already found no reference block: `to_rows` now hands such a file an empty
  blocks frame. And the first pass counted out-of-range, misfit and unreadable values of keys the file does not
  declare (HQ, GP, PSL, SVLEN and others), columns of nulls polars still walks a list at a time: a count that needs an
  absent column is now the 0 it always was (`loaders.vcf.ZERO_WITHOUT`), and `hq`, `gp` and `dosage` are nulls without
  the arithmetic where nothing feeds them. Loading a public DeepVariant genome (Zenodo 18370498) took 190 s of CPU and
  now takes 118 s, at two threads. No row, warning, count or spill byte changes. A gVCF still reads its file three
  times. The VCF Zarr loader gets the first of the two only. Patch.

- **`group_mixture`'s fit runs at one BLAS thread** (RM403). A round of the fit is a dozen matrix-vector products of a
  few hundred microseconds, and between them each further OpenBLAS thread spun for the next: on that genome and
  250,292 sites the fit took 61 s of CPU at two threads and now takes 22 s. The bootstrap's replicates already ran at
  one thread (RM307); the fit before them now does too, and it works each point's site probabilities and the other
  allele's frequencies out once instead of two or three times. The shares, the likelihood and the number of rounds
  are, to the last bit, what the old fit gave at one thread. At more threads the old fit's last digits moved with the
  number of threads (by 7e-6 of a share at most in the cases tried), and now they do not. Patch.

- **A person of a population `1000g` holds is flagged as outside it about once in 125** (RM401). The panel's own people held
  out in 20 folds: 20 of 2,504 past `DEFAULT_DISTANCE_CUT` (1.3), PEL most often (7 of 86), ACB and ASW together 3 of 145,
  17 of the 26 populations never. The leave-one-out ratio on stored coordinates, which RM390 went by, overstates it: of 273
  people it flags, 20 are flagged when held out. The cut is unchanged. Table, intervals and limits in
  docs/ANCESTRY_PANELS.md, "Held-out people"; `scripts/ancestry_flag_rate.py` measures it. `scripts/ancestry_aadr_held_out.py`
  now draws each person's removed sites from the seed and their id, and its figures with 60 % of sites removed are re-run
  under five seeds: still nobody held out is flagged. No library code changes.
- **`loaders.pgen_records.read_alt_copies(..., follow_ld=True)` reads LD-compressed records too** (RM401). Such a record
  is a difflist against the nearest earlier one that is not LD-compressed, so reading it costs one more decode, not
  the unbounded walk the module first claimed. Off by default: without it such a record is refused as before. A panel
  that chooses its own sites can do without them, one whose sites are given cannot: of the 112,166 HGDP+1kGP rows at
  the `1000g` and `hgdp_1kg` panels' positions, 22,103 are LD-compressed. A base with two ALTs serves too, since
  only its main track counts.
- **`pgen_records.read_index` skips the provisional-REF flags a `.pgen` may store after each block** (found reading the 0.3.0
  batch). It did not, so in a file of more than 65,536 variants storing them, every record from the second block on was looked for in
  the wrong place. An index whose blocks do not meet is now refused (`index_inconsistent`). Never in a release.
- **A row of another REF at a panel site is unknown, where it was read as the panel's allele** (RM405). A released
  reading changes. `site_genotypes.read_site_genotypes` met a panel's site by contig and position and never read the
  row's own REF, so at an indel site a row spelled against another reference was read as the panel's pair of alleles.
  A hom-ref deletion, `AT` > `A` `0/0`, at an `A` > `AT` panel site spells both its haplotypes `AT`, which is the
  string of the panel's effect allele, and read as **two copies of the panel's insertion** — the opposite of what the
  row says; the same row's `0/1` read one copy and its `1/1` zero. The row and the site disagree about what the
  reference is there, so the row's alleles are not the panel's: such a site is now unknown, never a copy count
  (charter invariant 9), with a reason of its own, `SiteBasis.PANEL_REF_MISMATCH` (`panel_ref_mismatch`), counted as
  `SiteDosages.n_panel_ref_mismatch` and reported by every estimate as `AncestryEstimate.n_sites_panel_ref_mismatch`
  (`CountsEstimate` too), and named in the per-estimate log line. Only the row's spelling is compared, not an
  equivalence: at one position a row's haplotype strings come from its own REF and ALT, so a row spelled another way —
  the same insertion against one more reference base, a differently trimmed or left-aligned allele, a symbolic ALT, a
  `*` — already named no panel allele and was already unknown, and normalizing two spellings together would need the
  reference sequence, which a panel site does not carry. A row that states no REF at all (an array export before
  `resolve_ref`) is read from its haplotype letters as it always was, and a row whose REF states no base keeps
  `ref_unstated`. What a caller sees instead: on a panel holding indels — Privé's does — some sites that carried a
  count now carry none, so `n_sites_observed` falls, `n_sites_panel_ref_mismatch` rises, `n_sites_used` and
  `coverage` fall, and a proportion computed from those sites moves. Where the panel's two alleles and the row's REF are each one
  base (A, C, G or T; an `N` is none) the REFs need not agree: a one-base haplotype is the base carried there, whichever allele is called REF. So an
  SNV-only panel's reading is unchanged, a site whose reference allele is not the assembly's included (Privé's
  reference has 252). Touches `just_vcf.site_genotypes`,
  `just_vcf.ancestry.sites`, `ancestry.prive`, `ancestry.pca`, `ancestry.frequency`, `ancestry._counts_reading`,
  `ancestry.result`, and through `read_site_genotypes` also `just_vcf.relatedness`, which reads only sites with a
  count and so loses those sites. Released in 0.2.2 and therefore in every ancestry estimate made over a panel
  holding indels. Minor (a new optional field; the changed reading is pre-1.0 and said here).

- **`infer_ancestry` and `prive_proportions` now decline where they answered before: a file that lists only a person's
  variants and does not say what its silence means (an exome, a lifted genome, an imputed file without its `0/0` rows, a
  callset of unknown type) gets `carriers_only`, no group and no shares** (RM404). Instead, give the file with its `0/0`
  rows or a gVCF, or state what its silence means (`load_rows` with `absence_means="weak_reference"` and `variant_classes`) where you know the
  sites left out were looked at; estimate a lifted genome before its lift. Released versions through 0.2.2 read such a
  file only where the person carries `alt`, leaned towards the group that carries it more often, and 0.2.2 gave no sign of
  it. On real public files: GIAB's HG002 lifted to GRCh38 changed broad group on `hgdp_1kg` and kept it on `1000g`;
  exomes read too few sites for `infer_ancestry`, and the three compared kept their
  group in `prive_proportions`, shares moved by 0.08 to 0.20. In a made-up worst case, two close groups of which one carries `alt` 8 % more often, they named the wrong one for
  18 and 20 of 20 people. Files that write their `0/0` rows, gVCFs whose reference
  blocks reach the panel's sites (Genos' exomes do not, and are declined), arrays and
  whole genomes whose silence reads as reference answer exactly as before. A `consensus` whose every estimate is unknown
  for this reason says `carriers_only` too, not `no_estimates`. The check is RM395's, now read by all six estimators,
  and its cut, 85 % of the reference sites predicted, is measured (docs/ANCESTRY_PANELS.md, "Files that list only variants"): files to refuse gave 0.000 to
  0.037, and complete files 0.877 or more at the fewest sites an estimator answers from. A wrong answer in a released function corrected.
  It also declines a gVCF with `<*>` on some records only (just-dna-lite's issue 72), whose variants alone pass the coverage
  floors, while under about three in five of the person's reference sites have a block; tests pin that for every estimator, and that
  a gVCF lacking sites whatever the genotype answers. At a cut of 75 % GIAB's HG002 with half of them written was answered with the
  wrong broad group on `aadr_ho`; at 85 % no file measured was, though a population's name still moves for some that pass. Where so
  few sites are read that chance alone reaches under 85 %, only a shortfall beyond three standard deviations of it is refused, or a share under a quarter, which only a list of variants shows.
- **A distance-weighted vote on a reference-PCA panel, and gates over estimates: `just_vcf.ancestry.vote_ancestry`,
  `reads_as`, `parents_one_population`, `every`** (RM396, D21 step 4, D24). `vote_ancestry` reads a panel of the
  just-prs layout on up to 30 axes instead of the 10 `infer_ancestry` reads, whitens them by the pooled
  within-population covariance of the panel's own people, lets the nearest of them vote each weighing one over one
  plus its squared distance, divides the log shares by one temperature and reports probabilities; populations a
  panel says it cannot tell apart are added into one label (its `label_merges`), and the whitened distance to the
  nearest population centre says when a genome is close to no group of the panel at all (`fits_a_group`, beside
  `within_panel`, Kleene: None where no cut holds for that panel). The temperature and the cut belong to a panel and
  this method together and ride in the panel's `fitted`, read by the same rule a counts panel's are
  (`ancestry.fitted.fitted_setting`, now shared by both kinds of panel); with none stated the temperature is 1.0 and
  there is no cut, because just-dna-lite's 0.4467 and 7.68 hold for its own panel alone. **`infer_ancestry` is
  unchanged**: this is an added reading, method `pca_weighted_vote`, and the two give different numbers by
  construction. The gates answer yes, no or unknown over estimates another method has already made, with a reason
  token: `reads_as` sums the shares of the groups outside the part of the world a method describes (and, apart, of
  the ones next door, because a southern European carries a quarter of a Middle Eastern group),
  `parents_one_population` reads an `AncientMixture`'s `heterozygosity_excess`, which is what sees a child of
  parents from two populations where the mixture's own fit distance does not, and `every` combines them the Kleene
  way. **A gate over an estimate that did not answer is unknown, never no**, and a group the shares do not name is
  unknown, never a share of 0; nothing runs a gate by itself, which gate a page applies staying the application's.
  Both read a facet through `ancestry.sites.site_dosages` and refuse a file that lists the person's variants and
  does not say what its silence means through the shared `carriers_only` check (`carriers_only`, RM395/RM404).
  Ported from just-dna-lite's `ancestry/fine.py` and `ancestry/compute.py` under MIT (D22, docs/PROVENANCE.md);
  their model file, panel download, record store and hardcoded group names stayed behind.
  `just_vcf.ancestry.calibration` fits such a temperature and measures how well it holds —
  `fit_temperature` (a golden-section search on the log of the temperature, no random start),
  `mean_log_loss`, `accuracy` and `calibration_error`, the expected error of the leading probability — over
  score matrices a caller has already computed, so the same four serve the vote and `classify_frequency`
  alike. `vote_reading` is the vote's whole arithmetic over one genome's dosages and `genotype_log_tables`
  with `group_log_likelihoods` the classifier's, both public, so a calibration run fits on the numbers the
  library itself makes; `panels.restate_fitted` and `pca.restate_fitted` put a measured number back into a
  panel already on disk, changing nothing else about it (a counts panel's `content_sha256` is recomputed, so
  it still checks out; a panel `load_panel` refuses is refused before anything is written, and a method stated
  twice is refused in either kind of panel). `fit_temperature` refuses an answer at an end of its bracket. A
  panel's fitted temperature and cut are read only at the axes, neighbours and resolution they were measured at;
  at others the temperature is 1.0 and there is no cut. `parents_one_population` has no default limit and answers
  unknown (`no_limit`) without one. A `consensus` reads the vote's `fits_a_group` as it reads `within_panel`, so a
  vote close to no group is set aside beside one within its panel's range. Minor.

- **The HGDP+1kGP panels state the numbers they are fitted with, measured on 329 people they have never
  seen** (RM396 item 2, `scripts/ancestry_calibrate.py`). RM402 holds a tenth of each region out of every
  panel it builds; those people are read again out of the `.pgen`, the 329 are split by sorted IID into a
  fitting half of 165 and a reporting half of 164, and every figure is given on the half it was not fitted
  on. A new reference-PCA panel, `hgdp_1kgp_pca` on GRCh38, is built from the 3,001 counted people alone
  (48,711 sites, 71 populations, leave-one-out broad-group accuracy 0.9933 against the installed
  `hgdp_1kg` panel's 0.9940), because the installed one holds all 329 and a temperature fitted on it would
  be fitted on people who shaped its axes. The vote takes temperature **0.553** and a distance cut of
  **7.008**: on the reporting half the calibration error falls from 0.401 to **0.062** and the log loss from
  1.351 to 0.787, with top-1 0.768 and the broad group 0.982 — top-1 cannot move with a temperature and does
  not. `classify_frequency` takes temperature **3,299** with a prior of **2** alleles on `hgdp_1kgp_world`
  (top-1 0.945, calibration error 0.055 to **0.034**) and **199** with a prior of **100** on
  `hgdp_1kgp_europe` (top-1 0.886, 0.114 to **0.069**); its untempered loss of 38 and 62 nats is what a
  log-likelihood summed over a quarter of a million linked sites does, which is why the default of 1.0 only
  orders the groups. just-dna-lite's own vote on its own panel and 3,329 people reads 0.868, 0.994 and 0.024
  with a temperature of 0.4467 and a cut of 7.68: the two fitted numbers land close, the three measures do
  not, and the reasons that can be supported — a different site list with no LD pruning, and 164 people
  against 3,329 — are in docs/ANCESTRY_PANELS.md, with what is only supposed marked as such. No panel is
  committed or shipped. Minor.

- **A frequency classifier and a group mixture, on a panel of the RM393 layout: `just_vcf.ancestry.classify_frequency`
  and `group_mixture`** (RM394, D21 step 2). The classifier gives the likelihood of a facet's genotypes under each
  group's allele frequencies, a small group's counts shrunk toward the mean of all of them by a prior worth so many
  alleles (`prior_alleles`), the summed log-likelihoods divided by one `temperature` and turned into probabilities over
  any subset of the panel's groups. It reads the groups' sample sizes, so a panel of bare frequencies is refused with
  `frequencies_only` and no n is ever assumed. A file read almost only where the person carries ALT (an exome, a lifted
  or an imputed file, whose silence is unknown) is refused by both with `carriers_only`, RM395's check, now shared by all
  four estimators: such a reading leans towards ALT, and named the wrong one of two close groups for 16 of 20 people
  before it (docs/ANCESTRY_PANELS.md). The mixture fits maximum-likelihood shares over the panel's fixed
  frequencies (supervised ADMIXTURE's model, EM with SQUAREM), with a block bootstrap over stretches of the genome for
  the errors and the percentiles, and the same shares summed over the broad groups the panel folds its groups onto,
  each interval from the draws summed within each draw. Both read the facet through `ancestry.sites.site_dosages`, with
  `exclude_regions`, so the facet's own `absence_means` is the one absent-site rule; both answer unknown with a reason
  (`too_few_sites`, `frequencies_only`, `no_group_data`, `assembly_unknown`, `assembly_mismatch`); both are
  seeded and deterministic, and say which panel, which version and hash, and which fitted numbers they used. Ported
  from just-dna-lite's `ancestry/european.py` and `ancestry/mixture.py` under MIT (D22, docs/PROVENANCE.md); its
  restoration gates, hard-region mask, model files and the Fisher errors stayed behind. A share is always "like this
  reference group", never a statement of descent. Minor.

- **Counts panels built from the real sources, and a reader that can make them: `just_vcf.loaders.pgen_records`,
  `just_vcf.ancestry.hgdp`, `just_vcf.ancestry.aadr_sources`** (RM402). polars-bio reads a PLINK 2 fileset one sample
  at a time and parses the whole `.pvar` at every registration (472 s and 5.1 GB for one sample of HGDP+1kGP; a
  registration naming all 3,942 did not finish in 35 minutes), so `pgen_records` reads the `.pgen`'s own record index
  and seeks to the records a panel asks for, decoding each for everybody: 265,272 sites for 3,001 people in 368 s.
  It refuses an LD-compressed record with that reason, never a guess, unless asked to follow it to its base
  (`follow_ld=True`, RM401); every representation is checked against what polars-bio reads from the same bytes. On top of it,
  four panels of layout version 1: `hgdp_1kgp_world` and `hgdp_1kgp_europe` (GRCh38) and, from AADR v66.p1's 1240K
  files, `aadr_ancient_sources` and `aadr_archaic` (GRCh37, nothing lifted). The group and site rules are ported from
  just-dna-lite (D22, docs/PROVENANCE.md). `ancestry.aadr._sites` became `aadr_sites`, shared between the builders.
  **No panel is committed or shipped**: the sources' terms are unreviewed, and each panel says so with
  `licence_reviewed` false. `ancestry.panel_lift.lift_counts_panel` carries a counts panel to another assembly with
  this repository's own `lift_positions`, dropping a site that does not lift, crosses a chromosome, lands on the
  minus strand or collides, and turning a group's `ac` into `an - ac` where the target's base is the old `alt`; the
  new panel's `parameters` say what the lift lost. On the lifted GRCh38 panels the public genome of Zenodo 19487816
  gives a Neanderthal share of 0.0209 ± 0.0033 and six held-out Yoruba give 0.000 ± 0.002. Counts, timings and the
  first results are in docs/ANCESTRY_PANELS.md. Minor.
- **A genome's shares over ancient source groups, and an f4 ratio: `just_vcf.ancestry.ancient_mixture` and `f4_ratio`** (RM395). Both
  read a facet against a counts panel (`load_panel`) through `site_dosages`, `exclude_regions` included, and are ported from
  just-dna-lite (D22, docs/PROVENANCE.md). `ancient_mixture` gives least-squares shares with each source's sampling noise taken off,
  their intervals, and a distance above which there are no shares (`no_fit`). `f4_ratio` gives one share with a block jackknife's
  error, for a Neanderthal share or any other four groups. Each answers in a type of its own (`AncientMixture`, `F4Ratio`), unknown with
  a reason: a panel of bare frequencies, a missing group, too few sites or stretches, a file that lists only variants and does not
  say what its silence means. A share means "like this reference group". No panel ships, and none is built from real data yet (RM402).
  just-dna-lite's published numbers are not reproduced yet, since its panel files are not on this machine; its code and ours agree on
  made-up data (docs/ANCESTRY_PANELS.md, "Shares over ancient sources, and an f4 ratio"). Minor.
- **An estimate that read a filtered genome's silence as reference names the facet** (RM400). A panel read takes the
  silence of a whole genome cut to its SNVs (`content_filter = snv_only`) as reference by passing `force=True` itself, and
  nothing told the caller. The reading stays; `AncestryEstimate`, `Relatedness`, `RELATEDNESS_FRAME`, `PEDIGREE_CHECKS`
  and `SiteDosages` gain `filtered_absence_facets`, the ids of such facets with at least one absent site read so. An uncut
  genome, a gVCF's reference blocks, and a cut genome that wrote every site read get none. An ancestry `consensus` names those
  of every estimate it was given. `same_person` answers a bare True, False or None and cannot say it (`relatedness` does),
  and somalier's rows leave it null. No value changes. Minor (added fields and columns).
- **A region file reaches every estimate read at a panel's sites** (RM398). `infer_ancestry`, `prive_proportions`,
  `relatedness`, `pairwise_relatedness`, `same_person` and `check_pedigree` take `exclude_regions=`, the BED file
  `site_dosages` has taken since RM392, keyword-only and `None` by default. The panel sites it took away are counted in
  the new `AncestryEstimate.n_sites_excluded_region` (0 without a file) and in a new column of that name, last, on
  `RELATEDNESS_FRAME`, `Relatedness` and `PEDIGREE_CHECKS` (null where a pair was not compared). A file covering too much
  of a panel gives `too_few_sites`, unknown, and an ancestry estimate's `detail` says how many sites it took. Without a file no
  existing value changes. `just_vcf.somalier` does not take one. RM394's and RM395's four estimators carry this count and
  RM400's `filtered_absence_facets` too. Minor (added arguments, fields and columns).
- **An ancestry panel has one documented file layout, layout version 1: `just_vcf.ancestry.load_panel`,
  `write_panel` and `build_counts_panel`** (RM393). A metadata JSON and a parquet of sites, with each group's allele counts
  (`ac_`, `an_`), or its frequency where the source publishes no counts, or PCA loadings; the reference people's
  eigenvectors in a file of their own. The metadata has the assembly, method, parameters, sources with their licences, the
  numbers fitted per method, and per group the source's spelling, a token, the broad group (just-dna-compiler's column
  names; an empty broad group means none and is never guessed) and the source's own broader label (`source_group`, for every
  group or for none), so `hgdp_1kg`'s `MID` people keep a name. With reference people, an axis whose loadings or people's
  numbers are not of unit length within 1e-6 is refused (`not_unit_length`): rows lost or another scale would place a genome
  wrongly with nothing said. Hashes cover the content, equal on both polars majors.
  `load_panel` refuses what does not hold with a reason (`PanelRefused`), and with a reference store finds swapped
  alleles. `AncestryPanel.carries_counts()` says, with a reason, whether a method that needs sample sizes can run.
  The layout is agreed with just-dna-compiler and frozen; a file of the draft, version 0, is refused
  (docs/ANCESTRY_PANELS.md, "A panel's files"). `load_pca_panel`,
  `panel_paths`, `PcaPanel` and Privé's reference are untouched, and no panel needs rebuilding. Minor.
- **An admixed person of a population `1000g` holds is not flagged as a rule** (RM390 item 2). Eleven more held-out ACB,
  ASW, CLM, MXL and PUR people were read and placed: with every site read they sit at 0.63 to 1.14, and none passes 1.3
  at any level above the coverage floor. HG01881, the ACB person at 1.68, is the outlier: a mixture with a South Asian
  share the panel holds almost nobody like. `DEFAULT_DISTANCE_CUT` stays 1.3 (errors 34 at 1.2, 26 at 1.3, 36 at 1.4, 55
  at 1.5). Table and limits in docs/ANCESTRY_PANELS.md, "Held-out people". Documentation only.
- **`scripts/ancestry_held_out.py` draws each person's removed sites from the seed and their IID** (RM390 item 1).
  `range` and `curve` handed the draws out in the roster's IID order, so reading one more person redrew everyone whose
  IID sorted after theirs and docs/ANCESTRY_PANELS.md's tables moved with no change to the code. Each person's draw is
  now seeded by the seed and the SHA-256 of their IID. RM348's 50 people re-run with the new draws (docs/ANCESTRY_PANELS.md,
  "Held-out people"): the every-site column is unchanged; with sites removed, over five draws above the floor, 1.3
  flags 21 of 630 held-in placements (25 under the old draws), every one HG01881's, and misses 5 of 420 Middle Eastern
  ones (10); 1.5 flags 14 (15) and misses 41 (40). The cut's order is the same, and `DEFAULT_DISTANCE_CUT` stays 1.3.
  Test: `tests/test_ancestry_held_out_draws.py` (a person's ratio stays put when others join the roster; fails under
  the position-keyed draw and, for its control, under a draw keyed on the seed alone). No library change.
- **The reference PCA has public names in `just_vcf.ancestry`: `DEFAULT_MISSING`, `ReferencePCA`, `build_reference_pca`,
  `project_samples` and `standardize`** (RM391). just-dna-lite's shipped code imports the four besides the constructor
  from the private `just_vcf.ancestry._projection`; the public names are the same objects, re-exported. The private
  names stay where they are through 0.3.0 and go only in a release after just-dna-lite has moved off them. The rest of
  `_projection` its tests and scripts reach (`oadp`, `svd_eigcov`, `ref_aug_procrustes`, `svd_online_from_projection`)
  gets no public name, being FRAPOSA's algebra beneath the model rather than the model, and is held in place the same way.
  `tests/test_downstream_imports.py` pins every name just-dna-lite imports from us (RM391's list, read from its import
  lines at bdbfbfd2) where it imports it, as the kind of object it uses, and, from its shipped code (D22), the fields
  it reads off a result and the arguments it passes. Among them are `ancestry.pca.panel_paths` and `project_restricted`,
  `ancestry.sites.facet_of` and `site_dosages`, `assembly.infer_assembly` and `ASSEMBLY_LENGTHS`. Our S10 reply to just-prs counted `panel_paths` and `infer_assembly` among names that can move in
  any release; they hold through 0.3.0 now. Minor.
- **A panel read can leave out sites in regions the caller names** (RM392). `ancestry.sites.site_dosages` and
  `site_genotypes.read_site_genotypes` take `exclude_regions=`, a BED file (0-based half-open, read as 1-based closed;
  `chr1`/`1` and `chrM`/`M`/`MT` mapped as every reader maps them; gzip read through), keyword-only and `None` by
  default, so every existing call reads as before. A site inside a region is unknown whatever the facet shows there,
  `basis = excluded_region`, counted in the new `SiteDosages.n_excluded_region`. just-vcf ships no region file. A
  malformed or missing file is refused. docs/ANCESTRY_PANELS.md ("Absent sites") tables our absent-site rule against
  just-dna-lite's restoration and placement rules case by case, with the decision for each difference (D21 step 1);
  no other reading changes. Minor (an added argument and field).
- **`consensus`'s call is the top of its `gp` as written** (RM388, `CONSENSUS_VERSION` 16). The call was the top of the
  Float64 posterior while `gp` is written in Float32, so where two entries differed by less than Float32 can write,
  `gp`'s own top (the first on a tie, as `genotype_evidence` reads it) was another genotype than `gt`. The most probable
  copies are now taken from the Float32 probabilities, the fewer on a tie (RM387's rule), and `gt`, `gt_alleles`,
  `support.copies`, the votes and `confidence` follow them; `gp` is unchanged, still `list[f32]`. On RM371's minted
  HG002 cuts 100 of 117,887 calls moved on chr22 and 44 of 670,859 on chr1, every one to the fewer copies, and no `gp`
  value changed (docs/GRID_TRIALS.md, RM388; docs/SCHEMA.md "The call is `gp`'s own top" has the options turned down).
  A consensus facet made before has another `facet_id`, and `readings`' spills, keyed by `CONSENSUS_VERSION`, are
  written again with the same values. Patch.
- **The opt-in suites read one GRCh37 and GRCh38 store, `/cache/just-dna-cache/rm381/reference`** (RM389). RM381's store
  was a copy of RM374's with GRCh36 and T2T-CHM13 added: its 265 sequence files and both collections equal rm374's by
  sha256, and no file is in rm374's alone. `test_liftover_chain_edge.py`, `test_liftover_chain.py`,
  `test_masked_reference.py`, `test_pyliftover_oracle.py` and `test_vrs.py` gave the same outcome on both stores, test by
  test, so the extra assemblies change no answer. PROVENANCE, DATA_DIGESTS and METHOD_ATLAS name rm381's store, and
  rm374's copy (3.8 GB with the GRCh37 FASTAs) goes to the person to remove. Data only.
- **`consensus` sums each site's values correctly rounded, and a tie between copies goes to the fewer** (RM387,
  `CONSENSUS_VERSION` 15). A vector's copies and an allele's log posterior were `group_by` sums, added in the order of
  the frame's rows, so `support.confidence` moved in the last bit with the window a site fell in and the thread count,
  and a tie between two numbers of copies (facets saying none, one and two copies at one rate) was read as a tie or not
  by which facet came first. Each sum is now `math.fsum` of the site's own values, which depends on them alone: the
  same in any window and at any thread count, and a tie is read as one and called as the fewer copies (docs/SCHEMA.md,
  "Sums, and a tie between copies"). On RM322's twelve HG002 facets the calls changed at exact ties only, every one now the
  fewer copies: 72 of 117,887 on chr22 and 233 of 670,859 on chr1 (votes at 9 and 16); `confidence` moved by more than
  1e-12 at 3 and 29 alleles, at most 3.8e-11, none past 1e-12 relative (docs/GRID_TRIALS.md, RM387). `readings`'
  `copy_probabilities` may change in the last bit, and its spills, keyed by `CONSENSUS_VERSION`, are written again; a
  consensus facet made before has another `facet_id`. Patch.
- **`consensus` divides a vector's copies by its total on the site's own row** (RM386). The total was joined beside
  each copy, and from a frame of one site polars broadcasts it and divides by its reciprocal, a last bit off: a window
  in which a facet has one graded stated allele read its copies otherwise than the contig. Patch.
- **A long record no longer makes a window as long as itself** (RM386), in `readings` and `consensus` alike. A record
  spanning more than 1,000 positions (`contig_windows._LONG_RECORD`: a structural deletion in `calls`, a long deletion
  spelled out) held back every cut inside it. It now holds a cut back only where an allele it states can be spelled,
  and is handed to each later window it reaches, where a facet's allele inside it reads `covered` from it; it states
  its alleles once, in the window it starts in, which reads blocks to the end of its REF span. The rows, summary,
  pairs, calls and warnings are unchanged at every window size, and `support` but for the last bit of `confidence`
  (below). A long deletion-insertion or MNV still holds back every cut it spans. Patch.
- **`consensus` reads a contig in the windows `readings` reads it in** (RM386). It read each contig whole, every
  parent's graded rows and readings at once. The window helpers moved out of `readings` into `just_vcf.contig_windows`,
  which both read a contig through: each parent's rows graded once and written with its blocks to a working copy (for
  `consensus` a `work_copy` entry under the cache's `readings/`, its files removed when the run ends), the contig read
  a window at a time, cut where nothing a window reads crosses the cut. The calls, rates, facet row and warnings are
  unchanged, and so is `support` but for the last bit of a few `confidence` values, which polars' `group_by` sums move
  with the frame's rows and their order (25 of 117,887 alleles on RM322's HG002 chr22, within 3.7e-14,
  docs/GRID_TRIALS.md RM386); `calls` and `support` are still held whole until the facet is returned, so the windows bound the reading,
  not the result. Over RM322's twelve HG002 facets the peak fell from 3.4 to 1.2 GB on chr22 and from 14.1 to 1.5 GB
  on chr1, whose CPU took 1,335 s against RM385's 3,849 s; the working copy costs 1.2 GB of disk on chr1. Two divisions by a literal became products with the reciprocal, since polars divides a one-row
  column truly and a longer one by the reciprocal: the `confidence` of a contig with one allele, and the spread of a
  block graded by its GQ, may change in the last bit. Patch.
- **`readings` reads a contig in windows of positions, so its memory no longer grows with a contig** (RM385, F46).
  It built each contig's frame whole, about 1.35 KB a row: 28.6 GB on chr1 over RM322's twelve HG002 facets. Each
  facet's rows on a contig are now graded once and written to a working copy, and the contig is read about 500,000
  readings at a time, cut only where no facet's record and no allele's stating rows cross the cut. The rows, their
  order, the summary, pairs and warnings are unchanged (equal to the whole-contig reading on chr22, chr12 and chr1);
  the peak fell from 6.8, 15.7 and 29.0 GB to 1.5, 1.7 and 1.7 GB, and the CPU on chr1 from 3,143 s to 1,373 s. The
  working copy costs disk while a contig is read (1.2 GB on chr1). The spill's parts now hold consecutive windows, up
  to `SPILL_PART_ROWS` rows, not whole contigs; an entry's earlier generation stays beside the new one until
  `clear_cache`. Patch.
- **`DEFAULT_DISTANCE_CUT` is 1.3, was 1.5** (RM348 item 1, on 50 people held out of `1000g`). The rest of the
  HGDP+1kGP read is done, one person at a time: 25 HGDP people of five populations `1000g` holds, 5 1000 Genomes people
  outside both panels (ACB, PUR, PJL, CHS, IBS) and 20 Middle Easterners, whose group it lacks (docs/ANCESTRY_PANELS.md,
  "Held-out people", replacing the 35-person tables: `range` then drew each person's removed sites by their place in IID
  order, so every earlier person drew anew). With every site read 29 of the 30 held in sit at 1.04 or less and the
  Middle Easterners at 1.67 or more, so either cut flags the same people, among them an ACB person at 1.68 whom no cut
  below that spares. With sites removed, over five draws at the levels above the coverage floor (40 to 75 % removed;
  these people read about 90 % of the panel, so 80 % removed is under it), 1.3 misses 10 of 420 Middle Eastern
  placements against 40 at 1.5 and flags 25 of 630 held-in ones against 15, 21 of them the ACB person's: a false flag
  withholds, a miss answers wrongly. The fine population holds at 0.77 to 0.90 to the floor and past it (0.87 with
  every site), the broad group at 1.00, so the coverage floor stays. The figures here with sites removed are from
  RM348's own draws; RM390 (above) keyed the draws by IID and re-ran them (1.3 misses 5 and flags 21, 1.5 misses 41 and
  flags 14), and docs/ANCESTRY_PANELS.md holds the new ones. `within_panel` turns False for an estimate between 1.3 and 1.5 when no `distance_cut`
  is passed. Test: `tests/test_ancestry_range.py::test_the_default_cut_flags_people_the_old_one_let_through` (fails
  under 1.5). Minor (a default's value).
- **A facet reading no more panel sites than the panel's online loadings is withheld** (RM348 item 2).
  `infer_ancestry` projects a facet on the sites it read alone (RM346); with no more of them than the panel's
  `dim_online` (40 at the defaults) their loadings span every one, the target's residual is zero by construction
  and the eigendecomposition rank-deficient, the condition the jackknife already withholds a replicate on (audit
  16). Such a facet now gets `reason = too_few_sites`, its `detail` naming the bound, whatever `coverage_floor` is;
  one site more and it is placed as before. The two checks share one predicate, `pca.spans_kept_sites`. It is the
  projection's bound, not a quality one: on a synthetic panel people reading 39, 40 and 41 sites were placed alike.
  Reachable at the default floor only on a panel of under 200 sites. Tests: `tests/test_ancestry.py` (39, 40 and 41
  sites at a lowered floor; 40 and 41 on a 198-site panel at the default floor), and the jackknife's small panels
  reshaped so a facet reading all their sites still has more than 40. Patch.
- **The opt-in suites read UCSC's hg19ToHg38 chain of 2026-12-15, and the data gone from `/data` is back on `/cache`**
  (RM381). The new edition maps every base as the old one did and joins 121 chains into 29 on hg19 chr10, 8, 2, X, 4,
  17, Y, 19, 9, 1, 16 and 7. One of the joins leaves a one-base gap, at chr2:19,212,422, which RM351's rule reads as
  aligned: a single-base row there lifts through the new edition (to GRCh38 chr2:19,012,647) and stays behind as
  `no_chain_block` through the old. chr21 and chr22 are the same in both. HG002's benchmark, gVCF and plain VCF on those two contigs lift to the
  same rows through either edition, the five opt-in HG002 tests print the same figures, and RM337's chain-edge check
  passes on the whole genome through both, so their runs moved to
  `JUST_VCF_TEST_CHAIN_DIR=/cache/just-dna-cache/rm381/liftover`. A lift through the new edition gets another
  `facet_id`, since the id covers the chain's sha256. Fetched again and checked against each publisher's digest:
  UCSC's `hg38ToHs1`, `hs1ToHg38`, `hg19ToHg18`, `hg18ToHg19` and `hg38ToHg19` chains; the ten Illumina manifests
  `chip_markers.json` was built from; Zenodo's two public genomes. A store at `/cache/just-dna-cache/rm381/reference`
  holds GRCh37, GRCh38, GRCh36 (UCSC's hg18 `chromFa.zip`) and T2T-CHM13, the digest `store-chm13` had. The 1000
  Genomes T2T cuts and the CHM13 dogfood are not on this machine (docs/PROVENANCE.md). Docs and test data only.
- **The cache and the store check each file they wrote before reading it again** (F45, RM381). A bit flipped in a
  parquet file at rest reads back through polars mostly as other rows with no error, and neither polars major writes
  or checks parquet's page CRC. Every spill generation now records each file's size and sha256 in its `result.json`,
  and a run checks them before it reuses the generation: one whose file differs is removed and written again, with a
  warning naming the file. That covers `load`, `rejoin_split`, `resolve_ref`, `normalize`, `mint_vrs_ids`,
  `liftover`, `readings` and `alignment_coverage`. `cache.SPILL_LAYOUT` is 3, so each cached result is computed once
  more. The sweep removes an entry no run has used since, once unused past the grace period; an entry a run writes
  into keeps its layout-2 generations beside the new one until `clear_cache`, as RM377's layouts did. A store's manifest records each facet's four files
  (`StoredFacet.files`), and `Store.loaded()` refuses a facet whose files differ with `StoreDamagedError` (new,
  exported). `loaded(verify=False)` and `person(verify=False)` check the sizes only. A re-add and `migrate_store`
  check the held facets first. `Store.verify()` (new, returning `StoreCheck`, exported) reads every file again and
  reports each facet as verified, damaged or unverified. A file is read for its digest once per process while it is
  unchanged. A store's costs one read at the first `loaded()` (RM322's 10.5 GB store: 106 s cold, 47 s warm, on a
  loaded machine). **Store layout 3**: a store is created at it, and an add moves a layout 1 or 2 store to it. A
  just-vcf that reads only layouts 1 and 2 (every release so far) refuses such a store, since its next add would drop
  the digests. A facet added before layout 3 is read unverified, with a warning naming it. Its digests are never
  filled in from its files as they are now. The digest is read back after the write, so it covers damage at rest or
  in a copy, not a bad first write (docs/PREVIOUS_ISSUES.md F45). Minor.
- **A test runs `just-vcf convert` on a whole genome** (RM383): the smallest RM4's classifier accepts, a gVCF of
  116,006 indels (a genome cut to its indels needs `MIN_WGS_INDEL_SITES`, 116,000, where an uncut one needs a
  million), exits 16 without `--gvcf` and writes with `--drop-no-calls` (`tests/test_cli.py`).
- **`write_vcf` refuses a whole-genome gVCF written without blocks too** (RM383). A gVCF's position outside every
  block is unknown (`reference_support` reads `none`), and RM382's guard did not cover it, since no no-call block is
  involved: written with `blocks=False`, the file reloaded as a whole genome's silence and the position as weak
  reference (`absence`). A facet whose `callset_type` is `wgs` and whose `absence_means` is `blocks` (a gVCF, a CGI
  `var` or `masterVar` file) now raises `NoCallSpansError` wherever the file would hold no block, with or without
  no-call blocks; the error's new `outside_blocks` says so beside `count`. `drop_no_calls=True` leaves them out, its
  warning naming the positions outside every block; `convert` exits 16 unless `--gvcf` or `--drop-no-calls`. The
  guard reads the facet's `absence_means`, never a count of gaps: the positions past a contig's last block and every
  contig with no block are outside them too, and a contig's length is not always stated. Writing the gaps as `./.`
  records was rejected for RM382's reasons (a REF base each; the file then reads as a gVCF). **Breaks** a
  `write_vcf(loaded, path)` of a whole-genome gVCF cut to its reference blocks, which wrote before. A whole genome
  read as `weak_reference` or `reference` writes as before: its silence already reads as reference, and the reference
  blocks a file without blocks leaves out reload weaker.
- **`write_vcf` refuses to leave out a whole genome's no-call blocks where the file would hold no block** (RM382).
  A load of a VCF without blocks reads its silence as a whole genome's, so a no-call span left out by `blocks=False`
  came back as weak reference where the facet read it as no call: stronger than the caller said. On a whole-genome
  facet (`callset_type = wgs`) whose file would hold no block (`blocks=False`, or every block `block_ref_unread`), any
  no-call block left out, its own or a masked span the header does not restate, now raises `NoCallSpansError`
  (`count`). `blocks=True` writes them; the new `drop_no_calls=True` leaves them out with a warning saying what a load
  then reads there. `convert` refuses so with exit code 16 (`ExitCode.NO_CALL_SPANS`) unless `--gvcf` or the new
  `--drop-no-calls`; `somalier_relate`'s own writes pass `drop_no_calls=True`, since somalier reads sites, not
  just-vcf's reading of silence. Writing the spans alone as `./.` records was rejected: each needs a REF base, so a
  resolved facet and its store, and one such record makes the file a gVCF whose silence everywhere else is unknown
  (SCHEMA, "Writing blocks back out"). **Breaks** a `write_vcf(loaded, path)` of a whole-genome gVCF or CGA vcfBeta
  facet, which wrote before: pass `blocks=True` or `drop_no_calls=True`. Facets of any other callset type write as
  before. `tests/test_write_no_call_spans.py` writes two synthetic whole genomes (a gVCF, a CGA vcfBeta) and reloads them.
- **Ensembl 76 to 78's chrY is a second masked chrY** (RM377). Those releases write chrY's two PARs and 78 runs inside
  its centromere model (203,744 bases) as `N`, md5 `a74384b1…`, where 79 to 109 write NCBI's masked chrY; a header
  stating that md5 masked nothing before. Now it masks chrY with those 80 spans (3,304,736 bases), packaged as
  `just_vcf/grch38_ensembl_76_78_chrY_masks.txt` (docs/PROVENANCE.md: measured against release 110; written `N` over
  UCSC's unmasked chrY the spans give that md5). A stated md5 that is a masked sequence's takes that sequence's spans
  whatever the name says, so the analysis sets named beside that chrY md5 mask Ensembl's chrY, not the sets' (it was
  left unmasked, with a warning). Load warnings name the edition whose spans they read. Written out, a contig is
  restated only where the reload masks the same sequence: `write_vcf` restates the 80 spans by the `##contig` md5,
  `write_vcf_zarr`, which keeps no md5, counts them among the blocks it lacks. `ReferenceStore.masked_contigs` lists
  that chrY too. Internal: `masked.masked_sequences`, `Masking.masks`, and `masked_blocks`, `rows_inside` and
  `span_blocks` take or give the masked sequence per contig.
- **The stale-version sweep removes resolve, normalize, VRS and lift results cached before RM375** (RM377). RM375 keyed
  those spills' generations by the store's files too, so no run finds one written before it, yet the entries' manifests
  carried the same versions and the sweep kept them. `RESOLVE_LAYOUT`, `NORMALIZE_LAYOUT`, `VRS_LAYOUT` and
  `LIFT_LAYOUT` go from 1 to 2: an entry no run has used since RM375 is removed by its step's sweep once unused past the
  grace period. An entry a run has written into since keeps its old generations beside the new one until
  `clear_cache` (SCHEMA, "A repaired store does not serve what its damaged state computed"). A cache that ran RM375's
  code computes each such result once more; one from 0.2.2 or before computes it once, as RM375 already made it.

- **docs/ANCESTRY_PANELS.md has RM348's held-out curve on `1000g`** (RM348 item 1, read with RM380's load). 35 HGDP
  people outside the panel's reference samples, 19 of populations it holds: the fine population 0.84 with every site
  and 0.74 from 70 to 90 % removed on the sites read, the broad group 1.00 to 95 %, which keeps the coverage floor at
  80 %. Their distance ratio never reaches 1.2, and the 16 Middle Easterners' never falls below 1.15 (1.42 to 60 %
  removed): the default cut, 1.5, false-flags none of them, and 1.3 is supported too (a choice left to the lead). No
  library change. Superseded by the 50-person read above, whose draws differ.

- **A VCF Zarr store's kept key of a fixed Number above 1 comes back declared as written** (RM380, RM369 item 8). Such
  a key gets a dimension of its own in the store, as a key of `Number=.` does, so `load(store, keep_fields=...)`
  declared it `.`. `write_vcf_zarr` now records the count in the array's `.zattrs` (`just_vcf_number`), and the loader
  reads it back; a store another tool wrote, without it, still reads `.`, never a count guessed from the width. The
  test fails on the code before. Patch.

- **A lifted single `0/0` record no longer becomes a derived variant** (RM378, D17, amending D9; `LIFT_VERSION` 27).
  A single-base `0/0` record with no ALT over a base the target writes otherwise stays behind as
  `ref_call_mismatch_after_lift`, a new reason in `UNLIFTED_REASONS`, counted in `Lifted.reasons` and the warning per
  reason, where RM355 wrote the variant it implies, marked `ref_block`. On GIAB HG002 (Illumina's 2014 gVCF, chr21
  and chr22, to GRCh38) GIAB judges 12 of the 31 such rows and 1 agrees; `ref` blocks' bases, 341 of 341 judged
  agreeing, still derive, and the derived-row warning now counts them alone. The two neighbouring cases that rest on
  a single `0/0` record stay as they were: a `0/0` naming an ALT that gains the target's REF (marked `ref_block`)
  and one whose target base is its ALT (swapped to `1/1`, `assay`). HG002's public files hold no `0/0` record
  naming an ALT, so neither could be measured (SCHEMA, "Lifting" step 3a). **Values change** on RM355's unreleased
  output: those rows leave the lifted facet, and every lifted facet's `facet_id` moves with the version.
  `tests/test_liftover_derived_hg002.py` asserts the records stay behind and counts the caller's call there by FILTER.

- **`scripts/ancestry_held_out.py curve` votes a panel's own reference sample with that sample left out** (RM348).
  The HGDP people of HGDP+1kGP are reference samples of `hgdp_1kg` (all 45 chosen), so their vote counted
  themselves; the first line now says how many people are the panel's own, and that the panel's factors still hold
  them, so on such a panel the curve is not a held-out one. On `1000g`, which holds none of them, nothing changes.
  A person's own population label now counts beside the ones `--population-map` names: the map replaced it, so on
  `hgdp_1kg`, which holds both HGDP's `Yoruba` and 1000 Genomes' `YRI`, an HGDP Yoruba placed among HGDP Yoruba
  scored wrong (31 people at 0 % removed: 0.48 before, 0.68 after). No library change.

- **`scripts/ancestry_held_out.py read` resumes across shard counts** (RM348). It skipped only the people its own
  shard's log named, so a run with another shard count read again everyone the other shards had read; it now skips
  anyone any `read.*.tsv` in the output names. No library change.

- **A `.pvar.zst`'s header is read** (RM380 item 3). A zstd-compressed `.pvar` (told by its magic bytes) had its
  header skipped, so a fileset like the PGS Catalog's HGDP+1kGP release, whose header carries GRCh38's `##contig`
  lengths, loaded with no build. Its head alone is now decompressed through polars (`scan_lines`, on both majors) and
  read by the same rules as a plain `.pvar`'s: HGDP+1kGP's facets get `assembly_label` GRCh38 (inferred from the
  lengths, though the header names `chr1` above rows named `1`), `header_contigs` and the digest, and a male's X and Y
  are read haploid outside GRCh38's PARs instead of along the whole of X. Its INFO column is read only where the header
  declares END, SVLEN or an imputation quality, since reading it decompresses the rows once more (HGDP+1kGP declares
  none; a warning says so). A head that is not UTF-8 text stays unread, with a warning; a stream cut short before
  its head ends (polars-bio cannot read it either) is refused with `PgenFilesetError`. **Values change** for such
  facets' build fields and their males' X and Y PAR rows. Patch.

- **A `pgen` load parses the `.pvar` once, and leaves no table registered** (RM380 item 1, P34). polars-bio's
  `scan_pgen` keeps its scan-time table registered (so `pb.sql` can query it) and registers and parses the `.pvar` again
  at every collect, so each of the load's two passes held two parsed `.pvar` tables, and the scan's stayed registered
  after the load. The load now registers the fileset once under a name of its own (`pb.register_pgen`), reads both
  passes through `pb.sql`, and drops the table when it ends, failed or not (`loaders.pgen.registered`). Measured on
  polars-bio 0.37.0 (the lock), two threads, peak RSS plus swap above the import for the load's two passes: 286 to 156
  MB on 1.2M synthetic variants, 922 to 488 MB on 5M, at half the CPU (12.5 to 6.8 s); the rows come in the same
  order. Loading samples one after another in one process no longer leaves a parsed `.pvar` behind each (about 350 MB
  each at 5M variants without the drop). On the 84M-variant HGDP+1kGP release, the fileset counted with no genotype
  read (P34's floor) peaked at 5,069 MB RSS plus swap in 158 s (166 s CPU, four threads), where `scan_pgen`'s count
  peaked at 9,381 MB in 1,328 s (498 s CPU, two threads, a loaded machine). No value changes.

- **A restricted `pgen` load no longer holds the scan's strings until its rows are written** (RM372). A kept row is
  a slice of polars-bio's batch, and its strings still point into that batch's buffers, so the working sink, which
  held kept rows until a row group of 200,000 filled, held every batch they came from. One HGDP+1kGP person peaked
  at 15,759 MB before it, against 9,381 MB for the scan alone; with this fix and RM380's single registration it peaks at
  5,377 MB (1,257 s CPU, where it took 1,811 s), and a whole-fileset load of the same person at 6,511 MB (2,330 s CPU). The restricted load's working parquet now flushes every 4,096 rows
  (`pgen.RESTRICTED_ROW_GROUP`). On 5M synthetic variants at 50,000 sites the load peaks at 917 MB, where it peaked at
  1,255 MB (the whole load: 1,593 MB). No value changes.

- **`scripts/ancestry_held_out.py read` loads each person at the panels' sites only** (RM372, F44 resolved here, P34
  upstream). It passes the union of the panels' 81,090 positions as `sites`, so the 84M variants elsewhere are never
  written or sorted. HGDP00557: 1,811 s CPU and a peak of 15.8 GB (before the next entry's fix); the first PLINK 2-written fileset read
  here (PLINK v2.00a4, storage mode 0x10); dosages equal
  to the whole-fileset load's for both panels. F44 moves to docs/PREVIOUS_ISSUES.md with the measurements by stage.
  No library change.

- **A PLINK 2 fileset's MT calls load haploid** (RM369 item 5). PLINK reads MT haploid whatever the sex, and plink2
  writes such a call as a homozygous pair, which loaded as a diploid `[1, 1]`. In a human set every sample's
  homozygous and missing MT calls now load with one allele, counted; a het (a heteroplasmy) keeps both, counted, and a
  stored dosage on MT is left out. Under a `##chrSet` 26 keeps its pairs. **Values change** for MT rows' `gt`,
  `gt_alleles` and `dosage`. Patch.

- **A `.pvar`'s INFO SVLEN is read** (RM369 item 6). A symbolic SV allele with no END kept REF's extent; it now ends
  at POS + |SVLEN| and `svlen` holds the length as stated, by the VCF loader's rules, where the row's REF is stated (a
  row of letters reads neither END nor SVLEN). An SVLEN that is not one value per ALT is read by neither, counted.
  SVLEN leaves `dropped_fields`. **Values change** for such rows' `end_pos` and `svlen`. Patch.

- **PLINK's `chrXY` is read, and `contig_names=source` keeps a `chr`-prefixed file's spelling** (RM376 items 2, 3
  and 5). `--output-chr chrM` writes code 25 as `chrXY`: it now reads as `XY` wherever PLINK's codes are read (a human
  `.pvar`, a VCF PLINK wrote, the array formats), and stays as named under a `##chrSet`; a facet that maps it so counts
  as one that read the codes (`schema.reads_plink_codes`), so a VCF's load says so. Under `contig_names=source` a
  file of `--output-chr chr26` names is written `chrX`, `chrY` and `chrM` beside `chr1` where it was `X`, `Y` and
  `MT` (`chr25` and `chrXY` as `XY`, which has no `chr` name every reader takes); the warning names the new spelling
  (`chr23→chrX`). A test pins that a male's fileset whose coded contig is too long to be human keeps X and Y as pairs:
  the haploid rule follows the human reading (RM368), not only the `##chrSet` line. **Values change** for `chrXY` rows
  and for written `chr26` files. Patch.

- **`load(pgen, sites=...)`: a PLINK 2 fileset's load restricted to a list of sites** (RM372). A frame, or a parquet
  or tab-separated file, of `chrom` and `pos` and optionally both `ref` and `alt` (a row is then kept where both are
  among its alleles, in either order). Each kept row reads as in a load of the whole fileset: its `.pvar` index, which
  per-variant REF flags and INFO lines are met by, is taken before the restriction, and the PLINK codes are decided on
  every variant. The facet is its own: the list's digest enters `facet_id` and `derivation_inputs` (`role` `site_list`),
  no `content_filter` is inferred from the subset, and a warning counts the rows kept and the sites with no row. Every
  variant is still decoded (polars-bio's pushed-down `is_in` costs 7 to 12 ns per variant per listed value, P34), so the
  list is a join after the scan; the rows not kept are never written, counted or sorted. Any other format given `sites`
  is refused (`SiteListError`, exported) before it is read. Beside it, the scan-side counts (contig spans, rows on
  chromosome 0, contig names) are one pass where they were two: polars-bio parses the whole `.pvar` again for every
  collect. Minor (a new keyword).

- **A load spill streams a part already in canonical order instead of sorting it in memory** (RM372, F44). Each part
  of a load's spill was sorted in memory, which holds every column of the part: about 0.7 KB a row, so a contig of 6.7M
  rows (chromosome 1 of the 84M-variant HGDP+1kGP fileset) held 5 GB or more. `canonical_parts` now sorts the part's
  keys alone with a row index (`in_canonical_order`), and where the rows are already in order (a sorted VCF, a `.pvar`
  in PLINK's order) streams them to the part; a part out of order is still sorted as before. Measured on synthetic
  PLINK 2 filesets of 50 samples, peak RSS+swap of `load`: 818 to 519 MB at 400k variants, 1,404 to 930 MB at 1.2M,
  2,974 to 1,583 MB at 3M variants on one contig. The parts hold the same rows in the same order. No value changes.

- **RM327's dispersion counts recounted on the rebuilt store** (RM375). The same two CGI / freeBayes pairs on RM374's
  rebuilt GRCh37 and an empty cache give October's published totals back: indels called both 405,102 and 338,839
  (RM327's damaged store gave 11 and 13 fewer), SNVs 3,278,624 called both and 17,760 discordant on hu1B2689's pair;
  every count that moved is on chromosome 7, and REF mismatches fall from 47, 78, 50 and 72 per facet to 0, 3 (IUPAC
  codes), 0 and 0. φ moves in the second decimal at most (METHOD_ATLAS, "The dispersion recount on the rebuilt
  store"). Data only.
- **The masked GRCh38 round trip runs on a real collection, and Ensembl's chrY is read on every release** (RM370).
  `tests/test_masked_reference.py -k real_grch38` completed its first run, on RM374's rebuilt store: it had placed
  one row every 1,800 bases, capped at 52,000 a contig, which gave 988,522 rows on real bases, under
  `MIN_WGS_SITES`, so the facet earned no `wgs` and the test failed at its first assertion. It now places a fifth
  more rows than that floor across the autosomes and asserts the count first; it passes (9 minutes). Ensembl's chrY
  for releases 95 to 98 and 101 to 108, matched before by the releases' gzip checksums alone, read as NCBI's masked
  chrY (`ce3e3110…`), each file the one 99, 100 and 109 share; release 78's (`a74384b1…`), read against 110's,
  holds `N` over the PARs and over 203,744 bases inside chrY's centromere model, and still masks nothing here
  (PROVENANCE). GIAB's two 2021 `maskedGRC_exclusions` sets, read whole: the first masks chr21's five GRC false
  duplications and one unplaced scaffold, `_v2` those and chr9, chr13, chr16, chrX and two scaffolds; in both chr5, chr14,
  chr19, chr22 and chrY are NCBI's masked sequences and chr21 is not, as `masking` already reads them. Tests and data only.
- **Every reader of the reference store checks it, and no result read from a damaged store outlives the repair**
  (RM375). A repaired store keeps its collection digest, so a resolve or VRS spill read from damaged bases (by a
  version before RM374, or under a kept match for a file that decayed in place) was a cache hit after the repair.
  Each spill read from the store (`resolve_ref`, `mint_vrs_ids`, `normalize`, `liftover`) is now keyed as well by
  where the bytes it read are now, the sequence files' identity (`ReferenceStore.read_key`), which a rebuild or a
  copy back changes; keying on the verified md5s would not have (they equal the recorded ones before, during and
  after), nor would dropping entries in `verify` (only where it ran, on that cache dir, before the repair) (SCHEMA,
  "A repaired store does not serve what its damaged state computed"). `verify` forgets the kept match of a sequence
  it finds damaged. The check `resolve_ref` made alone now stands before every read
  (`ReferenceStore.require_intact`): an array's build inference and strand check over every collection they sample,
  `normalize`, `mint_vrs_ids`, `write_vcf(blocks=True)` before a line is written, `liftover`'s source and target
  collections, the I/D orientation reading and `build_aadr_panel`, each raising `DamagedReferenceError` (CLI exit
  15); `ReferenceStore.fetch` checks a sequence the first time an object reads it. New:
  `ReferenceStore.require_intact`, `ReferenceStore.read_key`. Every resolve, VRS, normalize and lift result is
  computed once more under the new key; no version is bumped, since an intact store's rows do not change.
- **The GRCh37 and GRCh38 test store is rebuilt at `/cache/just-dna-cache/rm374/reference`** (RM374). `verify` over
  `/data/just-dna-cache/rm327/reference` found 264 of its 265 sequences intact and GRCh37 chr7 damaged (3,626 R,
  3,696 Y, 4,133 U and substitutions); `resolve_ref` now refuses a facet with chr7 rows there. GRCh37 is rebuilt
  from Ensembl's FASTA, its md5s checked against NCBI's GRCh37.p13 analysis-set sequences, GRCh38 copied through
  its bases after `verify` passed on it; both collections keep their digests, and `verify` reads all 265 sequences
  as matches (PROVENANCE). The opt-in suites' `JUST_VCF_TEST_REFERENCE_DIR` points there. RM351's four-contig store
  verifies intact; the default cache dir holds no reference store, so the sibling apps share none there. Data only.
- **Reference store integrity: `ReferenceStore.verify`, `just-vcf verify-reference`, and `resolve_ref` refuses a
  damaged contig** (RM374). A store on the failing /data disk returned GRCh37 chr7 with md5 `9c02691b…` where it
  had recorded `618366e9…` (11,455 letters that are no base, and substitutions); the file's modification time is
  its write in October and its status-change time the day /data was copied back. `resolve_ref` trusted the
  records and the damage showed only as REF mismatches.
  `ReferenceStore.verify(collection=None)` reads every sequence back through `fetch` in 8 Mb windows and returns a
  `StoreVerification` of one `SequenceCheck` per sequence (`match`, `mismatch` or `unreadable`, with the recorded
  and computed md5, the sha512t24u check, and the letters outside ACGTN and outside the IUPAC codes); true only
  when every sequence matched, `intact` None for an empty store. `just-vcf verify-reference [STORE]` prints the
  counts per outcome and per collection, never a name or path, and exits 15 (`ExitCode.REFERENCE_DAMAGED`) on any
  sequence that is not a match; `check` and `convert` exit 15 too when refused so. `resolve_ref` reads back each
  contig its rows are read from before reading a base or reusing a spill, and refuses the facet with
  `DamagedReferenceError` (a `ReferenceMismatchError`) when one fails (SCHEMA, "A damaged store refuses the
  facet"). A match is kept per sequence file under the cache's `reference_checks/`, keyed by the file's identity,
  so the first run on a store reads each contig it needs once; a verdict file that is not one is read again. A
  byte that is not UTF-8 in a store that keeps bases as bytes, on which gtars 0.12.1 panics, is `unreadable`, and
  `resolve_ref` refuses before a read reaches the panic. New: `DamagedReferenceError`, `SequenceCheck`,
  `SequenceOutcome`, `StoreVerification`. Minor.
- **RM356 counted: no indel, MNV or SV end on a one-base chain gap is worth a rule yet** (RM351's residuals). Over UCSC
  hg19ToHg38's 10,667 one-base gaps and HG002's public GRCh37 files, every GIAB benchmark record reaching such a base is
  a single-base row (1,736), which RM351 lifts; Illumina's 2014 plain VCF has no indel anchored on one, 4 whose REF span
  ends on or covers one, and no MNV; its SV VCF has no SV end or breakend mate on one and 25 sequence deletions over one.
  None has a benchmark record to check a lift against, so none was built. At none of the 10,215 whose target is the same
  contig do the two references write the same base, so that branch has no real site; the opt-in `tests/test_liftover_gap_base_hg002.py` counts the cases
  and fails the day a chain writes one (docs/SCHEMA.md, "Lifting" step 2a). No behaviour change.
- **`liftover(..., from_silence=True)` infers a variant from a whole-genome VCF's silence where the target writes
  another base** (RM367, D13; schema 0.0.30, `LIFT_VERSION` 26). Where a plain whole-genome VCF writes nothing at a
  base the two assemblies differ at, its silence (weak reference) says the person has the source's base, a variant on
  the target: written as the row a reference block gives there (RM355), homozygous at the ploidy of the calls either
  side, marked `evidence_basis = inferred_from_silence` (a new member, in `DERIVED_EVIDENCE`), with no `gq` or `dp`.
  Never on a target base the chain reaches from two source regions: refused, counted as `SilenceRead.two_images`.
  Off by default: the lift counts those bases in `Lifted.silence` and one warning. Refused for an array, an exome, a
  panel, imputed content, a gVCF, a filtered file and unknown silence (`SilenceNotReferenceError`, the reason
  `absence_support`'s; `force` does not open it). Graded `inferred_from_silence` (a label: no number orders it under a
  block); written as INFO `JUST_VCF_EVIDENCE=inferred_from_silence` and read back; flagged by `concordance`, weighed by
  `consensus` with the silence error. Measured first on Illumina's public 2014 plain HG002 VCF (chr21 and chr22, GRCh37
  to GRCh38) against GIAB's benchmarks, before the two-region refusal: 11 of 353 rows false inside both confident
  regions (3.1%); 566 of 919 rows unjudged, 160 of those on a no-call or filtered block of the run's own gVCF against 7
  of the 353 judged. The false rate outside the confident regions is likely higher and not measured. The refusal takes
  out 96 rows, all unjudged; a copy missing 10 Mb invents 161 there (docs/SCHEMA.md, "Lifting" step 3b). The opt-in
  `tests/test_liftover_silence_hg002.py` repeats it. A store migrates by a cast. **Values change**: every lifted
  facet's `facet_id`. Minor.
- **`load` and `Store.add` no longer hang on polars 1.x with a small thread pool** (RM373). `loading._spill_files` sank
  a facet's calls and blocks together in one `pl.collect_all` of lazy sinks, and `store._sink_facet` its four frames the
  same way. On polars 1.44, once a plan holds a `map_batches` function that calls the engine (the canonical `chrom`
  does), every thread could sit in a futex wait for good on a small pool: a gVCF load at POLARS_MAX_THREADS 1 and 2, a
  store add of such frames at 1 and 2, four synthetic sinks at 2 to 4. `_spill_files` and `_sink_facet` now sink
  through `loading.sink_parquets`, together on polars 2 and one after the other on 1.x (`loading._JOINT_SINKS`). A
  load's joint sink already read the source once per frame, so on 1.x only the sinks' parallelism goes: on a
  3.3M-record synthetic gVCF at 4 threads the sinks took 1.5 to 2.0 times as long, the load 18 to 49% longer in five
  pairs of runs and 76% in a sixth, on a shared machine. `tests/test_liftover_derived.py`'s wait at 1 and 2 threads
  was the same one, in the `load` each test lifts from; `liftover`'s own sinks run one at a time and are unchanged. The
  test suite's floor of 4 polars threads under 1.x is gone. No change in values or files. Patch.
- **docs/METHOD_ATLAS.md: the atlas's missing indels were a damaged reference store, not gtars** (RM347 items 1 and
  3). Rebuilt on gtars 0.10.0 and 0.12.1 from the same files, hu1B2689's CGI pair mints every indel id alike and counts
  alike (405,091 called both), so RM319 changed nothing there. Both read RM327's GRCh37 store, whose chromosome 7 no
  longer matches its md5 (11,455 non-DNA letters between 111.8 and 143.8 Mb): its REF mismatches withhold the ids of 12
  and 36 indels, which then meet only an allele spelled alike, and CGI and freeBayes spell indels differently. The
  October counts are the right ones. The end-to-end `scripts/method_atlas.py`
  run stays owed: RM327's GIAB directory holds 2 of the 15 region classes. No code change.
- **`query(...).carries(chrom="23")` reads a PLINK 2 fileset's facet by its format** (RM368 item 3). PLINK 2 names X
  `X` by default, so such a facet has no coded row and its `contig_map` showed no code read: asked `23`, it answered
  for a contig 23 it does not have. A fileset is PLINK's own, so `23` is now X there unless the facet shows another set
  (a code kept as itself, a contig past 26, a `##contig` too long to be human; `loading.fileset_reads_codes`). A VCF
  PLINK wrote with no coded row still reads `23` as contig 23: its facet keeps no trace of its `##source`. **A
  regression for one case**: a `##chrSet` fileset whose rows name no code and nothing past 26 (a mouse's 19 autosomes
  and X) now reads `23` as its X, where it read contig 23 before; its facet keeps no `##chrSet` line. **Values
  change** for `carries` asked by a code against such a fileset. Patch.
- **`RESOLVE_VERSION` stays 15 after RM364's stated-length reading** (RM368 item 4). `resolve_ref` checks only the
  contigs a facet has rows on, and for those `schema.header_chrom` and the old reading name the same contig on every
  facet the loaders make of a PLINK file; they differ only for a coded `##contig` with no row of its name beside rows
  on its contig under another, which no PLINK file writes. A test pins it; `RESOLVE_VERSION`'s docstring says why. Found
  on the way: PLINK 1.9 writes a contig's length as its last position plus one, so `resolve_ref` refuses its VCFs on
  the autosomes' lengths (unchanged; a residual). No behaviour change.
- **PLINK's `--output-chr chr26` names read as the codes, and a coded contig too long to be human keeps every name**
  (RM368 items 1 and 2). `chr23` to `chr26` are read as X, Y, XY and MT wherever the bare codes are: a VCF or VCF Zarr
  store PLINK wrote with no `##chrSet`, a `.pvar` with none, and the formats that always read the codes
  (`schema.PLINK_CHR_CODES`); `contig_names=source` writes them by name. A PLINK file whose coded contig is longer than
  any human contig its code numbers (a non-human 26 of megabases against the mitochondrion's 16,571 bases;
  `assembly.codes_longer_than_human`) keeps 23 to 26 as named, with a warning: a dog's VCF cut to contigs 1 to 26 no
  longer reads as human. The PLINK 2 loader now applies the VCF's rules too: a contig past 26 (a headerless dog `.bim`)
  or one past a human length (by `##contig` length or the highest position) keeps the codes. A non-human file cut to
  1 to 25 within X's and Y's lengths still reads as human; docs/SCHEMA.md says so. **Values change** for such files'
  `chrom` and `contig_map`. Patch.
- **`COUNTING_RULES` is guarded** (RM347 item 2). A test pair with a site for every rule the atlas counts by is run
  through `concordance` and `pair_counts`, and the digest of its counts is pinned per counting-rules version: a change
  to what an allele counts as fails until the version is raised and its digest added. Checked by breaking two rules
  (the F22 haploid match in `concordance`, the filtered `0/0` miss in the atlas): each moves the digest. Same digest on
  polars 2.1 and 1.44. Tests only.
- **An ancestry estimate says when the person fits none of the panel's groups** (RM363, D11, from a reading of GenoPred's
  idea, none of its code). `infer_ancestry` always names the nearest group, and still does; it now also gives
  `neighbour_distance` (the mean distance to the k neighbours that voted), its ratio to the leading group's own
  people projected on the facet's sites as the facet was (`neighbour_distance_ratio`, `neighbour_distance_rank`,
  `n_distance_references`), and a Kleene flag, `within_panel`: True at or below `distance_cut`
  (`DEFAULT_DISTANCE_CUT`), False beyond it, None where the leading group has fewer than `MIN_DISTANCE_REFERENCES`
  reference samples (`within_panel_reason`, `WITHIN_PANEL_REASONS`). `check_range=False` skips it. `consensus`
  carries the flag (the Kleene AND of the estimates it read) and sets a far placement's readings aside
  (`ConsensusWitness.set_aside`) where another estimate is within its own panel's range. Additive, minor. **Values
  change**: a consensus that combined a far `pca_knn` estimate with one within its range no longer reads the far
  one, so its `probabilities` and possibly its `estimate` move; every answered `pca_knn` estimate takes k more
  projections (docs/SCHEMA.md, "Whether a person lies within a panel's range").
- **Doubled tabs: still read past only after the id** (RM325). The `snps` package removes one empty field wherever
  it sits; just-vcf keeps F2's rule after measuring every PGP-HMS 23andMe, AncestryDNA, Genes for Good, Living DNA
  and preamble-less export: the 49 rows in 2 of 479 23andMe files all have it after the id, and no AncestryDNA export
  (41) has one at all. A test pins that an AncestryDNA row with an extra empty field is dropped and counted.
- **A GenomeStudio table with R's column names loads** (RM325): `genomestudio_table`, Mapmygenome's older export in
  `snps`' samples (`SNP.Name`, `Allele1...Plus`, `Chr`, `Position`, with or without `rsID`), was refused. Read as a
  Final Report's plus-strand allele columns are, Top, Forward and Design never; the id is `rsID` where present; vendor
  `Illumina` (the file names no other), chip by marker overlap, build unknown. An export without Plus columns is
  refused with `TableLayoutError`.
- **CircleDNA's sequencing table loads** (RM325): `circledna`, `# MARKERNAME\tCHROM\tPOS\tGT` with `A/G` genotypes,
  was refused. One base per allele is read (`text.slashed_alleles`), an indel's multi-base alleles stay text with
  `gt_alleles` null, and the facet's `callset_type` is null: the file is sequencing output and says neither exome nor
  genome, so it is never typed `array` or `wgs` and absence is never reference. PLINK's 23 to 26 are not read into its
  contigs (`table.SEQUENCED`), nor into the contig `query(...).carries` asks it for (`loading.PLINK_CODED_FORMATS`
  leaves it out, so a `23` asked is its contig 23 even where it has no row there).
- **23andMe's allele-per-column export and FamilyTreeDNA Family Finder's commented CSV load** (RM325). New ids
  `23andme_alleles` (`# rsid\tchromosome\tposition\tallele1\tallele2` under 23andMe's first line, its build read as
  `23andme`'s) and `ftdna_famfinder` (`# name,chromosome,position,allele1,allele2` under a line naming Family Finder or
  FamilyTreeDNA, chip by marker overlap as `ftdna`'s), both refused before. `loaders.table` now reads a commented
  column line by name (`HeaderMode.COMMENTED`).
- **A genotype table whose column line is not a comment loads** (RM325). The new fallback `named_genotype_table`
  takes a table whose first non-comment line names an id, a chromosome, a position, and a genotype or two allele
  columns (any case; tab, comma or blank separated): tellmeGen's bare export, the "PLINK" text table and Sano's export
  in the `snps` samples, and hand-made tables, all refused before. Vendor, build and callset type stay unknown.
  Mapmygenome's current export (`mapmygenome`, build 37 read from its preamble, an array) and Diagnomics' (`diagnomics`,
  no-call `.`) get their vendor from line 1. `loaders.table` reads a column line separated by blanks, and a format's
  allele columns may carry their own no-call spellings (`-`, `0`, `.` here).
- **Exports whose first line names their vendor get that vendor** (RM325, from the pm's survey of the `snps`
  package's sample inputs). New format ids `wegene`, `23mofang`, `dna_land`, `adntro` and `tellmegen` (the 23andMe
  layout under a vendor line, read by `loaders.rsid_table`) and `myheritage` (the `RSID,CHROMOSOME,POSITION,RESULT`
  table under a comment naming MyHeritage, read by `loaders.table`, its chip inferred by marker overlap as
  `rsid_result_csv`'s is). WeGene's and ADNTRO's stated build 37 is now read. ADNTRO's space-separated column line
  and tellmeGen's commented form (GSA probe names as ids, `.` for none) were refused and now load. A DNA.Land file's
  `callset_type` is null: the file does not say whether it holds imputed calls. **Values change** on such files:
  WeGene, 23Mofang and DNA.Land exports loaded as `rsid_table` and MyHeritage's as `rsid_result_csv`, with vendor
  null; their `format_id`, `vendor` and therefore `facet_id` change. A DNA.Land facet is no longer read as an array
  downstream: `karyotype` gives it no letter-count lines (`not_wgs`, type unknown) and its rows are not read per probe
  (`callset.reads_per_probe`). A named vendor also appears in `karyotype`'s `vendor_asserted` detail, where "the vendor
  is unknown" stood; none of these vendors is in `ARRAY_Y_VENDORS`, so whether Y is read does not change. The
  signatures come from `snps`' synthetic samples, whose headers are shortened; no real export of these vendors was
  available to check them.
- **A PLINK 2 fileset's `.pvar` INFO gives an SV's END and the imputation qualities** (RM360 item 3). polars-bio reads
  no `.pvar` INFO; the loader now reads the column itself, met with polars-bio's rows by index and checked by CHROM
  and POS: INFO END is a symbolic
  allele's `end_pos` by the VCF loader's rule, and R2/DR2 and ER2 fill `imputation_r2` and
  `imputation_empirical_r2`, several values on a row withheld and counted. `dropped_fields` lists each declared INFO
  key not read (`pvar.INFO/AF`) instead of `pvar.INFO` whole. **Values change** on filesets with INFO. Patch.
- **A PLINK 2 fileset's ploidy comes from the `.psam`'s SEX, never from the pair** (RM360 item 2). plink2 writes a
  male's haploid call as a homozygous pair, so a male's X read diploid: `karyotype` counted it in `ploidy` as two
  haplotypes and among the diploid X calls. For a male (`1`, `M`, `m`) the homozygous and missing calls on X and Y
  outside the PARs now load with one allele (PARs by the build where known; `XY` rows are PAR; with no build, X is
  haploid throughout as PLINK reads it, with a warning); a het there keeps two alleles and a stored dosage there is
  left out, each counted. A female's pairs stay diploid. The SEX is kept as `ploidy_statements` (`SEX=1`) and leaves
  `dropped_fields`. A facet whose SEX is not male or female has its X and Y ploidy and heterozygosity withheld by
  `karyotype`, a new reason `ploidy_unstated` (`PAIRED_HARDCALL_FORMATS`). `PAR_BOUNDS` moved to `just_vcf.assembly`
  (still importable from `karyotype`). **Values change** on male filesets. Patch.
- **A PLINK 2 fileset's `PAR1` and `PAR2` rows load on `XY`** (RM360). `plink2 --split-par` (just-dna-lite's real
  fileset used `--split-par hg38`) names X's pseudo-autosomal rows so, and PLINK reads them as its code 25; they
  loaded as contigs named `PAR1` and `PAR2`, which `resolve_ref` could not place and `karyotype` did not read. They
  now load on `XY`, as code 25 does, only where the `.pvar` declares no chromosome set, the names kept in
  `contig_map`. **Values change** on such filesets. Patch.
- **A PLINK 2 call over a second ALT is tested** (RM360 item 3). polars-bio read a multi-allelic record's patch track
  already; no test wrote one. `tests/pgen_files.py` now writes pgenlib's multi-allelic hardcall track (two ALTs, as
  pgenlib_misc.h lays it out), and a test reads every genotype over the second ALT, REF stated and provisional; a
  flipped patch bit makes it fail. No code change.
- **A zipped VCF Zarr store is recognised and refused by name** (RM362 item 2). polars-bio 0.37.0 reads a store only
  as a directory ("VCF Zarr path is not a directory store", probed on a zip of the committed example), so a zip
  whose root, or whose one top folder, holds a store's root attributes now sniffs as `vcf_zarr` with the `zip`
  layer, and `load` and `vcf_samples` refuse it with `VcfZarrStoreError` (reason `zipped`); the CLI exits with the
  store's code (14) in its own words. Before, it sniffed as an archive of unknown members. It is not extracted.
  Patch.
- **`keep_fields` reads a VCF Zarr store's own INFO and FORMAT arrays** (RM362 item 1). It was refused for a store; it
  now reads `variant_<KEY>` and `call_<KEY>` into `calls.extra` as a VCF's kept keys are read, with their declarations
  in `Loaded.extra_declarations`, sentinels as nulls and lists cut to the row's count, and those keys leave
  `dropped_fields`. A `write_vcf_zarr` round trip of kept fields comes back as written; a fixed Number above 1 comes
  back declared `.`. A key the store has no array for is all null, with a warning. Minor (a refusal lifted).
- **A VCF Zarr store's warning counts are cached as a VCF's are, and its filter flags are counted per filter id, not
  per variant** (RM362 item 4). A store loaded again reads the `scan_stats` result its first load stored
  (`stats/<key>/`, keyed by the store's content digest, the keys and sample asked for and the stats versions,
  `loaders.vcf_zarr.stats_key`); a changed chunk is counted again. The stats code digest (`STATS_CODE`) now covers
  `loaders/vcf_zarr.py` too, so every cached stats entry is counted once more after this change. `filter_flag_counts`
  ORs the filter ids' columns of each chunk's bytes together instead of looping over its variants in Python; the
  counts are the same (checked against the flags as written: no PASS id, no filter id, an absent chunk filled either
  way, a chunk at the store's end). Patch.
- **A VCF Zarr store's GL and GP lists above diploid come back cut to the row's own genotypes** (RM362 item 3). A
  store's genotype dimension is as wide as its widest row, so a triploid row beside a wider one is padded; the loader
  cut a G list only for a haploid or diploid GT and left a triploid's padding as trailing nulls. It now cuts at the
  row's own ploidy, 1 to 4, by `schema.genotype_count` (the count `evidence` already used, moved there). **Values
  change** on stores with calls of ploidy 3 or 4. Patch.
- **Masked GRCh38 editions checked and named: DRAGEN-GATK's and GIAB's, Ensembl's chrY, the store's masked sequences**
  (RM343, RM332's residuals). DRAGEN-GATK's `Homo_sapiens_assembly38_masked` (its dictionary states NCBI's six masked
  md5s; it masks only alt and HLA contigs further) and GIAB's `maskedGRC` sets (the no-alt set with the GRC's
  exclusions masked too; their words now reach `facets.reference`, which withheld them as `<file>`) state the 49 spans
  by name, with a warning that what else they mask is not read (`masked.names_masked_further`). Ensembl's chrY is
  NCBI's masked chrY by md5 in releases 79 to 109 (measured; 76 to 78 hold another md5, 110 on are unmasked), so a
  stated md5 masks it, pinned by a test. `ReferenceStore.masked_contigs(digest)` lists a collection's sequences whose md5
  is a masked chromosome's (read-only, additive; `load` does not read it). Tests pin that none of the 15,289 packaged
  GRCh38 relatedness sites falls in a span (somalier's `--unknown` never meets them), and that `concordance` and
  `consensus` read a masked facet's silence there as a no-call, not reference. Why UCSC's 2bit copies of chr21 and chr22
  give other md5s than NCBI's `M5:` is settled: NCBI's sequences hold 3 and 5 IUPAC codes, which a 2bit writes as `N`
  (re-derived from GenBank, docs/PROVENANCE.md). Minor: `masked_contigs` added; a facet naming one of those editions now
  gets its spans.

- **A written facet keeps its edition, and a load of the file reads the same masked spans** (RM342, RM343 item 7).
  `write_vcf` wrote no `##reference`, so a facet loaded from a hard-masked GRCh38 edition (RM332) came back from its own
  VCF without its spans, reading 14.2 Mb as reference; with `blocks=True` the spans went out as `./.` blocks, and the
  reload read the file as a gVCF (`absence_means = blocks`), the silence everywhere else unknown. Now the header writes
  the facet's `reference` as `##reference=` beside the `##contig` md5s it stated, and declares every masked contig, row
  or not. The span blocks are never written as records: where they are the facet's only blocks the header restates them
  and a load derives the same blocks again (`VcfWritten.blocks_restated`, not counted in `blocks_not_written`); beside
  blocks of the facet's own the file reads as a gVCF either way, and they are counted as not written, with a warning. A
  facet whose header named the edition but which the load did not mask (a recorded liftover, two references named)
  gets no `##reference` line, with a warning, since the written header carries neither. `write_vcf_zarr` writes the same
  `reference` into `vcf_meta_information` and names the spans apart in a warning and `VcfZarrWritten.blocks_restated`:
  counted among the blocks a store lacks, they made its reload read absence as unknown. The round trip the
  default suite runs uses a one-contig chrY store for `blocks=True`; the one on a genome-shaped file over a full-length
  GRCh38 collection (opt-in, `JUST_VCF_TEST_REFERENCE_DIR`), comparing `reference_support` and `query.carries` at three
  points of each of the 49 spans and beside each, with and without blocks, has not completed a run yet (stopped twice
  on a saturated disk). **Values change**: a written VCF of any facet with a `reference` gains a `##reference` line (new bytes, so a
  new `facet_id` on reload), and a masked facet's write counts fewer blocks not written. Patch.

- **The weakest-block grade over a span is read once per block, not once per base** (RM344 item 2). `span_blocks`, in
  the shape `consensus` and `readings` call it, evaluated the block rule's phred of every base's block; it now carries
  a block row id and grades each block picked over a span once. On a synthetic contig of 20 million blocks and 600,000
  spans: 84 and 85 CPU s before, 67 and 65 after, the same answer (the plain call 43). Internal. Patch.
- **`readings` and `consensus` refuse minted facets beside an unminted one that states indels** (RM361 item 4). Alleles
  meet by VRS id, and a row without one by its spelling, so an unminted facet's indel spelled otherwise was two
  alleles, each read where the facet did not write it; it was a warning. Now a `ValueError`, raised before any contig
  is read, names the unminted facets and `mint_vrs_ids`. An unminted facet stating SNVs alone is still read, ids
  withheld for some alleles of a minted facet stay a warning, and a facet whose every id was withheld is read as
  minted. **Behaviour change**: such a set read before. Patch.
- **`consensus` meets indels by VRS id, as `readings` and `concordance` do** (RM361 item 3). Two parents that spell
  one indel otherwise (left-aligned and right-shifted in a repeat, or padded) gave two consensus rows, each with the
  other parent silent or `other_span`; they now give one, both parents read, at the least of the stating rows'
  minimal spellings. `readings` and `consensus` share the code that builds the alleles (`consensus._allele_sites`),
  and a test checks they have the same alleles and the same speaking and silent facets at each, its control (meeting
  by spelling) failing on exactly the indels spelled two ways. Parents without VRS ids meet by their minimal spelling
  (a padded indel meets its trimmed spelling; two placements in a repeat stay two).
  A population prior's table is joined at the row's spelling. **Values change**: consensus rows, their posteriors and
  support counts where parents spell an indel otherwise or pad an allele; `CONSENSUS_VERSION` 14 (13 is RM355's), so every
  consensus `facet_id` changes. Patch.
- **`readings`: a facet's padding no longer moves where a silent facet is read** (RM361 item 1). An allele's own
  spelling, where a facet that does not state it is read, was the least `(pos, REF, ALT)` as written, so adding a
  facet that pads it (DRAGEN's `GA`→`GTA`) or dropping the one that did not could turn another facet's `site` into
  `other_span`. It is now the least of the stating rows' minimal spellings (a common suffix, then a common prefix,
  trimmed; an indel keeps its anchor), so a padded SNV `CA`→`TA` reads as the SNV `C`→`T`. A repeat shift still
  moves it (left-aligning needs the contig's sequence), pinned in a test and stated in docs/SCHEMA.md. **Values
  change**: `pos`, `ref`, `alt` and `variant_class` of alleles only padded facets state, and silent facets' readings
  there; `READINGS_VERSION` 3. Patch.
- **`readings`: an allele inside another record of a facet is in that record's state** (RM361 item 2). A `covered`
  reading was `other` whatever covered it; now a record that failed a filter (DeepVariant's `RefCall`) gives
  `filtered`, a passing one holding another allele (a deletion held, `1/.` included) `other`, a passing one with a
  haplotype uncalled `no_call`, and a passing call of REF `reference` over the allele's whole REF span (`not_looked`
  over part of it). Several records: a passing one first, then an allele held, a call of REF, a no-call. The record's position,
  genotype, filters and grade are given. `reading` stays `covered`; `consensus` is unchanged. **Values change** in
  `Readings.rows` and the summaries; `READINGS_VERSION` 2. Patch.
- **`query.carries` reads a span several blocks tile as fast as one block's** (RM344 item 1). It ran
  `intervals.span_blocks`' polars pipeline per facet for a span blocks tile or reach in part, about five times
  the common case; it now reads the span off the blocks it holds, by a reading `tests/test_query.py` checks
  against `span_blocks` on 400 seeded layouts. On 298 synthetic deletions straddling two blocks: 189 to 208 ms a
  call before, 37 to 40 ms after. Answers unchanged. `span_blocks` loses its `no_call_reaching` and `alone`
  arguments and `intervals.NO_CALL_REACHES`, which only `query` asked for (internal). Patch.
- **`###` header keys: counted, and none names a caller or a step** (RM345, RM340's residual 3). Over the public
  headers on disk (362 PGP-HMS VCFs, the GIAB benchmark VCFs, the two Zenodo genomes) only F7's two Veritas uploads
  carry `###` lines, with the keys `#contig` (186 lines), `#reference` (2) and `#FORMAT` (2); no header has a `####`
  line. `###reference` and `###contig` are read since RM340; no rule reads any other `###` key, and `source._HASHED_KEYS`
  says why (a `###source` would be a key VCF does not define, and the files that write a third `#` put it on
  declarations, which the loader takes none from). A test pins it. No behaviour change.
- **Site tables, CGI's native files, the key=value table and Nirvana's JSON get no inferred callset type when their
  contigs run past 22** (RM364 item 4), as a VCF does since RM357. Their chromosome field is free text the loaders keep
  as written, so such a file can name contigs past 22; they warned of it and then typed the rows anyway (`panel` on a
  dense synthetic file of each). CGI's stated whole genome (`#TITLE`) stands. The past-22 warning now ends "no callset
  type is inferred from the rows" for every format. **Values change** on such files: `callset_type` null, and
  `absence_means` `unknown` (CGI keeps `blocks`). Patch.
- **`query(...).carries` reads a contig name as each facet read its own contigs** (RM364 item 3). Since RM357
  `carries(chrom="23")` asked every facet for contig 23, so an array export, whose `23` was read as X, answered with
  no row. Each facet now reads the name by its `contig_map`, and with PLINK's codes where it was read with them (an
  array export or PLINK's table, `loading.PLINK_CODED_FORMATS`, or a fileset or VCF whose map shows a code read):
  `query.asked_chrom`. A VCF that kept its 23 still answers for contig 23; `callable_at` says a coverage facet's 23
  is contig 23. **Values change** for `carries` asked by a code against an array facet. Patch.
- **A human VCF PLINK wrote reads its contigs 23 to 26 as X, Y, XY and MT; an array written with `source` names
  keeps its sex contigs** (RM364 items 1 and 2). PLINK 1.9's `--recode vcf` writes PLINK's codes by default
  (`--output-chr 26`) and PLINK 2's `--export vcf` under `--output-chr 26` (its default writes the names); the docs
  at cog-genomics.org/plink/1.9/data and /2.0/data say so, and their sources write `##source=PLINKv1.9` and
  `##source=PLINKv2.0`, PLINK 2 adding `##chrSet` for any set but the human default. `schema.plink_numbered_vcf`
  reads the codes in a VCF or VCF Zarr store whose `##source` names PLINK and whose header has no `##chrSet`, the
  rule a `.pvar` is read by, unless a contig is numbered past 26 (PLINK 1.9 writes no `##chrSet` even for a dog), and
  the load says so in a warning where a code was read. `--output-chr chr26`'s `chr23` to `chr26` stay as named. The
  hard-masked check and `resolve_ref`'s stated lengths read the header's contigs as the rows are read too. Such a file no longer gets the past-22 warning or a withheld callset type. Its
  `header_contigs` keep the names as written, and the writer and `concordance` read them by the facet's `contig_map`
  (`schema.header_chrom`), so a written PLINK facet declares X once, not 23 beside it. `write_vcf` and
  `write_vcf_zarr` with `contig_names=source` write a contig the source numbered with a code by its name (`23` as
  `X`), with a warning: just-vcf's own `##source` is no PLINK's, so a written `23` reloaded as contig 23 and the
  round trip lost the array's X, Y, XY and MT. **Values change** on PLINK-written human VCFs (contigs, warnings,
  callset type) and on `source`-named writes of array facets (CHROM and `##contig`). Patch.
- **A `0/0` naming an ALT whose lift adds the target's REF is marked derived** (RM352 with RM355, decided at their
  merge). RM352 lifts `G>C` 0/0 over a target `A` as `A>G,C` 1/1, and alone left it `assay`, a hom-ALT call no
  caller made. Every haplotype is the source's REF, so it is a reference call re-spelled against the target, and
  D9's step 3a marks such a row `evidence_basis = ref_block` (INFO `JUST_VCF_EVIDENCE` when written). Its alleles
  stay RM352's; the report says `lift_ref_added` and `lift_derived` both, and a warning counts them. A `0/1`, `1/1`
  or `0/.` with its REF added stays `assay`. Not changed: a `0/0` whose target base is its ALT swaps and stays
  `assay`, as before both. `LIFT_VERSION` 25 (RM355 and RM352 each built as 24), so every lifted facet's
  `facet_id` changes. Minor.
- **`liftover` adds the target's REF where it matches none of a row's alleles** (RM352, D8). `G>C` 0/1 on a target
  `A` was left behind as `ref_mismatch_after_lift`; it now lifts as `A>G,C` 1/2, the same two bases: the target's
  REF is REF, the row's own REF and ALTs follow as ALTs, every genotype index one higher, and the report's new
  `lift_ref_added` column says so. It applies inside a block, in a one-base gap, across a gap (a flank base the
  target writes otherwise) and to an indel in a repeat the assemblies differ in whose haplotypes none is the target's
  (the pm's survey counted 27 of 378 on HG002), which stayed behind as `gap_in_change`; there it never overrides a
  reason step 2 finds in the REF span itself. A minus-strand re-anchored indel and a `*` beside the ALT are handled
  as on any row; an array row's ALTs are derived again against the new REF. `gl`, `gp` and `ad` stay over
  `source_alleles`, so nothing is invented for the added allele; `write_vcf` writes them with its slots missing
  (AD `.,7,5`; GL and GP re-placed over one more allele), where it would have left them out. Per-ALT INFO lists gain a
  missing first slot, a kept `extra` list is shifted alike, and the dosage is withheld. Still left behind: a target
  REF holding an `N`, and a row with no ALT, a reference call (D9's). bcftools +liftover's `SWAP=-1` is the idea
  (docs/PROVENANCE.md). Measured on public GIAB HG002 v4.2.1, chr21 and chr22, through UCSC hg19ToHg38: 18 of 104,967
  rows gain the target's REF (17 indels of the 358 judged by their haplotypes, which were `gap_in_change`, and 1 other
  indel, which was `ref_mismatch_after_lift`; no SNV), so 104,840 lift where 104,822 did. The code before this change
  counts the same 358 repeat indels (341 swapped, 17 left behind) on these inputs, so the survey's 27 of 378 comes
  from its own run, not from this change. Compared with GIAB's GRCh38 benchmark inside the confident regions of
  both builds, 9 of the 10 added rows that can be compared agree and 1 differs; without the lifted row all 10 differ
  (opt-in `tests/test_liftover_added_ref_hg002.py`). The 1 non-repeat row lies outside a confident region, so the reach
  beyond repeat indels (a flank base in 2b, a row inside one block) has no confident case here. `write_vcf_zarr`
  still leaves an added row's vectors out, counted. **Values change**: such rows lift,
  `LIFT_VERSION` 25. Minor: rows lifted that were not, a report column added.
- **`liftover` carries a `*` allele beside a sequence ALT** (RM354, D8). A row such as `G>C,*` (the `*` an allele a
  deletion upstream spans) was left behind as `allele_not_sequence`. The `*` is now carried in its slot as it is,
  the genotype indexing it as before: never complemented, re-anchored or compared with the target, and the row's
  indel shape, padding base, change across a gap and room in a repeat are read from its sequence alleles alone, so
  `A>AT,*` on a minus strand is re-anchored as `A>AT` is. A `*` with no sequence ALT beside it, and `<*>`, still stay
  behind. bcftools +liftover carries `*` too (docs/PROVENANCE.md). **Values change**: such rows lift where they were
  left behind; `LIFT_VERSION` 25. Minor.
- **`liftover` carries a swapped row's dosage as ploidy minus dosage** (RM353, D8). A row whose REF and ALT swap had
  its `dosage` (FORMAT DS, the count of ALT copies) withheld, since it counted the allele that is now REF. Where the
  row has one ALT and its genotype shows the ploidy (`gt`'s length: `0/1` is 2, haploid `1` is 1), the dosage is now
  that ploidy less the source's: `0/1` DS 0.3 lifts as 1.7, `1` DS 0.9 as 0.1. It stays withheld, counted, on a row
  with more than one ALT, with no genotype (GT `.`), with a dosage past its ploidy, or an array row. bcftools
  +liftover does the same but assumes a ploidy of 2 where none is stated; we assume none (docs/PROVENANCE.md).
  **Values change**: such rows have a dosage where they had none, and `LIFT_VERSION` is 25, so every lifted facet's
  `facet_id` changes. Minor.
- **Schema 0.0.29: a block keeps its own GT's ploidy, `blocks.ploidy`** (RM355). The VCF loader read a block's GT only
  for whether it called anything; it now keeps the haplotypes it was written with (`0/0` two, `0` one, `./.` two; null
  where the GT shows none, and on every other loader's blocks). `liftover` takes a `ref` block's ploidy from it before
  its likelihoods, so a gVCF whose blocks carry no PL (Illumina's gvcftools) derives its rows; `write_vcf(...,
  blocks=True)` writes GT at it and `load` reads it back. A store of 0.0.28 migrates with the column null, named on its
  VCF facets holding `ref` blocks: load the source again to keep it. Minor: an added column.
- **The method-error atlas leaves out alleles read from a row derived from a reference call** (RM355). Such a row
  restates its facet's reference block or `0/0` record, so `method_atlas` (`pair_counts`) measures no error of the
  method there: the allele is left out of every count and counted apart, `derived_left_out` (in `COUNTS` and `ATLAS`,
  null where pooled with counts made before it). `COUNTING_RULES` is 2, so counts made under 1 never pool with these.
  `method_error_rates` reads the atlas's counts and so leaves them out too. Minor: an added column.
- **`liftover` writes the variant a reference call implies where the target writes another base, marked derived**
  (RM355, D9). A `ref` block's base, or a single-base `0/0` record with no ALT, where the target assembly has another
  base was left behind as `ref_mismatch_after_lift` (RM335, 0.2.1), and the lift lost true variants. It is now a
  `calls` row: REF the target's base, ALT the source's (complemented on a minus strand), every haplotype that ALT at
  the call's ploidy, `evidence_basis = ref_block`. A block's row takes the block's `gq` and its MIN_DP as `dp` (a floor
  at that base), no likelihoods, and the block is still cut around the base; its ploidy is its own GT's
  (`blocks.ploidy`, below), else its likelihoods', else the base stays behind as before, counted. A `0/0` record keeps
  its own fields and the report says `lift_derived`. A `no_call` block, a base nothing covers, a half-called `0/.`,
  an array's letters and an `N` REF give nothing new; a `0/0` naming an ALT lifts by RM352's added REF (above),
  marked derived too. The cost D9 names: the output holds rows no
  caller wrote, and a tool that ignores the mark (`JUST_VCF_EVIDENCE` in a written VCF) takes them for calls. On
  public GIAB HG002 v4.2.1, chr21 and chr22, through hg19ToHg38, the 342 reference sites where the references differ
  (284 inside chain blocks, 58 in one-base gaps), written as one-base blocks, lift as 342 derived rows, all GIAB's
  GRCh38 genotype. On Illumina's public 2014 HG002 gVCF (GATK 1.6, gvcftools blocks without PL) 821 rows derive, 790
  from block bases and 31 from `0/0` records. Of the block rows, 344 lie at GIAB sites where the references differ and
  both benchmarks are confident: 341 agree with GIAB's GRCh38 benchmark, and the 3 that do not are where GIAB called a
  variant the block missed; of the other 446, GRCh38's benchmark judges 14 and agrees at 9. Of the `0/0` rows, 12 PASS
  (GRCh38's benchmark judges 5, agrees at 1) and 19 filtered (judges 7, agrees at none); GRCh37's benchmark says the
  caller's `0/0` was itself wrong at 9 of the 10 it judges. Opt-in `tests/test_liftover_derived_hg002.py`.
  **Values change**: `LIFT_VERSION` is 24 (25 with RM352, above), so every lifted facet's `facet_id` changes. Minor.
- **`concordance` flags a row derived from a reference call, and `consensus` weighs it as its block** (RM355, D9).
  `Concordance.sites` gains `a_derived` and `b_derived`: True where the row a side was read from is one `liftover`
  derived from a reference call (`evidence_basis = ref_block` on a `calls` row), False for the side's own record,
  null where it has no row; the agreement is computed as before, and the warnings count such alleles. In `consensus`
  such a row speaks with its method's silence error, as the block it restates would, never its genotype error or a
  confidence band, and `Consensus.support` gains `derived`, the speaking facets read through one. `CONSENSUS_VERSION`
  is 13, so every consensus facet's `facet_id` changes; values change only where a parent holds such rows. Minor:
  added columns.
- **`write_vcf` marks a row derived from a reference call, and `load` reads the mark back** (RM355, D9). A `calls` row
  whose `evidence_basis` is `ref_block` (a variant `liftover` derives where a reference call covers a base the target
  writes otherwise) is written with INFO `JUST_VCF_EVIDENCE=ref_block`, declared in the header only where such a row
  is, and counted in a warning; a reader that ignores the key still reads a valid record. `load` reads the key into
  `evidence_basis` (`ref_block`, else `assay`; any other value is counted in a warning and read as `assay`), and
  `keep_fields` refuses it as carried. Readers test `DERIVED_EVIDENCE` (exported), the set of values a derived row
  takes, so D13's inferred-from-silence kind (RM367) slots in as one more member. The loader's stats cache moves to `STATS_VERSION` 6. `write_vcf_zarr` writes
  the mark as `variant_JUST_VCF_EVIDENCE`. Minor: an INFO key written and read.
- **Karyotype evidence leaves out rows derived from reference calls** (RM355, D9). `sex_chromosome_evidence` already
  read `assay` rows only; a test now pins that a lifted gVCF's derived rows (`evidence_basis = ref_block`, hom-ALT at
  the block's ploidy, the block's MIN_DP as depth) change no line, and that the same rows marked `assay` would. No
  value changes.
- **`reference_support` tells a block by its frame, not by `evidence_basis`** (RM355, D9). A `calls` row marked
  `ref_block`, which `liftover` now writes where it derives a variant from a reference call, was taken for a block,
  and with no block kind it answered `no_call_block`. It now answers `call`, stating the source's base, an ALT on the
  target. `genotype_evidence` and `genotype_evidence_at` keep calls before blocks at one position the same way.
  `EvidenceBasis.REF_BLOCK` now reads "materialised from a reference call". No facet held such a row before, so no
  answer changes on an existing facet. Patch.
- **A VCF's contigs 23 to 26 stay as named; PLINK's codes are read only where PLINK's numbering is written** (RM357,
  S13 from just-dna-lite). `schema.CONTIG_ALIASES` carried PLINK's codes (23 X, 24 Y, 25 XY, 26 MT) beside the
  spellings, and every reader applied it, so a VCF declaring contigs 1 to 38 and X, or a real cow genome, loaded with
  contig 23's calls on X, 24's on Y, 25's on XY and 26's on MT, silently. The codes now sit in their own table,
  `schema.PLINK_CONTIG_CODES`, read through `canonical_chrom(name, plink_codes=True)` (and `canonical_chrom_expr`,
  `contig_map`) by PLINK's `--recode 23` table, the array exports and a panel's sites only. VCF, gVCF, BAM and CRAM
  coverage, coverage files, site tables, CGI, key=value, Nirvana and `load_rows` keep a contig `23` as `23`. A load
  or coverage read whose contigs are numbered past 22, bare or `chr`-prefixed (`23`, a dog's `chr23`), warns once, with the count: such a file is no human genome, and
  its build, karyotype and callset type, read by a human genome's layout, do not describe it. A VCF numbered so gets no
  inferred callset type (the cow cut and a dense synthetic genome typed `panel` before; S13 saw dog, cow and horse typed
  `wgs`), so `absence_means` is `unknown`; a type the header states stands. A VCF Zarr store (RM359) is read so too:
  it warns once and gets no inferred type. A non-human file gets no build from its
  contig lengths, so its karyotype is `no_build`. An opt-in test reads a cut of a public cow VCF
  (`JUST_VCF_NONHUMAN_DIR`, `scripts/nonhuman_vcfs.py`, one of the files S15 named). **Values change** on files with
  contigs 23 to 26 outside PLINK's tables and the arrays, a human VCF written with PLINK's numbering included, whose
  23 is no longer read as X, and on VCFs numbered past 22, whose inferred `callset_type` and `absence_means` are withheld. `COVERAGE_VERSION` 3: every coverage facet's `facet_id` changes, and `alignment_coverage`
  computes a cached file's windows again. Patch.
- **`readings`: what each facet says at every allele, one row per allele and facet** (RM323, the facet grid's item
  3). `concordance` takes two facets; `readings(person)` reads all of them at every allele any states, by
  `consensus`'s own reading code, and gives each reading out with a state (`carries`, `reference`, `other`,
  `no_call`, `unreadable`, `filtered`, `not_looked`), where it came from (`stated`, `site`, `ref_block`, `absence`
  or why the facet says nothing), the genotype, its copies of the allele, the filters and the grade. Indels meet by
  VRS id. The long frame is spilled per contig under the cache (`readings/`) and scanned lazily, never collected
  whole. `Readings.summary` counts agreement patterns by stated library, route and caller (`summarize_readings`
  takes any grouping); `Readings.pairs` counts what each pair of facets states, and a pair that states the same
  alleles with the same copies throughout (one run read twice) is warned of. A `ref` block of GQ 0 reads
  `reference` with `block_gq` 0, counted in a warning. Its test is agreement with `concordance` on every pair of a
  synthetic set. `consensus` is unchanged. Cache manifests gain `source_sha256s` and `source_paths` for an entry
  read from several sources, so `clear_cache(source=...)` removes a reading with any of its genomes. Minor: added.

- **`load` reads a VCF Zarr store** (RM359, asked as S15 by just-dna-lite). A directory whose root attributes
  name a `vcf_zarr_version` sniffs as the new format `vcf_zarr`, whatever it is called; polars-bio reads it
  (Zarr format 2, version 0.4), and the rows are made by the VCF loader's rules, so a store gets a VCF's facet.
  A store `write_vcf_zarr` wrote loads back with every carried `calls` column as written, except what the store
  cannot hold, which is said: `source_gt` null (the genotypes are integers), a row with no GT back as `./.`,
  FILTER `PASS` withheld where polars-bio's rendering cannot tell it from FILTER `.` (it renders a row with no
  flag as PASS), `absence_means` unknown where the store's root counts blocks it left out, `ref` back in
  `source_ref`, no VRS ids, PSO, PSQ, imputation quality or SVCLAIM, and a row the writer wrote unphased for a
  hapLink or PSL set back unphased (a false negative the store does not record). A stated callset type is not
  carried: it is inferred again from the rows, as after a `write_vcf` round trip. `sample_meta`,
  `ploidy_statements` and `method_steps` are null unless the store's `vcf_meta_information` states them
  (`write_vcf_zarr` writes `fileformat` alone); `vcf_version` is the store's. `source_sha256` is a digest of
  the store's files. Contig lengths are read where the codec is none, gzip or zlib; a Blosc store's (bio2zarr's)
  are unknown. Another version or Zarr format 3 is refused with the new `VcfZarrStoreError`; `keep_fields` is
  refused for a store for now, its other arrays listed in `dropped_fields`. `vcf_samples` lists a store's
  samples. The command line takes a store's directory as its input (any other directory is a usage error
  naming no path), and refuses one polars-bio cannot read with the new exit code 14
  (`ExitCode.VCF_ZARR_STORE`), in its own words; `VcfZarrStoreError` carries `reason` and `version` for it.
  `loaders.vcf.shape_records` is `read_records`' shaping, split out for the store's records. The
  example store is `assets/vcf_zarr/example.vcz`; FORMAT_REGISTRY.md regenerated. Additive: minor.
- **PLINK 2 filesets load** (RM358, S14 from just-dna-lite). `load(path)` reads a `.pgen` (recognised by its magic
  bytes `6c 1b` and a PLINK 2 storage mode, format `pgen`) with the `.pvar` and `.psam` beside it, through polars-bio's
  `scan_pgen`, one sample at a time: `load(path, sample=…)` by IID, `just_vcf.pgen_samples(path)` listing them. The
  `.pvar`'s REF is the row's `source_ref` only where the `.pgen` header states it is the reference's (control byte
  bits 6-7); a provisional REF (a PLINK 1 import's A2, or a header that does not say) makes the row one of observed
  letters, which `resolve_ref` reads as an array's, so an A1/A2 guess is never confirmed. The build comes from the
  `.pvar` header (`##reference`, `##contig`), else is unknown; PLINK's codes 23 to 26 are X, Y, XY and MT, read by
  RM357's `PLINK_CONTIG_CODES` only where the `.pvar` has no `##chrSet` line. Depth, quality, FILTER, blocks and caller are not
  stated, so they stay null; a stored dosage is read, polars-bio's derived one is not. A `.pgen` inside an archive or
  compression layer, a missing companion, or repeated IIDs are refused with `PgenFilesetError`, CLI exit 13 (new).
  The CLI's no-sample refusal now reads for a `.psam` too. A `.pvar` ALT of `.` (PLINK 2's missing allele) is
  refused whole by polars-bio 0.37.0, an upstream gap left as it is. PLINK 1 filesets stay unread; FORMATS.md, the
  README and the refusal of a file not named `.pgen` give the lossless conversion, `plink2 --bfile <prefix>
  --make-pgen --out <prefix>` (its REF provisional, so read as letters, unless plink2 gets `--ref-from-fa`). New: format `pgen`,
  `pgen_samples`, `PgenFilesetError`, `ExitCode.PGEN_FILESET`; docs/SCHEMA.md "PLINK 2 filesets", FORMAT_REGISTRY.md
  regenerated. Additive: minor.
- **`liftover` reads a base in a one-base chain gap as aligned** (RM351, D8). A single-base row (REF and every ALT one
  base, a site record with no ALT included) on a base the chain leaves out as a gap of exactly one base on both sides
  (a `size 1 1` line) was left behind as `no_chain_block`. It is now placed at the offset of the blocks either side and
  its REF compared with the target's base as on any row: kept, swapped where that base is an ALT, or
  `ref_mismatch_after_lift`. A gVCF block over such a base is cut there and the base compared, as RM335 compares a
  block's bases. Looked up per base, never by merging the chain's blocks, so steps 2b and 2c see the same gaps; an
  indel meeting the gap, a longer equal gap and a base another chain covers lift as before. bcftools +liftover's
  `--max-snp-gap 1` is the idea (docs/PROVENANCE.md). On public GIAB HG002 v4.2.1, chr21 and chr22, through hg19ToHg38,
  70 of 70 called sites and 58 of 58 reference sites there agree with GIAB's GRCh38 benchmark, while gaps of 2 to 5
  bases agree at 1 of 4 reference sites and stay unlifted (opt-in `tests/test_liftover_gap_base_hg002.py`).
  `lift_positions` keeps `chain_gap`, and the pyliftover test oracle (`tests/pyliftover_oracle.py`) does not read these bases.
  **Values change**: such rows and block bases are lifted where they were left behind, and `LIFT_VERSION` is 23, so
  every lifted facet's `facet_id` changes. Minor: rows lifted that were not; no shape changes.
- **Packaging: the `liftover` extra is gone; pyliftover is a test oracle** (RM328, RM336, RM350; D8). 0.2.1's
  `liftover` extra named pyliftover, which no code imported; it is removed, and no extra takes its place, so
  `pip install "just-vcf[liftover]"` now installs the core alone with a warning that the extra does not exist (uv's checked on the built wheel). `liftover` and
  `lift_positions` stay in the core, with their names and answers. pyliftover is a `dev` dependency: the test suite's
  second reading of a chain (`tests/pyliftover_oracle.py`) runs the core's lift with each position looked up by
  pyliftover's `convert_coordinate` and the chain's blocks taken from pyliftover's own parse of the file, everything
  after the placement being `liftover`'s code, and checks the two agree row by row and reason by reason on the core's
  own suites (`test_liftover`, `test_liftover_bnd`, `test_liftover_repeats`, `test_lift_positions`), and opt-in on
  UCSC's hg19ToHg38, hg38ToHg19, hg38ToHs1 and hs1ToHg38 chains, all alike. The library never imports pyliftover,
  which a test now checks. The oracle was built first as `just_vcf.conversions` behind a `conversions` extra (D4),
  neither ever released; D8 kept the core's lift, since the oracle places call rows about fifty times slower for the
  same answers (docs/SCHEMA.md). Breaking, pre-1.0, for an install that names the `liftover` extra.
- **The partial-`assembly=` warning no longer says a species-only line states none** (RM340). Where only some
  `##contig` lines name a reference, the warning read "N of M ##contig lines state an assembly=", which a line
  tagged `assembly=Homo sapiens` does. It now reads "N of M ##contig lines name a reference in assembly=; reference
  left null". Such lines stay in the count: a species tag names no edition for its contig, so filling `reference`
  from the other lines would guess that one's. **Values change**: the warning's text. Patch.
- **A reference of names joined by `/` states the GRCh38 mask where one of them does** (RM340). `GRCh38/hs38DH`, now
  kept whole as `facets.reference`, read as one word and so stated no masked edition. `masked.names_masked_edition`
  now reads each joined name on its own, and one masked edition among them states the mask (`hg38` beside it says
  nothing either way). No public header carries such a name. **Values change**: a facet with such a reference gets
  the analysis sets' masked spans as `no_call` blocks, as RM332 describes. Patch.
- **A `##contig` `assembly=` of names joined by `/` gives the build its names agree on** (RM340). `facets.reference`
  now keeps `GRCh38/hg38` whole, but the build hint read only a single name, so such a header named no build. Each
  `assembly=` hint now also reads names joined by `/`, one of them its build's and every other one a name some hint
  reads (rCRS included, which names no build): `GRCh38/hg38` names GRCh38 and `GRCh37/Mito:rCRS` GRCh37, while
  `GRCh38/hg19` names both and is the conflict any two builds are (build unknown, with the warning). A part no hint
  reads (`GRCh38/plantedlab`) or a leading `/` names nothing, as before; a `chm13` or `t2t` name no longer runs on
  past a `/`. FORMAT_REGISTRY.md regenerated. No public header (272 read) carries such a tag. **Values change**: the
  build of such a header is named where it was unknown. Patch.
- **`###reference=` and `###contig` lines fill `facets.reference`, as they fill the build** (RM340). Veritas's SV and
  CNV uploads (F7, two public headers) put a third `#` on `##reference` and on every `##contig` line. The build hints
  already read those two keys' text; the method chain did not, so `reference` came back null beside a build of
  GRCh37. Now the chain reads the two keys as it reads `##reference=` and `##contig`'s `assembly=` (a third `#`
  counted in the same lines, so a tag only some of them state is still partial). A `###contig` line still declares
  no contig, and no other `###` key is read. **Values change**: such files' `reference` is `hg19.fasta` where it was
  null. Minor: a field filled where it was null.
- **A `##reference=` or `assembly=` naming only the species states no reference** (RM340). `Homo sapiens` (or
  `Homo_sapiens`, `human`) says which organism, not which edition: Broad's hg38 dictionary carries it as `SP:` beside
  `AS:38`. A bare value only: a path named for the species (`/refs/human`) still names a file, withheld. It was written `<file>`, which says a reference's name was withheld; now it states none, as an empty value
  does, so the caller's reference or the other source fills `reference` where one names it, and otherwise it stays
  null. Beside `##reference=GRCh38` it no longer draws the "written differently" warning; among `##contig` lines that
  name an edition it counts as a line that states none. No public header read (272) carries it. **Values change**:
  `facets.reference` of such a file is null (or the other source's name) where it was `<file>`. Patch.
- **Plain reference names real headers write are kept, not withheld as `<file>`** (RM340, RM331's residual). Read
  from the `##reference=` and `##contig` `assembly=` values of 272 public VCF headers (PGP-HMS, GIAB HG002 GRCh37, the
  two Zenodo genomes the sibling suites use). Genes for Good writes `##reference=GRCh37/Mito:rCRS` (61 headers): the
  path cut took `Mito:rCRS` and withheld it. Names joined by `/` where nothing marks a path (no leading separator or
  URL, no file extension, every part a known name on its own) are now one value, `GRCh37/Mito:rCRS`, and `GRCh38/hg38`
  likewise; any other `/` is still a path's and its base name is read (`plantedlab/hg38.fa` gives `hg38.fa`, as
  before), and comparisons read the last of the joined names, as the cut did, so `GRCh38/hg38` beside a caller's
  `-f GRCh38/hg38` or `/refs/GRCh38/hg38` is no dispute. `rCRS` is an assembly word and `mito` a descriptor, so
  `Mito:rCRS` alone is kept too. Words glued without a separator are read piece by piece
  (`GRCh37p13`, 23andMe's `intersection_dbSNP_23andme` header; `1000GenomesGRCh37`, Minimac3's), and `anchor`
  joins the descriptors (`hs37d5-cnv-anchor.v7`, a reference directory 6 headers name, 2 beside a DRAGEN line). Every word must still
  be known, so a name carrying any other word stays `<file>`; a bare number (`38`, `9`) names no assembly and stays
  `<file>` too. **Values change**: `facets.reference` (and a step's reference option) of such files is the name where
  it was `<file>`. No column added, `facet_id` unchanged, so a store holding the old rows refuses the new load with
  `StoreConflictError`. Patch: a wrong value corrected.
- **Promethease's spec says a loader must take the genotype out of `Name` before `ids_expr`** (RM341). `Name` holds
  the site with its genotype (`rs1333049(C;G)`), and `ids_expr` splits on every `;`. A note in the spec, so in
  docs/FORMAT_REGISTRY.md; Promethease still has no loader. No behaviour changed.

- **A 23andMe chip guess counts a row as internal when any of its ids is** (RM341). `chip.id_profile` read only each
  row's first id, so a re-saved 23andMe table joining ids with `;` (`rs…;i…`) lost the internal id from the generation
  profile, and the guess could move to another generation or none. A row now counts once, by its lowest internal id,
  wherever it stands; a row of one id reads as before. Patch: a wrong value corrected.

- **SCHEMA.md says a `;` in a table's id field splits wherever it stands** (RM341, RM333's residual). Measured: of
  the 692 PGP-HMS uploads of the table formats `load` reads (514 million ids), 189 SelfDecode rows and 3 PLINK
  `--recode 23` rows join ids with `;`, and no id is left with an unbalanced bracket or quote, which a `;` inside
  a bracketed or quoted name would leave (2 ids hold brackets, SelfDecode indel probe names with the gene in
  parentheses, whole); no loadable format's example has one either. Promethease's `Name`
  (`rs1333049(C;G)`) holds one in its 2 uploads and its example, and has no loader. No behaviour changed.

- **A row of several ids is tested through the chip overlap and `resolve_ref`'s rsid lookups** (RM341, RM333's residual).
  A table joining several ids of one site with `;` gives a row of several `ids` since RM333. Two tests now load such
  rows and compare them with the same ids written one to a row: the marker overlap counts every id of a row, a marker
  written twice once (`tests/test_chip.py`), and `resolve_ref` matches an `I`/`D` code row and a mixed-strand row
  withheld for its probe's allele pair by any of its ids, on its own contig, leaving a row whose ids name two indel
  sites or two pairs as loaded, counted (`tests/test_probes.py`). The code already did so; each test fails when its
  lookup reads only a row's first id, or (the overlap) keeps a repeat. No behaviour changed.
- **`method_atlas` gives each rate a block interval, X and Y rows of their own, and keys that keep unlike counts apart**
  (RM327, RM334). Discordance clusters by chromosome: on two public CGI/freeBayes pairs the chromosomes' rates spread 4 to
  43 times as far as a binomial (docs/METHOD_ATLAS.md), so the plain Wilson intervals were 2 to 6.6 times too narrow there.
  Each atlas row now carries, beside the plain interval (unchanged), `discordance_block_n`, `discordance_block_ci_low`,
  `discordance_block_ci_high` and `discordance_block_withheld`, and the same four for the one-sided rate: the Wilson
  interval at the effective number of alleles the delete-one-autosome jackknife gives (`weighted_block_jackknife`),
  withheld with its reason off the autosomes, at 30 events or fewer, and on fewer than ten autosomes. The key gains
  `contigs` (`autosomes`, `X`, `Y`, `MT`, `other`), `region_set_digest` (a `RegionSet`'s content digest, so two sets of one
  name never pool; `pool_counts` warns) and `counting_rules` (`atlas.COUNTING_RULES`). A new count,
  `filtered_reference_miss`, beside `carried_pass`: alleles a side missed at a filtered `0/0` row, which `carried_pass`
  leaves out by its rule, unchanged. `COUNTS` (what `pair_counts` returns) is now one row per contig, with a `chrom`
  column. **Rows change**: a region class's `all`-contigs row is now split into one row per contig group, so a consumer
  reading one row per (methods, class, variant class, scope, bands) sums over `contigs`; `method_error_rates`, and so
  `consensus`, already sum and give the same rates. Counts written before pool with the new keys null. `scripts/method_atlas.py`
  reuses a pair's saved counts only where both facet ids, the region set's digest, the counting rules, the contigs and
  minting match the sidecar it now writes, and pools only the plan's own pairs; saved counts from before count again once.
  Columns added and rows split by a new key: a break for a reader that takes one row per old key (pre-1.0, said here).
- **A facet called on a hard-masked GRCh38 edition reads its masked spans as no-call** (RM332, the pm's survey finding).
  NCBI's GRCh38 analysis sets (and hs38DH, the GATK bundle's `Homo_sapiens_assembly38`, the 1000 Genomes' GRCh38, all
  built from them) replace the chrY PARs and duplicate centromeric arrays on chromosomes 5, 14, 19, 21 and 22 with `N`. A
  plain whole-genome VCF called on one is silent there because its caller saw no base, and that silence read as
  reference (`weak_reference`). Now a VCF facet whose header states such an edition, by its reference's name
  (`##reference=`, the caller's command line or the `##contig` lines' `assembly=`) or by a `##contig` md5 equal to the
  masked chromosome's, gets a `no_call` block over each of NCBI's 49 masked spans (14,245,431 bases, carried as NCBI's own
  file, `just_vcf/grch38_analysis_set_masks.txt`, with the six chromosomes' definition lines; docs/PROVENANCE.md). Every
  reader of blocks answers there as at any no-call block; `absence_means` is unchanged. A call row inside a span stands
  and is counted in the load's one warning. Nothing is assumed: a reference not named, `<file>`, `hg38.fa` or Ensembl's
  release-less name changes nothing, and a liftover recorded, two references named, another assembly, or a contig whose
  `##contig` states another length or md5 leaves the spans (or that contig) unmasked with a warning. A gVCF keeps its own
  blocks only. The panel reads (`site_genotypes`, so ancestry and relatedness) now read a `weak_reference` facet's
  silence as reference only outside every block, as they already did for `reference`. **Values change**: the `blocks`
  frame of such facets gains the spans, and `reference_support`, `query` and the panel reads answer unknown inside them
  where they answered reference (tested); `concordance` and `consensus` read a no-call block before the absence rule, so
  they do too (by that rule, not run on a masked facet here). `write_vcf_zarr` counts the spans among the blocks it
  cannot write. `facets.reference` also keeps names it used to withhold as
  `<file>`: `hs38a`, NCBI's decoy set `hs38d1` (`GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz`) and
  UCSC's `hg38.analysisSet` are now known words. No column added, `facet_id` unchanged, so a store holding the old rows
  of such a facet refuses the new load with `StoreConflictError`. Patch: a wrong value corrected.

- **A header's `##contig` `assembly=` fills `facets.reference`** (RM331, the pm's survey finding). GIAB's HG002 benchmark
  names the no-alt analysis set on every `##contig` line (`assembly=human_GRCh38_no_alt_analysis_set.fasta`) and has no
  `##reference=`, so `reference` came back null. Where neither `##reference=` nor a call step names a reference and every
  `##contig` line states one `assembly=`, that value fills it, as written (quotes trimmed, a path cut to its base name,
  withheld as `<file>` unless every word of it is a known reference's, as `##reference=` is). Lines that disagree, or a
  value only some lines state, leave it null with one warning counting the lines. `##reference=` and the caller's
  reference still win; where every line's tag is written differently from the one kept, and both are sequence file names
  or neither is, a warning says so. A conflict between two references stays null. No facet column added, `facet_id`
  unchanged. Minor: a field filled where it was null.
- **A Final Report with one plus-strand allele per column loads** (RM333, the pm's survey finding). Report Wizard can
  write the plus-strand alleles as `Allele1 - Plus` and `Allele2 - Plus` instead of one `Alleles - Plus` field; such a
  report was refused, the message saying the alleles would have to come from the chip's manifest, though they are in the
  file. The spec now declares the two columns (`allele1_plus`, `allele2_plus`; FORMAT_REGISTRY.md regenerated) and the
  loader reads them as AncestryDNA's two columns are: `gt_alleles` the two observed alleles, a `-` in either a missing
  one, `source_gt` the two joined. REF still comes only from the reference. Where a file has both layouts the one
  field is read and the two columns are listed in `dropped_fields`; a half pair is refused naming the column it lacks.
  Forward, Design or Top alleles alone are still refused. Patch: a file now read.
- **Ids joined with `;` in a table's id field are split into `ids`** (RM333, the pm's survey finding). SelfDecode's own
  format note says it joins several ids of one site with `;`; a loader kept `rs3;rs9` as one entry, `["rs3;rs9"]`, so a
  lookup by either id missed the row, and SCHEMA.md already said `ids` were split. `loaders.text.ids_expr`, which every
  table loader builds `ids` with (the 23andMe layout, the vendor tables, a Final Report's probe name, the site tables'
  `dbSNP` and Big Y name columns), now gives one entry per id, trimmed, in the order written, empty entries and `.` left
  out, and null where none is left. VCF's `ID` was already split on `;`. **Values change** in `ids` for files with such
  fields (and so in what `resolve_ref`'s rsid lookups and `chip`'s marker overlap read); the `facet_id` does not, so a
  store holding the old rows refuses the new load with `StoreConflictError`. Patch: a wrong value corrected.
- **The 23andMe-layout loader drops a call on chromosome `0` and counts it**, as the vendor-table loader already did
  (RM333, the pm's survey finding). `0` is a probe the manifest leaves unplaced (PLINK `--recode 23`, Illumina's GSA
  exports); `rsid_table` kept it as a `calls` row on a contig named `0`, with no warning. Now both loaders share one
  rule (`loaders.text.drop_unplaced`): the row is dropped before its position is read, the same warning counts it
  (`N row(s) on chromosome 0 (probes with no mapped position) dropped`), and an appended export (F3) is read so too.
  **Rows change** for every 23andMe-layout file holding such rows (fewer `calls` rows, no `0` in `contig_map`, a chip
  row count over the placed rows); the `facet_id` does not, so a store holding the old rows refuses the new load with
  `StoreConflictError`. Patch: a wrong value corrected.
- **`liftover` unchanged for an indel whose room runs past a chain's edge: measured, none in HG002's benchmark** (RM337).
  Step 2c judges an indel by its haplotypes only where its room meets a gap of one chain, so one whose room runs past
  the chain's first or last block still lifts as written. On public GIAB HG002 v4.2.1, its whole GRCh37 benchmark
  (autosomes 1 to 22) lifted to GRCh38 through UCSC hg19ToHg38, none of 584,403 indels held by one chain has such a
  room; a synthetic insertion at each of 1,922 chain ends does. docs/SCHEMA.md "Lifting", step 2c, records the count.
  New opt-in `JUST_VCF_GIAB_DIR` for `tests/test_liftover_chain_edge.py`, which counts over whatever contigs its
  inputs share. No value changes.

- **The weakest block over a deletion's REF span grades `consensus`'s vote** (RM339, RM329's residual). Where several
  `ref` blocks tile the REF span of a deletion or an MNV (a gVCF cuts its blocks where the GQ band changes), the facet's
  vote of zero copies was graded by the block over the first base alone, though a later block may state far less. It is
  now graded by the block that states the least confidence in hom-ref by the block rule: the lowest GQ under `gq`, the
  lowest `-10·log10(1 − p_0)` of the likelihoods under the default (that block's vector whole), the lower of the two
  under `lower_of_gq_and_likelihoods`. A tiling block lacking what the rule reads withholds the number for the span:
  zero copies, unquantified, as a lone block lacking it. `intervals.span_blocks` picks the block for every caller.
  `concordance` carries no block grade and is unchanged. **Values change** in `consensus`'s posteriors for such alleles;
  `CONSENSUS_VERSION` 12, so a consensus cached earlier is recomputed. Patch: no shape changes, but values do.

- **`consensus` compares parents' collections contig by contig, as `concordance` does** (RM330). Parents whose REF was
  read from different collections were refused for their digests alone; they are now read on the contigs whose refget
  sequence is one in every collection, by the check `concordance` runs, moved into `just_vcf.one_assembly` and shared by
  both: the same refusals and messages where a primary contig differs or none is shared (RM326's editions hint included),
  a warning counting the contigs read, and one naming the contigs with calls left out. `consensus` takes
  `reference=` (default `reference_dir()`), opened only where collections differ. Such a consensus facet's
  `ref_seqcol_digest` is null. `CONSENSUS_VERSION` 10. Minor: a refusal lifted and an argument added.
- **A reference block speaks for a deletion or an MNV only over its whole REF span** (RM329, the pm's survey finding).
  Facet `a` calls `ACGTA>A`; facet `b` has a `ref` block over the first two bases and `./.` or nothing over the rest.
  `concordance` read `b`'s silence as `ref_block` (which the atlas counts as a one-sided reference) and `consensus`
  counted `b` as contradicting the deletion, though the block says nothing of the bases deleted after it. Now `ref_block`
  holds only where every base of `pos..pos+len(REF)-1` reads `ref`, one block or several tiling it; a `no_call` block
  over a base of it gives `no_call_block`, a base with no block `unknown`, and `consensus` reads that facet as silent.
  Each counted in a warning. One rule for both, `intervals.span_blocks`. Insertions (REF is the anchor base) and SNVs
  are unchanged; `query` already read the whole span. **Values change** in `concordance`'s `absence` and in
  `consensus`'s votes and posteriors; `CONSENSUS_VERSION` 11 (10 with RM330), so a consensus cached earlier is recomputed. Atlas counts
  built before this may count such deletions as compared (docs/METHOD_ATLAS.md). Patch: no shape changes, but values do.

- **`consensus` warns on parents that share a stated library** (RM324). Two callers over one library's reads are not
  independent evidence, which the posterior still assumes: one warning line per shared `stated_library` names its facets
  with their count, and, where some parent states a library, one more counts the parents that state none, whose
  independence is unknown. Labels match exactly, as recorded, and are never printed (a shared library is given by its
  ordinal). Nothing is refused
  and no row changes; `CONSENSUS_VERSION` stays at 9. Patch: warnings only.

- **`load` and `load_rows` take the library, aligner and route the caller states** (RM320, schema 0.0.28). Three new
  `facets` columns, `stated_library`, `stated_aligner` and `stated_route`, beside the header-read `aligner`: recorded as
  stated, null where not stated, written to every facet a load returns and inherited by every derived facet; a consensus
  keeps each where its parents all state the same. `stated_route` is one of `STATED_ROUTES` (`linear`, `lifted_reads`,
  `graph_projected`, exported); anything else, or a blank library or aligner, is refused before the file is read. A header
  that records another aligner than the stated one gives a load warning, counted by header aligner, and keeps both. The
  statements do not enter `facet_id`, so a store refuses a held facet re-added with other statements (`StoreConflictError`,
  whose message now says so). A store of 0.0.27 migrates with the three null (`migrate_store`). Minor: added columns and
  arguments.

- **`concordance` tells two editions of one assembly from two assemblies** (RM326). Two collections whose differing primary
  contigs all have one length in both (GRCh38's no-alt analysis set against Ensembl's primary assembly: masks and IUPAC codes
  written as `N`) are still refused, now with "read both facets' REF against one collection" (`resolve_ref` on each facet as
  loaded) and both collections' digests, since a lift would move nothing. A length that differs, or no primary contig in both, keeps "lift one onto the other's
  assembly first". Patch: same refusal, another message.

## 0.2.2 — 2026-12-25

Ancestry's PCA path fixed for files that miss panel sites (RM346, S11 from just-dna-lite); nothing else changes. Patch:
the values change, ancestry results (`pc_coords`, the vote, `proportions`, the jackknife's fields) for any facet that
misses panel sites; no field or shape changes.

- **Ancestry's PCA path projects a facet on the panel sites it read, not with the unread ones at the panel's mean**
  (RM346, S11 from just-dna-lite). `infer_ancestry` projected through FRAPOSA's `project_samples`, which sets an
  unread site to the panel's mean, so a facet that missed sites was pulled toward the panel's centre in proportion
  to what it missed: just-dna-lite measured exact-population accuracy on `hgdp_1kg` with real people held out at
  0.80, 0.53, 0.23 and 0.12 at 0, 20, 40 and 60 % of sites removed at random. Now it projects on the sites read
  alone (`pca.project_dosage`, through `project_restricted`, which recomputes the reference's SVD on those sites
  from the panel's factors), and each leave-one-chromosome-out replicate keeps the sites read off its chromosome
  instead of every site there, read or not, so a replicate is the facet placed as though it had never read that
  chromosome. Measured here on `hgdp_1kg` with 217 people drawn from the panel's factors (not held-out genotypes):
  fine population 0.62, 0.52, 0.27 and 0.08 at 0, 20, 40 and 60 % removed before, 0.62, 0.62, 0.62 and 0.62
  after; broad group 0.98, 0.98, 0.85 and 0.51 before, 0.98 throughout after. The jackknife's
  `too_few_sites_per_block` now counts the sites read a replicate keeps. `DEFAULT_COVERAGE_FLOOR` stays 0.2, read
  again on the new curve (its docstring no longer describes a pull toward the centre);
  `scripts/ancestry_missing_sites.py` re-derives the curve on a panel. **Values change**:
  `pc_coords`, the vote, `proportions` and the jackknife's fields of any facet that misses panel sites (arrays,
  low-pass, filtered VCFs); a facet reading every site moves only within the Procrustes fit's tolerance (under 1e-4 in
  the tests). No field or shape changes. Patch: a wrong value corrected.

## 0.2.1 — 2026-12-23

The two liftover faults 0.2.0 named as known (RM335), fixed; nothing else changes. Patch: wrong values corrected; some rows
that lifted before now stay behind with a reason.

- **`liftover` no longer states a wrong genotype for an indel in a repeat whose length differs between the assemblies**
  (RM335, `LIFT_VERSION` 21). Source run `TTTT`, target `TTTTT`, a person `G>GT` 1/1 (five Ts on both copies) lifted
  unswapped as `G>GT` 1/1 with no reason, which spells six. Where a gap of one chain, read as a change of its own and rolled
  through the repeat, shares a place to sit with the row's indel, each allele's haplotype over the repeat is now compared
  with the target's sequence there: the row keeps, swaps (here `GT>G` 0/0: the person's run is the target's), or stays
  behind as `gap_in_change` when no allele is the target's (`G>GTT` against five Ts). The lifted alleles are trimmed as
  `normalize` trims. An insertion on a block's last base beside a gap's target bases, which could sit on either side of
  them, now goes the same way (docs/SCHEMA.md, "Lifting", step 2c). A lifted facet's `facet_id` changes with the version.
  Patch: a wrong value corrected.
- **A lifted `ref` block no longer says reference over a base where the two assemblies differ** (RM335, `LIFT_VERSION` 22).
  The block is cut there and the base stays behind as `ref_mismatch_after_lift`, counted in `Lifted.block_reasons`; a
  `no_call` block lifts whole. The opt-in pyliftover block check (`tests/test_liftover_chain.py`) leaves those bases out of
  its expected pieces, read from the store. Patch: a wrong value corrected.

## 0.2.0 — 2026-12-23

Cut from what was finished on `main` (the person's D6, desk #961). Minor: added columns, reasons and functions; nothing a
0.1 consumer reads is removed or renamed. It carries 0.1.1's fix too (S9, `import just_vcf` starts no Polars thread pool),
which was built for upload on its own branch. The entries under this heading were Unreleased until now; schema v0.0.27. Tested on polars
2.x (the lock) and 1.44.2: 3,335 passed on each.

**Known faults, in 0.1.0 as well; fixed in 0.2.1 (RM335):**

- **`liftover` can state a wrong genotype for an indel in a repeat whose length differs between the assemblies.** Source run
  `TTTT`, target `TTTTT`, a person `G>GT` 1/1 (five Ts on both copies) lifts unswapped as `G>GT` 1/1 with no reason, which spells
  six. Measured on public GIAB HG002, chr21 and chr22, GRCh37 to GRCh38: 203 such rows lifted, and none of the 198 inside GIAB's
  confident regions is in its GRCh38 benchmark, where 14,555 of the other 14,561 lifted indels are. Until 0.2.1, treat a lifted
  indel in a repeat as unchecked.
- **A lifted `ref` block still says reference over a base where the two assemblies differ.**

- **Strelka2 is named as a caller** (RM321). A header with `##source=strelka` and Strelka2's germline
  `##content=strelka germline small-variant calls` gives `caller` `Strelka2` and `caller_version` from `##source_version`
  (`2.9.10`), and its `configureStrelkaGermlineWorkflow.py` command line becomes its call step. Before, `caller` was null.
  Strelka 1 writes the same source line, so a somatic Strelka header stays unnamed; Strelka to 2.6.0 wrote `starling` and
  still reads as Isaac Variant Caller. Checked on a real 2.9.10 germline genome VCF and variants VCF (Galaxy's Strelka
  test outputs): blocks and block detection read as before, and so does FT, though every FT there is `PASS`. Its blocks
  carry no grade and lose their FILTER (F37, open).
  Minor: a value appears where null was.

- **`lift_positions` lifts nothing onto a target contig the chain gives two sizes** (audit 21): its new reason `target_sizes_disagree`, as
  `liftover` drops such a contig. Two minus-strand chains differing only in the target's size were read as one mapping. Minor: an added reason.
- **docs/SCHEMA.md's status line names v0.0.27**, the version the code writes (audit 21); `tests/test_schema.py` now checks the two agree. Docs.
- **A `load_rows` facet has `dropped_fields` `[]`** (audit 21), nothing dropped, where it was null, which SCHEMA.md keeps for a format with
  no notion of fields. Patch.
- **`load_rows` counts a position past 4,294,967,295 as a refused row** (audit 21): `pos` or `end_pos` past `u32` raised polars'
  own `InvalidOperationError` from `conform`'s cast, not the counted `ValueError`. Patch.
- **`load_rows` refuses a blank `chrom`** (audit 21), counted with the null ones: `""` passed as a contig of its own. Patch.
- **`load_rows` refuses a `source_ref` of letters other than A, C, G, T and N** (audit 21), counted: a `Z` was kept and, left unread by
  `resolve_ref`, written as REF. The VCF loader and the writer have the same gap, recorded as F38 in docs/DOGFOODING.md. Patch.
- **`load_rows` takes `pos` 0 for an insertion before a contig's first base** (audit 21), an empty `source_ref` there, as the CGI
  loader writes it and `resolve_ref` anchors it. Any other `pos` below 1 is still refused; its reason now reads "a position below 1". Patch.
- **`load_rows` leaves an insertion point's `end_pos` null** (audit 21): an empty `source_ref` got `end_pos = pos` where the CGI loader
  writes null, and a null the caller gave was filled. Patch.
- **`load_rows` refuses an `end_pos` inside the REF span** (audit 21): `pos=100, end_pos=100, source_ref=AT` was kept, and `write_vcf`
  wrote `END=100`. An `end_pos` before `source_ref`'s last base is now refused, counted. Patch.
- **`load_rows` infers a content filter from the rows when no `variant_classes` is stated** (audit 21), as SCHEMA.md promised and
  as a file's load does: 10,000 alleles or more, all but 1% of one class, give `content_filter` with basis `rows`. Patch.
- **`load_rows` refuses a list column of another inner type** (audit 21): a Boolean or float `gt`, or a `gt_alleles`, `alts` or `ids` of
  anything but strings, was cast, so `[False, True]` became the genotype 0/1. It is now refused, counted. Patch.
- **The suite no longer writes to the user's cache.** A module- or session-scoped test fixture loaded before the per-test
  cache was set, so its spills went to the real `~/.cache/just-vcf`, where one went missing mid-run (two
  errors in `tests/test_reference_support.py`). `session_cache` in `tests/conftest.py` now points those at a temporary
  directory; `tests/test_cache.py` checks it. Tests only.

- **gtars 0.12.1 is the floor, from 0.10.0** (RM319). `mint_vrs_ids` takes an indel's state from gtars: `normalize_allele`
  now returns the repeat unit of a `ReferenceLengthExpression` (our databio/gtars#282), so our own search for it
  (`_factors_descending`) is gone. Ids are unchanged: VRS 2.0's, as vrs-python 2.3.3 and gnomAD v4.1.1 mint, checked by the
  oracle tests. A consumer locked on gtars below 0.12.1 must move up. Patch.

- **`load_rows` makes a facet of a caller's own genotype rows** (RM317, asked by just-prs as S10). It returns a `Loaded`, so
  ancestry and every other reader works on it. The caller states the assembly, what an absent site means, the variant classes and the callset
  type; whatever is left out is unknown, an unstated absence never reads as reference, and an absence is refused
  without the classes it speaks for. An array's letters stay observed alleles, never
  REF. docs/SCHEMA.md ("A facet from a caller's rows") lists what each public function answers. It replaces just-prs's
  `loaded_from_genotypes` and its imports of our internals. New public name: `load_rows`. Minor: additive. **One
  grouping changes**: facets that name no source file no longer count as one source. Besides these facets, that touches only a step run on a
  consensus of several files; two such used to be taken for one source and were not checked against each other.
- **`lift_positions` lifts bare positions through a chain file** (RM318, asked by just-prs as S10). A frame of contig
  names and 1-based positions goes in and comes back whole, with `lift_chrom` (spelled as the caller spells it),
  `lift_pos`, `lift_strand`, `lift_check` (`not_run`: no reference is read, so nothing is checked) and, for each row that did
  not lift, its `lift_reason`: no chain there, a gap, more than one place, and six more told apart (docs/SCHEMA.md,
  "Lifting bare positions"). It replaces just-prs's `lift_frame`, which drops a position on the minus strand where this
  returns it with its strand. New public names: `lift_positions`, `LiftedPositions`. Minor: additive, nothing else changes.
- **`import just_vcf` starts no Polars thread pool** (S9, just-prs). One constant was read from a dtype with a Polars
  operation at import, which started the pool, so a process that forked after the import (a server's workers) waited for
  ever at its first parallel Polars call. The constant is written out and a test holds it to the dtype;
  `tests/test_import_fork_safety.py` checks the import's threads and a load in a forked child. Patch: no value changes.
- **The worldwide ancestry panels are checked** (RM5): just-prs's published `1000g` and `hgdp_1kg` (GRCh38) work with
  `infer_ancestry` unchanged, and two public whole genomes are placed alike on both (docs/ANCESTRY_PANELS.md).
  The opt-in panel test now draws 12 people a group and compares each with the panel's own vote; it rebuilt one a
  group by rounding, which read Europeans as AMR. The library is unchanged.
- **The suite runs with progress bars off** (P26): `tests/conftest.py` sets `TQDM_DISABLE=1` before
  polars-bio is imported, since tqdm can raise when a garbage collection finalizes an unclosed bar.
  Development only; the library leaves a caller's bars as they are.
- **The README states the CPU just-vcf needs** (S8, just-dna-lite): on x86-64, one with AVX2, since
  polars-bio's PyPI wheels are built with `-Ctarget-cpu=skylake` and importing one on an older CPU ends the
  process. Documentation only; a wheel that runs there is polars-bio's to publish, and RM315 waits on it.
- **The suite runs on four workers** (desk #722): pytest-xdist joins the dev group, and merges and
  builders run `pytest -n 4` on both polars majors. Development only; the package is unchanged.
- **A per-row marker of a REF the source stated, `calls.source_ref_read`** (RM314; schema 0.0.27;
  `LIFT_VERSION` 20; every step's spill re-keyed by the schema version its name and key carry). Every
  loader sets it (True where it read a `source_ref`, False on array rows and on a site table's row whose
  REF text is unreadable), every step carries it, and `rejoin_split` and `consensus` write True on the
  rows they state. **Behaviour change**: `liftover` routes a row by it, so a non-VCF row that states its
  REF (Color, CGI, the CASAVA, SOAPsnp, Big Y and GET-Evidence tables, Nirvana, the key=value table) and
  that `normalize` moved, clearing `source_ref`, swaps and complements as the stated row it is, where it
  was read as an array row and a homozygous call swapped lost its ALT (shown on Color, CGI `var` and
  Nirvana; a GET-Evidence facet's rows that state no `ref_allele` stay array rows beside the ones that
  do). RM313's per-facet VCF routing is gone as a route; it stays as the fallback for a row whose marker
  is null, counted in the warnings. `resolve_ref` infers no build from a facet whose source states its
  rows' REF (a VCF loader's, or one whose every row states it): a VCF with no meta lines (`vcf_no_meta`,
  no version line) was sent into inference from its rows, scored none and was refused for that; it is
  now refused for stating neither contig lengths nor an assembly, the same `ReferenceMismatchError`.
  `mint_vrs_ids` reads an `I`/`D` allele as an array code by the marker, with the same ids (no stated row
  holding one is ever moved). A store of 0.0.26 migrates with the column filled where its rows prove it
  (a row holding a `source_ref`, a VCF loader's facet, a genotype table, a facet read from a file), null
  and named (`FilledUnknown`) on a derived non-VCF facet's rows with no `source_ref`. Minor: an added
  column. Tests: `tests/test_source_ref_read.py`, `tests/test_load_seams.py`, `tests/test_store_migration.py`.

- **An opt-in `keep_fields` round trip on a public whole genome** (RM313). `tests/test_keep_fields_public.py`
  loads Livia Zaharia's DRAGEN genome (Zenodo 19487816) with twelve kept keys, one of each Number (1, 4,
  A, R, G, `.`, a Flag) and Type, writes it with `write_vcf` and loads it again: the declarations, the
  struct's dtype and every row's `extra` come back equal (5,064,598 calls, about 2.5 minutes). It reads
  the new opt-in `JUST_VCF_PUBLIC_GENOMES_DIR` and skips without it.

- **`liftover` reads a VCF facet's rows as VCF rows after `normalize` or a lift** (audit 20; no schema
  version change, `LIFT_VERSION` 19, so a lifted facet's `facet_id` changes). **Fix**: a row with no
  `source_ref` was lifted as an array row, its ALTs derived again from the genotype, and `normalize` and
  `liftover` clear `source_ref` on every row they move. So a normalized or already-lifted VCF facet's
  no-call lost its ALT on a swap, a hom-ref call lost its ALT on a minus strand, and a swapped row's kept
  Number R and A lists stayed on the old alleles, unwarned. A facet the VCF loader read (by its
  `format_id`) now has no array rows; its rows swap and complement in place. An array row whose ALTs are
  derived again keeps no `extra` list there but a fixed count, counted. Tests: `tests/test_keep_fields_steps.py`.

- **`liftover` carries a kept FORMAT Number=G list through a REF/ALT swap** (RM313, SCHEMA Decision 9
  B; no schema version change, no `LIFT_VERSION` bump). **Behaviour change**: where RM312 withheld it,
  a swapped row now reorders the list by the genotype permutation the swap implies, at the ploidy the
  call's GT shows (haploid, diploid, any ploidy). A list whose length is not that ploidy's genotype
  count is withheld, counted with the per-allele lists that miss theirs; one on a call whose GT shows no
  ploidy (no GT, or `.`) is withheld under a warning of its own. An INFO G list stays withheld, and G
  stays withheld on `normalize`'s split and `rejoin_split`'s join. A lift whose input carries declared
  `extra` fields keys its spill by the rule too (`liftover.EXTRA_RULE` 2), so a spill RM312 wrote is not
  reused. Tests: `tests/test_keep_fields_steps.py`.

- **A merge part's kept values keep their declaration when a later part's retry leaves the key out**
  (audit 20). `Loaded.extra_declarations` was taken from the shared header after every part of a
  freeBayes+VarScan2 merge, so where VarScan2's column held a value polars-bio cannot parse and its
  retry left a kept key out, freeBayes's facet kept that key's values with no declaration, and both
  writers left them out. The declarations are now taken as each part's read is done: a key some part
  read has one, a key no part read has none. Tests: `tests/test_keep_fields.py`.

- **`rejoin_split` reads a split row's null per-allele list as missing values** (audit 20). `normalize`
  nulls a split row's Number A or R list where every value it cut is missing, and `rejoin_split` then
  withheld the whole joined list: `AF=0.5,.` split and joined back lost the 0.5. A null list now gives a
  missing value for each of its row's alleles, as a row with no `svlen` does, so the joined list is
  `[0.5, .]` again. Tests: `tests/test_keep_fields_steps.py`.

- **`normalize` drops duplicates on the schema's columns alone** (audit 20). Duplicate removal compared
  `extra` too, so two records that state the same call and differ only in a kept value (two site
  depths) stayed two rows: the rows behind one derived `facet_id` depended on `keep_fields`, and
  `write_vcf` wrote two records for one allele. Now the derived facet has the same rows with
  `keep_fields` or without; where the duplicates disagree on a kept value the row kept withholds it
  (null), counted in `N row(s) kept of duplicates that disagree on kept value(s) in extra
  (keep_fields): those values withheld`, as `rejoin_split` withholds a disagreeing scalar. No
  `NORMALIZE_VERSION` bump (without `extra` the rows are the same, and the version names the derived
  facet); the spill's key carries the rule instead (`_EXTRA_RULE`), so a spill with `extra` written
  before is not reused. Tests: `tests/test_keep_fields_steps.py`.

- **A kept key the writer writes itself is left out, named** (audit 20). A hand-built `Loaded` whose
  `extra` declares a key `write_vcf` writes from the frames (FORMAT DP, INFO CN) had its value replace
  the writer's own and its line declare the key a second time; in `write_vcf_zarr` it named an array the
  writer writes too. Both writers now leave such a field out with the reason `a key the writer writes
  from the frames' own columns`. A load never gave one: `keep_fields` refuses a carried key.
  Tests: `tests/test_keep_fields.py`.

- **An unknown kept Flag is written as not set only with a warning** (audit 20). `rejoin_split`
  withholds a Flag its split rows disagree on (null), and `write_vcf` and `write_vcf_zarr` wrote it as
  not set without a word, turning unknown into a negative. Neither VCF nor VCF Zarr's boolean array can
  say an unknown Flag, so it is still written not set, now with one warning per write counting such
  values by field: `N unknown (null) value(s) of kept Flag field(s) in extra (keep_fields) written as
  not set by WRITER, which cannot say a Flag is unknown: info.DB (N)`. Tests: `tests/test_keep_fields.py`.

- **`write_vcf_zarr` writes a kept list's sentinel element missing alone** (audit 20). An element VCF
  Zarr reads as its own missing or fill value (text `.`, an Integer -1 or -2) blanked the whole list on
  its row, so INFO `XL=p,%2E` lost `p` and a Number=A `[2, -1]` lost the 2. Now only that element is
  written missing, in its place, and the warning counts elements:
  `N element(s) of NAME (keep_fields) that VCF Zarr reads as a missing or fill value; written missing
  there, the rest of the list kept`. A scalar's warning is unchanged. Tests: `tests/test_keep_fields.py`.

- **`write_vcf_zarr` gives each dimension one size** (audit 20). `genotypes` is as wide as the widest
  list on it, GL's, GP's or a kept Number=G field's, and `call_AD` is as wide as `variant_allele`'s
  `alleles`; each array on a dimension is padded to it with the fill value. Before, each of these
  arrays was sized from its own widest row, so one dimension could have two sizes (3 and 6 for a
  kept G list beside GL), which a reader aligning arrays by dimension cannot open. A kept key named as
  one of the writer's own dimensions (FORMAT CIPOS beside INFO CIPOS) at another width gets a
  dimension of its own, and a store that would still give a dimension two sizes is refused before it
  is written. **Behaviour change** for a store with such rows: AD and GL are wider, padded. An AD that
  is not one value per written allele (no loader writes one; VCF's nulls it) is left out on its row,
  counted, since on the shared `alleles` width it would run into the next row's place, and a row
  longer than its array is refused rather than written. Tests: `tests/test_keep_fields.py`.

- **`just-vcf load` and `convert` take a repeatable `--keep-field`** (RM312), passed to `load`'s
  `keep_fields`. `load` reports, per facet, the rows holding each kept field (`kept_fields`), never a
  value; `convert` carries the fields through its steps and writes them back out. A name the library
  refuses, or a format with no INFO or FORMAT fields, is a usage error (exit 2) in the CLI's own words; a
  key the file uses to mark split records is refused with the new exit code 12 (`ExitCode.KEEP_FIELDS`).
  Tests: `tests/test_cli.py`.

- **`keep_fields`' values are written back out, and follow their alleles through the steps** (RM312,
  SCHEMA Decision 9 B; no schema version change). Each kept key read keeps its header declaration
  (Number, Type, Description) in `Loaded.extra_declarations`, a new optional field holding
  `ExtraDeclaration`s sorted by name, empty without `keep_fields`; every step that passes `extra` on
  passes them too. **Behaviour change**: `write_vcf` writes `extra` under the source's own `##INFO` and
  `##FORMAT` lines, text percent-encoded, and a load with the same `keep_fields` reads the file back to
  the same values and declarations; `write_vcf_zarr` writes them as `variant_KEY` and `call_KEY`
  arrays. A field with no declaration of its own type, a key VCF 4.3 does not allow, or one the written
  version reserves with another Type is left out, named in a warning by reason. **Behaviour change**:
  `normalize`'s split rows carry a Number A list as their ALT's value and a Number R list as REF's and
  their ALT's; `rejoin_split` joins them in `alts` order (R where the rows state REF's value alike);
  `liftover`'s swapped rows exchange REF's and the ALT's value in a Number R list and leave the swapped
  ALT missing in a Number A list, which has no value for REF; a fixed count stands as a scalar does.
  Number G, `.` and undeclared lists are withheld as before, counted. `normalize` and `liftover` key
  their spill by the declarations too, so a spill written before is not reused for `extra`.
  `keep_fields`' refusals are now `KeepFieldsError`, a `ValueError`. The store still refuses `extra`.
  Tests: `tests/test_keep_fields.py`, `tests/test_keep_fields_steps.py`.

## 0.1.0 (prepared 2026-10-27, brought up to date 2026-11-05, not yet published)

The first release. It loads 32 formats (consumer array and table exports, VCF, BCF and gVCF, and the
older sequencing outputs PGP-HMS carries) into the facets, calls, blocks and links frames (schema
0.0.26), with build, callset type, vendor, caller and chip described per facet; reads REF from a refget
store, normalizes, lifts over and mints VRS ids; writes VCF, gVCF and VCF Zarr; compares facets
(concordance, relatedness, karyotype, a person's files grouped); and ships the `just-vcf` command line,
which prints counts and aggregates only. Pre-1.0, breaks are allowed; the entries below that break say so.

- **`load(..., keep_fields=[...])` carries INFO and FORMAT keys the schema does not** (RM310, SCHEMA
  Decision 9 B, schema 0.0.26; asked by just-dna-lite in S3 and S4). Names are namespaced as the header
  declares them, `info.DP`, `format.JDP`, so INFO/DP and FORMAT/DP cannot clash; the keys land in
  `calls.extra`, a struct after the shared columns, one field per key, sorted by name, typed as the
  header declares it (a list where Number is not 1), and leave `facets.dropped_fields`. A key the file
  does not declare, or declares in a way polars-bio cannot read, is a field of nulls with a warning and
  stays in `dropped_fields`; a file that loads without `keep_fields` loads with them. Refused with
  `ValueError`: a name not `info.KEY` or `format.KEY`, one given twice, a key a column carries already
  (named), and any name for a format that is not a VCF or gVCF. Without `keep_fields` nothing changes.
  `facet_id` is unchanged by it; the store refuses a `Loaded` carrying `extra` (`StoreError`). The schema
  goes to 0.0.26 with an identity store migration. Measured on the public DRAGEN genome S3 names (Zenodo
  19487816, 5,064,598 calls, 105 s): INFO/DP ≥ 10 beside FORMAT/DP < 10 on 21,755 calls, 10,494 of them
  PASS or `.` with QUAL ≥ 20, the count S6 gave; FORMAT/JDP on 188 calls, all of them without FORMAT/DP.
  Tests: `tests/test_keep_fields.py`.

- **`calls.extra` passes through the derived steps** (RM310). `resolve_ref`, `mint_vrs_ids` and
  `normalize`'s alignment pass it row for row; `normalize`'s split rows, `rejoin_split`'s joined rows and
  `liftover`'s swapped rows withhold its list fields (a per-ALT value cannot follow its allele without
  the header's declarations), counted in one warning each, and a joined row keeps a scalar only where
  its rows agree. `write_vcf` and `write_vcf_zarr` leave `extra` out with a warning naming its fields;
  the files are those the same rows without it give. `Person.of` reads facets whose calls carry several
  shapes of `extra` (one list over files that declare its keys differently, a facet loaded without it)
  as one struct of every field, a field's type widened where the facets differ, with a warning; a
  `consensus` with such a parent is the one a plain parent gives. Tests: `tests/test_keep_fields_steps.py`.

- **Two records of one allele are no longer read as a split** (S7, from just-dna-lite). A position whose rows
  repeat one REF and ALT fits RM270's patterns without being a split, which writes each ALT once: DRAGEN's
  targeted GBA caller and its small-variant caller each write `chr1:155235379 A>G`, one `0/0`, one `0/1`, and
  `rejoin_split` joined the two into one call with both FILTERs. `load` now leaves such a position's
  `split_signal` null and counts it in a warning of its own ("fit a split pattern but repeat one REF and ALT"),
  so `rejoin_split` keeps its rows as written. Rows a split marker tags are flagged as before.
- **The marker overlap compares an export with every GSA and OmniExpress version** (RM4). `chip_markers.json`
  holds a sample of ten Illumina manifests, one per chip version on GRCh37 (GSA v1.0, v2.0, v3.0;
  OmniExpress-12 v1.0, v1.1; OmniExpress-24 v1.0 to v1.4), where it held GSA v3.0 and OmniExpress-24 v1.2;
  sources in docs/PROVENANCE.md, 1.45 MB against 285 KB. `chip.CHIP_VERSIONS` and `is_chip_version` are
  the manifests compared with, `chip_version_families` maps each to its family, and `family_overlap`
  gives each family's best manifest with its coverage and recall. The rule is unchanged, read per family:
  the margin stands between families, never between one family's versions (they share 92-100% of their
  sampled rsids, and a margin between them would refuse every export). `chip` still names the family; the
  warnings now name each family's best manifest. **Behaviour change**: an export within the coverage floor
  of any version is named, where only GSA v3.0's and OmniExpress-24 v1.2's counted (an export of OmniExpress-12
  v1.0's markers at 0.90 coverage held 0.88 by v1.2 read unknown). The internal helpers (not in `__all__`)
  `chip_markers()`, `chip_marker_chroms()` and `marker_overlap()` are keyed by manifest, not by family,
  and the JSON's top key is `manifests`. Measured on the 108 PGP-HMS exports in the formats the overlap reads (103 FTDNA,
  2 in its space-separated layout, the rsid CSV, 2 Final Reports, of which one states its chip and one does
  not load): none changed its chip. The 96 OmniExpress FTDNA exports are held 99.9-100% by
  OmniExpress-12 v1.0 (0.965-0.99 by v1.2); the rsid CSV reaches 0.85 against
  GSA v1.0, still under 0.90; the 2010 Affymetrix layout 0.34 at best. `scripts/chip_markers.py` reads a
  manifest published as a bare CSV too. Tests: `tests/test_chip.py`
  (`test_each_manifests_markers_are_recognised_as_its_family`, `test_the_margin_is_between_families_not_versions`,
  `test_an_export_at_the_floor_of_a_later_version_is_its_family`, which reads unknown on the code before).

- **The ancestry jackknife's replicates run at one BLAS thread** (RM307, desk #501). Their SVDs and
  products are small (80 x 80 on aadr_ho), and at the default threads they waited on each other:
  `infer_ancestry` with the jackknife on aadr_ho took 1.9 to 9.6 s at 16 threads, 1.1 to 1.7 s now in nine runs of ten
  (one 4.5 s; load 6 to 12 on 16 cores). `chromosome_jackknife` holds threadpoolctl's `threadpool_limits(1)` around
  the replicates alone and the caller's own BLAS setting comes back after; while it holds, the cap is
  the whole process's (one OpenBLAS pool). It does nothing where threadpoolctl finds no BLAS it controls
  (Apple's Accelerate, which numpy's macOS arm64 wheels use) or another thread already holds a limit. threadpoolctl joins the `[ancestry]` extra and
  `just_vcf.ancestry` refuses to import without it, as without numpy. Rejected: presetting
  `OPENBLAS_NUM_THREADS` before numpy loads, without a dependency (measured: pyarrow, under polars-bio,
  imports numpy at `import just_vcf` wherever numpy is installed, and OpenBLAS reads the variable only
  as it loads). Test: `tests/test_ancestry.py::test_the_replicates_run_at_one_blas_thread_and_the_callers_setting_comes_back`.

- **A store read during a migration gives one version's manifest beside that version's files**
  (RM309, from audit 19). `migrate_store` moved the old `facets/` aside and the new one in before it
  replaced the manifest, and `Store.loaded()` takes no lock, so a reader running the old version found
  no facets between the two moves and the new version's facets under the old manifest after them; a
  lazy frame read before a migration read the new files when collected after it. Both shown by the new
  tests on the old code. The migration now moves the new facets to `facets-<version>/`, which its
  manifest names (`StoreManifest.facets_dir`), and commits by replacing the manifest alone; the old
  directory goes after. A reader still takes no lock and never waits; a frame held across a migration
  fails at collect instead of mixing versions. The store layout gains a version: a store is created at
  `store_layout` 1 (`facets/`, readable by every just-vcf of its schema version, as before) and a
  migration's commit writes 2, which a just-vcf before this one refuses. A migration made ready by an
  earlier just-vcf and cut off finishes into the new directory. Rejected: a shared lock for readers
  (released before a lazy frame reads anything; no shared mode in the Windows lock). Tests:
  `tests/test_store_migration.py::test_a_reader_during_the_swap_sees_one_version_or_is_refused` and
  the RM309 tests after it, `tests/test_store.py::test_a_manifest_naming_another_facets_directory_than_its_layouts_is_refused`.

- **T2T-CHM13's karyotype lines measured on the 1000 Genomes T2T callset; T2T stays `uncalibrated_build`**
  (RM286). 201 samples of the 3,202 joint-called on T2T-CHM13v2.0 (100 reported men, 100 women over the
  five superpopulations, and HG02300, which the two sample sheets disagree on), read with `load` and
  `sex_chromosome_evidence`: X depth ratio 0.419-0.484 in the men against 0.774-1.000 in the women, a
  clean gap; X het share 0.464-0.791 in the women; X-degenerate Y depth ratio 0.424-0.500 in the men,
  all under the GRCh37/38 present edge of 0.52. The callset calls men's X haploid and chrY in men only,
  as SGDP's and HPRC_PLUS's T2T calls do, so the Y line has no two-X side and `ESTIMATE_BUILDS` does not
  take T2T-CHM13; nothing in the library's behaviour changed. HG02300 reads two X by depth, and no Y is shown,
  though the pipeline called it as a man; NA18963's X depth (0.774) is the women's lowest. The callset
  could not be read as published (F36, docs/DOGFOODING.md): `scripts/t2t_1kgp_karyotype.py` cuts windows
  through the `.tbi` and writes one VCF per sample. Tests: `tests/test_t2t_karyotype.py`, opt-in through
  the new `JUST_VCF_T2T_1KGP_DIR`.

- **`concordance` no longer sizes an SV allele by a sibling's length** (audit 19). On a multi-ALT
  record `end_pos` is the record's largest end, and an allele stating no SVLEN was sized `end_pos -
  pos` whatever its siblings: `<DEL>,<DUP>` with `END=6200` and `SVLEN=.,200` sized the `<DEL>` 200, its
  `<DUP>`'s length. The extent now sizes such an allele only where it is its own, by the rule
  `write_vcf` writes SVLEN from END by, now shared as `writing.extent_is_each_alts_own` (one
  length-type ALT; copy-number alleles alone; `<DEL>`/`<DUP>`/`<CNV>` beside FORMAT CN). Elsewhere it
  meets unsized, counted in the existing warning. `normalize` leaves such records as written, so the
  answer is the same after it. Test: `tests/test_svlen.py::test_an_allele_stating_no_length_is_sized_by_the_extent_only_where_it_is_its_own`
  (the failing case and one still-sized case per clause of the rule, each as loaded and normalized).

- **`query` reads a GET-Evidence GFF's one-base `REF` block for an SNV only** (audit 19, RM303's rule,
  which `concordance` and `consensus` already applied). `Query.carries` never asked
  `callset.blocks_per_probe`, so an insertion `1:2000 A>AT` at a GFF's listed `REF` base answered
  `basis = ref_block`, `evidence_basis = ref_block`, as if the block had looked at it. Where only
  one-base `ref` blocks of a probe-shaped facet reach the span of an insertion, a deletion or an MNV, the
  answer is now `class_not_carried`, carried unknown, no evidence basis. An SNV there, a longer block and
  a caller's gVCF blocks read as before. Tests: `tests/test_probe_class.py::test_query_reads_a_gff_one_base_block_only_for_an_snv`
  and its control, `test_query_reads_a_callers_or_a_longer_block_for_every_class_as_before`.

- **`svlen` keeps a length only up to 2^31 - 1, so every kept length writes back readable** (audit 19).
  The loader kept stated SVLEN lengths up to `u32`'s 2^32 - 1, and `write_vcf` wrote them under
  `Type=Integer`, signed 32-bit in the VCF spec: a length of 3,000,000,000 (it arrives only through a
  header declaring SVLEN Float) loaded, then wrote a file polars-bio refuses to read back. A length past
  2^31 - 1 (`loaders.vcf.SVLEN_MAX`) is now null at load, counted in the warning for lengths left out of
  `svlen`, which names the reason, and `end_pos` no longer reads it either: a `<DEL>` with such an
  SVLEN and no END took `POS + |SVLEN|` as its extent and wrote it back as an END past a VCF Integer;
  it now ends at its anchor. The column stays `u32`. **Values change** for such a length only;
  `STATS_VERSION` 5. Test: `tests/test_svlen.py::test_a_length_past_a_vcf_integer_is_left_out_and_counted`.

- **Schema 0.0.25, a breaking change pre-1.0: `calls` gains `svlen`, each SV allele's stated length**
  (RM282). The loader folded INFO SVLEN into `end_pos` and kept nothing else, so an `<INS>`'s inserted
  length, each ALT's own length on a multi-ALT record and an SVLEN that disagreed with END were lost.
  `svlen` (`list[u32]`, one per ALT) now holds `abs(SVLEN)` as stated on the alleles VCF 4.5 defines it
  for (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<INS>`, subtypes, `<CNn>`); a null element on any other ALT,
  where the source wrote `.`, and past `u32` (counted); null where SVLEN is not one per ALT (now counted
  in a warning; `end_pos` already left it unread). Never filled from END: where the two disagree both
  are kept, `end_pos` following END as before. `write_vcf` writes SVLEN from `svlen` where the row holds
  it, an `<INS>`'s included, and falls back to END restated only where it is null; a reload of that
  fallback reads it as a stated length equal to the extent. `write_vcf_zarr` writes it as
  `variant_SVLEN` on `alt_alleles`. `concordance` sizes each side by its stated length first, else its
  extent, as truvari's `var_size` does, so two `<INS>` stating SVLEN meet only within `pctsize` 0.7 and
  the pick prefers the nearer in size; an `<INS>` without SVLEN still meets unsized, counted (truvari
  reads `SVLEN[0]` per record; here each ALT's own). `liftover` carries an `<INS>`'s length, and a
  length-type allele's only where the lift kept the extent's length, withholding it, counted, where the
  length changed within `SV_LENGTH_TOLERANCE` (a stated deletion length counts source reference bases;
  rejected: carrying it, which would size a lifted deletion by a span the target lacks). `normalize`
  splits it with its ALT, `rejoin_split` joins it. `NORMALIZE_VERSION` 12, `REJOIN_VERSION` 8,
  `LIFT_VERSION` 18, `STATS_VERSION` 4. `migrate_store` adds the column null to a 0.0.24 store and names
  the facets holding a symbolic SV row, whose lengths were not kept. On the five PGP-HMS SV and CNV
  files (aggregates): the two Manta files state SVLEN on 1,406 and 713 symbolic records, now kept, and
  on none of their 251 and 1,049 `<INS>`, so their insertions still meet unsized; the Veritas and
  `.cnv.` files state none. `write_vcf` counts a row whose `svlen` holds no length for one of its
  length-type ALTs (`.` written there, never filled from END).
  Tests: `tests/test_svlen.py` (an opt-in one over the PGP-HMS `.sv.` uploads), the SVLEN expectations
  of `tests/test_load_sv.py` changed on purpose (an `<INS>`'s and each ALT's own length now written),
  `tests/test_store_migration.py::test_an_sv_facet_migrated_to_0025_has_its_lengths_named_not_kept`.

- The PCA jackknife's replicates no longer copy the panel's sites matrix (RM306). Each leave-one-chromosome-out
  replicate formed the kept sites' loadings (`U[keep]`, 177,000 x 80 on `aadr_ho`), their Gram matrix and
  their rotation, then a residual over every kept site, so one placement's jackknife took 43.9 s on the
  real panel against 0.6 s without it. A replicate now takes the panel's sums `U^T U`, `U^T w` and `|w|^2`,
  computed once per placement (`pca.restricted_sums`), less its chromosome's share, and OADP's update
  reads the target only through its coordinates and the residual's norm, `r^2 = |b|^2 - |c|^2`
  (`_projection.svd_online_from_projection`, which shares FRAPOSA's update proper with `svd_online`).
  On a synthetic panel of `aadr_ho`'s shape (2,567 x 184,882, `dim_online` 80, one BLAS thread) the
  jackknife went from 29-32 s to 1.0-1.1 s; its standard errors agree with the old ones to about 1e-12. No
  output changes beyond rounding. Tests: `tests/test_ancestry.py`'s
  `test_a_replicate_from_the_panels_sums_is_the_direct_computation`,
  `test_a_replicate_with_a_residual_near_the_tolerance` and
  `test_online_svd_from_the_projection_is_the_full_update`, each against the old algebra kept in the test.

- The store notices every changed reading of a held facet (RM305, desk #149's default). `Store.add` used
  to compare a facet it already held only by its REF state; re-added under the same `facet_id` with
  other rows (a loader fixed, VRS ids minted, `state_imputed_from` stated after the first add, a source
  loaded again after a migration filled values unknown) it was reported `present` and the store kept the
  old rows without a word. After the REF-state check, which keeps its own message, the add now compares
  the facet's four frames as it would write them against the held files, each a row count and an
  order-free digest of its rows computed in one process and never stored (polars' row hash is not stable
  across releases), streamed with no in-memory fallback on polars 1.44 or 2.1. `facets.source_path` is
  left out (`store.COMPARED_WITHOUT`): the same file read from another directory is the same facet. A
  difference is refused with `StoreConflictError`, naming the facets and the row counts of each frame
  that differs, never a row or a path; the rows go into a new store. An identical re-add is still a
  no-op. Breaking for a caller that relied on `present` for a changed facet. Tests:
  `tests/test_store.py`'s `test_a_re_add_*` (the one-row, blocks, links and minted cases fail on the old
  code) and `test_the_re_add_comparison_streams`.

- GRCh37's PARs and X-degenerate Y follow the sequence, not GIAB (RM269). `PAR_BOUNDS["GRCh37"]` are now
  Ensembl's GRCh37 `PAR` assembly exceptions (carried in `assets/ensembl_116_grch37/`): Y 10,001-2,649,520
  and 59,034,050-59,373,566 on X 60,001-2,699,520 and 154,931,044-155,270,560, NCBI's published PARs, PAR2
  running through the telomere gap. GIAB's were wrong on the sequence (UCSC's hg19, whose Y carries the
  PARs): its Y PAR1 ran 100,286 bases into Y-only sequence (SRY among it, 26% alike with X, chance), its
  PAR2 started 99,421 bases late on sequence identical to X, and its X PARs each started a base late.
  `X_DEGENERATE_Y["GRCh37"]` is GIAB's described Y less XTR and ampliconic between those PARs: its first
  interval now starts at 2,649,521, its last ends at 59,034,049 (9,895,461 bases, from 9,894,596), and
  `X_DEGENERATE_Y["GRCh36"]`, lifted from it, starts at 2,709,521 (9,894,855 bases, from 9,794,569).
  `region_set` for GRCh37 names Ensembl. So on GRCh37 a call in Y 2,649,521-2,749,806 groups as non-PAR Y
  and counts toward the X-degenerate Y, one in Y 59,034,050-59,133,470 groups as PAR and no longer counts,
  and X 60,001 and 154,931,044 group as PAR; on GRCh36 the X-degenerate Y gains 100 kb. Y depth ratios,
  call ratios and coverage medians over the X-degenerate Y shift slightly. Minor: an estimate's input
  changes, no field or value set does, and no threshold moved. Tests:
  `tests/test_karyotype.py::test_par_bounds_are_ensembls_par_exceptions`, the X-degenerate and GRCh36
  lift derivations, and the opt-in `test_grch37s_pars_are_where_the_sequence_puts_them`
  (`JUST_VCF_TEST_REFERENCE_DIR` with GRCh37 and GRCh36) fail on the old constants.
- `query`'s `carries` reads no row for a class the row never looked at (RM304), the rule `concordance`,
  `consensus` and the panel reads took in RM299 to RM303. Where no row states the asked allele, a row at
  its position over the same REF read the site as genotyped without it, `site_genotyped`,
  `carried=False` for an SNV: an indel-only facet's hom-ref insertion row there, or a chip's `DD`
  insertion probe row (a one-base REF, no ALT), answered as if it had genotyped the SNV. A facet that
  `callset.class_gate` says carries no allele of the asked class, and an array whose rows reaching the
  span all probe another class (`callset.reads_per_probe`, `callset.row_class_expr`), now answer
  `class_not_carried` (a new `PresenceBasis` member), carried unknown, still rows there so no block or
  absence rule reads the position. A row that states the asked allele is read as before, and so are
  blocks: a gVCF's `ref` block cut to one class still answers an SNV inside it. Indels were never
  answered `carried=False` from a row that does not state them, so only their basis can change. The
  CLI does not ask presence. No version keys the answer. Minor. Tests:
  `tests/test_query.py::test_an_indel_only_facets_row_says_nothing_of_an_snv_at_its_position` and
  `tests/test_probe_class.py::test_query_reads_a_chips_insertion_probe_row_for_no_snv` fail on the old
  code (`site_genotyped`, `carried=False`); the controls (a facet carrying SNVs, null and `[]` classes, a
  chip's SNV probe rows, an export before `resolve_ref`, a gVCF block) pass on both.

- A GET-Evidence GFF's blocks are read per probe (RM303, part 3), in `concordance` and `consensus`.
  The GFF loads each `REF` row (a hom-ref site it lists) as a one-base `ref` block beside its `SNP`
  rows, so its block at another facet's insertion anchor, or at a deletion's first base, read
  `ref_block`: zero copies, a one-sided disagreement in concordance and a vote against in consensus.
  Such a block is probe-shaped and speaks for an SNV at its base only. A one-base `ref` block of a facet
  whose blocks are probe-shaped (`callset.blocks_per_probe`: an array, or a format in the new
  `callset.PROBE_BLOCK_FORMATS`, `get_evidence_gff`; the GFF's own callset type is null, so the rule is
  the format's) is now `class_not_carried` for any allele but an SNV, counted in a warning per class in
  concordance. A caller's blocks are read exactly as before, of any length: the facet-wide gate left
  unmerged in RM302 (4187b91) withheld a cut gVCF's true reference calls and every block of a gVCF
  with no variant row. `read_site_genotypes` is unchanged: a panel's sites are SNVs, which the block
  speaks for. `CONSENSUS_VERSION` 9. Minor. Tests: `tests/test_probe_class.py`, the GFF concordance and
  consensus cases fail on the old code (`ref_block`, a vote against, for the insertion and the
  deletion); the gVCF controls and the panel read pass on both.

- No `content_filter` is inferred for an array (RM303, part 2). The VCF loader read a chip exported as
  VCF (`##workflow_type=Illumina_GenotypingToVCF`, Open Humans' 23andMe conversion, Genes for Good's
  genotype calls) by a whole genome's notion: a chip is mostly SNV probes, so its rows showed
  `snv_only` (`basis = rows`), and `class_gate` then cut its resolved indel probes away. A facet whose
  header states array content now has its classes counted and no filter from its rows, its header or
  its name, and no content-filter warning. A genotype table already got none (RM301). The facet
  guard's reason for a table's null filter names the rule. No version keys a loaded facet, so a store
  keeps an array's old value until it is reloaded; no reader asks it any more. Minor. Test:
  `tests/test_content_filter.py::test_no_content_filter_is_inferred_for_an_array` fails on the old code
  (`snv_only`, `rows`) for the rows, the name and the header; its control without the array line still
  reads `snv_only`.

- An array's row speaks only for its own probe's class (RM303, part 1), in `concordance`, `consensus`
  and `read_site_genotypes` alike. RM299 to RM302 gated a facet's rows by the classes the whole facet
  carries (`callset.class_gate`), right for a whole-genome caller but not for a chip, which is a set of
  probes each for its own allele: a chip with one resolved non-REF indel counts `indel`, so its hom-ref
  SNV probe row at another facet's insertion anchor read as zero copies again (a mismatch, a vote
  against); a chip whose `I`/`D` rows are all hom-ref counts no indel, so its deletion probe row was
  withheld from the very deletion it probes; and a hom-ref insertion probe row (`DD`, a one-base REF
  twice) read at a panel SNV as zero copies. A facet whose `callset_type` is `array`
  (`callset.reads_per_probe`) is now read per probe: a row is there for an allele only where the row's
  own class (`callset.row_class_expr`: `indel` for an `I`/`D` code kept in `source_gt` or an ALT of
  another length than REF, a hom-ref row over a REF longer than a base being a deletion probe read
  `II`; otherwise `snv` over a one-base REF) is the allele's, and rows of other classes alone leave the
  allele `class_not_carried`. A row whose class cannot be told (REF not read) is read for every
  class, as before. Whole-genome and other facets keep `class_gate` exactly. The array's concordance
  warning for such alleles is worded for probes. `CONSENSUS_VERSION` 8, so a consensus facet made
  before gets a new `facet_id`. No stored frame or schema changes. Minor. Tests:
  `tests/test_probe_class.py` (the chip cases fail on the old code; the whole-genome controls pass on
  both).

- `callset.class_gate` no longer reads a facet that wrote no allele of any class as one that lacks
  every class (audit 18). `variant_classes` of `[]` (counted, no class with an allele) answered
  `class_not_called` for every class, which is in `CLASS_UNSAID`, so RM299's to RM302's rule read none
  of the facet's rows. RM301 makes that list for a 23andMe-style table whose every read row is
  hom-ref (its ALTs are known and empty), and a VCF of `ALT .` rows had it already: against a panel
  site its hom-ref row read `class_not_carried` instead of zero copies, `observed`; in `concordance` a
  whole genome's het SNV there was one-sided instead of a mismatch; in `consensus` the table was
  silent instead of voting against it. Such a list names no class the facet carries or lacks, so the
  gate now answers the new `AbsenceReason` `no_variant_allele`, unknown, not in `CLASS_UNSAID`, and
  the rows are read as before RM299. It is a reason of its own, not `class_not_counted`, because the
  classes were counted: `reference_support` writes the reason out, and "not counted" would send a
  reader to `resolve_ref` for a facet it already resolved. A whole genome's silence with `[]` stays
  unknown, never reference. A facet that wrote alleles of one class and none of another still gates
  the other. `CONSENSUS_VERSION` 7, so a consensus facet made before gets a new `facet_id`;
  `REFERENCE_SUPPORT_REASON` gains the member. No stored frame or schema changes. Minor. Tests:
  `tests/test_site_genotypes.py::test_a_facet_that_wrote_no_variant_allele_has_its_rows_read`,
  `tests/test_concordance.py::test_a_facet_that_wrote_no_variant_allele_has_its_rows_read` and
  `tests/test_consensus.py::test_a_facet_that_wrote_no_variant_allele_has_its_rows_read` fail on the
  old code, as do the `no_variant_allele` cases of `tests/test_content_filter.py`;
  `tests/test_reference.py::test_a_table_of_only_hom_ref_rows_counts_classes_and_finds_none` pins the
  premise (`[]`, not null).

- `read_site_genotypes`, the panel-site reading behind `relatedness` and `ancestry`, no longer reads a
  row of a facet that carries no SNV (RM302), the rule `concordance` and `consensus` took in RM299 and
  RM300. Only its absence reading asked the class gate: an indel-only facet's hom-ref insertion row at a
  panel SNV's position has the haplotypes REF and REF, both panel alleles, and read as zero copies of
  the panel's ALT, `observed`; a genome cut to its indels read the SNVs of its residue. Where
  `callset.class_gate(facet, "snv")` says the facet carries no SNV (none among its `variant_classes`, or
  its `content_filter` cut SNVs away), a site with its rows is now unknown, `basis = class_not_carried`
  (a new `SiteBasis` member), and still a row there, so the absence rule does not reach it. A facet
  whose classes were not counted (null) is read as before. `ancestry` counts such sites as
  `SiteDosages.n_class_not_carried` and `AncestryEstimate.n_sites_class_not_carried` (optional, default
  null). No stored frame, schema or version changes: neither result is keyed by a version. Minor.
  Tests: `tests/test_site_genotypes.py::test_an_indel_only_facet_row_says_nothing_of_a_panel_snv` and
  `::test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue` fail on the old code;
  `::test_a_facet_that_carries_snvs_or_was_not_counted_is_read_as_before` pins what stays.
  `tests/test_relatedness.py::test_a_genome_cut_to_its_indels_says_nothing_at_an_snv_site` reads no site
  of its `indel_only` facet now, where it read that facet's non-reference SNV rows before.

- `resolve_ref` counts a genotype table's `variant_classes` once it has read REF (RM301). A 23andMe-style
  export has no REF and so no ALT at load, and kept `variant_classes` null after `resolve_ref`, so
  `callset.class_gate` answered `class_not_counted` and RM299's and RM300's rule could not reach it: its
  hom-ref SNV row at the base another facet's insertion is anchored on still read as zero copies of the
  insertion in `concordance` (a mismatch) and in `consensus` (a vote against). The same calls exported
  as VCF were counted at load and handled. The classes are now counted from the rows `resolve_ref` read,
  as the VCF loader counts a VCF's (ALT alleles per class, a hom-ref row none), so a table and its VCF
  export give the same classes. A row left unread carries none: an `I`/`D` code no manifest resolved
  counts no indel, one resolved counts an indel where it calls the allele that is not REF. Where REF was
  read on no row the classes stay null. A table gets no `content_filter`: an array's few indels are its
  probe design, not a cut. A VCF's count is still the one load made. `RESOLVE_VERSION` 15, so a store
  holding a table resolved before refuses the new one as another REF state, and every resolve spill is
  read once more (the rows are the same). No frame or schema changes. Minor. Tests:
  `tests/test_reference.py::test_a_tables_variant_classes_are_counted_once_its_ref_is_read`,
  `tests/test_probes.py::test_resolved_codes_count_as_indels_and_unread_ones_do_not`,
  `tests/test_concordance.py::test_a_genotype_tables_snv_row_says_nothing_of_an_insertion_anchored_on_it`
  and `tests/test_consensus.py::test_a_genotype_tables_snv_row_says_nothing_of_an_insertion_anchored_on_it`
  fail on the old code; `tests/test_reference.py::test_a_table_whose_alleles_were_read_on_no_row_keeps_its_classes_null`
  pins what stays null.

- `consensus` no longer reads a facet's row for an allele of a class that facet carries none of
  (RM300), the rule `concordance` took in RM299. An array export with no indel row, or a genome cut
  to its SNVs, wrote an SNV row at the base another facet's insertion is anchored on; the `site`
  reading took that row's genotype as zero copies of the insertion, a vote against the caller that
  saw it (two facets, a het insertion and the SNV facet's row: the posterior's top genotype stayed one
  copy, at about 5 phred where the caller alone gives 25). Where the class is not among the facet's
  `variant_classes`, or its `content_filter` cut it away (`callset.class_gate`), the facet is now
  silent on the allele, counted in the warnings as the new silent reason `class_not_carried`. It holds
  both ways and for any class (an SNV at the anchor of an indel-only facet's row). A facet whose
  classes were not counted (null, a genotype table) keeps the old reading. `CONSENSUS_VERSION` 6, so a
  consensus facet made before gets a new `facet_id`; no frame or schema changes. Minor. Tests:
  `tests/test_consensus.py::test_an_snv_only_facet_row_says_nothing_of_an_insertion_anchored_on_it`,
  `::test_an_indel_only_facet_row_says_nothing_of_an_snv_at_its_anchor` and
  `::test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue` fail on the old code;
  `::test_a_facet_that_carries_the_class_is_read_as_before` pins what stays.

- `concordance` no longer reads a facet's row for an allele of a class that facet carries none of
  (RM299). An array export with no indel row, or a genome cut to its SNVs, wrote an SNV row at the base
  another facet's insertion is anchored on; the `site` key read that row's genotype as zero copies of
  the insertion, so the allele counted as called by both and discordant (RM279: an array against a CGI
  genome read 15,869 such indels, all discordant; a DRAGEN SNV file 4,009, 78.7%). Where the class is
  not among the facet's `variant_classes`, or its `content_filter` cut it away, its row now says no
  more of the allele than its silence already did: the allele is `only_a`/`only_b` with the new
  `absence` value `class_not_carried`, counted in a warning per class. It holds both ways and for any
  class (an SNV against a genome cut to its indels). A facet whose classes were not counted (null, a
  genotype table) keeps the old reading. The class gates are `callset.class_gate`, which
  `absence_support` now reads too, unchanged. A consumer matching on `absence`'s categories meets a
  new one; no stored frame or schema changes, and `method_atlas` counts such alleles one-sided. Minor.
  Tests: `tests/test_concordance.py::test_an_snv_only_facet_row_says_nothing_of_an_insertion_anchored_on_it`,
  `::test_an_indel_only_facet_row_says_nothing_of_an_snv_at_its_anchor` and
  `::test_a_class_cut_by_the_content_filter_is_not_read_even_from_a_residue` fail on the old code;
  `::test_a_facet_that_carries_the_class_is_read_as_before` pins what stays.

- `ReferenceStore.add_fasta(…, assembly_label=X)` refuses X for a second collection while X is asserted for
  another, with a `ReferenceMismatchError` naming the collection that holds it. On the locked gtars 0.10 the
  label moved off the first collection without a word, so that collection lost its assembly; gtars 0.12
  refuses the call with its own `OSError: alias conflict`. A store keeps one collection per asserted label,
  as `collection_for` already read it. Found by the upstream-liaison seat reading gtars 0.12. Patch.

- `read_chain` reads a chain file opening with a UTF-8 BOM, plain or inside its gzip, as the file without
  it (RM298). It decoded the text with the BOM kept, so the first header's `chain` token did not read as
  one and the read failed with a raw `ValueError` from `int()`. The BOM is dropped now. Patch.

- A 23andMe-layout table whose column line does not name the four columns is warned of when a UTF-8 BOM
  opens the file and the column line is its first line (RM298). `loaders.rsid_table.column_line_ok`
  decoded its head with the BOM kept, found no column line there and answered unknown, so the "columns
  taken by position" warning was lost. `sniff` reads a 23andMe preamble line anywhere in the head, so such
  a file loads as `23andme` with its column line first. The head is now decoded with the BOM dropped, as
  the rows' reader drops it. Patch.

- A VCF opening with a UTF-8 BOM loads as the same file without it (RM298), plain, gzip or BGZF, and
  re-saved by a spreadsheet or not. `sniff` dropped the BOM and named the file `vcf`, but the loader read
  the BOM-led `##fileformat` line as a record: the copy it wrote put that line and the whole header after
  it among the records, and polars-bio failed with a raw `unexpected EOL`. The loader now reads the payload
  from past the BOM, and a file it would otherwise read as it is goes through the copy, since VCF 4.3 and
  4.5 forbid a BOM and polars-bio does not read past one. `vcf_samples` reads past it too. No warning is
  added: nothing in the file is changed. `REWRITE_VERSION` 20, so a copy 19 wrote of such a file is not
  reused. Patch.

- `read_coverage` tells a file opening with a UTF-8 BOM as it tells the file without it (RM297). The
  lines its kind is detected from kept the BOM on the first, where the reads drop it, so a header or a
  `#` comment there was no longer one: with no `kind`, a mosdepth summary, a `samtools coverage` output,
  a `samtools depth` output with its `#CHROM` header and a thresholds file were refused "not a BED of
  depths", and a per-base or quantized BED opening with a comment "rows of different widths". A
  thresholds file was refused even with `kind` stated, since its read takes the thresholds from the
  same first line. The BOM is now dropped there too, gzip or not. A file read before reads differently
  only where the BOM hid a `#` line shaped like one of its rows, which then set the kind (a per-base BED
  told as quantized). `COVERAGE_VERSION` stays 2, which is not released yet. Patch.

- `COVERAGE_VERSION` is 2 (audit 17). RM289, RM291 and RM293 each changed the intervals or warnings
  `read_coverage` gives for some inputs, as do the BOM and blank-block fixes above, and none bumped the
  version its docstring says is bumped then. Every coverage facet's `facet_id` changes, and
  `alignment_coverage` reads each BAM once more, since its spill is keyed by the version, though its
  windows are the same. Patch.

- On a chip read per probe (23andMe v3 and v4, RM281), an `I`/`D` row is read only through the probes of
  the rsids its orientation table lists (audit 17). A row of two rsids, one listed `flipped` with no probe
  and one unlisted with a probe, had its codes swapped by the first and was resolved through the second's
  probe, which nothing had checked. `resolve_ref` now keeps only the listed rsids of a row when matching it
  with a probe; a row whose listed rsids name no probe is left as loaded and counted with the rows that
  have no probe. The ungated read the table is learned with is unchanged. Every array loader writes one
  rsid per row, so no row a loader gives reads differently, and `RESOLVE_VERSION` stays 14. Patch.

- A per-base coverage file's blank lines read the same wherever its 64 MiB blocks end (audit 17). The
  block reader behind `read_coverage` for a mosdepth per-base BED and a `samtools depth` output skipped a
  block whose bytes were whitespace alone, so blank lines that filled a block of their own lost their null
  rows and their count in the facet's warnings, and a line of spaces lost its short-row count, where one
  read of the file has both. Every block of whole lines is now read. Patch.

- `read_coverage` counts a file opening with a UTF-8 BOM as it reads it (audit 17). The read drops the
  BOM and then skips a `#` comment line, while the count of cut and padded rows (RM291) split the lines
  with the BOM still on the first, saw no comment there and counted a short row. A file opening with a BOM
  and a comment warned of a short row it did not have, and a quantized BED took that row off its count of
  bins naming no depth range, so the warning could read `-1` or vanish. The count now drops the BOM first,
  on polars 2.1 and 1.44. Patch.

- A UTF-8 BOM opening a Complete Genomics `var` or `masterVar` file no longer hides its first header key
  (audit 17, found beside finding 1). The header reader (`loaders.cgi.copy_body`) decoded the first line
  with the BOM kept, so `#TITLE` read as a key the reader did not know, and a whole-genome file's facet
  lost `callset_type = wgs`. The first line is now decoded with the BOM dropped. Patch.

- A UTF-8 BOM opening a key=value table no longer lands in its first chromosome (audit 17). The table's
  line reader (`loaders.text.tab_fields`, RM288) reads with `scan_lines`, which keeps a BOM as U+FEFF on
  the first line where the `scan_csv` it replaced dropped it, so a PGP-HMS key=value payload opening with
  one loaded its first row on a contig `\ufeffchr1` of its own. A shared reader,
  `loaders.text.scan_text_lines`, drops it from the first line, on polars 2.1 and 1.44; the EIGENSTRAT
  `.ind` and `.snp` reader (RM296) now reads through it too, with no change to what it reads. Patch.

- An EIGENSTRAT `.ind` is read as its `.snp` is (RM296). `ancestry.eigenstrat.read_ind` split lines and
  fields with Python's `splitlines` and `split`, so a byte 0x1C to 0x1F broke a line or a field that
  `read_snp` reads as text, a UTF-8 BOM stayed on the first genetic id as U+FEFF, and the line an error
  named counted only the non-blank lines. Both readers now share one line reader (`scan_lines`, BOM
  dropped, blank lines skipped, fields split on runs of whitespace, errors naming the line in the file), on
  polars 2.1 and 1.44. Other differences that follow: a bare CR, 0x0B or 0x0C no longer ends a `.ind` line
  (a file ending its lines with bare CRs is refused for its width, where it was read); a byte that is not
  UTF-8 is refused with polars' `ComputeError`, not Python's `UnicodeDecodeError`; and a gzip `.ind` is
  read through, as a `.snp` already was, where it failed to decode. Output columns and order are unchanged.
  Patch.

- A blank line in an EIGENSTRAT `.snp` is no site (RM295). `ancestry.eigenstrat.read_snp` read an empty
  line as a row of nulls and refused a line of spaces or tabs as one field, so a `.snp` ending in a blank
  line had one site too many and `build_aadr_panel` then refused the `.geno`, whose header counts the sites.
  A line that is empty or whitespace alone is now skipped, as `read_ind` already skipped one, on polars
  2.1 and 1.44; a line of the wrong width is still named by its line number in the file. Patch.

- `read_coverage` reads a double quote as text (RM293). The read parsed with `read_csv`'s default quote
  while the count of cut and padded rows (RM291) split plain lines, so a field opening with `"` joined
  tabs, or whole lines, the count saw apart: a warning could name a row the read did not cut, a line
  could vanish into the field before it, and a quote never closed failed the read. No coverage format
  quotes a field; the read now splits at tabs and lines alone, on polars 2.1 and 1.44, and a field
  written `"chr1"` keeps its quotes. A number written in quotes (a depth `"5"`) is no longer read as the
  number: the read fails with polars' `ComputeError`, as it does for any depth that is not a number. Patch.

- A text line holding the byte 0x1F is read (RM294). The text loaders' line reader (`loaders.text.lines`,
  behind the 23andMe-layout and vendor tables) and the EIGENSTRAT `.snp` reader split lines with
  `read_csv` on that byte as the separator, so a line holding it, even in a comment, failed the load with
  polars' `SchemaError` or `ComputeError` on 2.1 and 1.44. Both now read lines with `scan_lines`: any byte
  but the line end is text. Every other line comes out as before (BOMs, CRLF and bare CR, blank lines, a
  last line without its newline, a byte that is not UTF-8 read as U+FFFD by the text loaders and refused
  by the `.snp` reader). An empty `.snp` reads as no sites on polars 1.44 too, where it raised
  `NoDataError`. Patch.

- `atlas.read_bed` skips UCSC `track` and `browser` lines wherever they stand, as its docstring said
  (RM292): a BED opening with a `track` line failed with polars' `ColumnNotFoundError` on polars 1.44
  and 2.1 alike, since the read took the file's width from that one-field line. It now reads the first
  three fields by name, with no quote character (a track line's `description="a b"` is text), and a
  line is a track or browser line only when the word stands alone, so a contig named `track_x` is
  read. A BED of comments alone reads as no intervals on both versions, where both raised polars'
  `NoDataError`. GIAB stratifications read as before. Patch.

- `read_coverage` counts the rows it cut or padded (RM291). A coverage facet's `warnings` gain one line
  per reason: the rows carrying more fields than the format's, whose fields past them were not read; the
  rows carrying fewer, whose missing fields read as null; and the blank lines, which read as rows of
  nulls. A `samtools depth` file of several alignment files, read with `kind` stated, says how many depth
  columns its rows carried and that the first was read. The counts come from the same bytes the read
  parses (`scan_lines`), about 0.05 s on top of 0.40 s for a 90 MB per-base BED. A quantized row short
  of its label field is counted there, no longer as a renamed bin; an empty label still is one. A
  well-formed file warns of nothing new. Patch.

- Loading a VCF re-saved by a spreadsheet leaves no file for the collector to warn about (RM290). The
  stream `undo_resave` returns read through a text wrapper that, once the stream reached the payload's
  end, was collected with the payload still open: it closed the payload under `open_payload` and raised
  `ResourceWarning: unclosed file`. The stream now lets go of the wrapper when it closes, never closing
  the payload, and the loader closes it before the payload on every exit. Patch.

- `read_coverage` reads a depth tool's output whose rows differ in width, alike on polars 1.x and 2.x
  (RM289): a row's fields past the format's are not read and a field it lacks is null, whichever row is
  the wide one. polars 2 refused a file holding any row wider than the format's columns, and polars
  1.44 refused a wide row past the first hundred. A file with a header or comments and no row reads as
  a facet with no intervals on both, where both raised polars' `NoDataError` before. A well-formed file
  with rows reads as before. Patch.

- The upstream-liaison seat now holds the kit's liaison role (`roles = "liaison"`), and with it the
  duty upstream-index: a final release of polars-bio, polars or gtars on PyPI reaches it as a watcher line
  the day it is out (`[seat.upstream-liaison.watch.upstream-index]`, the kit's
  `drivers/pypi/watch-pypi.py --upstream --final`), instead of at its next start. The pin is at v0.1.223.

- **The floor is polars-bio 0.37.0, and the lock moves to polars 2.1.0** (RM288; from polars-bio 0.36.0
  and polars 1.44.2). polars-bio 0.37 admits polars `>=1.40,<2.2`, and just-vcf pins no polars of its
  own, so a consumer still on polars 1.4x installs it unchanged; the suite runs on polars 2.1.0. Two
  changes the move needed, each kept working on polars 1.44.2: the PGP-HMS key=value loader splits each
  line itself (`scan_lines`), since polars 2 refuses a headerless `scan_csv` whose first row is wider or
  narrower than the names given, and a table whose first row is malformed (narrower than the twelve
  fixed fields), which polars 1.44 refused as well, now loads with that row counted as malformed; VRS
  minting's horizontal `concat` passes `strict` only to polars 1.x, which deprecates leaving it out,
  while polars 2.x deprecates passing it. The lock dropped `polars-config-meta`, which polars-bio 0.37
  no longer requires. Minor: a consumer pinned to polars-bio 0.36 has to move.

- The Complete Genomics `var`/`masterVar` loader reads a first data row wider than the header's
  columns as it reads any other row, by `loaders.text.tab_fields`, the line split the key=value loader
  now uses (RM288): polars 2 refused that file outright, where polars 1.44 cut the row. Patch.

- polars-bio 0.37 no longer configures the root logger on import (P16, checked on 0.37.0). The
  `just-vcf` command still turns logging off while it runs: with no handler configured, Python's
  last-resort handler prints each library warning to stderr unredacted, so P16 was only one way out. A
  new test runs the command as its own process and requires an empty stderr. No behaviour change.

- **23andMe v3 and v4 read their I/D codes per probe** (RM281). Against the same people's Complete
  Genomics `var` (13 v4 and 23 v3 people on PGP-HMS, 2026-11-07), these chips' `I` is Illumina's `I`
  on most indel probes and Illumina's `D` on a few dozen (41 on v4, 45 on v3), so the chip-wide gate
  that withheld them gives way to a per-probe one: `resolve_ref` reads a code row when its rsid is in
  the chip's orientation table (`probes.id_orientation`, the package's `id_orientation.json`), `same`
  as written, `flipped` with `I` and `D` swapped first (`source_gt` keeps the codes; the warnings count
  the swapped rows); a row the table does not list stays unread, counted `id_orientation_unverified`.
  `IdCalibration` now carries a `mode` (`IdGate`: `chip_wide`, `per_probe`, `withheld`) in place of
  its `resolve` flag, which stays as a property. The table is learned by `scripts/id_orientation.py`
  (at least 3 people one way over a CGI reference block and none the other), its orientations are part
  of `facets.resolve_inputs`, and `RESOLVE_VERSION` is 14. It is learned 2026-11-07 on 36 PGP-HMS pairs (23 v3 and 13 v4 people, listed in docs/PROVENANCE.md): v3 128 probes `same` and 45 `flipped`, v4 142 and 40. Over those exports 3,912 of v3's 23,057 I/D rows resolve (1,005 swapped) and 2,194 of v4's 144,375 (503 swapped); the rest are unlisted, on v4 mostly internal ids no probe carries. An empty table reads as the withheld gate did. Tests: `tests/test_probes.py` (the rule
  case by case, the table's checks, flipped, same and unlisted probes, the empty table) and
  `tests/test_id_orientation.py` (the learner on synthetic exports and a CGI `var`).

- **A jackknife replicate with no more sites than the online loadings is withheld, not divided by zero**
  (audit 16, RM5). A leave-one-chromosome-out replicate that keeps p panel sites, p no more than the
  panel's `dim_online` (40 at the defaults), has loadings spanning every kept site, so OADP's residual
  was zero and `svd_online` normalised it by 0; the replicate and the jackknife's standard errors were
  meaningless. `infer_ancestry` now withholds the jackknife when any replicate would keep that few sites
  (`jackknife_reason = too_few_sites_per_block`, a new `JACKKNIFE_REASONS` value, additive), decided
  from the sites per autosome before anything is projected; and `svd_online` reads a residual below
  `RESIDUAL_TOLERANCE` (about 1.5e-8 of the target's norm) as none, the vendored file's one recorded
  change. Only a panel of a few dozen sites meets the bound. Tests (numpy):
  `tests/test_ancestry.py::test_a_replicate_with_no_more_sites_than_the_online_loadings_withholds_the_jackknife`
  (21 kept, exactly 40 kept, and 41 kept, which runs) and
  `::test_online_svd_of_a_target_in_the_loadings_span_is_finite`.
- **A row across abutting blocks of one chain lifts across its gap** (audit 16). The chain axis
  merges abutting or overlapping blocks of one mapping (a `size 0 0` gap line writes two) into one
  segment, but the gap planner asked a single block to hold the segment's piece of a span, so a span
  over source `[90, 230)` on blocks `[0,100)`, `[100,200)`, `[201,300)` of one chain was refused as
  `split_across_chains`. A chain now holds a piece when its blocks of the mapping cover it without a
  hole, merged into one block per run (they share the offset, so the merge is exact); the lowest chain
  id and the F14 duplicate-chain rule are unchanged, and abutting blocks of two chains still refuse.
  `LIFT_VERSION` 17, so a lifted facet's `facet_id` changes. Tests:
  `tests/test_liftover.py::test_a_row_across_abutting_blocks_of_one_chain_lifts_across_its_gap` fails on
  the old code; `::test_abutting_blocks_of_two_chains_still_split_the_span` pins the refusal.
- **A null SV claim no longer decomposes into a junction nobody claimed** (audit 16, RM282).
  `concordance` read every null `sv_claim` as "implies both", so a VCF 4.5 `<DEL>` with `SVCLAIM=.` or
  none, and any `<DEL>` or `<DUP>` of a facet migrated from 0.0.23 whose `dropped_fields` list INFO
  `SVCLAIM` (claims in the file, unread), was turned into breakends. Now a null claim on a `<DEL>` or
  `<DUP>` decomposes only where the facet predates SVCLAIM: its `vcf_version` is before 4.4 (the
  version that added it; the 4.5 spec's change list says so) or absent, and its load did not leave
  SVCLAIM out. Elsewhere it is not decomposed and is counted in the not-decomposed warning under a
  reason of its own, "claim unknown" (4.4 or later) or "claim not read" (left out); an `<INV>` keeps its
  implicit J. `migrate_store`'s 0.0.24 caveat now says so. Values change, no column does. Tests:
  `tests/test_sv_claim.py::test_only_an_adjacency_claim_is_decomposed_in_a_45_file` (its `.` and
  no-claim cases), `::test_a_null_claim_is_unknown_from_44_on` and
  `::test_a_facet_that_left_sv_claim_out_does_not_decompose_a_null_claim` fail on the old code;
  `::test_a_null_claim_before_44_implies_both` and `::test_an_inversion_with_no_claim_is_a_junction_in_45`
  pin what stays.
- **A dense extract of one chromosome no longer reads `wgs`** (audit 16, RM4). Breadth divides the
  reach by the span the sites spread over per contig, so 116,000 indels 100 bp apart on chromosome 1
  alone, or a million SNVs packed there, measured a genome's breadth and the facet read `wgs`, with
  `absence_means = weak_reference`. The WGS band now asks calls on all 22 autosomes, as the WES band
  already did; such a facet reads unknown. Breadth itself is unchanged (just-dna-lite's, ported as is).
  Tests: `tests/test_callset.py::test_a_dense_one_chromosome_extract_is_not_wgs` and
  `::test_a_genome_missing_an_autosome_is_not_wgs` fail on the old code;
  `tests/test_karyotype.py::test_through_load_a_genome_shaped_vcf_is_estimated` now spreads its genome
  over all 22 autosomes instead of two.
- **Schema 0.0.24, a breaking change pre-1.0: `calls` gains `sv_claim`, VCF 4.5's SVCLAIM, and the
  decompose honours it** (RM282). VCF 4.5 says per ALT what a structural-variant call claims: `D`
  abundance (copy number changed, no junction), `J` an adjacency, `DJ` both. The frame dropped it, so
  `concordance` turned a `<DEL>` claiming abundance only into the breakends of a junction it never
  claimed. Now `sv_claim` holds the claims (`list[Enum]`, one per ALT, `.` and a value that is no claim
  a null element, a count not one per ALT a null list, each counted in a load warning), and the
  decompose skips an allele claiming `D` only; `J`, `DJ` and no claim decompose as before. The
  not-decomposed warning now counts each reason apart: an abundance claim, an allele without END (counted
  under the SVTYPE reason before), and an SVTYPE or duplication subtype that names no junction. INFO
  `SVCLAIM` leaves `dropped_fields`. `normalize` splits it with its ALT, `rejoin_split` joins it,
  `liftover` carries it (withheld on a swapped row); `write_vcf` writes it only as VCF 4.5 and counts
  the rows a 4.3 export leaves out, `write_vcf_zarr` does not write it. `REWRITE_VERSION` 19,
  `STATS_VERSION` 3, `NORMALIZE_VERSION` 11, `REJOIN_VERSION` 7, `LIFT_VERSION` 16. `migrate_store` adds
  the column null to a 0.0.23 store and names the facets whose `dropped_fields` list INFO `SVCLAIM` as
  not read. Additive, but a consumer checking the exact `calls` columns meets a new one. Tests:
  `tests/test_sv_claim.py` (the decompose and reason tests fail on the old code),
  `tests/test_store_migration.py::test_an_sv_facet_migrated_to_0024_has_its_claims_named_not_read`.
- **Beagle's `##source` names the caller.** A Beagle output VCF gets `caller` `Beagle` and
  `caller_version` the build its jar names, read from every form Beagle's own `VcfWriter` writes:
  5.x `"beagle.22Jul22.46e.jar"` (`22Jul22.46e`), 4.1 `"beagle.27Jul16.86a.jar (version 4.1)"`
  (`27Jul16.86a`), 4.0 `"beagle.jar (r1399)"` (`r1399`); before, the caller was null. The line states
  no content in `detect_source`: the facet's `imputed` still comes from `callset.imputation_marker`,
  which reads the DR2 and IMP declarations and a `##source` naming beagle, both unchanged; and no
  `phase` step is added. Tests: `tests/test_source.py::test_beagle_is_the_caller_with_its_build`
  (each form, failing on the old code), `::test_a_beagle_vcf_reads_imputed_from_its_info_keys`.
- **An FTDNA X-only export reads its chip from its own rows** (RM4, the lead's call). Marker overlap
  measures recall over the chromosomes the export carries, those holding at least 0.5% of its rows
  (`chip.MIN_CARRIED_SHARE`, `chip.carried_chroms`), and needs 200 sampled rsids instead of 1,000, so an
  X file on OmniExpress or GSA content reads `illumina_omniexpress` or `illumina_gsa` (basis `inferred`),
  and its warning says "recall over X, the chromosomes the export carries". A curated list of rsids
  across chromosomes is still refused by recall. `chip_markers.json` gains `sample_chrom`, each sampled
  marker's chromosome from the manifest's `Chr` column (`XY` as `X`, unplaced as null; read by
  `chip.chip_marker_chroms`), 187 KB to 285 KB; the rsid samples are unchanged. `marker_overlap`'s
  recall is now over the carried chromosomes, and None where no sampled marker of a manifest lies on
  one. Tests: `tests/test_chip.py::test_an_x_only_export_of_a_chip_is_that_family` (refused by the old
  code, `too_few_markers`, and at a floor of 200 by recall over every chromosome, 2.4% and 3.4%), `::test_a_loaded_ftdna_x_export_gets_its_family_by_overlap`,
  `::test_a_stray_autosomal_row_does_not_make_its_chromosome_carried`, `::test_a_curated_list_across_every_autosome_is_not_the_chip`,
  `::test_an_extract_of_the_carried_chromosomes_is_not_the_chip`, `::test_the_carried_chromosomes`.
- **The PCA path reports its uncertainty** (RM5, the lead's call of method). `infer_ancestry` runs a
  leave-one-chromosome-out jackknife by default: the facet is projected again by OADP with each shared
  autosome left out, the reference's SVD recomputed on the kept sites from the panel's stored factors
  and the result fitted into the full projection's frame, and the weighted delete-one-block jackknife
  (Busing, Meijer and van der Leeden 1999, as ADMIXTOOLS uses it, blocks weighted by their sites read)
  gives `pc_errors` per PC coordinate and `proportion_errors` per centroid proportion; `vote_stability`
  is the share of replicates whose vote names the estimate. Fewer than five autosomes read
  (`MIN_JACKKNIFE_BLOCKS`): withheld with `jackknife_reason = too_few_blocks`; `jackknife=False` skips
  it (`not_requested`). New optional fields `pc_errors`, `vote_stability`, `error_method`,
  `n_jackknife_blocks`, `jackknife_reason`; `prive_qp` now names its errors `block_bootstrap`. Additive;
  the formula is `just_vcf.jackknife`. About 4.8 s per target at `aadr_ho`'s shape (22 replicates). Tests:
  `tests/test_jackknife.py` (the formula against a weighted mean's exact pseudo-values and the ordinary
  jackknife; fails with `h_j` in place of `h_j - 1`), `tests/test_ancestry.py::test_a_genome_on_every_autosome_carries_its_jackknife`,
  `::test_the_jackknife_needs_its_minimum_of_autosomes`, `::test_a_replicate_that_keeps_every_site_is_the_full_projection`,
  `::test_replicates_are_not_shrunk_toward_the_origin`, `::test_jackknife_blocks_are_the_autosomes_read_in_canonical_order`,
  `::test_a_jackknife_reason_stands_only_where_no_jackknife_does`.
- **A genome cut to its indels is measured, not estimated, for its karyotype** (RM4 follow-up, the lead's
  call). Since a whole genome cut to its indels can read `wgs`, `sex_chromosome_evidence` (and so
  `person_karyotype`) would have run the unsplit genomes' X het share and call-site depth thresholds on
  it, quantities that mean something else on indels alone. A facet whose `content_filter` keeps a class
  other than SNVs now answers `UNKNOWN_KARYOTYPE` with a new reason, `filtered_content`, its
  measurements still reported as for `uncalibrated_build`; `SexChromosomeEvidence` carries the facet's
  `content_filter`. An `snv_only` half is estimated as before. At the person level such a callset is
  withheld like any other. Tests: `tests/test_karyotype.py::test_a_genome_cut_away_from_its_snvs_is_measured_but_not_estimated`,
  `::test_the_content_filter_is_read_off_the_facet`,
  `::test_an_indel_only_callset_is_withheld_as_any_withheld_callset_is`, each failing on the code
  before; `::test_a_genome_cut_to_its_snvs_is_estimated_as_an_unsplit_one` pins the SNV half.
- **A genome cut to its indels reads `wgs`** (RM4, the lead's call). A facet whose `content_filter` is
  `indel_only` is typed `wgs` at `MIN_WGS_INDEL_SITES` (116,000) sites on the primary assembly and the
  usual 75% breadth, where it needed the 1,000,000 sites an unsplit genome does: a genome carries about
  a tenth as many indels as SNVs, and the floor keeps the ported floor's ratio (1,000,000 is 4.3x below
  the smallest genome just-dna-lite measured; 500,000 indels / 4.3 = 116,279). Every loader now decides
  the filter before the type, and `callset.classify` takes it. The filter, not the label, still gates
  absence: `absence_is_reference` is `None` for the indels without `force=True` and for the classes cut
  away with it. An exome cut to its indels stays out by its breadth; an SNV-only half reads as before.
  The panel reads (`site_genotypes`, used by `infer_ancestry` and `relatedness`, and somalier's
  `--unknown`) take a whole genome's silence at an SNV site as reference only where
  `absence_is_reference(facet, "snv", force=True)` is True, so an indel half's is unknown, and so is
  that of a facet that wrote no SNV or whose classes were not counted. Values change on files that
  already load (the PGP-HMS DRAGEN indel halves read `wgs`); no version moves. Tests:
  `tests/test_callset.py::test_a_genome_cut_to_its_indels_meets_a_floor_of_its_own`,
  `tests/test_content_filter.py::test_load_reads_an_indel_only_genome_as_wgs_and_holds_its_absences_back`,
  `tests/test_relatedness.py::test_a_genome_cut_to_its_indels_says_nothing_at_an_snv_site`, each failing
  on the code before.

- **A chip's way out checked against the imputation servers' input rules** (RM287). Tests only; no
  library change. A synthetic 23andMe export goes through `resolve_ref`, `liftover` and `write_vcf`, and
  `tests/imputation_rules.py` reads the file as Michigan's and TOPMed's servers do, rule by rule (sources
  and outcomes in docs/SCHEMA.md, "What an imputation server checks"). Met: bgzip, sorting, GT, REF
  from the reference, FILTER, call rate, chrX ploidy, and `chr` names on GRCh38 with
  `contig_names="chr"`. Not met, each a strict xfail for the lead's decision: one file holds every
  contig; array code 25 is written as contig `XY`, which the servers refuse; one sample where 20 are
  the minimum; VCF 4.3 where TOPMed asks for 4.2 or lower; a hom-ref call written ALT `.`, which the
  servers' QC drops as an invalid allele; a two-ALT array call; two probes at one position; and the
  default contig names on a GRCh38 facet. A/T and C/G sites are counted, written and withheld, in a
  forward and a mixed-strand export; the servers' QC keeps them unflipped. An opt-in test runs the
  same check on a real export (`JUST_VCF_SAMPLES_DIR`, `JUST_VCF_TEST_REFERENCE_DIR`).

- **`Person.of` checks a stated chip and imputation pair once** (merge audit 15). Since RM287 the
  chip and the imputed facet stated as made from it (`state_imputed_from`) are one callset, checked
  only against the person's other callsets, so a chip of another person stated as the source went
  unchecked. The statement is now checked once, the chip (or, where it is not given, a facet the
  library made from it) against the imputed facet, its row in `Person.checks` read as any other:
  `different` makes `one_person` False and is warned, an unknown answer or no check keeps it from
  True. They stay one callset against everyone else; a liftover or normalize is never checked
  against its parent. A consumer counting `Person.checks` rows meets one more per statement. Tests:
  `tests/test_imputed_from.py::test_a_stated_pairs_check_is_read_as_any_pairs`,
  `tests/test_imputed_from.py::test_a_chip_stated_for_another_persons_imputation_reads_as_two_people`,
  each failing on the code before.

- **`consensus` refuses two parents made from one ancestor** (merge audit 15). It refused a parent made
  from another given parent, but not two given parents sharing an ancestor, so a chip's normalized
  facet beside an imputation stated from the chip (`state_imputed_from`), or two derivations of one
  file, counted the same reads as two witnesses. It now refuses any two parents whose lineages (each
  facet and its ancestors, through the lineage relations and `derived_from`) meet, naming the nearest
  shared ancestor. No consensus it still makes changes, so `CONSENSUS_VERSION` stays 5. `Person.of`
  already took such facets as one callset (tested). Test:
  `tests/test_imputed_from.py::test_a_consensus_refuses_two_facets_made_from_one_ancestor`, its three
  pairs each failing on the code before.

- **`liftover` lifts a row across a gap whichever chain repeats part of its blocks** (merge audit 15,
  `LIFT_VERSION` 15). A row across a gap of one chain was judged by the one block the chain axis keeps
  per mapping, the last of the blocks repeating it, so a second chain repeating only the first of two
  blocks made the row `split_across_chains` in one order of the chains and lifted it in the other;
  where that second chain repeated both mappings with a shorter first block, the lift raised a
  `TypeError`. The row is now judged by every block of each mapping: it lifts where one chain holds
  each piece of its span, in either order (docs/SCHEMA.md "Lifting", step 2b). Lifted facets' ids
  change with the version. Test:
  `tests/test_liftover.py::test_a_row_across_a_gap_lifts_alike_whichever_chain_repeats_part_of_it`, three
  chains, each failing on the code before.

- **`concordance` meets a symbolic `<DEL>`, `<DUP>` or `<INV>` with the breakends another caller
  writes for it** (RM282), as truvari 5.5's default `decompose` does: the symbolic allele is turned
  into the breakend records it implies (a deletion joins POS to END + 1, a tandem duplication END to
  POS + 1, an inversion POS to END and POS + 1 to END + 1; the inversion's and the deletion's records
  pinned to the VCF 4.3 and 4.5 specs' own, the duplication's to 4.5's prose) and those meet the other facet's records by `bnd_match`. Such a pair was an `only_a` and
  an `only_b` row; it is one row with the new `key` value `decomposed` and `sv_kind` the symbolic
  type. A lone breakend near an implied one, and a lone symbolic allele whose implied breakend lies near
  the other facet's breakend, read `other_alleles`. Where it differs from truvari (like meets like
  first, SVTYPE=CNV and dispersed duplications not decomposed, an inversion taken once) is in
  docs/SCHEMA.md, "Symbolic alleles against breakends". A consumer matching on `key`'s categories meets
  a new one; no stored frame changes. Tests: `tests/test_concordance_decompose.py`.

- **`state_imputed_from`: the caller states which chip an imputed facet came from** (RM287). A new
  lineage relation, `imputed_from`, which just-vcf never infers: the server's file does not say which
  export went in. `state_imputed_from(imputed, chip, tool=, tool_version=, panel=, panel_sha256=)`
  returns the imputed facet with `derived_from` the chip, `relation = imputed_from`, the panel in
  `derivation_inputs`, and the link `chip → imputed` with the tool as `provenance.step`; its id and rows
  are unchanged. Stated, the two are one callset: `person_karyotype` answers once for them, `Person.of`
  and `check_pedigree` no longer check the pair against each other (the chip stands for both against
  the person's other files; `Person.of` checks the statement itself once since merge audit 15, above),
  and `consensus` refuses them together. `ancestry.consensus` reads no
  facet lineage and is unchanged. A store already holding the imputed facet keeps it without the
  link, so state it before the first add. docs/SCHEMA.md Decision 12, "A stated lineage", has the
  builder's calls for the lead's veto. Tests: `tests/test_imputed_from.py`.

- **Schema 0.0.23, a breaking change pre-1.0: `calls` gains `imputation_r2` and
  `imputation_empirical_r2`** (RM287). An imputation server's VCF says per site how well it imputed:
  minimac's INFO `R2` (estimated r², every site) and `ER2` (empirical r², typed sites only), Beagle's
  `DR2` (the same estimate as `R2`). The VCF loaders read them only as header markers and dropped the
  values; now `imputation_r2` holds `R2` or `DR2` and `imputation_empirical_r2` holds `ER2`, null where
  the row writes none. Withheld, with a load warning that counts them: a row writing several values
  (Beagle's per-ALT `DR2` on a multi-allelic site), a value that is no number, and a row whose `R2`
  and `DR2` differ. The three keys leave `dropped_fields`. `normalize` withholds both on the rows it
  splits, `rejoin_split` leaves a joined row's null, `liftover` carries them; `write_vcf` and
  `write_vcf_zarr` do not write them. Additive, but a consumer checking the exact `calls` columns
  meets two new ones. **No grade changes**: `genotype_evidence` does not read them (the lead's
  decision, listed for the person's veto), so a site imputed at r² 0.2 still grades by its GP or DS.
  `REWRITE_VERSION` 18 and the stats cache's `STATS_VERSION` 2, so cached copies and counts are read
  anew. `migrate_store` adds both columns null to a 0.0.22 store and names the facets whose
  `dropped_fields` list one of the keys as not read. docs/SCHEMA.md Decision 6, "Imputation quality",
  has the rule and the builder's call on the shape (two columns by quantity, not by key), for the
  lead's veto. Tests: `tests/test_imputation_quality.py`, `tests/test_store_migration.py`.

- `README.md` (the PyPI page) brought up to date for the release: it names coverage (`read_coverage`,
  `alignment_coverage`), sex-chromosome karyotype (`sex_chromosome_evidence`, `person_karyotype`) and
  the ancestry `consensus`, which landed after the first README pass, and imputed files' per-site quality
  and `state_imputed_from` (RM287).
- **`liftover` lifts a sequence row across a gap of one chain** (RM6, `LIFT_VERSION` 14; docs/SCHEMA.md
  "Lifting", step 2b). An SNV in context, MNV or indel whose REF span crosses a chain gap, with both
  ends in blocks of one chain, every crossed gap under `GAP_LIMIT` (50) bases each side, and each ALT's
  change (with a repeat's room for an indel) inside one block, lands on the span's image: REF read from
  the target there, each allele the target's sequence there with its change put in. Before, all such
  rows stayed behind as `split_across_blocks`. New reasons `split_across_chains`, `gap_in_change` and
  `gap_too_large`; `split_across_blocks` now means a span whose first or last base is in no block.
  Lifted facets' ids change with the version.

- **Behaviour change: `ancestry.consensus` takes one panel's methods as one witness** (RM5). It
  multiplied every vote and every set of proportions as independent evidence, so one panel's vote and
  proportions, or two resolutions of it, sharpened each other: a 50/50 EUR/EAS person on a synthetic
  panel came out 0.709 EAS where no reading gave more than 0.60. Now readings of panels not declared
  disjoint are one witness, answered by their mean (`combination = mean`), which gives the leader no
  more than any one reading did; only witnesses the caller declares disjoint, `disjoint_panels=[(a,
  b)]`, are multiplied (`product_of_means`, as is any call with a `prior`). The same person reads
  0.551 EAS. Nothing infers disjointness from panel names, so by default every panel is one witness.
  New, additive: `AncestryEstimate.combination` and `.witnesses` (`ConsensusWitness`,
  `WitnessReading`: the readings pooled, their mean and their spread per group, and readings left out
  because no group of theirs is continental), `CONSENSUS_COMBINATIONS`, `CONSENSUS_READINGS`, and the
  reason `no_continental_groups`, where the old rule answered a flat 0.2 per group. Refused now: a
  consensus given as an input, and a `prior` that leaves a group out or at 0 (it was read as weight 1).
  docs/SCHEMA.md "Combining ancestry estimates" has the rule and the lead's calls for veto. Tests:
  `tests/test_ancestry.py`, the consensus tests.

- **`person_karyotype(person, pairs=None, array_y=None)` weighs a person's facets against each
  other** (RM269, new, additive; `PersonKaryotype` exported, `CallsetKaryotype` and `SetAsideFacet`
  in `just_vcf.karyotype`, `SINGLE_PARENT_RELATIONS` in `just_vcf.links`). Facets joined by one-parent
  lineage (`liftover_to`, `normalized`, `split_rejoined`) to one loaded file are one callset and answer
  once, saying which member stands and why; a merge or a consensus, and what is made from one, is set
  aside. Independent callsets ranked by none: where they differ, a genome against an array included,
  the person's answer is withheld as `facets_disagree` with each callset's answer listed; a callset
  whose members differ withholds it as `members_disagree`; a callset withheld on its karyotype still
  contradicts with the X or Y it states (23andMe's two-letter X against a genome's `XY`). `x_copies`
  is weighed the same way on its own. `sex_chromosome_evidence` and `person_sex_chromosome_evidence`
  return what they did. Whether a measured answer should outrank an estimated one is open, the lead's
  call to veto (docs/SCHEMA.md). Tests: `tests/test_karyotype.py`, the person-level section.

- **`alignment_coverage(..., quantize=(0, 1, 4, None))` gives mosdepth-style quantized runs from the
  same depth pass** (RM278). The returned windows carry `Coverage.quantized`, a facet of
  `resolution = bin` (`format_id = alignment_depth`, `CoverageFacet.quantize` the edges) whose
  intervals equal what `read_coverage` gives for mosdepth's `.quantized.bed.gz` with `--quantize
  0:1:4:` on the same reads: bins `[lower, upper)`, labels `lower:upper` / `lower:inf`, a depth under
  the first edge or at a closed top in no run, a contig no read reached in zero's bin. The BAM is still
  read once: with bins, `depth()`'s rows are folded batch by batch into both the windows (unchanged,
  same `facet_id`) and the runs. Both go into the `coverage/` spill, keyed by the edges only when
  given, so earlier spills stay valid and `COVERAGE_VERSION` stays 1. Two departures from mosdepth,
  written in docs/SCHEMA.md for the lead to veto: a contig's last base takes its own bin (mosdepth folds
  it into the run before it), and `MOSDEPTH_Q<n>` labels are not read. Tests:
  `tests/test_coverage.py::test_quantized_runs_are_what_read_coverage_gives_for_mosdepths_file` (four
  edge sets) and the six tests after it, one counting polars-bio's source executions.

- **`read_coverage` reads mosdepth's thresholds file** (RM278). A `.thresholds.bed.gz`
  (`--thresholds` with `--by`) is told by its `#chrom start end region 1X ...` header and reads as
  `format_id = thresholds_bed`, `resolution = thresholds`: `intervals` holds the regions with no depth
  (mean, min and max null; `label` the region column verbatim, mosdepth's `unknown` included), and the
  counts of bases at or above each threshold go to a new `Coverage.thresholds` frame
  (`COVERAGE_THRESHOLDS`, long form), never into a depth column; `CoverageFacet.thresholds` lists the
  thresholds. A count above its region's length, or one rising with the threshold, is refused, as is a
  header that names no ascending `<n>X` thresholds. Such a facet answers callable unknown
  (`no_bounds`) everywhere, and `sex_chromosome_evidence` sets it aside with the new reason
  `coverage_no_mean`, as it now sets aside a quantized facet: **behaviour change** for those, which
  measured nothing with no reason, counted as usable, and beside a windows facet of one build made the
  person-level pairing `several_on_build`. Also a **behaviour change**: a headerless five-column BED
  ending in a whole number (a one-threshold file whose header tabix dropped, or a regions file of
  whole-number means) is refused unless `kind=` states it, where it read as a regions file. Tests:
  `tests/test_coverage.py::test_a_thresholds_file_keeps_its_counts_apart_from_every_depth` and the
  three after it, `tests/test_karyotype.py::test_coverage_that_states_no_mean_is_set_aside_with_a_reason_never_read_as_zero`,
  `tests/test_karyotype.py::test_a_quantized_facet_beside_the_windows_of_one_bam_does_not_block_the_pairing`.

- **`query.counts(by=["variant_class"])` classes an `unstated` row's ALT against its source REF**
  (merge audit 14, finding 6), as `facets.variant_classes` counts it at load. It read
  `coalesce(ref, source_ref)`, the reference's base under the `N`; no count moved, since `resolve_ref`
  reads `ref` over the `source_ref`'s own span and the class reads only lengths and which letters an
  allele holds, so the finding is a non-issue at the count level, shown by a test that passes on the
  code before and after. The rule is now written in the expression, so a REF read over another span
  could not move the count. `genotype_class` is a shape of the GT indices and stays as written; its
  docstring says so. Test: `tests/test_unstated_ref.py::test_query_counts_variant_classes_as_the_facet_counted_them_at_load`.

- **`normalize` keeps the duplicate whose REF was stated and matched** (merge audit 14, finding 5).
  Two rows equal in everything but how the source wrote them (`source_ref`, `ref_check`, ...) are one
  row, and canonical order chose which: it sorts `source_ref`, so of `N` → `A` (`unstated`) and `T` →
  `A` (`match`) over a reference `T` the `unstated` row was kept, whose ALT no reader takes as stated,
  and of `C` → `A` (`mismatch`) and `T` → `A` the unwritable `mismatch`. The kept row is now chosen by
  `ref_check` first, `match`, null (a REF read from the reference with nothing to compare), `not_run`,
  `unstated`, `mismatch`, then canonical order, and stays at its own place in that order.
  `NORMALIZE_VERSION` 10, since a facet holding such a pair emits another row; every normalized facet
  is renamed. Test: `tests/test_unstated_ref.py::test_normalize_keeps_the_stated_row_of_two_that_differ_only_in_their_source_ref`,
  both input orders, failing on the code before.

- **`rejoin_split` leaves a split site spelled against an `N` as written** (merge audit 14, finding
  4). On a facet whose REF was read, a split site whose rows' source REF is `N` (`ref_check =
  unstated`, sequence ALTs) joined into one row with `ref_check = not_run`, which every reader reads as
  written, so the sequence ALTs spelled against the `N` became readable again; `resolve_ref` refuses a
  facet read once, so nothing could mark the row `unstated` again. Such a group now stays as written,
  counted ("a source REF of only N, which states no base (ref_check unstated)"), as the other groups
  that cannot be read as one site do. `REJOIN_VERSION` 6, since a facet holding such a group emits other
  rows, which renames every rejoined facet. On a facet not yet read nothing changes. What a join after
  `resolve_ref` costs a `match` row (its `ref` and VRS ids, for good) is a separate finding, F34, left
  open with three candidate repairs. Test:
  `tests/test_unstated_ref.py::test_rejoin_leaves_a_split_site_spelled_against_an_unstated_ref_as_written`,
  failing on the code before.

- **The sex-chromosome measures read an `unstated` row per GT slot** (merge audit 14, findings 2 and
  3). `karyotype.measure` dropped the whole row from its ALT counts when any ALT was a sequence allele,
  so `N` → `<DEL>,G` with GT `0/1` lost its symbolic call from the diploid ALT, het and depth counts,
  against SCHEMA's "a symbolic ALT on such a row counts as any symbolic call does". Now a slot on a
  symbolic ALT is read and a slot on a sequence ALT is not: `0/1` counts as `N` → `<DEL>` does, `0/2`
  and `1/2` count no ALT. The array letter measures (`base_pairs`, `letter_hets`, read for an array's
  X) still read the letters of such a row, so a chip VCF's `N` → `C,G`, `1/2`, was a base pair and a
  letter het; it is neither now, while its call and its letter count as written still count
  (`called`, `no_calls`, `called_one`). `sex_chromosome_evidence` moves only on facets holding such
  rows; no file in hand writes them. Tests: `tests/test_unstated_ref.py`, the two new
  `test_sex_chromosome_measures_read_a_symbolic_alt_...` and `test_array_letter_measures_...`, both
  failing on the code before.

- **GET-Evidence's CGI copies named by their assembly id are checked** (RM4's last CGI item). The
  12 PGP-HMS `var` files served as `<assembly>.tsv.bz2`, without the `var-` prefix (two at format 1.x,
  ten at 2.0 with no `#TITLE`), all sniff as `cgi_var` with the build from `#GENOME_REFERENCE`; four
  loaded whole as `wgs` genomes with no row dropped. No code changed: detection never read the name.
  New opt-in test: `tests/test_load_cgi.py::test_a_real_get_evidence_copy_named_by_its_assembly_loads`.

- **Phase blocks keep the `unstated` rule as genotype evidence does** (the lead's call).
  `cis_phased_blocks(reference_alleles=True)` took the minted REF slot of a `REF=N ALT=G` row as a
  member, so `0|0` joined both haplotypes' blocks, and `0|1` haplotype 0's, stating the reference's
  base where the GT indexed `[N, G]`, while `genotype_evidence` grades no genotype on that row. Now no
  slot of such a row joins a block, and a block it would have joined is withheld `ref_unstated`,
  `withheld_allele` naming the slot as `gt_alleles` holds it (`N` on a REF slot). The default
  (`reference_alleles=False`) does not move: a REF slot joins nothing there, and the sequence ALT was
  already withheld by `mint_vrs_ids`. An unstated row with only a symbolic ALT is read as before.
  Computed on request, stored nowhere, no version constant (`MINT_VERSION` keys the ids, which do not
  change); `write_vcf` writes PS/PSL/PSO/PSQ from the columns, not the blocks, and refuses such a row
  anyway (`ref_unstated`), so nothing written moves. Test: `tests/test_unstated_ref.py`, watched
  failing on the code before (`reference_alleles=True`; the default case passed before and after).

- **The panel-site reading behind relatedness and ancestry keeps the `unstated` rule** (its last
  reader; the lead's call). `site_genotypes.read_site_genotypes` matched a row's `gt_alleles` letters
  against the panel's two alleles without reading `ref_check`, so `REF=N ALT=G GT=1/1` at a site whose
  effect allele is `G` read two copies, `observed`, the same as a stated `C` → `G`, at a site whose
  base the source never named; its `0/1` and `0/0` were unknown only because the letter `N` matches
  neither panel allele. Such a row is now never usable, and a site whose every row is one reads
  unknown with `basis = ref_unstated`, a new `SiteBasis` member. `unusable` did not fit: it says a
  row's alleles could not be read against the panel's (a no-call, a haploid call, another allele),
  while here they were never read, and with it the `0/1` and `0/0` cases would still say the letter
  `N` is the reason, as they did before. It is still a row at its position, so a whole-genome facet's absence rule is not read
  there; a stated row beside it at the same position is the one usable row (two rows had made that
  site `unusable`). A symbolic ALT reads as before; before `resolve_ref` the row is read as written
  (`not_run`). Pre-1.0 this widens the `basis` values of a returned frame, and adds
  `SiteDosages.n_ref_unstated` and `AncestryEstimate.n_sites_ref_unstated` (optional, default null),
  counted apart from `n_sites_unusable` and entering neither `n_sites_used` nor the absence count;
  the ancestry log lines name it. `relatedness` reads only sites with a count, so these drop out of
  its shared sites as every unknown does. Nothing stored, no schema change, no version constant:
  relatedness and ancestry are computed on request and key no cached result (`PANEL_VERSION` is the
  packaged site file's layout). Tests: `tests/test_unstated_ref.py` and `tests/test_ancestry.py`,
  watched failing on the code before.

- **`sex_chromosome_evidence` keeps the `unstated` rule.** `karyotype.measure` counted any row's GT
  index past 0 as an ALT, so `REF=N ALT=G GT=0/1` on non-PAR X was a het, and fed the het share, the
  allele balance and the depth line, from two bases the source never named. Such a row now carries no
  ALT there; its ploidy as written still counts (the caller's statement of how many haplotypes it
  saw). A symbolic ALT on such a row counts as any symbolic call does, as before. Before `resolve_ref`
  the rule cannot apply (`ref_check = not_run`). Computed on request, stored nowhere, no version
  constant. The PGP-HMS copy-number files write symbolic ALTs or none, so their measures do not move.
  Test: `tests/test_unstated_ref.py`, watched failing on the code before.

- **`facets.variant_classes` and the `unstated` rule, written down** (no code change). The count runs
  at load, where every row's `ref_check` is `not_run`, so it cannot know a row's REF states no base;
  `N` → `G` counts as `snv` by its lengths, and `resolve_ref` keeps the count. Decision 2 says so, and
  what it would cost (a whole-genome facet whose only SNV-shaped rows are spelled against `N` reads
  its silence as reference for SNVs; no file in hand has one). A test pins the count, so a recount at
  `resolve_ref` is a decision; it passes on the code before, since nothing changed.

- **The graded-evidence readers keep the `unstated` rule** (the last readers of an `unstated` row's
  ALT; the lead's call). `genotype_evidence`, `genotype_evidence_at` and `reference_support` indexed
  GT into `[N] + alts` without reading `ref_check`, so `REF=N ALT=G GT=0/0` was graded hom-ref and
  `reference_support` answered reference at a base the source never named, the case `query` already
  refused. Such a row now grades no genotype: `grade_basis = ref_unstated`, a new `GradeBasis` member,
  `confidence_kind = unknown`, no `genotype_index`, alleles, vector or confidence (its GP and
  likelihoods are over `[N] + alts` too). It still covers its position, so `reference_support` answers
  `call` there and never the facet's absence rule. A row with only symbolic ALTs, or none, is graded
  as before; a row not yet through `resolve_ref` (`not_run`) is graded as written. Pre-1.0 this widens
  the `grade_basis` enum of three returned frames, so a consumer that matches on every member breaks;
  nothing stored changes, no schema change. `consensus` already read no such row (its output is
  unchanged, `CONSENSUS_VERSION` stays 5); the atlas's confidence bands read no confidence from it,
  and key no cached result. Test: `tests/test_unstated_ref.py`, watched failing on the code before.

- **`concordance` and `consensus` keep the `unstated` rule too** (the two readers audit 13 left; the
  lead's call). Both keyed an allele on `ref`, else `source_ref`, plus the ALT, and never read
  `ref_check`, so `REF=N ALT=G` over a reference `T` was compared and counted as `T` → `G`.
  - `concordance` leaves such an ALT out, counted in `excluded` as `ref_unstated` (a new member of
    `EXCLUDED_REASONS`, an open vocabulary). It met another facet's `T` → `G` by position as a
    `match`. Such a row's genotype is no longer read for another facet's allele at its position
    either (the `site` key): `N` → `G`, `1/1`, read a `mismatch` against `T` → `C`, `1/1`. That
    allele is now `only_a`/`only_b` with `absence = other_alleles`. A symbolic ALT on such a row
    meets by type and extent as before, and on a row with both (`N` → `<DEL>,G`) only the `G` goes.
  - `consensus` states no allele from such a row, and its genotype is read for no other facet's
    allele there: that facet is silent as `ref_unstated` (a new silent reason, in the warnings), where
    a `0/0` read as zero copies, a contradiction from a base it never named. The row still counts as
    a row at its position, so a whole-genome facet's absence rule does not read zero copies there.
    `CONSENSUS_VERSION` 5, so a consensus facet made before gets a new `facet_id`.
  No schema change. `concordance` (and `method_atlas`, which runs it) keys no cached result and has no
  version constant. The PGP-HMS copy-number files write symbolic ALTs or none, so their comparisons
  do not move. Tests: `tests/test_unstated_ref.py`, each watched failing on the code before.

- **An `unstated` row's sequence ALT is read by no reader** (merge audit 13, two outside models, each
  finding checked against the code). F23 made `mint_vrs_ids` withhold a sequence ALT on a row whose
  source REF is only `N` (`ref_check = unstated`): it was spelled against the `N`, not against the
  reference's base. Three readers still read it, and now keep the rule (`schema.unstated_sequence_alt`);
  a symbolic ALT, no ALT and the REF slot are read as before.
  - `liftover` leaves such a row behind as `source_ref_unstated`, counted in its warnings
    (`LIFT_VERSION` 13). It lifted it as a `match` row: `REF=N ALT=G GT=0/0` over source base `A`,
    where the target reads `G`, swapped into `REF=G ALT=A GT=1/1`, an allele the source never called,
    and an unswapped row lost `ref_check` on the way, so minting the lifted facet gave the id the
    parent withheld.
  - `write_vcf` and `write_vcf_zarr` refuse it as `ref_unstated` (`resolved_only=True` skips it,
    counted). `N` → `NAC` over `C` was written `C` → `NAC` and loaded back as `match`.
  - `query.carries` no longer answers `stated` from it: `N` → `G` with GT `0/0` answered `carried =
    False`, `hom_ref`, for a base the source never named. The asked allele now reads
    `overlapping_call`, carried unknown, as an allele the row does not spell already did.
  No schema change, no new wire value: the reasons are open vocabularies. The writers and `query` key
  no cached result, so no other version moves. The three PGP-HMS copy-number files lift as before
  (568, 538 and 118 rows, none left behind as `source_ref_unstated`): DRAGEN and Canvas write symbolic
  ALTs or none. Tests:
  `tests/test_unstated_ref.py`, each watched failing on the code before.

- **The packaging test refuses a symlink under `src/just_vcf`** (merge audit 13). hatchling follows
  one, so `internal_docs -> ../../docs` would ship docs/ inside the package's own prefix, past the
  allow-lists the sdist and wheel tests read. `test_the_package_holds_no_symlink` walks the package
  without following links and lists every file or directory symlink; the walk is itself tested on a
  temporary tree holding both kinds.

- **`liftover` cuts each source contig's chain axis once per lift.** `_segments` was not slow per call:
  the lift cut a contig's axis anew for its sequence rows, for each end of its SVs and for its gVCF
  blocks, beside the cached copy its breakends already read (four cuts per contig on a Manta file).
  Every caller now takes the chain's cached axis (`_contig_segments`), and `_place` requires it. On hu416394's Manta file through
  hg38ToHg19, the lift took 2.8 s with 0.98 s in 96 `_segments` calls (35%); it now takes 2.1 s with
  0.25 s in 24 calls (12%). Its gVCF (9.65M rows, 8.4M blocks) spent 0.47 s of a 63 s lift there in 50
  calls and now 0.23 s in 25; the rest of that lift is polars collects, partitioning and target reads.
  `_segments` itself is unchanged, and so is every lifted row, report row and warning on both files,
  so neither `LIFT_VERSION` nor the spill key moves. Test: `test_a_lift_cuts_each_source_contigs_axis_once`.

- **Schema 0.0.22, a breaking change pre-1.0: `ref_check` gains a fourth value, `unstated`** (F23).
  A source REF made only of `N` (any case) where the reference reads a base states no base:
  DRAGEN's and Canvas's copy-number VCFs write it on every record. `resolve_ref` wrote `mismatch` there
  and `liftover` left every such row behind, so no copy-number facet lifted; it now writes `unstated`
  (`RESOLVE_VERSION` 13) and counts those rows apart in its warning. A consumer matching on
  `not_run`/`match`/`mismatch` will meet the new value, and `calls.ref_check`'s `pl.Enum` dtype
  changes. A partial `N` (`AN`) is compared as before, and an `N` over a reference gap stays `match`.
  Per reader: `liftover`, `write_vcf` and `write_vcf_zarr` take the row as a `match`, REF the
  reference's base, when no ALT is a sequence allele (the entry above for one that is);
  `mint_vrs_ids` mints its REF slot and withholds a sequence ALT as `ref_unstated`
  (`MINT_VERSION` 4); `normalize` leaves it as written, counted; `query` never answers
  `site_genotyped` from it (the source said nothing about the base), nor `stated` (the entry above); the
  CLI's `check` counts it. On the PGP-HMS copy-number files F23 measured (hu6ABACE and hu1C1368
  DRAGEN, GRCh37 → 38; hu416394 Canvas, GRCh38 → 37): 1,324 rows, all `mismatch` and 0 lifted before,
  all `unstated` and 568 + 538 + 118 = 1,224 lifted after, the rest behind for chain reasons
  (`no_chain_block`, `sv_*`, `target_contig_unmatched`), none for its REF. `migrate_store` widens a
  0.0.21 store's enum and keeps its values: the facets holding all-`N` `mismatch` rows are named
  (a migration caveat may now select rows, `Caveat.rows`), and the store refuses the same facet
  resolved today as another REF state. Code: `reference._resolve_rows`, `vrs._slot_reason`,
  `query._presence`, `store_migration.MIGRATIONS`; tests in `tests/test_unstated_ref.py` and
  `tests/test_store_migration.py`; docs/SCHEMA.md Decision 2.

- `README.md` is the PyPI page: what the library loads and writes, install with the `ancestry` extra,
  a Python example, the command line with its exit codes, and the configuration variables. It said
  nothing was implemented. It links nothing under `docs/`, which neither artifact ships. `pyproject.toml`
  gains keywords and classifiers (no License classifier: the SPDX `license` replaces it) and a
  description that names what is loaded; no project URLs while the repository is private.
  `twine check` passes on both artifacts.
- The source distribution is an allow-list (`[tool.hatch.build.targets.sdist] only-include`): the
  package, `pyproject.toml`, `README.md` and `LICENSE`, with the `PKG-INFO` and `.gitignore` hatchling
  adds. It took every file git does not ignore, 237 of them, among them all of `docs/` (documents
  derived from private genomes), `tests/`, `scripts/`, `assets/` and the agent and team files at the
  root, so a PyPI upload would have published them. `tests/test_package.py` builds both artifacts with
  `uv build` (about a second) and fails on any other sdist member, on any wheel member outside the
  package and its dist-info, and on an sdist whose package files differ from the wheel's; it failed on
  the old selection with 161 stray files. The wheel did not change: 75 files.
- `ReferenceStore.fetch` no longer scans every text it returns for lowercase. Case is settled where a
  sequence enters the store: a collection `add_fasta` added came in through gtars' FASTA import, which
  uppercases every sequence line (gtars 0.10.0, `FastaReader::next_record`, the only version `uv.lock`
  has pinned), and its `just_vcf_fasta` alias is the store's record of that, read once per
  `ReferenceStore` from metadata and again after `add_fasta` adds a collection. Those sequences are
  returned as gtars gives them. Any other sequence keeps the `isupper` guard, because gtars does not
  uppercase every path in: a `SequenceRecord` whose `sequence` was set by hand is stored as given in a
  raw store, and a store another tool built carries no such record. The "Uppercase" promise and every
  output are unchanged. On hu416394's Manta file (942 contigs, 24 whole-contig fetches) `mint_vrs_ids`
  11.27–11.29 s → 7.45–7.55 s, three runs each, minted calls, `vrs_withheld` and warnings hashing the
  same. The soft-masked FASTA test now runs on an in-memory, an on-disk and a reopened store and checks
  that the unscanned path is taken, so a gtars that stopped uppercasing fails it; the stand-in store
  test gave way to a real gtars raw store holding a hand-set lowercase sequence.
- `mint_vrs_ids` mints a group of whole runs of one contig at a time (F24, amended), where it made a
  slice-`collect` and a pass of about twenty `collect`s per run, so a header full of decoys paid a fixed
  pass per contig. The groups are consecutive in row order, up to `SPILL_PART_ROWS` rows unless one run
  alone has more (`loading.bounded_groups`, which `canonical_batches` now groups by too); one slice, one
  pass and one ids part per group, where the parts were cut every million rows (`_IDS_PER_PART`,
  gone). Each contig's indels are justified together and its sequence read once per group, where it
  was once per run. Same ids, `vrs_errors`, withheld reasons, warnings and row order: on the two
  hu416394 files every output hashes the same before and after. On its Manta file (942 contigs)
  18.6–18.8 s → 11.4 s, 942 passes → 1; on its bcftools gVCF (9.65M calls on 2,057 contigs) 97.5–108.8
  s → 70.5–75.0 s, 2,057 passes → 12, 8 ids parts → 12, peak RSS 4.7 GB before and after
  (docs/PREVIOUS_ISSUES.md, F24). The spill's manifest and
  generation key carry `VRS_LAYOUT` (1), so the first run of this version mints a facet once more; the
  sweep retires the older entry once unused past the grace period. `MINT_VERSION` stays 3. What is
  left is per allele or per fetched contig, not per pass: a whole contig fetched for its first indel
  (on the Manta file, 24 fetches are most of the remaining time) and a gtars digest call per location
  and allele; both recorded in docs/PREVIOUS_ISSUES.md, F24.
- `ReferenceStore.add_fasta(…, assembly_label=…)` refuses the asserted label when any sequence whose
  canonical name is `1` has a length that names another assembly. It compared only the label the
  lengths give, which the entry below made unknown for a FASTA serving contig 1 twice, so GRCh37's
  `chr1` beside a GRCh38-length `1` took an asserted `GRCh37` or `GRCh38` that one of its own lengths
  contradicts, and `assembly_label` then answered the assertion. Both are refused again with the error the
  single-contig-1 case gives (`its contig 1 is GRCh38's length, not GRCh37's`). A label every contig 1
  length names, or that no length contradicts, is kept as before. Without an assertion the collection
  still has no label.
- A reference collection with two sequences whose canonical name is `1` (`chr1` and `1`) no longer gets
  an assembly label from its lengths (audit 12). `ReferenceStore._label_from_lengths` built a dict of
  canonical name to length, so the later sequence overwrote the earlier one: GRCh37's `chr1` followed
  by a GRCh38-length `1` was labelled GRCh38. It now answers unknown when contig 1 is served twice, as
  `contigs_by_chrom` already lists both and `resolve_ref` and `build_aadr_panel` read neither.
  `assembly_label` then falls back to a label the caller asserted with `add_fasta`, as for a reference
  without contig 1; without one, `collection_for` finds the collection under no assembly.
- `ReferenceStore.fetch` uppercases what it returns itself, as its docstring promised (audit 12). It
  returned gtars's substrings as they came; `liftover`, `resolve_ref` and `normalize` uppercased after
  it, `build_aadr_panel`'s REF read did not. gtars already stores every sequence uppercased (checked:
  a soft-masked FASTA reads back uppercase with encoding on or off, and 0 lowercase of 2,400 bases in
  a soft-masked hg19 region), so no output changes today; the guard holds for any store underneath.
  A text already uppercase is not copied. The seven `.upper()` calls on `fetch`'s results in
  `liftover.py`, `reference.py` and `normalize.py` are gone; those on a facet's own alleles stay.
- `build_pca_panel` checks `extra_meta` before it writes anything (audit 12). It wrote the sites and
  reference-sample parquet files first and only then refused an `extra_meta` key that would replace
  one of its own, leaving a new matrix beside the old meta file. The clash check (against the new
  `ancestry.pca.PANEL_META_KEYS`) and a JSON check now run first; `extra_meta` that is not JSON is a
  `ValueError` (it was a `TypeError` after the parquet files were written). The three files are
  written under temporary names in the panel directory and moved into place with `os.replace`, the
  meta file last, so a refused or failed rebuild leaves the previous panel loadable and unchanged.
- `load`'s cache sweep retires cached `scan_stats` results an earlier edit of the VCF loader counted
  (the person's decision, audit 12). The loader's code digest, `_STATS_CODE`, was in a stats entry's
  key but not among its version keys, so an entry written under another digest with the same
  `STATS_VERSION` was never read again and never swept: small JSON orphans piled up until
  `clear_cache`. The digest is now a version key, `STATS_CODE` (`stats_versions()`), and
  `cache.sweep_stale` takes `digests=`, keys compared for equality only: an entry whose digest differs
  is behind unless a numbered key is ahead. The grace period still applies. A newer install sharing
  the cache under the same numbered versions can lose its stats entries this way and count them again
  on its next load; only the stats sweep passes `digests`, since nothing reads a stats entry after its
  load returned. Every stats entry written before this change lacks the key and is swept once its
  grace period has run. `cache.py`'s module docstring now lists every input of the stats key.
- `tests/test_ancestry_panels.py`'s own-sample check accepts a reference sample placed on its region's
  border with one other region (the person's option 1, 2026-10-26): in its own region, or a two-way vote
  (its own region and the leader at least 0.9 together) with its own region at least a third. It
  failed on `aadr_ho`, whose regions meet along clines: a Karakalpak 0.35 Central Asian and 0.60
  European, a Xibo 0.40 Eastern Asian and 0.60 Central Asian. Not a skip: the test also shuffles the
  panel's region labels and asserts the check then fails (on `aadr_ho` it fails six of seven regions),
  and an always-on test shows the same on a synthetic panel. Tests only; no library change.
- `build_aadr_panel` refuses an `.anno` that lists one Genetic ID more than once, with a `ValueError`
  naming how many repeat, before reading any genotype (audit 12). The `.ind` was left-joined to the
  `.anno` with no check, so a repeated row selected that person's `.geno` column twice and weighed
  them double in the frequencies and the PCA. AADR v66.p1's `compatibility_HO` `.anno` has no repeat.
- **`build_aadr_panel` keeps AADR's numbered sub-groups** (the person's decision, 2026-10-26: "keep
  numbered AADR groups"). Rule 5 excluded every group label with a `-` in it, which also dropped
  `Kumyk-1`, `Uzbek-2`, `Hazara_1-1` and the like. AADR's README names only `Ignore_` and outliers as
  marks to filter on. Rule 5 now reads every `-` qualifier of a label (`group_label_flag`): `Ignore` at
  the start, an outlier qualifier (`-o`, `-o…`) or one of the new `QC_QUALIFIERS` (`QCremove`, `Dup`,
  `Discovery`, `NotPermittedToPublish`, `DontUseHighlyProblematic`, each read off v66.p1's `.ind`)
  excludes; a qualifier of digits is a sub-group and is kept, with `population` the label as written.
  A qualifier that is neither is counted under a new reason, `group label qualifier not recognised`,
  with a warning naming the labels. **Changed names:** the reason `group label flagged (Ignore_ or a
  -qualifier)` is now `group label flagged (Ignore_ or a QC qualifier)`, and `INDIVIDUAL_EXCLUSIONS`
  has one entry more, so a panel meta's `selection.excluded` keys differ. Rebuilt from Krypton:
  2,567 individuals (was 2,556; 22 in 16 numbered sub-groups, 11 of them people who were in under their
  shotgun genome's bare label and are now in under their Human Origins genotype's numbered one),
  184,882 sites, leave-one-out 0.942; hu6ABACE still in Europe, population GBR. docs/ANCESTRY_PANELS.md
  has the rule and the counts.
- `just_vcf.ancestry.build_aadr_panel` builds a reference-PCA panel, `aadr_ho` on GRCh37, from AADR's
  Human Origins release (RM5), so `infer_ancestry`'s PCA path has a real panel to run on. Ported from
  just-prs `ancestry/aadr.py` and `eigenstrat.py` (docs/PROVENANCE.md). New module
  `just_vcf.ancestry.eigenstrat` reads `.ind`, `.snp`, `.anno` (by header name) and `.geno` in the
  transposed packed (`TGENO`, what AADR v66 ships), site-major packed and text layouts, told apart by
  their first bytes and checked against the line counts and the file size. The panel is AADR's
  present-day individuals with diploid data, a passing assessment and an unflagged group label, inside
  just-prs's West Eurasia box, one representation per person; `population` is the group label,
  `superpop` a region from the political entity (UN M49, Russia split at the Urals; `AADR_REGIONS`,
  `region_of`). Sites: autosomal one-base SNVs, not A/T or C/G, one record per position, REF read from a
  GRCh37 refget store (the build refuses without one; a `.snp` line listing it second is swapped),
  minor allele frequency at least 0.02. The result, `AadrBuild`, and the panel's meta file count every
  individual and site left out, by reason (`INDIVIDUAL_EXCLUSIONS`, `SITE_DROPS`). `build_pca_panel`
  takes `extra_meta` (added keys only). `ReferenceStore.collection_for(assembly)` replaces
  `scripts/relatedness_sites.py`'s own copy. Measured 2026-10-26 on v66.p1 `compatibility_HO` from
  Krypton: 2,556 of 27,594 individuals, 184,833 of 276,725 sites, 24-54 s, peak 6.1 GiB, leave-one-out
  0.944 by region; PGP-HMS hu6ABACE placed in Europe (population GBR). The regions overlap along clines
  (Eastern Asia 0/32 in leave-one-out), and `test_ancestry_panels.py`'s own-sample check fails on this
  panel; docs/ANCESTRY_PANELS.md has the rules and the numbers.
- **Behaviour change: an AncestryDNA array facet's Y probes are now read under default arguments.**
  `sex_chromosome_evidence` and `person_sex_chromosome_evidence` take `array_y: bool | None = None`
  (was `bool = False`). None decides per facet by `facets.vendor`: the Y line is read for a vendor in
  the new `just_vcf.karyotype.ARRAY_Y_VENDORS`, which holds `AncestryDNA` alone, and not for 23andMe,
  any other vendor or a facet whose vendor is null. So an AncestryDNA facet that answered
  `UNKNOWN_KARYOTYPE` with `y_reason = vendor_asserted` before now answers `XX` or `XY` (or unknown
  with the band's reason) with no argument given; every other facet answers as before. `array_y=True`
  and `array_y=False` keep their meaning, for every array facet whatever its vendor. A person with an
  AncestryDNA and a 23andMe facet gets the first's Y read and not the second's. The person's decision
  (desk #136, 2026-10-26, "yes, per-vendor decision"): on PGP-HMS, AncestryDNA calls what its chip
  measures (its women call 0.8–9.9% of the Y probes), while 23andMe no-calls every Y probe for the
  samples it calls female, a mask the file cannot tell from absence (RM269). Not read, `y_reason` is
  still `vendor_asserted`; the detail now says whether the vendor's default or `array_y=False` turned
  it off. No reason value added, no frame column changed.
- The method-error atlas's six private pairs (RM279) were rebuilt with `scripts/method_atlas.py` as the
  PGP pairs were: REF read by `resolve_ref` from the store's GRCh38 collection, VRS ids minted on both
  sides, alleles met by VRS id, with F21, F22 and the band cells (docs/METHOD_ATLAS.md, "The private
  pairs met by VRS id"). Every source REF matched; every allele was minted but GATK's spanning deletions.
  The same-reads pairs' rates move by at most 0.02 point. DeepVariant 1.1.0 spells about 14,000 indels
  unlike the later releases: met by id, its indel discordance rises from 7.1 to 8.0% (against 1.3.0)
  and 8.0 to 8.7% (against 1.8.0), and its one-sided indels fall from 8.8 to 6.0% and 9.2 to 6.3%. Data
  only; no code changed.
- A VCF load run again reads its records through polars-bio once, to spill them (F26). The first pass,
  `scan_stats`, which counts what the warnings and the facet need, is stored in the cache as
  `stats/<key>/stats.json` (a new entry kind, `scan_stats`, with its manifest), and a load whose key is
  there reads it instead. The key is a sha256 of everything the pass depends on
  (`loaders.vcf.stats_key`): the bytes polars-bio reads (the copy's, hashed on every load, 0.3 s for
  hu416394's 490 MB copy, or the source's when no copy is made) and the file's name; the source's
  digest and member; the keys and sample column asked for and the registration options
  (`loaders.vcf.SCAN_OPTIONS`); the header's VCF version, the keys left out of the copy and those the
  retry left out; the part; `READER_DEFINITIONS`; a new `STATS_VERSION` (1), bumped whenever the pass
  or the records it reads change; the polars and polars-bio versions; and a digest of the source of
  `loaders/vcf.py` and `loaders/text.py`, so an edit that forgets the bump costs a pass, never a stale
  count. Written and read under the entry's lock (a second session waits for the first one's pass) and
  moved into place whole; a file that does not read whole is counted again and rewritten; a refused
  read is never stored. `load` sweeps older `STATS_VERSION`, polars and polars-bio entries like its
  other kinds, and `clear_cache(source)` removes a source's stats with its copies. The load's
  generation stays keyed by its staged bytes. hu416394's bcftools gVCF (9,651,143 calls, 9,473,303
  blocks), frames cached, library only, under a 40 GB cap: 85.0 / 86.7 s → 47.4 / 48.4 s, peak 2.0 GiB
  both; the first load on this version still counts (88.9 s); warnings, facet row and row counts the
  same (hashed). Nothing changes in the frames.
- `write_vcf_zarr` names a breakend's mate as `write_vcf` does (F32). It stored `variant_allele` as
  the frame held it and listed only the rows' contigs in `contig_id`: `A[2:500[` written with
  `contig_names="chr"` read back as CHROM `chr1` beside a mate `2` that `contig_id` did not list. The
  mate's contig is now written under the style CHROM is written under (`breakends.mate_renamed`, under
  `source` the source's spelling), and every contig a written ALT names is listed in `contig_id`, rows
  or none; a mate in angle brackets (`<ctg1>`, a contig of the `##assembly` file) is written as held
  and listed nowhere, and a row `resolved_only` leaves out lists no mate. It reuses the writer's
  helpers (`_mate_chroms`, `_contig_names`). **Values change** in the store: under `stored` a mate
  spelled `chr2` is stored `2`, under `chr` a `2` is stored `chr2`, and `contig_id` gains the mate
  contigs no row stands on. Under `source`, a contig only ALTs name, spelled two ways by them
  (`chr3`, `3`), is now refused with a `ValueError`, as `write_vcf` refuses it, where the store
  wrote both spellings as held. No version constant changes.

- A breakend mate in angle brackets (`C[<ctg1>:7[`, VCF 4.3 §5.4.2's large insertion) is read as a
  contig of the `##assembly` file, not of the reference, by `liftover` and `concordance` too (the
  writer already did). `liftover` left every such row behind as `breakend_mate_not_lifted`, the
  contig being in no chain; it now lifts the record's own position, keeps the mate as written, and
  turns the form by POS's strand alone (`t[p[` on a minus-strand block becomes `[p[t`), `ciend`
  unmirrored; the lifted facet's `contig_map` does not list the contig (the lead's call; docs/SCHEMA.md,
  "Lifting breakends", step 7, which derives it from §5.4's four sentences). `concordance` compares
  such a mate by its text as written, as truvari 5.5's `bnd_position` does, and no longer leaves it
  out as `contig_not_shared` when the two facets' collections differ; a lone one reads `unknown`,
  never `reference`. `breakend_parts` keeps the name verbatim, and `breakends` gains
  `is_assembly_contig` and `Breakend.mate_in_assembly`. `LIFT_VERSION` 12, so lifted facets get a
  new `facet_id`. **Values change**: such rows are lifted, and compared.

- `resolve_ref`, `normalize` and `liftover` work and spill a group of whole contigs at a time (F24),
  where each contig with rows cost a filtered scan, a pass and a parquet file. The groups are the ones
  `load`'s spill is written in, consecutive contigs in canonical order up to `SPILL_PART_ROWS` rows
  (`loading.canonical_batches`, split out of `canonical_parts`), so reading a step's output is one scan
  of a few parts. Rows on contigs the store cannot read, or the chain does not cover or covers at
  another size, or the collection does not hold, take their answer together in one call per group; a
  contig that is read, aligned or lifted is still worked on its own, and a lift places the group's
  breakend mates once per mate contig. Same rows, order, ties, dtypes, reasons, warnings and
  `contig_map`: every output of the two PGP-HMS files below hashes the same before and after. On
  hu416394's Manta file (942 contigs): `resolve_ref` 4.6–4.9 s → 0.3 s, `liftover` 17–22 s → 3.0–3.3 s,
  `normalize` 12–33 s → 0.4 s, 942 part files → 1 each. On its bcftools gVCF (9.65M calls on 2,057
  contigs): `resolve_ref` 110 s → 28 s, `liftover` 227 s → 66 s, `normalize` 206 s → 72 s, 2,057
  part files → 12, memory the old steps' within the noise (the run's peak 8.7 GB → 8.3 GB, the load's
  7.7 GB; measurements in docs/PREVIOUS_ISSUES.md, F24). A
  spill's manifest and generation key carry a new layout key per step, `RESOLVE_LAYOUT`,
  `NORMALIZE_LAYOUT` and `LIFT_LAYOUT` (1): a generation an older version wrote is never read, and the
  sweep retires its entry once unused past the grace period; an entry this version has written into
  since keeps the old generation beside the new one, costing disk only, until `clear_cache`.
  `RESOLVE_VERSION`, `NORMALIZE_VERSION`, `LIFT_VERSION` and the derived `facet_id`s do not change.
- `write_vcf(..., contig_names="source")` writes a breakend mate as the source spelled it (F30,
  amended; the lead's call). A mate on a contig the facet does not know (no row, no `##contig` line)
  was written under its canonical name: a chr-named VCF's `A[chr2:500[` came back `A[2:500[`, declared
  `##contig=<ID=2>`. It now comes back as the ALT wrote it, declared under that spelling. A contig the
  facet knows keeps the facet's spelling, so an ALT's `chr2` beside CHROM `2` still writes `2`. A
  contig only ALTs name, spelled two ways by them, is refused under `source`, as a contig CHROM spells
  two ways already was. `stored` and `chr` are unchanged. **Bytes change** under `source`. No version
  constant changes.

- `write_vcf` declares no `##contig` line for a breakend mate in angle brackets (F30, amended). VCF
  4.3 §5.4.2's large insertion, `]<ctg1>:7]T`, names a contig of the `##assembly` file, which is no
  reference contig; it was declared `##contig=<ID=<ctg1>>`, which htslib warns is an invalid contig
  name. The ALT is written as held under every style (`breakends.assembly_mate`). A row
  `resolved_only=True` leaves out no longer declares its mate either. **Bytes change** in such a
  header. No version constant changes.

- NCBI36's RefSeq accessions name contigs (RM4). A build-36 VCF whose chromosomes are named
  `NC_000001.9` … `NC_000024.8` reads them as `1`…`Y` in `calls.chrom` and `contig_map`, and its
  `##contig` lengths name `GRCh36`, as GRCh37's and GRCh38's accessions already did. The names come
  from NCBI's NCBI36 assembly report, already carried in `assets/`, through
  `scripts/contig_names.py` into `contig_names.tsv` (123 rows). That report is RefSeq only: every row
  has GenBank `na` and Relationship `<>`, so the script now carries a RefSeq accession where the row
  names no GenBank sequence for it to differ from, and still refuses one beside a GenBank accession
  it is not. `NamedSequence.genbank` can be None. A test checks that no assembled molecule's accession
  is in two builds' reports except the rCRS's, and that each chromosome's RefSeq version differs per
  build. **Values change** on files that already load with such names (they kept the accession and
  had no label). No version constant changes.

- An opt-in test of VRS ids on a real assembly (RM271): `tests/test_vrs.py` mints on the refget
  store `JUST_VCF_TEST_REFERENCE_DIR` names, GRCh37 and GRCh38, and compares every allele with
  vrs-python's id on the same store. Synthetic alleles of every kind placed on real chromosome 22 and
  MT (repeats found at test time, multi-allelic rows, the N boundary, MT under both names), the withheld
  cases with SCHEMA's reasons, a 23andMe-shaped export, and slices of the smallest PGP-HMS upload per
  build. Measured 2026-10-26: 2,776 synthetic and 12,113 PGP-HMS alleles, 0 mismatch. It skips without
  the variable, and the whole file skips without vrs-python. No library change.
- `load` streams a VCF's rows into its spill again, a batch at a time (F26). The canonical `chrom`
  (`schema.canonical_chrom_expr`) was polars' `replace` with the alias mapping, which polars 1.44's
  streaming engine runs as a columnar function it cannot split into batches, an in-memory fallback,
  and it held every other column of the plan beside it until that function had the whole column. It
  now maps each batch on its own (`map_batches`, elementwise), to the same values. The same plan shape
  held the key=value and Nirvana loaders' calls, and every other step that canonicalises `chrom` with
  it (coverage, concordance, consensus). The passes after the spill (`split_groups`, the callset
  spread, the variant-class counts) run in the streaming engine. Same rows, order, dtypes, facet and
  warnings (both frames hashed row by row, before and after), and the spill's staged bytes are the
  same, so no version constant changes for it: a generation written since the spill rekeying below
  (7e35a46, in this same Unreleased block) is found again, while one written before it is written
  once more, by that rekeying and not by this change. PGP-HMS
  hu416394's bcftools gVCF (9,651,143 calls, 9,473,303 blocks; 2026-10-26, a 62 GB machine shared
  with other sessions): peak 8.1 → 3.9 GB on a fresh cache (now the sort a part at a time,
  `canonical_parts`), 8.1 → 2.1 GB with its frames cached; the spill's sink alone 8.1 → 0.8 GB.
  hu80855C's Isaac gVCF (45,242,155 calls, 138,019,217 blocks): 46 to 54 GB → 9.4 GB fresh (1,035 s,
  measured before the passes after the spill streamed, which held that peak) and 6.8 GB cached (804 s,
  with them). Not changed: a load whose frames are
  cached still reads the VCF through polars-bio twice, once for the warning counts and once for the
  bytes its spill key is computed from (docs/PREVIOUS_ISSUES.md, F26).

- `write_vcf` names a breakend's mate inside ALT as it names CHROM, and declares it (F30). The mate's
  contig in each of the four bracket forms is read canonically and written through the same
  `contig_names` mapping as CHROM (`breakends.mate_renamed`), and every contig a written ALT names
  gets a `##contig` line, whether or not a row stands on it (VCF 4.3 §1.4.7). Before, `chr` wrote
  CHROM `chr1` beside a mate `2` that the header did not declare (all 1,228 of hu1C1368's Manta
  breakends, all 1,216 of its GRCh38 lift), and `stored` left a lifted mate's contig with no row
  undeclared (1 of 1,216); now every one is declared under each style. **Bytes change** for a facet
  with breakends: under `stored` a source's `chr2` inside ALT is written `2`, and the header can
  gain `##contig` lines. Two canonical names a style writes as one (a lifted scaffold under the
  chain's name and the FASTA's) share one `##contig` line, and `write_vcf_zarr` indexes `contig_id` by
  written name for the same reason. `write_vcf_zarr` itself still writes ALTs as held and declares
  no mate (left open; logged as F32 in docs/DOGFOODING.md). No version constant changes: the writer has none and its output is cached
  nowhere.
- A spill's generation key covers the step's versions and the set of file groups its generations
  hold (`cache.Spill.key`), besides the input it was computed from, and a generation found holding
  other groups than its step's is written again. `liftover` from 0d3599a on failed with
  `KeyError: 'mate_contigs'` on a generation 45126a2 had written at the same `LIFT_VERSION` 11, before
  the group existed. Every step's key changes with this, so each cached generation (load, rejoin,
  resolve, normalize, VRS, lift, alignment coverage) is written once more on its next run, the old one
  kept beside it until `clear_cache`, as after a polars upgrade. `load`'s and `rejoin_split`'s keys no
  longer name `FRAMES_LAYOUT` and `REJOIN_LAYOUT` by hand: they are in the versions.

- `concordance` pairs symbolic SV alleles by one range join per contig too (`intervals.contig_join`),
  where the contig equality beside the two `refdist` inequalities held every pair of SVs on a contig
  at once. Same candidate pairs, so the same rows, order and ties. 1,500 deletions on one contig
  compared with themselves: 2.6 GB → 120 MB above the start (2026-10-26; a test holds it under 1 GB).

- `concordance` pairs breakend records by one range join per contig (`intervals.contig_join`), where
  one `join_where` with the contig equality beside the two window inequalities made polars join on
  the contig and filter after, holding every pair of records on a contig at once. Same rows, order
  and ties (the join tested against the old one on seeded random frames). On the audit's probe of
  20,000 breakend records on 22 contigs compared with themselves: peak 26.2 GB → 0.6 GB, 6.0 s → 0.3 s
  (2026-10-26, auditor's measurement 25.7 GB). A test holds 1,500 records on one contig under 1 GB
  above the start; the old join took 3.2 GB there.

- `load` reads a Complete Genomics `var` or `masterVarBeta` one locus range at a time
  (`loaders.cgi.locus_ranges`, `range_frames`), so a whole file no longer holds every haplotype in
  memory. The payload is first written as a typed parquet copy of its rows; then each range of whole
  loci, about `cgi.CHUNK_ROWS` (2,000,000) rows, is read into memory once, its haplotypes made once,
  and its frames and warning counts all taken from them. Every step from a row to a frame row works
  within one locus, so the ranges give the same rows, order, dtypes, facet and warnings as the
  whole-file plan (tested against that plan, kept in the tests as the oracle). Before, the whole file
  ran as one lazy plan twice: once for the warning counts, seven plans side by side, and once for the
  spill. On PGP-HMS hu1B2689's `var` (GS000039664, 233 MB bz2, 18.9M rows; 2026-10-26, a shared machine
  with load average 10 to 38, so the times are rough): peak 17.3 GB → 3.3 GB, 493 s → 85 to 120 s; its
  `masterVarBeta`: 22.3 GB → 4.3 GB, 631 s → 147 s. The 8.9 GB noted before was one plan alone; the
  warning counts' plans beside it doubled it. A CGI file loaded by an earlier version writes its spill
  once more, since the rows come to it in another order and the generation is keyed by those bytes;
  the frames it gives are the same.

- `rejoin_split` writes its spill in canonical order once, as `load` does, so the rejoined `calls`
  are one scan of the spill's part files with no sort when they are read (F27). Before, every read
  ran one filtered scan and sort per contig of the parent's `contig_map`. Same rows, row order, ties
  and dtypes. On PGP-HMS hu416394's bcftools gVCF (2,179 contigs, 70,115 sites re-joined):
  `select(pl.len())` 17.2 s → under 0.01 s, the calls collected 80.9 s at 20.5 GB → 0.75 s;
  `rejoin_split` itself takes 10 s longer for its one sort pass (measurements under RM6). A rejoin
  spill's manifest and generation key carry a new `REJOIN_LAYOUT` (1): an older version's generation is
  never read. The stale-version sweep removes an older entry once it is unused past the grace period;
  an entry this version has rejoined into since keeps the old generation beside the new one, costing
  disk only, until `clear_cache` removes it.
  `REJOIN_VERSION` and the derived `facet_id` do not change. `loading._canonical_parts` is now
  `loading.canonical_parts`; `schema.canonical_order_per_contig`, with no caller left, is gone from
  the library (internal, never in `__all__`).
- `liftover` lifts breakends (RM6; docs/SCHEMA.md, "Lifting breakends"), which it left behind before.
  POS lifts as one base and must keep its REF (complemented on a minus-strand block); each ALT's mate
  lifts through the chain on whatever contig it names and is written back as the target collection
  names that contig; the bracket form turns per VCF 4.3 §5.4 with each end's strand (a strand table in
  SCHEMA), `t` reverse-complemented to the brackets' other side when POS lands on a minus block. A
  mate on the record's own contig must keep its target contig, its order (where the strands agree)
  and its distance within 5%, as liftoverSV checks. Single breakends lift by their one position;
  `cipos` mirrors with POS's strand and `ciend` with each mate's, never swapped. New reasons:
  `breakend_mate_not_lifted`, `breakend_ends_apart`, `breakend_ends_reversed`,
  `breakend_distance_changed`; **`breakend_not_lifted` now means only a breakend the lift cannot read**
  (none of the four forms, beside another allele kind, REF over one base): a pre-1.0 narrowing. A
  lifted facet's `contig_map` lists the contigs only a breakend ALT names. `LIFT_VERSION` 11, so lifted
  facets get new ids. The breakend ALT reading moved from `concordance` to `just_vcf.breakends`, shared
  by both; `concordance.BREAKEND_FORMS` moved with it. A lift reads each contig's chain axis once
  (cached on the `Chain`) wherever breakend mates point. Measured on the PGP-HMS Manta files: hu1C1368
  1,216 of 1,228 breakend records lift to GRCh38, hu416394 1,043 of 3,350 to GRCh37 (most of the rest
  on or pointing at decoys); a round trip through the inverse chain gives back all but 2 and 8, which
  pyliftover also sends elsewhere.

- `load` writes a facet's spill in canonical order once, so `calls` and `blocks` are one scan of the
  spill's part files with no sort when they are read (F27). Before, each frame was a union of one
  filtered scan and sort per contig with rows, re-run on every read: 2,179 of them on PGP-HMS
  hu416394's decoy-heavy bcftools gVCF. The rows are still sunk unsorted in one streaming pass, then
  sorted a part at a time: a part holds whole contigs, consecutive in canonical order, up to
  `SPILL_PART_ROWS` (1,000,000) rows unless one contig alone has more, so contigs with a few rows share
  a file (F24's first repair, for `load`'s spill only). The same frames come back, row for row and
  dtype for dtype; only the plan changes. On hu416394: `select(pl.len())` over both frames 15.7 s →
  0.3 s, `reference_support` at 1M sites 249 s → 4.0 s, `load` within the same 7.8 GB peak
  (measurements under RM3). Applies to every loader that spills: VCF, Nirvana JSON, PGP's key=value
  table and Complete Genomics. A load spill's manifest and generation key carry a new
  `FRAMES_LAYOUT` (1): a generation an older version wrote is never read. The stale-version sweep
  removes an older entry once it is unused past the grace period; an entry this version has loaded
  into since keeps the old generation beside the new one, costing disk only, until `clear_cache`
  removes it. `cache.SPILL_LAYOUT`, which the derived steps' spills carry too, did not change, so their
  spills stay valid.

- `reference_support` and `genotype_evidence_at` answer a whole-genome gVCF within a few GB. They
  matched the asked sites by joining the facet's lazy frames, which held every asked contig's rows at
  once: on PGP-HMS hu416394's bcftools gVCF (9.65M calls, 9.47M blocks) 1,000 random sites ran past
  30 GB before the block lookup changed and past 45 GB after it (one lazy range join per contig, each
  re-reading the blocks). Now each frame is read once, filtered to the asked contigs, holding only the
  calls that start at an asked position or span more than one base and the blocks that cover a site:
  1,000 sites take 107 s at a 5.3 GB peak (the load's own is 7.8 GB), 1M take 235 s at 5.6 GB, nearly all of
  it reading the frames (F27). Answers do not change. `intervals.covering` collects the as-of join and
  the overlapping blocks together, so the frame is sorted once, and returns a DataFrame; `concordance`
  and `consensus` read blocks through it too. `reference_support` now reads the covering records when
  called; grading and the answer stay lazy. Measurements in docs/ROADMAP.md (RM3).
- `concordance` compares breakends (RM282), as truvari 5.5's `bnd_match` does: one contig and
  positions less than `2 * bnddist` apart (plus each record's `|CIPOS[1]|`), the mates parsed from ALT
  on one contig and as near (`|CIEND[1]|`), and the same one of the four bracket forms. `SvMatching`
  gains `bnddist` (100), `key` gains `breakend`. The unit is the adjacency: mates written as two
  records are one row, found by the ends they state (MATEID is not carried), including Manta's mates
  that state their ends within each other's CIPOS. **Breaking (pre-1.0):** `excluded` no longer
  counts breakends as `breakend`; they are rows of `sites`, so `summary` and the atlas count them, and
  `EXCLUDED_REASONS` drops `breakend` and adds `single_breakend` and `breakend_unparsed`.
  docs/SCHEMA.md, "Breakends".

- `genotype_evidence_at` orders a site's records over one span by what they state (block kind, basis,
  confidence, alleles, genotype) after start, origin and end, so blocks two source regions sent to one
  identical target span come out in one order whatever the file's. Before, their order was the file's.

- docs/ROADMAP.md, RM6: a dated correction under the blocks-in-a-lift entry, whose "Not run on a real
  gVCF yet" the same day's dogfood on two PGP-HMS gVCFs had made untrue. No code changes.

- `liftover` keeps a precise end precise on the minus strand. There the new POS is the old END's image
  and the new END the old POS's, so CIPOS and CIEND swap and mirror; a source SV with CIEND and no
  CIPOS (a precise POS, an imprecise END) was lifted with `ciend` null, which VCF 4.5's fallback (a
  missing CIEND is CIPOS) reads as the imprecise interval. It gets `ciend = [0, 0]` per ALT now.
  `LIFT_VERSION` 10, so lifted facets get a new `facet_id` (docs/SCHEMA.md, "Lifting symbolic SVs").

- `absence_support` names a withheld absence meaning: a facet whose `callset_type` is known (`wgs`) but
  whose `absence_means` is `unknown`, as a lifted or consensus whole genome has, was given
  `callset_type_unknown`. It now gets `absence_not_carried` (new `AbsenceReason` member, so
  `REFERENCE_SUPPORT_REASON` gains it); the answer stays unknown. `callset_type` is also read as a
  `CallsetType` member, which matched no type and gave `callset_type_unknown` for an array or an exome.

- Overlapping blocks are read whole. `liftover` keeps the overlapping blocks two source regions sent
  to one place give (a lifted WGS gVCF carries hundreds of thousands), but `genotype_evidence_at`,
  `reference_support`, `concordance` and `consensus` took the block over a position to be the last one
  starting at or before it. Past an inner block's end the outer block was missed: `reference_support`
  answered `none`, `concordance` read the absence `unknown` and `consensus` counted the facet silent,
  and `records` undercounted inside both. Every covering block is found now (`intervals.covering`: an
  as-of join where blocks tile, a range join only for blocks that reach their successor), and where
  one block must answer it is the nearest-starting, then the shortest, then a `no_call` before a `ref`.
  **Values change** on facets with overlapping blocks; a tiled gVCF's answers do not.

- A consensus facet records its parents' REF states (`facets.resolve_inputs`, schema 0.0.21). Its
  `facet_id` digests its parents' ids, which `resolve_ref` keeps, and its `resolve_version` is null
  wherever the parents differ, so two builds over parents read by other `RESOLVE_VERSION`s had the same
  id and the same null, and `Store.add` reported the second `present` and kept the first's rows.
  `resolve_inputs` is now a digest of each parent's `facet_id`, `ref_seqcol_digest`, `resolve_version`
  and `resolve_inputs`, and the store refuses the other build with `StoreConflictError`. The id is
  unchanged. `migrate_store` names a 0.0.20 store's consensus facets as not recorded.

- A facet records the chip manifests that read its rows, and the store tells the states apart (schema
  0.0.21). `resolve_ref` reads an array's `I`/`D` codes, and a mixed strand's withheld rows, with the
  manifests `JUST_VCF_MANIFESTS_DIR` holds, which neither the `facet_id` nor `resolve_version` records:
  the same array resolved without manifests and then with them was reported `present`, and the store
  kept the unread rows. `facets.resolve_inputs` is new (a digest of the manifests that read rows, null
  where none did, inherited by derived facets), `store.REF_STATE` includes it, and such an add is now
  refused with `StoreConflictError`. `migrate_store` adds the column to a 0.0.20 store, null and named
  as not recorded on resolved array facets (docs/SCHEMA.md, "The durable store" and "Store migration").

- `reference_support(loaded, sites, variant_class=…)` materialises reference-supported positions
  (RM3): per asked position of a one-facet `loaded`, one row (`REFERENCE_SUPPORT`) saying what the
  facet states about the reference allele there and on what it rests: `support` `call` or `block`
  (graded as `genotype_evidence` grades the record, `block_grade` and `gq_on_reference` included),
  `absence` (a silence `absence_support` reads as reference: asserted, `genotype_index` 0, no number)
  or `none` (an array, an exome off target, a gVCF outside its blocks, a filtered genome without
  `force`, a class the facet never wrote, a callset of unknown type), with `records` and a `reason`
  (`RecordReason` or `AbsenceReason`). Where a call and a block both cover a position the call
  answers, and among calls one stating an ALT. Lazy, canonical order. New: `SupportKind`,
  `RecordReason`, `REFERENCE_SUPPORT`, `REFERENCE_SUPPORT_REASON`. `genotype_evidence_at` shares its
  record matching; its answers do not change (docs/SCHEMA.md, "Graded genotype evidence").

- `absence_support(facet, variant_class, force=False)` answers what `absence_is_reference` answers,
  with the gate that decided it (`AbsenceReason`): why a whole genome's silence reads as reference
  (`whole_genome_silence`, `omitted_called_reference`, `content_filter_forced`), or why an absence says
  nothing (`outside_blocks`, `array`, `targeted`, `imputed`, `callset_type_unknown`,
  `class_not_counted`, `class_not_called`, `content_filter_held`, `class_cut_by_filter`).
  `absence_is_reference` now returns its `reads_reference`; its answers do not change
  (docs/SCHEMA.md Decision 4).

- `concordance` compares structural-variant calls across two facets (RM282). A symbolic allele
  (`<DEL>`, `<DUP:TANDEM>`, `<INV>`, `<INS>`, `<CNV>`, `<CNn>`) pairs with at most one of the other
  facet's by type and extent, under truvari bench's matching and defaults (`SvMatching`: `refdist`
  500, `pctsize` 0.7, `pctovl` 0.0, `typeignore` off; truvari 5.5's `var_match` and `--pick single`).
  The type is the ALT's, not SVTYPE (DRAGEN writes `SVTYPE=CNV` on a `<DEL>`); CIPOS and CIEND widen
  the distance test, which truvari does only for breakends; an `<INS>` has no size in the frame, so
  its size test is withheld and counted, never passed. Pairs compare genotypes as sequence alleles do
  (`match`, `mismatch`, graded `p_same` from PL). A one-sided SV is `only_a`/`only_b` with `absence`
  `other_alleles` (an SV of the other facet within `refdist`), `reference` only where that facet is a
  whole-genome callset that called SVs and was not filtered, else `unknown`: an array, an exome or a
  small-variant callset never turns an SV into a disagreement. `sites` gains `sv_kind`, `b_alt`,
  `a_end_pos`, `b_end_pos`, `size_similarity`, `reciprocal_overlap`, `ci_needed`; `key` gains
  `extent`; `summary` groups by `sv_kind`. **Values change**: symbolic alleles were counted in
  `excluded` as `symbolic` and are now rows of `sites` (and of RM279's atlas, class `sv`); breakends
  are still left out, now as `breakend` (docs/SCHEMA.md, "Concordance between two facets").

- `resolve_ref`'s row sample for the build inference and the strand check (F9, F13;
  `assembly.sample_snv_rows`) keeps only rows over one base (`end_pos == pos`). It sampled a Genos
  insertion site, `G/G` inserted after a `G` at the anchor with `end_pos` null, as an SNV at the anchor
  base, and would have sampled a Genos or GET-Evidence row called over two bases whose alleles are
  single letters. Every other array format already wrote `end_pos = pos` exactly where the sample
  took a row, and CGI's and CASAVA's insertion points have a source REF, so only those two change.
  `RESOLVE_VERSION` 12: the strand is not in the spill key, so a cached result could hold rows a
  mixed strand withheld under the old sample. **Values change** where such rows tipped a facet's
  inferred `assembly_label` or `strand_check` (docs/SCHEMA.md, "Changes since sign-off").

- A VCF or a coverage facet whose header lengths are NCBI36's (hg18) gets `assembly_label = GRCh36`,
  basis `inferred` (RM4). `assembly.ASSEMBLY_LENGTHS` held GRCh37, GRCh38 and T2T-CHM13 only, so a
  build-36 header's lengths named no assembly and the label stayed null. The lengths come from NCBI's
  assembly report for GCF_000001405.12, MT from hg18's chrom.sizes (the report lists none), both
  carried in `assets/` (docs/PROVENANCE.md). No primary length is shared with another assembly, and
  the one shared mitochondrion length never supports a label, so a header with only chrM or two
  chromosomes stays unknown. **Values change**: null to `GRCh36` for those facets
  (docs/SCHEMA.md, "Changes since sign-off").

- `liftover` lifts symbolic SVs (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`, `<INS>`) and copy-number
  segments by both ends (RM6). POS and `end_pos` are lifted as two points; the row is kept where both
  land on one contig and strand, in order, with a length within 5% of the source's
  (`liftover.SV_LENGTH_TOLERANCE`, liftoverSV's rule), and otherwise left behind under the new reasons
  `sv_end_unlifted`, `sv_ends_apart`, `sv_ends_reversed` and `sv_length_changed`. REF is read from the
  target at the new POS; on a minus strand the SV is anchored on the target's base before the event's
  image and `cipos`/`ciend` swap and mirror. Breakends stay behind as `breakend_not_lifted`, where they
  were `allele_not_sequence`. **Fixed**: a copy-number segment (`ALT .` with END and CN) lifted with
  its `end_pos` cut to its one-base REF span. **Values change**: lifted facets get a new `facet_id`
  (`LIFT_VERSION` 9). Additive otherwise: minor (docs/SCHEMA.md, "Lifting symbolic SVs").

- `liftover` lifts the `blocks` frame (RM6). A gVCF reference or no-call block is cut wherever the
  chain's mapping changes: the pieces inside one chain block with one target lift, with `kind`, `gq`,
  `dp_min` and `gl` unchanged, and the rest stays behind, counted in bases per reason in the new
  `Lifted.block_reasons` and in the warnings. A block crossing a chain gap becomes several blocks,
  never one stretched over the gap; minus-strand and other-contig pieces lift as rows do. The frame
  keeps no block REF, so `write_vcf(..., blocks=True)` on the lifted facet reads it from the target.
  The lifted facet had an empty `blocks` frame; its `absence_means` stays `unknown`. **Values change**:
  lifted facets get a new `facet_id` (`LIFT_VERSION` 8). Additive otherwise: minor (docs/SCHEMA.md,
  "Lifting blocks").

- A facet records the rule that read its REF, and the store refuses a held facet given again in
  another REF state (schema 0.0.20). `resolve_ref` keeps a facet's `facet_id`, so `Store.add` of the
  facet resolved under a newer `RESOLVE_VERSION`, or of the loaded facet once its resolved twin was
  stored (or the reverse), reported it `present` and kept the held rows. `facets.resolve_version` is
  new (the `RESOLVE_VERSION`, null until REF is read, inherited by derived facets), and `Store.add`
  compares it and `ref_seqcol_digest` with the held facet's, raising `StoreConflictError` (new, a
  `StoreError`) before anything is written. A held facet is never rewritten: the other state goes into
  a new store. `migrate_store` adds the column to a 0.0.19 store, null and named as not recorded on
  facets whose REF was read (docs/SCHEMA.md, "The durable store" and "Store migration").

- `alignment_coverage` names a BAM or CRAM with no index beside it by the sha256 of its bytes, now in
  `CoverageFacet.source_sha256`, its `facet_id` and its spill key. Its header and byte size alone named
  it, so a file rewritten in place with the same header and size but other reads was served the old
  file's windows under the old `facet_id`. The cost is one more read of an unindexed file per call. An
  indexed file is named as before. **Values change** for an unindexed file: its `facet_id`, and
  `source_sha256` from null (docs/SCHEMA.md, "Coverage facets").

- `migrate_store` called after a migration that was cut off between committing the new manifest and
  removing the old version's files returns that migration, read from the manifest's `migrations`,
  and finishes the cleanup. It returned `from_version = to_version`, `migrated` null, which reads as
  nothing applied though the store had just been migrated (docs/SCHEMA.md, "Store migration").

- `check_pedigree` gives a pair whose kinship lies wholly in the first degree, but whose IBS0 count
  cannot tell parent from sibling where the pedigree expects one, the reason `kind_not_told`
  (`person.KIND_NOT_TOLD`). It read `between_bands`, which says the kinship's interval crosses a band
  boundary: kinship 0.25 ± 0.01 with no IBS0 over 300 sites against a parent link was reported as
  between bands. The reasons a check row may carry are now one vocabulary,
  `person.PEDIGREE_CHECK_REASONS`, checked where the row is built. **Values change** for a reader of
  `reason`: those rows read `kind_not_told`; `agreement` is unchanged (docs/SCHEMA.md, "Relatedness
  and pedigrees").

- `loaders.text.GT_INDEX_MAX` is an int (255), read from `gt`'s dtype. It was `pl.UInt8.max()`, an
  expression annotated `int`; the warning for an index `gt` cannot hold printed "(255)" only because
  polars renders that literal bare. No value changes.

- A store written under an older schema version can be migrated (RM276): `migrate_store(path)`
  rewrites it to this version by one step per schema bump since the store shipped under 0.0.14
  (`just_vcf.store_migration.MIGRATIONS`, five steps to 0.0.19), and returns a `StoreMigration`
  naming the steps, the facets, and every value it filled unknown (`FilledUnknown`, with the facet
  ids and the reason: a migrated VCF facet's `method_steps` and `gl_source` are null for not read,
  a CGI facet's `hq` and hapLink phase likewise; load the source again to read them). Each facet is
  written beside the old files and checked against them before a marked swap under the store's lock;
  a migration cut off before the mark leaves the store as it was, one cut off after finishes on the
  next call. The old version's files are removed once the new manifest is committed, or kept with
  `keep_previous=True`. Nothing migrates on read: `loaded()` and `add` on an older store are still
  refused, now naming `migrate_store`; a store from a later just-vcf is refused with "upgrade
  just-vcf". The manifest gains `migrations` (default empty, `store_layout` unchanged), and
  `loaded()` repeats each filled-unknown set as a warning (docs/SCHEMA.md, "Store migration").

- `resolve_ref` reads the anchor base of an insertion point and REF over a Genos row's span (RM3,
  `RESOLVE_VERSION` 10). An insertion point (CGI `var` and `masterVarBeta` loci of zero length, a
  CASAVA indel table's `-/T`, whose facet states no build and is still refused, a Genos
  `BEGIN == END` row) sits at the base before it; that base, read
  from the reference, is now `ref` and is written before every allele (`["", "GG"]` becomes
  `["G", "GGG"]`), `end_pos = pos`, `ref_check` null (the file wrote no REF base). Before a contig's
  first base, VCF's rule: the base after, appended, at POS 1. A point where nothing was called stays
  unread, counted, and so does one whose every called haplotype is the empty allele (CGI `""/""` and
  `""/?`, Genos `-/-`; `RESOLVE_VERSION` 11): it says no insertion is there, and anchoring it wrote
  `REF=X ALT=. 0/0`, a hom-ref call at the base before that the source never made, beside the
  source's own call there. It keeps its loaded `["", ""]`, counted under its own warning; Genos's is
  no longer counted among the array rows too. A Genos row gets REF over its stated span whatever its length, and its alleles
  derived against it as an array row's (`AT/GC`, `T/-`); before, only its single-base rows were read,
  and a one-base insertion site was read as a call at the anchor base: `G/G` inserted after a `G`
  read hom-ref there (checked on the old code), another base an SNV. `normalize` aligns the anchored
  rows (`NORMALIZE_VERSION` 9), and anchors a deletion at a contig's first base on the base after
  its span, where it left it unanchored. `genotype_evidence` names an anchored point's alleles with
  `ref`. **Breaking for a reader of a resolved CGI or CASAVA facet**: an insertion point's `alts`,
  `gt_alleles` and `source_alleles` change spelling, and `ref_check` goes from `not_run` to null
  (docs/SCHEMA.md, "How RM3 fills these slots" and "Changes since sign-off"). On PGP-HMS hu1B2689's
  `var`, 263,689 of 263,690 anchored insertions with an ALT equal CGI's own vcfBeta record at the same
  POS, REF and ALT set alike (RM3 in docs/ROADMAP.md).

- `write_vcf_zarr` writes `cipos`, `ciend` and `alt_copy_numbers` (RM276), which it counted as not
  written: `variant_CIPOS` and `variant_CIEND` (`<i4`, two offsets per ALT, on `CIPOS_dim` and
  `CIEND_dim`) and `variant_CN` (`<f4` on `alt_alleles`), each where any row has one, read back by
  polars-bio's `scan_vcf_zarr`. The warning "fields VCF Zarr export does not write" is gone. An
  interval holding an offset of -1 or -2, VCF Zarr's integer missing and fill values, is written
  missing on that row with a warning, since a reader would take the value for no value
  (docs/SCHEMA.md, "VCF Zarr export").

- `write_vcf` writes INFO `SVLEN` beside END on a length-type SV allele (`<DEL>`, `<DUP>`, `<INV>`,
  `<CNV>`, `<CNn>`; RM6), which VCF 4.5 requires and tools that read SVLEN rather than END need. The
  frame keeps no SVLEN, so the value is `end_pos - pos`, END restated: `.` on an `<INS>`, a breakend or
  a sequence ALT; VCF 4.3's `Number=.`, negative for a deletion; 4.5's `Number=A`, unsigned (a facet
  with a PSL set). A record with several length-type ALTs gets it only where VCF 4.5 says they share
  one length (copy-number alleles, or `<DEL>`/`<DUP>`/`<CNV>` beside FORMAT CN); elsewhere it is left
  out with a warning. A written file's reload reads the same `end_pos` (docs/SCHEMA.md, "Structural
  variants").

- A `Person` carries its coverage facets (RM278): `read_coverage` and `alignment_coverage` take
  `subject=`, written on the new `CoverageFacet.subject` (not in `facet_id`), and `Person.of` and
  `people` take `coverage=[...]`, grouped by that label and refused (`SubjectError`) without one or
  under another subject. `person_sex_chromosome_evidence(person, pairs=None)` is new: each facet's
  estimate with the person's coverage facet on its build, and a new `coverage_pairing` field saying
  which was used and why (`only_one_on_build`, `only_usable_on_build`, `stated`, …). Of two usable
  coverage facets on one build none is used and both are named, since nothing records which
  alignment a callset came from; `pairs` states one. `sex_chromosome_evidence` is unchanged and
  leaves `coverage_pairing` null. Additive.

- `alignment_coverage` reads a BAM or CRAM once (RM278): its windows are spilled to the cache under
  `coverage/` (a new entry kind, `coverage_spill`, with a manifest, the stale-version sweep and
  `clear_cache`, as RM268's), and a second call with the same file, window and read filters reads the
  spill instead of running polars-bio's `depth()` again. The key is the file's identity as `facet_id`
  takes it (header, index, size) with the parameters, `COVERAGE_VERSION` and the polars-bio version, so
  no spill made with other parameters or by another version is served; a stated `assembly_label` reuses
  the spill. The returned facet is the same, its Int16 warning included; `intervals` is now a scan of
  the spill's parquet. `just_vcf.coverage.POLARS_BIO_VERSION` is new.

- **Breaking, pre-1.0:** relatedness splits the first degree into `parent_child` and `full_siblings`
  by IBS0 (RM274), two new `RelationBand` members. A parent and child are never homozygous for
  opposite alleles absent genotyping error; full siblings can be, over the quarter of the genome they
  share nothing of by descent. The
  rule is KING's (Manichaikul et al. 2010, section 2.3) and the cutoffs KING 2.3.2's fixed defaults
  (IBS0 at most 0.005 parent and offspring, above 0.008 full siblings); a band is named only when the
  IBS0 share's Wilson interval (two SEs) lies wholly on one side, so KING's grey zone and too few
  sites stay `first_degree`, which now means the kind is not told. A consumer selecting
  `band == "first_degree"` gets fewer rows: the value narrowed, it was not added beside (docs/SCHEMA.md,
  "Changes since sign-off"). somalier's pairs are split the same way. `expected_kinship` expects
  `parent_child` for a listed parent link and `full_siblings` for two shared listed parents or a stated
  sibling term, and `check_pedigree` reads a parent link measured as siblings (or the reverse) as
  `disagrees`, where it read `agrees`. `same_person` is unchanged. KING's cutoffs assume array-grade
  genotypes: a parent and child read from facets as noisy as PGP's merges can read `full_siblings`
  (docs/RELATEDNESS.md, Limits).

- `normalize` no longer fails on a contig whose one multi-allelic site to split is an ALT beside `<*>`
  (`2 60 . A C,<*> 0/1`), which DeepVariant writes on every variant record, so a contig with one variant
  met it: the split's pieces were a frame of one row, where polars 1.44's `list.slice` at a column
  offset inside `when/then` raised `ComputeError` ("could not extract number from any-value of dtype:
  'Null'") on the `cipos`/`ciend` slice. Those two values are read with `list.get` now. The output of
  every input that normalized before is unchanged (`NORMALIZE_VERSION` stays 8).

- The VCF, key=value and Nirvana loaders count a genotype whose allele index the row has but `gt`
  cannot hold (`0/300` over 300 ALTs: `gt` is a `u8` list), with its own warning (`… genotype(s) hold
  an allele index past what gt can hold (255), though the row has that allele; gt and gt_alleles have
  a null there, as an uncalled slot does`). It read `gt [0, null]`, the frame of the half-call `0/.`,
  counted nowhere, since it is not past the ALTs. A genotype past the ALTs is counted as that alone.
  The frame does not change; widening `gt` to `u16`, a retype, is left to the person.

- A VCF 4.3+ refused because a key the version reserves as a Flag (INFO DB, SOMATIC) is written with a
  value (`DB=1`) now names the key: `HeaderRefused` says `INFO/DB written with a value: VCF 4.3 reserves
  DB as a Flag…`, with `key` set, where polars-bio's error ("invalid flag") named none. Where no record
  read ahead writes one, it says so and lists the version's Flags. The file is still refused, also when
  its own line declares the key otherwise (`Number=1,Type=Integer`), which the docs had said it was not:
  the reader refuses that line and the copy leaves it out, so the key is read as its Flag.

- A VCF 4.3+ key its version reserves and the loader never carries (FORMAT MQ, NQ, INFO DP, AN, and
  the rest of the reader's table) is skipped unread in the retry whatever its values, declared in the
  file or not: the structural copy left its line out, polars-bio's reader parsed it under the
  version's own definition, and FORMAT MQ `60.5` or INFO DP `30.5` under 4.3 failed the load with
  `HeaderRefused`, naming no key. The copy now declares every reserved key it does not declare
  otherwise `Number=.` with the reserved Type, GT and Flags excepted (`REWRITE_VERSION` 17). A Flag
  written with a value (`DB=1`) still fails the read.

- A VCF whose INFO holds a value polars-bio cannot parse reaches the loader's retry, as a FORMAT one
  does, in every version: INFO DP `Type=Integer` holding `30.5` beside a carried SVTYPE or a split
  marker failed the load with polars' raw `ComputeError` from the spill, since the pass the retry wraps
  read no INFO column. It now reads every INFO column the spill reads, and the file loads with DP not
  carried, under VCF 4.2 as under 4.3+ (the entry above).

- The VCF loader counts a genotype indexing past the row's ALT list, with the warning the key=value
  table and Nirvana JSON give (`… genotype(s) index an allele past the row's ALT list; gt_alleles has a
  null there`), counted from the GT text's digits: `0/300` loaded as `gt [0, null]` and `0/2` over one
  ALT as `gt [0, 2]`, both unwarned. The frame does not change.

- The key=value table and Nirvana JSON withhold a genotype that is not allele indices whole: `gt`,
  `gt_alleles` and `phased` are null and `source_gt` keeps the text, where the readable slots were read
  (`0/x` was `gt [0, null]`, the frame of the half-call `0/.`, and `N/A` was `[null, null]`, the frame
  of a written no-call). The warning says so (`… kept with gt, gt_alleles and phased null, and the
  text in source_gt`). A consumer reading these facets sees `gt` null on such rows; no column changes.

- A VCF 4.3+ key its version refuses under the declared Type (DP, GQ or PS `Type=Float`, CN `Float`
  under 4.3, INFO END `Float`) is skipped unread whatever its values, as Decision 9 says: `30` loaded
  with the key not carried, but `30.5` failed the whole load with `HeaderRefused` ("invalid digit found
  in string"), because polars-bio's reader parsed the key, left undeclared in the copy, under the
  version's own definition. The structural copy now declares such a key `Number=.` with the reserved
  Type, which the reader never parses for a key not requested (`REWRITE_VERSION` 16).

- Nirvana JSON counts a genotype indexing past the row's ALT list from the genotype text, as the
  key=value table does: `1/300` reads `gt [1, null]` (a `u8` list) and was counted from `gt`, so it
  went unwarned. Each genotype is counted under one reason there too (`1:2` is unreadable only).

- The key=value table counts each genotype under one warning reason: one not readable as allele
  indices (`1:2`) was counted there and again as indexing past the row's ALT list, from its digits; a
  readable genotype alone is checked against the ALTs now. A genotype with an index too long for 64
  bits (`0/99999999999999999999`) is counted as past the ALTs, where it failed the load with polars'
  `InvalidOperationError`.

- A BCF whose header declares GT with a Type other than String is refused with `HeaderRefused` naming
  GT and its Type, where polars-bio's own refusal named nothing under 4.3 ("invalid record"). The text
  VCF's warning that such a GT is read through a copy declaring it String no longer applies to a BCF,
  which has no copy.

- The tooling seat signs what it posts on this repository's issues with `Seat: just-vcf/tooling`, so its
  issues watcher no longer wakes it for its own comments and closes (kit v0.1.94, #165). The pin is at
  v0.1.94.

- The key=value table's and Nirvana JSON's warning for a genotype that is not allele indices says what
  the row holds: a null in `gt` and `gt_alleles` for each slot that is not an index, and the text in
  `source_gt`. It said "gt and gt_alleles null", but `gt` is a list of one slot per haplotype the text
  separates (`N/A` reads `[null, null]`), and a slot that is an index is read (`0/x` reads `[0, null]`).
  Wording only. **Superseded within this release** by the entry above that withholds such a genotype
  whole: `N/A` and `0/x` both read `gt` null now, with the text in `source_gt`, and the warning says so.
  This entry records the wording in between; neither frame it describes ships.

- A VCF read through a copy that declares its `Float` integer keys `Type=String` (`retyped_whole`)
  says so: one load warning names each key so read and its declared Type (`FORMAT/DP (Type=Float)`),
  as the GT retype's warning does. A key not carried is named by its own warning instead, and a BCF,
  read as stored, gets none. Additive.

- An array facet on GRCh36 is estimated (RM269), where it answered `uncalibrated_build` (and before
  GRCh36 had a region set, `unsupported_build`): `karyotype.ARRAY_ESTIMATE_BUILDS` adds GRCh36 to the
  builds the array rule reads, since its bands are not measured thresholds and the build only places
  the regions. A whole genome on GRCh36 still answers `uncalibrated_build`. Checked on PGP-HMS: the
  250 GRCh36 23andMe exports read as the GRCh37 ones do (73 two-letter X, all self-reported women,
  `XX` with `array_y`; 173 one-letter X, the vendor's call), and of the 69 tables `resolve_ref` places
  on GRCh36, 3 give one X and none reads against its label. A value change; no column changes.

- `sex_chromosome_evidence` places the sex chromosomes on GRCh36 (NCBI36, hg18), where it answered
  `unsupported_build` (RM269): `PAR_BOUNDS["GRCh36"]` are NCBI36's PARs as Ensembl 54 records them
  (checked on hg18's own sequence, X and Y identical inside each PAR), and `X_DEGENERATE_Y["GRCh36"]`
  is the GRCh37 set lifted through UCSC's hg19ToHg18 chain, kept between those PARs (docs/PROVENANCE.md;
  the sources are carried in `assets/` and the test re-derives both). A GRCh36 facet is grouped and
  measured, and answers `uncalibrated_build`, as T2T-CHM13 does: no NCBI36 genome was among the
  calibration files. `unsupported_build` is left for labels with no region set (NCBI35, a label a
  caller wrote). A coverage facet on GRCh36 or T2T-CHM13 is now set aside as `uncalibrated_build`,
  where it said `unsupported_build` although both have region sets. A value change; no column changes.

- `sex_chromosome_evidence` on an array facet tells a written no-call from an unreadable row (RM269):
  the check that the export writes its no-calls counted every autosomal row not called, so one row
  whose genotype no loader could read (`gt_alleles` null) let an export that drops its no-calls read
  its Y line with `array_y=True` (700 called Y rows of 700 read as a Y). It now counts the rows written
  as no-calls (`--`, a letter null), on `ArrayLines`' new `autosome_no_calls`, and both the Y ratio
  and `no_calls_not_written` read that count. Additive field.

- An integer key declared `Float` (GQ, DP, MIN_DP, LEN, PS, AD, PSO, PSQ, HQ, INFO END, SVLEN, CIPOS,
  CIEND) is read from its text, where polars-bio's 32-bit float rounded the fraction away and the value
  read as whole: DP `30.0000001` read 30, END `5000000.1` read 5000000, PS `10000000.5` read set
  `10000000`. The copy polars-bio reads declares such a key `Type=String` (`REWRITE_VERSION` 15), and
  whether a value is whole is decided by its digits, never by a float, for `String` keys too
  (`30.00000000000000001` was 30 there): a fraction is left out and counted. No magnitude threshold
  could do it, since `30.0000001` rounds well below 2^22 (docs/SCHEMA.md, Decision 9). A whole number
  past 2^24 now reads exactly (PS or END 123456789, which was left out as inexact). Exponent forms
  read by their digits as before (`1e2` is 100, `1.25e1` is left out). A BCF's Float is its stored
  32-bit value and reads as before.

- A VCF that declares PS but whose PS the loader does not carry (a Type its version refuses, such as
  `PS Type=String` under 4.3; a PS the retry left out) withholds the phase of every phased record,
  with one warning counting them, where `0|1:100` and `1|0:200` read as phased in one set across the
  chromosome, the implicit set of records that wrote no PS: the values are skipped unread, so which
  records wrote one is unknown. A record whose PSL names a set keeps it, here and where a PS value is
  left out, since PS is ignored there (it was withheld). A file that declares no PS is unchanged.

- A negative PS (`0|1:-5`, `0|1:-1`) withholds the record's phase (`phased` null where it was true),
  with a warning counting the values (`… PS value(s) negative …`), where the record landed in its
  chromosome's implicit phase set: VCF's PS is a non-negative integer, so the value names no set.
  PS `0` reads as before.

- A Nirvana JSON file whose sample entries carry no genotype loads with `gt` and `gt_alleles` null,
  where it failed the spill with polars' `InvalidOperationError`, the VCF loader's failure below; and
  `normalize` splits a contig whose every record has no GT, where its `<*>` check raised
  `InvalidOperationError` on the same Null-typed gather. Every `list.gather` indexed by a column that
  can be null is now guarded on that column, also in the CASAVA SNP (`ad`) and Color (`gt_alleles`)
  readers. Those two build eager frames, which carry the Null type in their own schema, and the
  frame's cast to the calls schema absorbed it: no input fails through `load` without their guard,
  and their sink tests, which pass on the unguarded readers too, are regression shape tests only. What
  the guard changes there is the reader's own frame, typed instead of `List(Null)`, which two tests
  check on `read_site_table`. The key=value table and CASAVA indels never reach one: a row without a
  genotype is dropped before `gt` is read.

- The forge gate keeps checking every session's GitHub writes (issues, comments, pull request bodies)
  against `.leak_words`, not only a seated session's: `[repo] forge_gate_unseated = true` in
  `.blueprints.toml`, since kit v0.1.93 (#162) gates unseated sessions only when asked. The pin is at
  v0.1.93.

- A VCF 4.3, 4.4 or 4.5 file declaring GT `Type=Integer`, `Float` or `Character` loads with its
  genotypes, where the retry after polars-bio's refusal left GT out and the load failed with
  `InvalidOperationError` (or, past the fix below, would have had no genotype on any row). GT is never
  left out: the copy polars-bio reads declares it `Type=String` and the rows are read as written, in
  every version, with a warning naming the declared Type. A 4.2 file, which loaded already, now gets
  that warning too. `REWRITE_VERSION` 14.

- A VCF whose records carry no GT (a FORMAT of `DP` alone, whether GT is declared or not) loads with
  `gt` and `gt_alleles` null, the genotype unknown, where a run of such records failed the spill with
  polars' `InvalidOperationError` (`list.gather` over a batch of all-null indices makes a list of a
  Null inner type, which the parquet sink cannot write). A file that declares no GT and whose records
  read ahead use none says so in a warning (`no GT: …`).

- `SexChromosomeEvidence` says where its build came from (RM269): `assembly_label_basis` (the
  facet's column), `assembly_label_source` (`stated`, `contig_lengths`, `rows` for a build
  `resolve_ref` inferred from an array's rows, `liftover`; null for a label no rule accounts for) and
  `ref_seqcol_digest`. All three are new nullable fields, carried and deciding nothing. The estimate
  already read a build `resolve_ref` inferred: an array table that states no build (FTDNA, an rsid
  table, a Final Report) answers `no_build` as loaded and is estimated on `resolve_ref`'s output, and
  `no_build`'s detail now says so. Nothing infers or defaults a build in the estimate.

- A VCF 4.2 file declaring FT, PSL or INFO SVTYPE with a Type other than String (`Integer`, `Float`,
  `Character`) loads, where the first value (`PASS`, `DEL`) failed the whole read: the key is not
  carried, with a warning that names it and its Type, and it is in `dropped_fields`, as a 4.3+ header
  declaring them so already was. `REWRITE_VERSION` 13.

- A PSO or PSQ declared `Number=1` loads, where a diploid row's two values failed the load with
  `HeaderRefused`: VCF defines PSL, PSO and PSQ as one value per GT allele, and the copy polars-bio
  reads now declares a `Number=1` one `Number=.`, as it does `Number=P`, with each row's count
  checked against GT and PSL. A PSL declared `Number=1` reads its values too, where its records' phase
  was withheld. `Number=2` reads as before. `REWRITE_VERSION` 12.

- A carried integer key declared `Float` or `String` (a VCF 4.2 header, or MIN_DP, LEN, PSO or PSQ in
  a version that holds no definition of them) keeps only whole numbers, where it was truncated or
  lost without a word: GQ `30.7` read as 30, AD `3.5,4` as `[3, 4]`, END `200.5` as 200, and GQ `x`
  as null. A whole number reads as it is (`30.0` is 30); a fraction, text that is no number, and a
  whole number a 32-bit float cannot hold exactly are left out, one warning per key and reason with
  its count. The last mattered: polars-bio reads a Float as a 32-bit float, so a PS or END of
  123456789 came back 123456792. A PS left out withholds a phased record's phase rather than putting
  it in the chromosome's implicit set. A PS, LEN or INFO END declared `String` with text that is no
  integer no longer fails the load with `InvalidOperationError`. Covers GQ, DP, MIN_DP, LEN, PS, AD,
  PSO, PSQ and INFO END, SVLEN, CIPOS, CIEND.

- A VCF with a carried key declared as VCF reserves it but holding a value polars-bio cannot parse
  under that declaration (HQ `Integer` with `30.5,40` or `x,40`, AD with `x,4`, INFO SVLEN with `x`)
  loads without that key, where it failed with `HeaderRefused`: when the structural retry is refused
  too and polars-bio's error names the key, the loader reads again with it left out, warns once
  naming it and polars-bio's reason, and lists it in `dropped_fields`. Each key is left out once at
  most. A single-value key (GQ `30.5` under `Integer`) still fails the load: polars-bio's error names
  no key there, and the loader does not guess.

- `sex_chromosome_evidence` reads array facets (RM269), which answered `not_wgs` before. From the
  letters as written (no REF needed): X copies from the het share of two-letter base calls on non-PAR
  X over the autosomes' (one X at most 0.1875, two or more from 0.5625, the central half of the gap
  between 0 and the 3/4 that two X carry under the neutral expectation), and a Y line from the
  X-degenerate Y probes' called share over the autosomes' (absent at most 0.25, present from 0.75).
  An X written with one letter is the vendor's call and answers `caller_asserted_only`. The Y line is
  read only with the new `array_y=True`, since a vendor may no-call Y for every sample it calls female;
  without it `y_reason` is the new `vendor_asserted` and the karyotype unknown. An export that writes
  no no-call on the autosomes has no Y line (`no_calls_not_written`): its rows are not its probes.
  The counts are on the result's new nullable `array` field (`just_vcf.karyotype.ArrayLines`).
  PGP-HMS check in docs/ROADMAP.md RM269. Minor.

- `sex_chromosome_evidence(loaded, coverage=…)` counts copies past two from the coverage facet
  (RM269): each copy reads half chr20's depth, so X reads one to three copies and Y none to two, each
  0.125 either side of its value, and names `XXX`, `XYY`, `XXYY`, `XXXY`, and `OTHER_KARYOTYPE` for
  three X with two Y. New nullable result fields `x_copy_count` and `y_copy_count`, and a reason
  `copies_uncounted`. Values that change: a coverage X ratio of 1.125–1.25 (was two X), one under
  0.375 (was one X) and a coverage Y ratio of 0.625–0.875 or over 1.125 (was a Y present) now answer
  unknown, `intermediate`; the calls' X depth above 1.25 allows three or more X where it read unknown,
  so `x_copies` is `two_or_more` there and the karyotype `copies_uncounted` unless coverage counts it.
  No XXX or XYY genome was measured: the bands are copy number alone. From calls alone `XY` and `XXY`
  are still named, though they cannot tell XY from XYY. Minor.

- docs/CONSENSUS.md measures why CGI's 10–20 phred band disagrees with freeBayes's capped top band on
  13% (hu1B2689) and 52% (huAF3C63) and with its 30–60 rows on about 1%: each side's band says which
  genotype it called (CGI's 10–20 SNVs are all VQLOW hom-ALT calls, freeBayes's 60–100 rows mostly
  hets), so the cell is mostly a genotype disagreement, and the fitted band rate is still the band's
  average error. No rule or default changed. `scripts/band_cells.py` counts the cells by genotype,
  VQLOW, region, depth and an optional third facet, aggregates only.

- A CGI `var` or masterVarBeta score that is not a whole number is left out of `calls.hq` and
  counted, where it was lost without a word: the score was cast to an integer leniently, so `30.0`
  and `30.5` alike became no score, silently. Now a whole number written as a float reads as it is
  (`30.0` is 30), a number with a fraction is left out (never truncated), text that is no number is
  left out, each reason with its own warning and count: the rule a VCF's HQ follows (below). A `?`
  slot's score is still not read, so not counted.

- The CGI `var` and masterVarBeta warning that counts haplotypes whose varScoreVAF differs from the
  varScoreEAF read into `hq` counts only haplotypes whose EAF is read. It counted a half-call's `?`
  slot, a partly called haplotype and a score past u16 too, whose EAF never reaches `hq`.

- An HQ value that is not a whole number is left out of `calls.hq` and counted, where it was
  truncated or lost without a word: a VCF 4.2 header declaring HQ `Type=Float` read `30.5,40.5` as
  `[30, 40]`, and one declaring it `String` read `30,x` as `[30, null]` silently. Now a number with
  a fraction is left out (never truncated or rounded), text that is no number is left out, and each
  reason has its own warning with its count. A whole number written as a float (`30.0`) reads as 30.

- A VCF whose HQ the loader does not carry loads again: HQ declared with another Number and a row
  writing more values than it allows (`Number=1` with `30,40`), or declared `Type=Float` under VCF
  4.3+, failed with `HeaderRefused` since HQ became carried, where it loaded before. The structural
  copy the loader retries on now leaves out every carried key declared with a Number it is not read
  under, which covers AD, PL, GL, GP and PP declared `Number=1` too. And a carried FORMAT or INFO key
  declared with a Type its VCF 4.3, 4.4 or 4.5 version reserves otherwise (GQ, DP, PS, END, SVLEN
  and the rest) is not carried, with a warning and the key in `dropped_fields`, as 4.3's CN already
  was; those files failed to load before. `REWRITE_VERSION` 11.

- `write_vcf_zarr` writes `hq` as `call_HQ`, shaped (variants, samples, ploidy) like `call_genotype`:
  `-1` on a slot with no score, `-2` past a row's ploidy (a haploid `[51]` is stored `51, -2`), and a
  row of three or more alleles is written whole, which `write_vcf`'s `Number=2` HQ cannot hold.
  polars-bio's `scan_vcf_zarr` reads it back as the `HQ` genotype field. An `hq` that is not one value
  per GT slot is left out, counted in the warning `write_vcf` gives. Before, the export dropped `hq`.

- `normalize` no longer leaves a split row's `hq` whole: a GT slot it writes `.` (the slot held
  another ALT) loses its haplotype quality too, and a row left with no score has `hq` null, so `1/2`
  with HQ `51,40` splits into `[51, null]` and `[null, 40]`. Before, both rows kept `[51, 40]`, and
  `write_vcf` wrote a score the loader then refused on the uncalled allele. `rejoin_split` now joins
  `hq` per GT slot, as it joins GT (one score per slot from the rows, null where they give two or
  none, or where the slot is uncalled), so a normalized site re-joins with its parent's scores, and a
  vt-split file's HQ joins where it was dropped. Grades are unchanged (a split row with a `.` slot is
  not graded by `hq`). `NORMALIZE_VERSION` 8, `REJOIN_VERSION` 5: derived `facet_id`s change.

- `write_vcf` writes `hq` as FORMAT `HQ` (`Number=2`, as VCF reserves it), so a CGI `var` or
  masterVarBeta facet keeps its allele scores in its VCF export, graded alike on both sides, and a
  VCF with HQ round-trips. A haploid row is written `51,.`, which `load` reads back as `[51]`; a row
  with more than two GT alleles cannot be written under `Number=2` and has its `hq` left out, counted
  in a warning.

- The VCF loaders read FORMAT `HQ` (haplotype qualities) into `calls.hq`, one value per GT allele, so
  a VCF row with HQ and no GP, GL or GQ that grades it is graded by its lowest HQ (basis `hq`), a
  reference genotype included. A haploid row's `Number=2` pair with its second value missing (`51,.`,
  as CGI's vcfBeta writes every haploid row) reads `[51]`; any other count withholds the row's `hq`,
  and a value on an uncalled allele or outside 0..65535 is left out, each counted in one warning. HQ
  declared with a Number other than `2`, `P` or `.` is not carried and stays in `dropped_fields`.
  CGI's vcfBeta EHQ is not read (equal to HQ on all 4.21M rows of one PGP-HMS genome). No schema
  version change; `CONSENSUS_VERSION` 4, `REWRITE_VERSION` 10.

- Each of the four seats now hears the desk's answers to its own questions as a watcher line
  (`[seat.<seat>.watch.desk]`, the kit's `classes/desk/watch-answers.py`, kit v0.1.88, D133), so an
  answer no longer waits on a secretary's relay. The pin is at v0.1.88.

- docs/METHOD_ATLAS.md and docs/CONSENSUS.md: the two public CGI `var` pairs rebuilt, now banded
  (hu1B2689, CGA 2.5.0.44; huAF3C63, CGA 2.5.0.33). A `var` facet's bands match its vcfBeta's (one
  confidence scale), and on the odd/even check a banded `var` facet calibrates as the vcfBeta does
  (from 0.37 to 0.85 of predicted disagreements seen, 10 phred and up). huAF3C63's freeBayes 0.9.15
  bands run twice hu1B2689's, and its pair's even split leaves CGA 2.5.0.33's 40–100 phred bands on the
  floor. The 10–30 phred underconfidence is measured: the region rule, the highest rate among nested
  GIAB classes, over-predicts in `difficult` regions; with GIAB's `easy`/`difficult` partition alone
  `easy` is calibrated in every bin and, with the `var` facet, every bin from 10 phred up is within a
  tenth of 1 (1.01 overall). Which regions to pass is the person's call (four options there); the
  library rule is unchanged. `scripts/consensus_check.py` gains `--no-regions`, `--classes` and a
  `region` column in its calibration detail.

- `build_prive_reference` writes the reference's rows in the frequency file's order. The join chose an
  order of its own, which moved from one build to the next; the bootstrap's blocks are runs of rows, so
  `prive_proportions`' `proportion_errors` moved with it (an EUR person's error for the group it holds none
  of took values such as 0.0015 and 0.0027 from build to build, close to the test's `0 < e`: the likely cause of the flaky
  `test_prive_proportions_of_each_group[EUR]`, whose failure message was not kept). Proportions were not
  affected. A reference built before this keeps its old order; rebuilding it gives stable errors.

- Schema 0.0.19: `calls.hq`, each haplotype's phred-scaled score parallel to `gt`, filled from
  Complete Genomics `var` and masterVarBeta files (`varScoreEAF`, the lowest of a `var` haplotype's
  sub-rows; none on a `?` or partly called slot). `genotype_evidence` grades a fully called genotype
  whose every slot is scored by the lowest score, basis `hq` (`GradeBasis.HQ`), reference genotypes
  included and no vector. CGI `var` rows were `gt_only` (band `none`) and can now be banded in the
  method-error atlas; CGI's own VCF writes GQ as exactly that lowest score (42,894 of 42,895 loci on
  one chromosome of hu1B2689). A load warns where a file's VAF and EAF scores differ, and counts a
  score past u16. `varScoreEAF` leaves CGI's `dropped_fields`. `consensus` weighs such rows by their
  band's rate (`CONSENSUS_VERSION` 3); `liftover` carries `hq` (`LIFT_VERSION` 7) and `rejoin_split`
  keeps it where split rows agree (`REJOIN_VERSION` 4).

- `consensus(prior=)` takes an `AlleleFrequencyPrior`, a caller-supplied allele-frequency table keyed
  as consensus rows are (`chrom`, `pos`, `ref`, `alt`, `alt_frequency`; `ALLELE_FREQUENCIES`). An
  allele the table holds gets Hardy-Weinberg genotype priors over its row's ploidy; every other allele
  keeps the flat prior. `Consensus.support` gains `prior`, naming `flat` or the table on each row. The
  table is validated (frequency in [0, 1], no allele twice, no nulls, its assembly the facets'), and
  its name and digest enter the consensus `facet_id` and `derivation_inputs`. Which catalogue, if any,
  is the person's call (desk #96); nothing is downloaded or packaged, and the default stays flat, with
  default outputs and `facet_id`s unchanged.

- `genotype_evidence`, `genotype_evidence_at` and `consensus` take `block_grade=` (`BlockGrade`), the
  rule a gVCF `ref` block is graded by: `likelihoods` (the default, unchanged), `gq`, or
  `lower_of_gq_and_likelihoods`, which takes whichever of GQ and the likelihoods' confidence in hom-ref
  is lower. Which one should be the default is the person's call (desk #94). A block lacking what its
  rule reads is `block`, reference asserted with no number, never graded by another rule's quantity.
  Default outputs, consensus `facet_id`s included, are unchanged. `gq_on_reference` (desk #95) was
  already built end to end for calls; tests now cover it in `genotype_evidence_at` and `consensus`.

- docs/CONSENSUS.md: the consensus's 2x overconfidence at 60 phred and up, measured. It was freeBayes
  0.9.15 speaking with freeBayes 0.9.20's band rates, measured on another person's facet whose
  confidence scale differs (PGP's 0.9.15 floors GL at -10 and caps at 97 phred; its 40-60 phred rows
  err about five times as often as 0.9.20's). With its own bands fitted on the odd autosomes, the
  even autosomes' 60+ band is at 1.02 (0.209% predicted, 0.212% seen). CGI and the array sharing
  freeBayes's errors is ruled out (where freeBayes and the array agree, CGI disagrees on 0.010%), and
  the even split of a pair's top cell is second order. `scripts/consensus_check.py` writes
  `<out>.calibration_detail.tsv`, the calibration by band of the held-out facet's row and by which
  facets wrote a row there. Whether to borrow bands across versions is left to the person (three
  options in docs/CONSENSUS.md).

- `consensus` warns, naming each facet weighted by confidence-band rates its caller was measured at
  in other versions (`rate_basis = caller` on a band row). The rates and rows are unchanged.

- `Person` and `check_pedigree` no longer check a merged or consensus facet against the facets it was
  made from, nor stand two of them for one source: computed from its parents, it agreed with them by
  construction and counted as evidence that they are one person (merge audit 4).

- The stale-version sweep in `load` and the derived steps no longer removes an older version's cache
  entry that was used in the last `JUST_VCF_CACHE_GRACE_DAYS` (default 7; `0` restores sweeping at
  once). Two sessions on one cache dir at two `SCHEMA_VERSION`s showed why: the newer one's sweep
  removed a generation the older one's live frame read, and its next `collect` failed with
  `FileNotFoundError`. The sweep judges each entry again under its lock, logs how many older entries
  it kept, and reports them in the new `CacheClearReport.recently_used` (an added field, empty from
  `clear_cache`). An entry with no manifest is judged by the newest modification time in it. A frame
  kept open past the grace period without its step running again is still not protected.

- docs/CONSENSUS.md: the consensus calibrated again on hu1B2689 against held-out freeBayes, on the
  atlas with F21 and F22. With rates by confidence band it predicts 31,462 disagreements and sees
  27,245 (pooled rates: 51,225 against 27,243); 10 to 30 phred is still about twice underconfident and
  60 phred and up about twice overconfident. `scripts/consensus_check.py` predicts with the held-out
  facet's own rate per allele (its region classes and band). docs/METHOD_ATLAS.md gains the PGP
  pairs' discordance by confidence band; its pooled PGP rates already were F22's.

- The method-error atlas counts each pair per cell of the two sides' confidence bands (`a_band`,
  `b_band`: `genotype_evidence`'s confidence of each side's row, `0-10` to `100+` phred, `none`),
  beside the pooled rows (`all`, `all`). `method_error_rates` gives a rate per band of a method's own
  confidence (`confidence_band`) from those cells, and `consensus` weighs a row in a measured band by
  that band's rate instead of its method's average, so a confident row of a method is trusted as far
  as such rows were measured to be right, and an unsure one less (`CONSENSUS_VERSION` 2;
  `Consensus.support` gains `banded`). A consensus given an atlas with region rows and no `regions`
  warns. An atlas without band columns reads as before.

- docs/METHOD_ATLAS.md: the two PGP-HMS CGI pairs rebuilt with F21 and F22. SNV discordance falls
  from 3.40% to 0.54% and from 3.07% to 1.02%, indel from 7.95% to 4.98% and from 10.41% to 7.92%;
  the per-region SNV table is now the VRS pairing's, with no complex-row artefact left to take out.

- **Breaking:** `concordance` reads a haploid call against the same allele's diploid homozygote (a
  male's X outside the PARs, `1` against `1/1`) as `match`, with a new `sites.ploidy_differs` flag
  (null on a one-sided allele) that `summary` groups by (F22). `Agreement.PLOIDY_DIFFERS` is removed:
  a haploid call against a het is a `mismatch`. The atlas's `ploidy_differs` now counts the flagged
  alleles of `called_both`, which is `match + mismatch`, and `discordant` is `mismatch`, so the
  convention leaves the discordance rate. The graded comparison meets a haploid `k` with a diploid
  `2k`.

- `concordance` reads each side's genotype for the allele's change in its own row (F21). A complex
  multi-allelic row met by VRS id (freeBayes REF `CGCCC`, ALT `TGCCT,TGCCC`, GT `TGCCT/TGCCT` against
  `C>T` `T/T`) now reads two copies instead of zero, where the other ALT holds the same change; one
  that cannot be read (another length over the allele's span) is never zero copies. New `agreement`
  value `unreadable` for a pair that leaves undecided, and a matching `unreadable` count in the
  atlas, outside `called_both`; the graded distribution and the `site` pairing read alleles the same
  way, and the atlas counts an allele carried where `concordance` read a copy under another spelling.
  An added enum value and column: minor.

- `scripts/method_atlas.py` mints VRS ids on both facets of a pair once REF is read, so alleles pair
  by VRS id (`--no-mint` pairs by position and spelling, as before); `method_atlas.pairs.tsv` gains a
  `pairing` column. The atlas's two PGP-HMS pairs (CGI vcfBeta against freeBayes) were rebuilt that
  way, with CGI's REF read since F20: one-sided indels fall from 99% to 53%, and docs/METHOD_ATLAS.md
  now gives their indel and one-sided rates, with two conventions counted apart (X haploid against
  diploid, and freeBayes's complex rows holding an allele under another spelling).

- `resolve_ref` refuses a facet only when an autosome's stated length or md5 differs from the
  reference (F20). A differing X, Y or MT leaves that contig's rows unread (`ref` null, `ref_check`
  `not_run`) and the matching contigs are read; the warning names each mismatching contig with its
  row count and the stated against the reference value. A PGP-HMS CGI vcfBeta, refused before over its
  chrY md5, now gets 99.93% of its rows read, every one matching. `RESOLVE_VERSION` 9; `SCHEMA_VERSION`
  unchanged. `concordance` across two collections and `liftover` keep their own rule, which refuses on
  a differing X or Y too.

- The reference conflict warnings fire again for files whose names are withheld: `##reference=` and the call
  steps' reference options are compared by their base names as written, and only the stored `reference` is
  written `<file>`. Before, two different unknown names both became `<file>` first and agreed, so neither
  "more than one `##reference`" nor "differs from the caller's" fired. The three warnings now name no file
  ("the header names 2 different ##reference files"), known reference names included.

- `facets.caller_version` written as a path or a file name (`##DeepVariant_version=/home/<name>/…`) is
  `<path>`, as a method step's version already was, so the frame never holds the path; a caller split's
  facets get the same. Two versions are still compared as written, so two different paths stay a conflict,
  and the warning quotes each as `<path>`.

- `ftdna_bigy` is in the `variant_calls` family, not `genotype_table`: Big Y is targeted chrY sequencing
  with the reference base stated, as CASAVA's and SOAPsnp's tables are, so `chip_absence` now refuses it as
  not an array export instead of reading its absent sites against a chip. A Big Y facet's `family` changes.

- The first consensus check (RM280, docs/CONSENSUS.md): PGP-HMS hu1B2689's CGI, freeBayes, VarScan2 and
  23andMe facets on the autosomes, rates held out from this person's atlas pair. The consensus's top SNV
  genotype agrees with CGI on 99.88%, the array 99.85%, VarScan2 98.58%, freeBayes 98.27%; against
  freeBayes held out it is calibrated below 10 phred and two to three times underconfident above.
  `scripts/consensus_check.py` runs it from a plan, aggregates only.

- `method_error_rates` takes a pair's genotype disagreement as `mismatch / (match + mismatch)`, leaving
  `ploidy_differs` out: 69 to 82% of the PGP pairs' SNV `discordant` is a male X written haploid by CGI
  and diploid by freeBayes, a convention and not a genotype error. With it in, the consensus check
  was about seven times underconfident. `METHOD_RATES.called_both` is now `compared`.

- `consensus(person, atlas=...)` (RM280, `just_vcf.consensus`): a derived facet (`relation = consensus`, a
  link from every parent) with one row per ALT allele the parents state on one assembly, its `gp` the
  posterior over the copies of it. Each parent's reading (its row, its vector tempered by its rate, a
  site row, a `ref` block, or silence where `absence_is_reference` allows) is weighted by its method's
  error rate; `method_error_rates` turns the atlas's pair rates into per-method genotype and silence
  rates (triangulated where three methods were compared, else half a pair's), by caller and version,
  else caller, else a stated default (the worst measured), and `regions` picks the highest rate among
  the classes holding an allele. `Consensus.support` counts per row the parents that supported,
  contradicted or were silent and those weighted by a default; the parents keep their calls. Refuses
  two assemblies, a facet with its own derivative, and two subjects. No column changes;
  `SCHEMA_VERSION` unchanged.

- `links.CONSENSUS` (`consensus`): a documented multi-parent lineage relation, for a facet whose rows are
  computed from all its parents (RM280). `merge` now means the parents' rows put together.
  `link_disagreements` checks a `consensus` facet as it checks a `merge` one.

- Schema 0.0.18: `facets.gl_source` says whether `gl` was read from PL or GL; `genotype_evidence` reports it
  on rows graded `gl`.

- `genotype_evidence` and `genotype_evidence_at` gain `gl_source`: on a row graded `gl`, the key its likelihoods were read from (`gl`, `pl`, `gl_over_pl`), from `facets.gl_source`; null on every other basis. `grade_basis` is unchanged: GL and PL stay one basis, `gl`.

- `facets.gl_source` names the FORMAT key a VCF facet's `gl` is read from: `gl`, `pl`, or `gl_over_pl` where the header declares both (GL per row, PL where a row's GL is missing). Null where the facet carries no likelihoods. A new `facets` column; `SCHEMA_VERSION` 0.0.18.

- `method_atlas(pairs, regions)` (RM279, `just_vcf.atlas`): discordance and one-sided rates per
  (each side's caller and version, region class, variant class, scope) over pairs of one person's
  facets, with 95% Wilson intervals and the mean `p_same` per basis; counts and rates only, never a
  per-site row. `giab_stratifications` reads the GIAB v3.6 BEDs (easy/difficult, low mappability,
  segdups, homopolymers and tandem repeats by length, GC extremes, X and Y) into a `RegionSet` merged
  once and reused per pair; each pair is compared once and its alleles placed in their classes, and
  only alleles a genotype carries count. `pair_counts`/`pool_counts` split the run from the pooling;
  `scripts/method_atlas.py` builds one from a plan of pairs, each gated by `same_person`. No column
  changes; `SCHEMA_VERSION` unchanged.

- The first method-error atlas (RM279), over eight same-person pairs (three callers on the same reads,
  three DeepVariant releases, two PGP-HMS CGI-against-freeBayes pairs): headline rates in
  docs/METHOD_ATLAS.md. `scripts/method_atlas.py` takes one facet of a file split per caller
  (`a_caller`/`b_caller` in the plan) and compares a pair by label where `resolve_ref` refuses a facet
  (CGI vcfBeta's chrY md5 differs from the store's GRCh37), saying so per pair.

- `UnsupportedCoverageError` names the kind of input (`the coverage input is an empty file`, `the
  BAM header lists no reference sequence …`, `the alignment input is not a BAM or CRAM …`), never
  the file's name, as `DamagedBgzfError` carries no path.

- The store's `manifest.json` keeps each facet's load warnings redacted as `query` returns them
  (the facets' sample, source path and member, and anything shaped like a path), where it kept them
  as the load gave them; `Store.loaded().warnings` reads them back so.

- `reference`, and a reference or chain named in a method step's options, keep a file's base name
  only where every word of it is a known reference's (`hg38.fa`, `hs37d5.fa.gz`,
  `Homo_sapiens.GRCh38.dna.primary_assembly.fa`, `GRCh38_to_GRCh37.chain.gz`, DRAGEN's
  `hg38_alt_aware`); any other is written `<file>`, since a base name like `ALICESMITH-hg38.fa` names
  someone. A value change on facets whose header names such a file.

- A method step's `tool` or `version` written as a path or file name is `<path>`, as an option's
  value is: `##liftOverProgram=</home/<name>/bin/CrossMap,…>` put a home directory in
  `method_steps`. A value change on such facets only.

- `chip_absence` reads only a genotype table as an array export: a headerless VCF, a CASAVA or
  SOAPsnp site table, a Nirvana, Color or GET-Evidence export and a CGI `var` or `masterVarBeta` file
  state no VCF version and load with no callset type, so they were read as arrays, and a site such a
  file has no row at could come back as a chip's `no_call`. They are refused as not an array export.

- A lifted facet's `reference` is null: it kept the parent's, which named the source assembly's
  file, while its rows are against the target (`ref_seqcol_digest`). `aligner`, `aligner_version`
  and `method_steps` stay the parent's, since the reads were aligned to the source. `LIFT_VERSION` 6:
  lifted facets get new `facet_id`s.

- `write_vcf_zarr` writes a row with a slot in a VCF 4.5 PSL phase set unphased, counted in a
  warning, as it does a hapLink's: VCF Zarr has one phase flag per call and no PSL, so `true` put the
  row in the chromosome's implicit set. The store's `fileformat` follows `write_vcf` (VCF 4.5 where a
  row holds a PSL set) instead of always saying 4.3.

- Relatedness names no band when a facet is homozygous reference at none of the shared sites
  (`variant_sites_only`): its own genotype chose them. This is the Genos exome's offset from RM274's
  note (a gVCF of no-call blocks only), measured: the participant's array cut to the exome's sites
  reproduces it. Kinship and SE are kept, `same_person` still reads them, and the pedigree check reads
  such a pair `cannot_tell`. Values change: those pairs read `unknown` where they read a band.

- A supplied GA4GH Pedigree is checked against measured relatedness (RM274, layer 4).
  `expected_kinship(pedigree)` gives each pair of individuals its expected kinship and bands, through
  parent links, stated KIN degrees, or the founders-unrelated assumption, each row saying which.
  `check_pedigree(pedigree, *people_or_loaded)` matches individuals to facets by subject and reports
  `agrees`, `disagrees` or `cannot_tell` with a reason per pair of facets; `people(..., pedigree=...)`
  warns on disagreements naming facet ids. Nothing in the pedigree is changed. `pairwise_relatedness`
  takes `pairs=` to measure only the pairs asked for. No schema version change: two computed frames.

- Schema 0.0.17: `phase_set_kinds` gains `cgi_haplink`; CGI hapLinks load as phase sets, and masterVarBeta read
  counts fill `ad`.

- CGI `var` files of format 1.6 and 1.7 (CGA 1.11, 1.12: one `totalScore`, no filter column) are
  tested: they load as 2.5 does, with `sample_filters` null and `totalScore` in `dropped_fields`
  (RM2). No code change; the loader already read columns by name.

- CGI's `hapLink` is read as phase sets (RM2): a new `PhaseSetKind.CGI_HAPLINK` (`cgi_haplink`); a
  linked haplotype of a `var` or `masterVarBeta` row has `phased` true and the id in `phase_sets`,
  and `cis_phased_blocks` gives one VRS CisPhasedBlock per id and chromosome, the same from both
  files. `write_vcf` has no VCF field for a hapLink: it writes the haplotypes one phases unphased,
  with a warning, since `|` without the set would read back as the chromosome's implicit set;
  `write_vcf_zarr` writes such a row's `call_genotype_phased` false, for the same reason. Adding the enum
  member changes the `phase_set_kinds` dtype: schema 0.0.17.

- CGI `masterVarBeta` rows carry `ad` (RM2): REF's count is `referenceAlleleReadCount`, each ALT's the
  read count of the slot that carries it, indexed over `source_alleles = [source_ref] + alts`. A row
  with an empty count, a partly called allele or counts that contradict each other keeps `ad` null,
  counted in a load warning by reason (`loaders.cgi.AD_WITHHELD_REASONS`). The read count columns
  leave `dropped_fields`. A value change on masterVarBeta facets; no column changes.

- Schema 0.0.16: the method chain on the facet (`method_steps`, `reference`, `aligner`, `aligner_version`);
  the CLI and `query` pass `reference` and the aligner through their path and name redaction.

- The two-process tests in `tests/test_rerun.py` fail within ten minutes instead of hanging the suite.
  A child put its result (about 57 KiB) on a `multiprocessing.Queue`; once the parent's loop failed
  (its 120 s deadline passes under a heavy load), nothing read the pipe, the second child waited in
  its queue's feeder thread forever, and pytest's exit joined it forever. Children now write their
  results to files, are daemonic and are killed when a test fails, and a missed deadline prints each
  live child's stack. Test-only: the library starts no processes.

- Graded genotype evidence across sources (layer 7, charter 7): `genotype_evidence(loaded)` gives every
  `calls` and `blocks` row a probability vector over its genotypes in VCF order where the source
  supports one (GP as given; GL/PL normalized under a flat prior, named in `prior`; GQ alone on its
  called genotype, the rest spread evenly), a phred-like `confidence` (null where nothing quantifies it,
  never 0 for unknown) and its `grade_basis` (`gp`, `gl`, `gq`, `dosage`, `gt_only`, `block`, `no_call`);
  `genotype_evidence_at(loaded, sites, variant_class=…)` adds a facet's absence reading at asked
  positions (`absent_reference`, `absent_unknown`, through `absence_is_reference`) and, with
  `coverage=`, callability beside it. Computed, not stored: no column changes and `SCHEMA_VERSION`
  stays. GQ grades no reference genotype unless `gq_on_reference=True` (VCF defines it conditional on
  the site being variant). docs/SCHEMA.md, "Graded genotype evidence".

- Schema 0.0.15: `calls.phase_set_ordinals`, `phase_set_qualities` (VCF 4.4+ PSO/PSQ); PSL phase sets load and
  write back under VCF 4.5.

- A BCF facet now takes the build its header states (`##reference=…hs37d5.fa` gives GRCh37, basis
  `stated`), as the same header in a text VCF always did. `sniff` stops at a BCF's magic bytes, so the
  loader reads the header's build lines itself, by the VCF spec's hints. Before, a BCF's
  `assembly_label` came only from its contig lengths. Found by the facet guard (`tests/test_load_seams.py`).

- A guard against merge seams in the loaders (`tests/test_load_seams.py`): every loadable format's
  spec example, a BCF written from the `vcf` one and the appended-export table are loaded from a zip
  through `load`, and any `facets` column left null fails unless the test states why null is right for
  that format, caller, family or every facet. A reason has to hold for every facet it covers, so a
  family-wide excuse cannot hide one loader that drops a column another fills. A new `FACETS` column
  fails for every format until its reasons are written. The same loads check that each load path
  returns `links` of the `LINKS` schema that agree with its facets, and that `subject` reaches every
  facet. One gap it found, a BCF's header build hints never read (no `assembly_label` where the
  same header as text gets GRCh37), is fixed in the entry above.

- The CLI printed header text unredacted. `sniff` printed `build_evidence`, the whole matched header line
  (a `##reference=file:///home/<name>/…`); it prints `build_hint` instead, the statement's key and the
  build it names (`{"kind": "##reference", "label": "GRCh38"}`). `load`, `convert` and `check` printed the
  facet's free-text fields as read (a `##DeepVariant_version` path landed in `caller_version`); every
  one `query` redacts (`query.PROVENANCE_TEXT`), and `dropped_fields`, now goes through `query`'s
  redaction (`query.FacetRedactor`) and then the CLI's labels. The CLI's warnings and refusals also
  lose anything shaped like a path, by the same rule (`query.redact_paths`), which now also catches
  `file:///` URLs, `//host` shares and one-component `~/` and `C:\` paths, in `query`'s answers too.
  Breaking for a script reading `build_evidence` from `sniff --json`.

- `chip_absence` and `learn_probe_sets` refuse a `Loaded` of more than one facet (an appended export)
  with `ValueError`, as the derived steps do: they read the first facet's chip and assembly against
  every facet's rows. `scripts/learn_probe_sets.py` skips such a file and counts it.

- `Person` carries `links` (RM275's frame), which it dropped: every link its facets' loads carried,
  once each, in `canonical_links` order, so a lifted facet grouped with its parent keeps its
  `liftover_to` link. The CLI's `--facet` narrowing kept no links either, so a step after it lost the
  load's kin links; it keeps them now. No column changes.

- `rejoin_split` keeps the SV columns RM282 added, which it wrote null: `sv_type` and `copy_number`
  where the split rows agree, and `cipos`, `ciend` and `alt_copy_numbers` concatenated in the joined
  `alts` order (null when a row does not state them per ALT, or two rows disagree on one ALT).
  `REJOIN_VERSION` 2: re-joined facets get new `facet_id`s.

- `liftover` withholds a swapped row's `alt_copy_numbers` (INFO CN, one per ALT), as it withholds its
  `dosage`: the swapped ALT's slot holds the old REF, whose copy number the source did not state; a
  warning counts them. `LIFT_VERSION` 3. `NORMALIZE_VERSION` 6, for RM282's change to what `normalize`
  emits (per-ALT SV columns split with their ALT, a moved row's intervals cleared), which shipped
  without a bump. Lifted and normalized facets get new `facet_id`s.

- The suite's opt-in variables (`JUST_VCF_SAMPLES_DIR`, `JUST_VCF_ANCESTRY_DIR`, `JUST_VCF_MANIFESTS_DIR`,
  `JUST_VCF_TEST_REFERENCE_DIR`, `JUST_VCF_TEST_CHAIN_DIR`) are empty unless the shell sets them:
  `tests/conftest.py` no longer reads them from the repo `.env`, and defaults each to `""` so the CLI's
  `load_dotenv` cannot fill them either. A plain `uv run pytest` never opens a private genome; an opt-in
  run names the variables on its command line (CLAUDE.md §4, docs/LIVE_SAMPLES.md). No library change.

- A withheld CisPhasedBlock names the first slot that withheld it: three new columns of
  `cis_phased_blocks`, `withheld_chrom`, `withheld_pos` and `withheld_allele` (RM284), so the one
  symbolic ALT that withholds a chromosome's implicit set can be found. Null when the block has an id
  or is `too_few_members`. Offering blocks per window instead stays the person's call.

- VCF 4.4+ phase-set lists are read and written (layer 8). The VCF loader reads FORMAT `PSL` into
  `phase_sets`/`phase_set_kinds` (kind `psl`) per allele, and `PSO` and `PSQ` into two new nullable
  `calls` columns, `phase_set_ordinals` and `phase_set_qualities` (schema 0.0.15; `liftover` and
  `rejoin_split` carry them, `LIFT_VERSION` 5 and `REJOIN_VERSION` 3). A
  PSL name on a VCF 4.4+ record's first slot makes that slot phased, which P4 otherwise leaves
  unknown. polars-bio refuses `Number=P` (P10), so such a header is read through the rewritten copy
  declaring `Number=.` (`REWRITE_VERSION` 9); before this, a file with PSL loaded with PSL dropped.
  `write_vcf` writes VCF 4.5 when a row holds a PSL set (PSL, PSO, PSQ, a leading GT phase indicator
  where it differs from the implicit one, CN declared Float), and 4.3 otherwise, as before; a PSL facet
  round-trips through `load`, and htslib reads it. `cis_phased_blocks` keeps a PSL record's
  implicit-set slots out of its PSL sets.

- A facet records its method chain (layer 2, charter 6): four new nullable `facets` columns from the
  `source` detector. `method_steps` lists every step the header records, in the order they ran, each
  with its tool, version, role (`align`, `call`, `filter`, `normalize`, `merge`, `lift`, `annotate`,
  `phase`, `other`), key options (paths written `<path>`, a reference or chain by its base name, no
  sample names) and the meta key it came from: GATK in its three header styles, DRAGEN, bcftools,
  vcftools, freeBayes, starling, Clair3, SnpEff, VEP, gvcftools, CrossMap, Eagle, WhatsHap, SHAPEIT4
  and HapCUT2. Dated steps (GATK, DRAGEN, bcftools) are put in date order, because htsjdk sorts meta
  lines by text. `reference` is `##reference=`'s base name or the caller's; `aligner` and
  `aligner_version` are DRAGEN's when it mapped the reads. `phasing_method` now also names a caller
  that declares FORMAT `PS` in its own words (DRAGEN, GATK HaplotypeCaller, DeepVariant, CGI) and the
  phasers above; two phasing steps leave it null with a warning. `##clair3_version` names Clair3 as
  the caller. A `##reference=` that differs from the caller's with no liftover recorded is a warning.
  The CLI summary prints `reference`, `aligner` and each step's role, tool and version. Schema
  0.0.16.

- `chip_absence` separates a written no-call from a call (RM281): a site the export writes as `--`
  (AncestryDNA: `0 0`) is `no_call`, where it was `in_export`, with or without a probe set; `in_export`
  now means the export has a genotype there. `AbsenceCause` keeps its three members; the meaning of
  `in_export` narrows, a value change for any caller reading it on no-call sites.

- `resolve_ref` resolves `I`/`D` indel codes only on a chip whose calibration passed (RM281,
  `just_vcf.probes.ID_CALIBRATION`): `23andme_v5` and `ancestrydna_v2`, where 98.7% and 98.4% of the
  resolved homozygous rows read hom-ref. `23andme_v3` and `23andme_v4` (76%, the same sites hom-alt in
  every export; on v3 a same-person CGI genome reads all of them hom-ref, so the codes run the other way
  there), `23andme_v1_v2` (6 rows), Final Reports and unknown chips keep their code rows as
  loaded, with one warning counting them as `id_orientation_unverified` and naming the evidence. A value
  change on those facets when the manifests are configured; `RESOLVE_VERSION` 8.

- Illumina Annotation Engine (Nirvana) JSON loads (`nirvana_json`, RM2, layer 1): each position object
  is the VCF record it annotated, so rows get `source_ref`, `alts`, `gt`, `phased`, `gq`, `dp`, `ad`,
  `qual` and `filters`; the annotations are listed in `dropped_fields`. Several samples load one at a
  time with `sample=`. 32 of 39 declared formats load. No column changes.

- Six more formats load (RM2, layer 1), through the new `loaders.site_tables`: CASAVA SNP and indel
  tables, SOAPsnp consensus rows, FamilyTreeDNA Big Y CSVs, Color's `variant_set.csv` and GET-Evidence genome
  GFFs. Each writes a reference base beside the genotype, so rows get `source_ref`, `alts` and a `gt`
  over `[source_ref] + alts` at load; CASAVA rows also `ad` and `dp` (indels `ad`, `gq`, `qual`, the
  padding dashes dropped, insertion points at the base before them), SOAPsnp `gq` and `dp`;
  GET-Evidence's `REF` rows are `ref` blocks (`absence_means = blocks`). Big Y's Known SNP rows, which
  have no position, are dropped with a count. 31 of 39 declared formats load. No column changes.
  docs/FORMATS.md says why each remaining format does not load, and which are not facets.

- In an array facet whose strand is `mixed` (F13), `resolve_ref` reads the rows it withheld by their
  probe's two alleles on the plus strand, from the Illumina manifests under `JUST_VCF_MANIFESTS_DIR`
  (RM281): matched by rsid, read only where the pair holds the reference base and is not `A/T` or
  `C/G`; a row whose alleles are the pair's complement is a minus-strand row, and its `gt_alleles` are
  complemented (`source_gt` keeps the text). Homozygous rows of such probes, withheld until now, get
  `alts` and `gt`. Forward facets are unchanged. One warning counts every outcome.

- An array's absence gets a cause (RM281): `chip_absence(loaded, sites)` says per site whether the
  export has a row there (`in_export`), the chip has a probe there and the export reports nothing
  (`no_call`), or the chip has no probe there (`not_on_chip`); null with a reason when the facet has no
  probe set. `probe_set(chip, assembly_label)` is the chip's own manifest for an `illumina:<manifest>`
  chip (configured), or the sites at least half of the chip's exports carry, learned by `learn_probe_sets` into the
  cache's `probes/learned/` (`scripts/learn_probe_sets.py` walks a directory of exports). Platform
  families named by marker overlap get none. New public names: `chip_absence`, `ChipAbsence`,
  `AbsenceCause`, `probe_set`, `ProbeSet`, `ProbeSetKind`, `learn_probe_sets`. No column changes.

- `resolve_ref` resolves an array's `I`/`D` indel codes (23andMe, AncestryDNA, Final Reports) against
  the indel probes of the Illumina manifests under `JUST_VCF_MANIFESTS_DIR` (RM281, `just_vcf.probes`):
  a row is matched with a probe by rsid, the probe's site is located in the reference by its flanks,
  and the row gets `ref` (from the reference), `alts`, `gt`, `end_pos` and `gt_alleles` spelled as the
  site's two sequences, REF starting at the row's own position; `source_gt` keeps the codes. Each
  manifest is read once into a probe table under the cache's `probes/`. Rows no probe resolves stay as
  loaded, each reason counted; without the manifests every code row stays unread, with a warning that
  says so. A value change on array facets with I/D rows when the manifests are configured. Tests see
  `JUST_VCF_MANIFESTS_DIR` empty; the opt-in manifest test takes the new `manifests_dir` fixture.

- A GRCh37 or GRCh38 scaffold now meets the reference store under any name NCBI's assembly reports
  give it (F19): UCSC's `chr1_KI270706v1_random`, GenBank's and Ensembl's `KI270706.1`, RefSeq's
  `NT_187361.1`, GRCh37's `chr4_gl000194_random`. `ReferenceStore.contigs_by_chrom` lists a contig
  under its report names only where its length is the report's and the collection holds no contig of
  that name; stated lengths and chain sizes are checked against it as before. `resolve_ref`,
  `normalize`, `mint_vrs_ids` and `liftover`'s target contigs all go through it, and `resolve_ref`
  says how many rows it read that way. `chrom` keeps the source's spelling. Values change on files
  that already load: such rows now get `ref`, alignment, VRS ids and lifts. `RESOLVE_VERSION` 7,
  `NORMALIZE_VERSION` 7 and `LIFT_VERSION` 4 (derived `facet_id`s change), `MINT_VERSION` 3. Measured:
  a PGP-HMS GRCh38 VCF goes from 44,594 rows unread to 0; GIAB HG002 lifted CHM13 → GRCh38 from
  75,001 `target_contig_unmatched` to 40,099 (all on `_fix` patches, which the Ensembl store lacks).

- GRCh37's and GRCh38's assembled-molecule accessions map to canonical `chrom`, as T2T-CHM13's do
  (`CM000663.2`, `NC_000001.11` → `1`; `J01415.2`, `NC_012920.1` → `MT`), from NCBI's GRCh37.p13 and
  GRCh38.p14 assembly reports, now carried in `assets/` and derived into the package table
  `contig_names.tsv` (`just_vcf.contig_names`, F19). A header named by accession is labelled with its
  assembly. Values change on files that already load: such a file's `chrom` and `contig_map` now say
  `1`…`MT` instead of the accession.

- `write_vcf_zarr(loaded, path)` exports one facet's calls as a VCF Zarr 0.4 store, which polars-bio
  reads back with `scan_vcf_zarr` (RM276). Rows follow `write_vcf`'s rules (REF from the reference
  or the file, never the genotype; unwritable rows refused or counted). The VCF Zarr spec has no
  blocks, so a facet's blocks stay in the parquet store and are counted. Written with the standard
  library (gzip chunks, no timestamp), so no extra and the same bytes for the same frame.

- A durable store per person (RM276): `Store.open(path, subject=...)` creates or opens a directory
  the caller names, `store.add(loaded)` writes each facet's four frames as parquet with a manifest
  (schema version, subject, facet ids, added times in UTC), and `store.loaded()` / `store.person()`
  read everything back lazily. Facets accumulate: a facet already held is a no-op and adding one never
  rewrites another; each add is atomic per facet and holds a lock, so concurrent adds are safe. Another
  schema version or subject is refused, never mixed. No column changes; the schema version is not
  bumped.

- `Person.of` and `people` check a subject's facets with `same_person` (RM274) when no check is named;
  `check=None` runs none, as no check did before. A pair of facets too small or on two assemblies reads
  `could_not_tell`. A behaviour change on RM273's API, no column changes.

- GA4GH Pedigree read as supplied data (RM274): `read_pedigree` takes the standard's Phenopacket
  `GA4GHPedigree` message as JSON (both protobuf JSON spellings of a field) into a `Pedigree` with an
  individuals frame and a relationships frame, KIN terms and sex values verbatim. Nothing is inferred
  from it or into it; a document without its required parts raises `PedigreeError`.

- somalier as an optional second opinion on relatedness (RM274): `just_vcf.somalier.somalier_relate`
  writes each facet at the panel's positions with `write_vcf`, runs `somalier extract` and `relate`,
  and reads `pairs.tsv` into the relatedness frame (`method = somalier`, its `relatedness` kept
  verbatim, half of it as `kinship`). Without a `somalier` binary on PATH it raises
  `SomalierNotFoundError`. Not run on this machine: docs/TRUST.md has no row for its binary yet. The
  module's names (`somalier_relate`, `read_somalier_pairs`, `somalier_binary`,
  `SomalierNotFoundError`) are module-level, under `just_vcf.somalier`, not in `just_vcf.__all__`: an
  optional runner of an outside binary, imported only by a caller who wants it.

- Relatedness between facets (RM274): `relatedness(a, b)` gives KING-robust kinship (between-family
  form), IBS0, IBS2, the shared site counts, a jackknife standard error and a band (`same_person`,
  `first_degree`, `second_degree`, `third_degree`, `unrelated`, or `unknown` with a reason);
  `pairwise_relatedness` does every pair of facets across several `Loaded` as a frame, and
  `same_person(a, b)` answers True, False or None. Sites come from a panel of 15,289 autosomal,
  strand-unambiguous SNVs per build (GRCh37, GRCh38) derived from somalier's site VCFs and shipped in
  the package (`relatedness_sites.json`); genotypes are read as ancestry reads them, now from the core
  module `just_vcf.site_genotypes`, so arrays and whole genomes compare alike. New API, no column
  changes.

- Schema 0.0.12 (RM273): `facets.subject`; `Person.of` groups one subject's facets and checks the claim.

- `Person.of(*loaded, check=...)` and `people(*loaded, check=...)` group facets by the subject the
  caller supplied, with their calls and blocks, and check the claim with a pluggable relatedness test
  (RM273). `Person.checks` keeps each pair's answer (`same`, `different`, `could_not_tell`, `not_run`)
  and `Person.one_person` their Kleene AND; a `different` pair is a warning naming both facets, and the
  facets stay where the caller put them. A file loaded under two subjects is allowed and warned. No
  check is wired by default yet: RM274's relatedness takes that place.

- `load(..., subject=...)` labels a file's facets with the person they belong to, in a new nullable
  `facets.subject` column (RM273). The label is the caller's: nothing fills it from the sample name or
  the file, and `facet_id` does not digest it. Every derived step (`resolve_ref`, `normalize`,
  `liftover`, `rejoin_split`, `mint_vrs_ids`) carries its parent's. Schema change, landed in 0.0.12.

- `query(source)` (RM283), the aggregate-only helper beside `load`, for agents and apps: counts per
  facet by contig, variant class (ALT alleles), filter set, genotype class, REF check, evidence basis
  and block kind (with the bases blocks cover); GQ/DP/QUAL/MIN_DP summaries; provenance without the
  sample, paths, archive member or header lines; warnings grouped by reason with paths and the sample
  replaced; and `carries(...)`, whether a facet carries one allele asked by VRS id or position, as a
  Kleene `Presence` with its basis (stated, site genotyped, ref or no-call block, absence read through
  `absence_is_reference`, unknown). Not-carried is answered for SNVs only. No row, sample name or
  unasked position appears in any answer (docs/TRUST.md). No column changes.

- The facet graph as a fourth frame, `Loaded.links` (RM275, SCHEMA.md Decision 12): one row per link,
  `from_facet_id`, `to_facet_id`, `relation` and a `provenance` struct (the step, its rule's version,
  the files it read). `rejoin_split`, `normalize` and `liftover` add a lineage link and carry their
  parent's links, so a facet several steps from its file keeps every step; `resolve_ref` and
  `mint_vrs_ids` pass them through. A load of several facets links them: a caller split's facets in
  every pair, an appended export from the first export. A plain load has none. `facets.derived_from`
  and `relation` stay for the one-parent case, and `link_disagreements` lists every place the two
  disagree. `LINKS` and `link_disagreements` are exported. No column of the other frames changes; the
  frame landed in schema 0.0.13.

- A command line, `just-vcf` (RM272): `sniff`, `load` (a summary of each facet), `check` (REF read
  from a reference, `ref_check` and withheld VRS ids counted) and `convert` (to VCF or gVCF through
  `write_vcf`, with `--reference`, `--normalize`, `--lift` and `--target-reference`, `--vrs`, `--gvcf`,
  `--resolved-only`). It prints counts and aggregates only, as text or `--json`; `--sample` is never
  echoed, library warnings and refusals are redacted of the input's path, file name, sample and member,
  and logging is off while a command runs (polars-bio's import configures the root logger, which would
  print each library warning unredacted). Refusals exit 3 to 11, one code per kind (`cli.ExitCode`); a
  crash exits 1 with its message withheld. No column changes; typer and python-dotenv were already core.

- docs/FORMAT_REGISTRY.md (RM285): every declared format as a language-neutral spec (detection rules,
  columns, coordinates, genotype encoding, build statements, whether it loads, a synthetic example)
  and the broken and odd shapes met in real files, F1-F17 and the dialects behind FORMATS.md's
  contract gaps, each with a synthetic example and what just-vcf does with it. Generated by
  `scripts/format_registry.py`; a test fails when the doc and the code disagree, and every shape's
  example is sniffed in the suite. No code or frame changes.

- Structural-variant and copy-number VCFs load as SV facets (RM282). Five nullable `calls` columns:
  `sv_type` (INFO SVTYPE as written), `cipos` and `ciend` (two offsets per ALT; VCF 4.2's one pair
  for the record repeated per ALT), `copy_number` (FORMAT CN) and `alt_copy_numbers` (INFO CN, per
  ALT); they landed in schema 0.0.14. Canvas's `<CN0>`,
  `<CN2>`… end at INFO END, and its copy-neutral segments (ALT `.` with END and CN) are calls, not
  reference blocks (F18), so a Canvas facet's absence is `unknown`, not `blocks`. `vrs_withheld`
  gives `sv_no_vrs_model` for an SV allele or breakend (it gave `symbolic`, which now names only
  symbolic alleles that are no variant, CGI's `<CGA_NOCALL>`). `write_vcf` writes SVTYPE, CIPOS,
  CIEND and CN back (CN as the Integer VCF 4.3 reserves; a fractional one is left out and counted),
  and the rows load back equal. A VCF 4.3 header declaring CN Float, which polars-bio refuses, loads
  without CN, with a warning. `normalize` splits the per-ALT columns with their ALT and clears the
  intervals of a row it moves, as `liftover` does. `REWRITE_VERSION` 8. Values change on SV and CNV
  files that already load. Breaking for a consumer matching `vrs_withheld == "symbolic"` on SVs.

- `cis_phased_blocks(loaded)` exports the phase sets as VRS 2.x CisPhasedBlocks on demand (RM284):
  one row per haplotype of each PS set (per GT slot) and per PSL set, the member Allele ids and the
  block's `ga4gh:CPB.` id, equal to vrs-python's on synthetic facets and on a phased Genes for Good
  upload from PGP-HMS. Members are the non-reference alleles unless `reference_alleles=True`. A
  block that cannot be stated whole is withheld with a reason (`phase_unknown`, `uncalled`, the
  member allele's `vrs_withheld` reason, `too_few_members`), never shortened. No column changes.

- Sex-chromosome evidence on T2T-CHM13 (RM286): `PAR_BOUNDS` and `X_DEGENERATE_Y` gain T2T-CHM13 (GIAB
  v3.6 CHM13 PAR and XTR, the T2T consortium's X-degenerate class), so a T2T facet's X and Y are grouped
  and its het share and depth ratios measured; the estimate is withheld with the new reason
  `uncalibrated_build`, since the thresholds were measured on GRCh37/38 genomes only. It answered
  `unsupported_build` before. `karyotype.REGION_SET` is now a dict by build (`region_set` names the T2T
  source too), and `REGION_BUILDS` joins `ESTIMATE_BUILDS`. A value change; no column changes.

- T2T-CHM13 names (RM286): a VCF whose contigs are T2T-CHM13v2.0's GenBank (`CP068277.2`…) or RefSeq
  (`NC_060925.1`…) accessions maps them to canonical `chrom` and gets its `assembly_label` from their
  lengths; those names kept their source spelling before. A `##reference` naming `chm13`, `t2t`, UCSC's
  `hs1` or the assembly's accession, or a `##contig` `assembly=` of `chm13…`, `t2t…` or `hs1`, states
  `T2T-CHM13`. The `T2T-CHM13` label cannot vouch for MT (the CHM13 mitochondrion and rCRS are both
  16,569 bases), so an array labelled T2T-CHM13 keeps MT unread. Value changes on files that already
  load; no column changes.

- `sex_chromosome_evidence(loaded, coverage=…)` takes a coverage facet (RM269 with RM278): the
  median read depth over non-PAR X and the X-degenerate Y against chr20 is a third X line and a Y line
  that can show a Y absent, so `XX` and `XO` are now named where the lines agree. Without coverage
  nothing changes; the result gains a nullable `coverage` field (`just_vcf.karyotype.CoverageRatios`,
  module-level like the result's other nested models) and two reasons
  (`coverage_no_build`, `coverage_build_mismatch`, `coverage_uneven` for an exome-shaped depth).

- Coverage as a facet (RM278): `read_coverage` reads mosdepth's per-base, regions, quantized and
  summary outputs and `samtools depth` / `samtools coverage` into a `Coverage` (a `CoverageFacet` and
  a lazy `intervals` frame of depth mean, bounds and described bases per interval);
  `alignment_coverage` runs polars-bio's `depth()` over a BAM or CRAM and folds its per-base depth
  into 1,000-base windows while it streams (13.3 GB peak, 12.7 minutes on a 27 GB BAM);
  `callable_sites` and `callable_at` say per position whether the reads reached a `min_depth`, `True`, `False` or unknown with a reason. A headerless
  three-column file that could be a BED3 is refused unless `kind=` states it. Nothing in `facets`,
  `calls` or `blocks` changes, so `SCHEMA_VERSION` stays (docs/SCHEMA.md, "Coverage facets").

- `concordance(a, b, *, region=None)` compares two facets of one person on one assembly, allele by
  allele (RM277). Alleles meet by VRS id where both facets minted one, else by position, REF and ALT,
  else against the other facet's one row at the position. Each row states the agreement (match,
  mismatch, ploidy differs, uncalled, one-sided), what a silent facet's absence means, and, where both
  rows carry likelihoods or both posteriors, `p_same`, the probability the two hold the same copies of
  the allele (likelihoods under a named flat prior). A summary counts alleles by agreement and variant
  class. Disagreement is kept, never resolved. Facets on different assemblies are refused. New public
  names: `concordance`, `Concordance`, `Agreement`, `PairKey`, `AbsenceReading`, `ComparisonBasis`.
  No column changes; `SCHEMA_VERSION` is unchanged.

- A PGP-HMS freeBayes+VarScan2 merge record whose INFO/SF names no caller (SF absent, or an index no
  `##sourceFiles` line declares) is counted in a load warning; it lands in no facet, as before, but
  was dropped without a word. Counting it reads the file a second time, beside the first part's stats
  pass. No column changes.

- A Complete Genomics `var` or `masterVarBeta` whose header does not say it is a whole genome (28 of
  250 PGP-HMS files have no `#TITLE`) gets its `callset_type` from its rows, by the rule a VCF's
  follows; it was null. `absence_means` stays `blocks`. A value change on files that already load.

- Complete Genomics' native `var` and `masterVarBeta` facets and the PGP key=value table's facets fill
  `variant_classes`, `content_filter` and `content_filter_basis` as a VCF facet does, from the rows and
  the file name; they were null. CGI's unanchored deletions and insertions (`""`) count as indels, so
  a whole CGI genome shows no content filter rather than reading `snv_only`. A value change on files
  that already load. No column changes.

- An appended export (F3) no longer takes the build the first export's preamble states: its
  `assembly_label` is null until `resolve_ref` infers it from its own rows (F9), where it read the
  first export's label as `stated`. A value change on files that already load. No column changes.

- A read of an intact BGZF input that fails for another reason walks the file's blocks once, where it
  walked them twice (once at the facet, once at the source) before re-raising the reader's error.

- The cache sweep removes only entries an older version wrote, comparing version keys numerically
  (`0.0.9` is behind `0.0.11`). An entry a newer just-vcf wrote is kept, so two installs sharing the
  platform user cache no longer delete each other's live spills on every load; before, any version
  other than the running one was swept.

- Schema 0.0.11: `absence_means` gains `reference` (a Complete Genomics VCF typed `wgs`). Values change on
  files that already load: the empty allele is `""` everywhere (Genos and upload `-` included), and
  `dropped_fields` is `[]` rather than null where nothing was dropped.

- A zero-length allele has one spelling, `""` (VRS's empty literal), in `ref`, `alts`,
  `source_alleles` and `gt_alleles`. An upload's ALT `-` (F12) and Genos's `-` load as `""`, where they
  were `"-"`; `source_gt` keeps what the file wrote. Every reader agrees: `""` is an `indel` in
  `variant_classes` and a site in the callset count; `normalize` anchors CGI's native deletions on the
  base before, as it does F12's (`NORMALIZE_VERSION` 5); `mint_vrs_ids` mints a resolved unanchored
  deletion with the id of its anchored spelling, where it withheld it as `not_sequence`
  (`MINT_VERSION` 2); `write_vcf` refuses an empty REF (a CGI insertion point) as `ref_unresolved`,
  where it wrote an empty REF field. Values change on files that already load.

- `normalize` aligns and trims the rows `resolve_ref` gave a REF with no source REF to check, in a
  facet read from a file: a Living DNA genotype split against the reference that spells an MNV or a
  deletion with extra shared bases (`CTA`/`CGA`) is trimmed (`T>G` one base on). Before, such rows passed
  through as unchecked. Array SNVs are already minimal and do not change. Normalized facets get new ids
  (`NORMALIZE_VERSION` 4).

- A Complete Genomics VCF reads its silence as reference calls: `AbsenceMeans` gains `reference`
  ("every position the file omits was called reference by its producer"), set on a VCF whose caller
  line names CGAPipeline when its rows show a whole genome, and `absence_is_reference` answers True for
  it, by the same class and content-filter gates as `weak_reference`. Settled by comparing a PGP-HMS
  vcfBeta with the same assembly's `var` (0 of 317.7M non-reference bases missed). A smaller CGI VCF
  keeps `blocks`, with a warning. Ancestry reads an omitted site of such a facet as reference outside
  its no-call blocks. A value change on files that already load (`blocks` becomes `reference`), and a
  new member of the `absence_means` enum (schema 0.0.11). CGI's native files keep
  `blocks`.

- `facets.dropped_fields` means the same in every loader: `[]` when the loader read the file's fields
  and dropped none, null only for a format with no notion of fields. The 23andMe-layout tables (all
  nine) and a Genos file without its `##Columns=` line wrote null; they now write `[]`. A value change
  on files that already load.

- `resolve_ref` splits Living DNA's run-together indel genotypes (`CCA`) against the reference where
  exactly one split fits (both pieces start with one base, one equals the reference over its span),
  and sets REF and ALT where only one allele is the reference. On the real file: 58 of 83 rows split, 4
  with REF and ALT; 25 stay unsplit, counted (F4 resolved; the rest is F17). Values change for
  `living_dna` facets (`gt_alleles`, and on those 4 rows `ref`, `alts`, `gt`, `end_pos`);
  `RESOLVE_VERSION` 4.

- A damaged BGZF input makes `load` raise `DamagedBgzfError` (exported) with the facet's id, the
  compressed byte offset of the first block that does not read back and what is wrong with it, in
  place of polars-bio's raw `ComputeError`; no path in it (F16). The damaged PGP-HMS starling upload
  now names offset 473,789,118. `just_vcf.bgzf.find_damage` is the block walker behind it.

- A VCF re-saved by a spreadsheet loads when a field is longer than 128 KiB: the re-save is undone
  without Python's `csv`, whose reader refused such a field with `csv.Error` (F7 follow-up).

- `normalize` left-aligns and trims the rows of a lifted facet (`relation = liftover_to`), whose REF
  `liftover` read from the target: an indel that a minus-strand block left at a repeat's right end
  moves to its left end, as `bcftools norm -f` on the target puts it. Before, lifted rows passed through
  as unchecked. Normalized facets get new ids (`NORMALIZE_VERSION` 3).

- A 23andMe-layout table that ends in 1,000 or more rows of one other width gets a warning that it
  looks like a second export appended, which is not read (F3 surfaced). Since resolved: an appended
  export of one allele per column loads as its own facet (the F3 entry below); a run of any other
  width keeps this warning.

- An FTDNA or MyHeritage-style export, or a Final Report that names no manifest, gets `facets.chip` by
  marker overlap with Illumina's manifests (RM4): `illumina_omniexpress` or `illumina_gsa`, basis
  `inferred`, only when one manifest holds at least 90% of the export's sampled rsids, 30 points above
  the other, and the export at least 40% of the manifest's; otherwise unknown with the shares in a
  warning. A sample of each manifest's rsids (1 in 61, 187 KB) ships as `just_vcf/chip_markers.json`,
  derived by `scripts/chip_markers.py`. On PGP-HMS, 57 of 103 FTDNA exports read `illumina_omniexpress`;
  the 43 X-chromosome exports, the 2010 Affymetrix exports and the one rsid CSV read unknown. No column
  changes.

- A 23andMe-layout table that ends in 1,000 or more rows of one allele per column (an AncestryDNA-shaped
  export appended after the first) loads as two facets in one `Loaded`: the first export as before,
  and the appended one read by its own layout (`0` is no call, chromosomes 23-26 are X, Y, XY, MT) with
  `relation = appended_export`, a new just-vcf relation (F3, resolved). The two are never merged. A run
  of any other width still gets the warning that it is not read. No column changes.

- A Final Report refused for want of positions or plus-strand alleles now names the manifest that
  would supply them, as its `Content` line states it (`HumanOmni2.5-8v1_A.bpm`); `chip` gains
  `final_report_content` for that line.

- A VCF re-saved by a spreadsheet (quoted fields with doubled quotes, tab-padded meta lines, bare-CR
  line ends) loads under `vcf`: the re-save is undone with `csv` and polars-bio reads a rewritten copy,
  with a warning (F7, now resolved). `vcf_samples` reads such a file too.

- A VCF whose column line is written `##CHROM` (two Veritas SV/CNV uploads, F7) loads: that line is
  read as the column line where no `#CHROM` exists, and `###` meta lines are kept without being read as
  declarations. An ALT of letters outside `ACGTN` (`CNV`) is no VCF allele: it gets no variant class
  and no callset site, and is counted in a warning (F15). Values change for files with such ALTs:
  `variant_classes` no longer counts them as indels or SNVs.

- A 23andMe-layout row with a doubled tab right after the id (`rs15842⇥⇥1⇥948921⇥CT`) is read without
  the empty field and counted in a warning, instead of being dropped (F2). Two 2012–2014 PGP-HMS exports
  gain 35 and 14 rows; an empty field anywhere else still drops the row.

- `liftover` lifts indels on minus-strand chain blocks (RM6): an indel whose alleles share their first
  base is reverse-complemented, that base dropped from every allele and the target's base before the
  lifted span put in front, so the row moves one base left; REF is read from the target over the moved
  span. Positions agree with pyliftover's image of the base after the source span. An indel that would
  land at a target contig's first base stays behind as `indel_minus_strand` (its meaning narrows); one
  whose alleles share no first base lifts complemented in place. Re-anchored indels are not
  left-aligned on the target. `LIFT_VERSION` 2: lifted facets get new ids.

- `write_vcf(…, blocks=True, reference=…)` writes a gVCF (RM6): the `blocks` frame as reference blocks
  (ALT `<*>`, or `<NON_REF>` with `block_allele=BlockAllele.NON_REF`; INFO `END`; FORMAT GT, GQ,
  MIN_DP and GL as the frame holds them), merged with the calls by position, contig by contig. A
  block's REF base is read from the collection `resolve_ref` read; a facet whose REF was not read is
  refused, and a block the collection cannot vouch for counts as `block_ref_unread`. `load` reads the
  output back to equal frames. `VcfWritten.blocks_written` is new, `blocks_not_written` counts only
  blocks left out, and `rows_written` counts calls only. Exports `BlockAllele`.

- `write_vcf` writes a tabix index, `<path>.tbi`, beside BGZF output (RM6), built from the offsets it
  wrote rather than by a second pass: `index=None` (the default) indexes every BGZF write, `index=False`
  skips it, and a plain-text write has none. A write without an index removes a `<path>.tbi` left
  from an earlier one. `VcfWritten.index_path` names it. htslib (pysam, opt-in test) answers region
  queries through it as the frame does, and builds the same linear index for the same file.
  `BgzfWriter` records its blocks' compressed offsets (`block_starts`, `virtual_offset`).

- Schema 0.0.10: `facets.chip`, `chip_basis` (array chip, stated or inferred) and `strand_check` (set by
  `resolve_ref`; a `mixed` facet withholds the alleles that read differently on the two strands).

- `resolve_ref` checks the strand of an array facet's genotypes (F13): `facets.strand_check` is
  `forward`, `mixed` (more than 2% of sampled hets carry the reference base's complement and not the
  base: part of the probes is written on the minus strand), or null (not an array, or fewer than 200
  hets). In a `mixed` facet the rows whose genotype reads differently on the two strands (homozygous
  calls, half-calls, hets without the reference base) keep `ref` and get `alts` and `gt` null, counted
  per reason; nothing is complemented. Before, such a facet's flipped hom-ref rows read as hom-alt.
  Values change on the one PGP-HMS export known to be mixed (an FTDNA file); exports `StrandCheck`.

- An array facet now says which genotyping chip it came from (RM4): `facets.chip` and
  `facets.chip_basis`. Stated where the header names it (AncestryDNA's array version, an Illumina
  Final Report's `Content` manifest as `illumina:<manifest>`, Living DNA's genotype chip); inferred for
  23andMe exports, and preamble-less tables carrying 23andMe's internal ids, when the row count and the
  internal-id profile both point at one generation (`23andme_v1_v2`, `_v3`, `_v4`, `_v5`); unknown
  otherwise, with a warning naming the features. FamilyTreeDNA and MyHeritage exports state nothing
  and stay unknown. Bands measured on 341 PGP-HMS 23andMe exports and checked against Illumina's GSA
  and OmniExpress manifests (docs/ROADMAP.md RM4). New columns are additive, nullable; exports
  `ChipBasis`. A 23andMe export too small for any band now carries one `chip unknown` warning.

- Loading a file again no longer touches the files an earlier `Loaded` of it reads, in this process
  or another. `load`'s spill (VCF, Complete Genomics, key=value) is a generation per content key under
  `frames/<facet_id>-<SCHEMA_VERSION>/`, like the derived steps': a reload sinks as before, finds the
  same bytes and keeps the first files. Before, it sank over `calls.parquet` and `blocks.parquet` in
  place. The manifest carries `SPILL_LAYOUT` 2, so the next `load` sweeps every load spill written
  before. The Complete Genomics and key=value loaders' working copy of the decompressed payload
  (`cgi/`, `keyvalue/`, a whole genome) is now an indexed entry (kind `work_copy`) under a lock: two
  loads of one file no longer write the copy at once, the copy goes even when a load fails, and
  `clear_cache(source)` removes a copy a killed load left, with the file's spills. Their spills had
  no manifest at all before, so `clear_cache(source)` missed them.

- `liftover` run again no longer breaks the `Lifted` an earlier run returned. It spills like the other
  derived steps: a generation per content key under `frames/<facet_id>-<SCHEMA_VERSION>/` (kind
  `lift_spill`, with a manifest naming the root source, so `clear_cache(source)` removes it), reused
  with its warnings and reasons when the same input comes again, a second one for other rows. Before,
  each run removed and rewrote `frames/<facet_id>-<SCHEMA_VERSION>-lift/`, which the index did not
  see at all; those old directories are swept by the next `liftover`.

- Schema 0.0.9: `facets.variant_classes`, `content_filter`, `content_filter_basis` (a genome file that
  kept one variant class is still `wgs`, but absence reads as reference only for the classes it carries;
  `absence_is_reference` answers it for consumers).

- A VCF facet now says which variant classes its rows carry and whether it was cut down to one:
  `facets.variant_classes` counts the ALT alleles per class (`snv`, `mnv`, `indel`, `sv`), and
  `content_filter` (`snv_only`, `indel_only`, `sv_only`) with `content_filter_basis` (`rows`,
  `stated`, `file_name`) names the cut. The rows decide first, then a bcftools or GATK SelectVariants
  command line in the header, then the file name's words (`.snp.`, `.indel.`, `.sv.`); a weaker piece
  that disagrees is a warning. The `.snp.` half of a split genome stays `callset_type = wgs` with
  `absence_means = weak_reference`, and the new public `absence_is_reference(facet_row, variant_class,
  force=False)` answers `True` or `None` (never `False`): `None` for a class the facet does not carry
  or that a filter cut, and for the kept class of a filtered facet unless `force=True`. Consumers that
  restore hom-ref from absence (just-prs, just-dna-lite) can gate on it; before, an SNV-only genome's
  absences read as weak reference for indels too. Three additive facet columns; the schema version
  is left for the merge.

- Running `rejoin_split`, `resolve_ref`, `normalize` or `mint_vrs_ids` again on a facet no longer
  breaks the frame an earlier run returned. Each run stages its spill and commits it as a generation
  named by the content it came from: the same input again reuses it (warnings included) and writes
  nothing, other rows under the same `facet_id` get a generation of their own, and two processes on
  one facet wait on the entry's lock and share one generation. Before, a second run removed and
  rewrote the files, and the first frame's next `collect` failed (`Invalid thrift`) when the rows
  differed or another process was mid-write. The derived spills' manifests carry `SPILL_LAYOUT` 2, so
  the next run of each step sweeps the entries written the old way. `load`'s own spill is unchanged.

- `normalize` drops `<*>` (and `<NON_REF>`) from the ALTs it splits: DeepVariant's variant records,
  `A>G,<*>`, become plain biallelic rows (no split flag) with `ad` and `gl` sliced exactly, and are
  then left-aligned like any other. Sites with two or more concrete ALTs beside `<*>` split as before,
  each row `split_signal = marker`. A site whose genotype calls `<*>`, and sites holding another
  symbolic allele, stay as written, counted. Before, every site holding `<*>` was left multi-allelic.

- `normalize` judges a duplicate on what the row states: the columns a move clears (`source_ref`,
  `ref_check`, `source_gt`, the VRS ids) no longer make two rows differ, so an indel the source wrote
  twice, once already left-aligned, with the same genotype and evidence, is one row (the unmoved one)
  rather than a reported conflict. Rows of one allele with other genotypes, evidence, filters or ids
  are all kept, with the warning, as before.

- A deletion written as ALT `-` (F12, about 8,080 rows in each of five PGP-HMS uploads) is now read as
  an unanchored deletion of the REF bases: the loader keeps it verbatim and counts it, `normalize`
  anchors it on the base before once REF has matched and then left-aligns it, and `write_vcf` refuses
  any ALT that is no VCF allele as `alt_not_an_allele` (a new `UnwritableRowsError` reason). Before,
  `write_vcf` wrote `-` and htslib refused the file. `NORMALIZE_VERSION` is now 2, which changes every
  normalized `facet_id`; the one bump also covers the dedup and `<*>` changes of the same day. No
  schema version change.

- `load` reads `write_vcf`'s own `INFO/JUST_VCF_SPLIT` back as a split marker: those rows get
  `split_signal = marker` and the facet's `split_marker` names the key, so a normalized facet written
  and reloaded keeps its split rows flagged and `rejoin_split` joins them again. Before, the tag was
  dropped as an unknown INFO key and the loader's patterns flagged some of the rows as `slot_pattern`.
  `writing.SPLIT_INFO_KEY` now lives in `loaders.vcf` (still importable from `writing`). No schema
  version change.

- PL now loads as the Float32 nearest `-PL/10`, divided in Float64 and rounded once, so a PL file and a
  GL file stating one likelihood compare equal on `gl` (F11). Complete Genomics' phred-unit GL is
  divided the same way. This changes `gl` by one Float32 step on some entries of files that already
  load. No schema version change (a rule change, no column).

- Cache eviction (RM268). Every cache entry now has a manifest beside it (`<name>.json`: kind, version
  keys, the root source's sha256 and path, the facet it holds and its parent, size, created and last
  used, ISO-8601 UTC) and a lock file its writer holds while it writes. `load` and each derived step
  (`rejoin_split`, `resolve_ref`, `normalize`, `mint_vrs_ids`) first remove the entries of their own
  kind an older version wrote, logging the bytes freed. New `clear_cache(source=None, older_than=None,
  dry_run=False)` removes every entry derived from a source (named by path, or by sha256 once the file
  is gone; derived spills included) or unused for longer than a duration, skips an entry being
  written, never removes an entry older than the index, and never touches the reference store; it
  returns a `CacheClearReport`. A manifest a newer version wrote is kept as unknown origin, never a
  reason for `load` to fail. Removing an entry a live `Loaded` reads breaks its next `collect`.
  `REWRITE_VERSION` 6 → 7, so every copy without a manifest is known stale and swept: the first load
  of each file after upgrading rewrites its copy once. Rules in docs/SCHEMA.md ("The cache under the
  lazy frames"). Measured on three PGP-HMS VCFs in a scratch cache: 4 entries, 48.1 MB; an old-version
  orphan of 34.8 MB was swept by the next load; `clear_cache(source)` removed one file's 2 entries,
  10.2 MB. Minor: new exports (`clear_cache`, `CacheClearReport`, `CacheEntryInfo`).

- Liftover as a derived facet (RM6, third slice): `liftover(loaded, chain, reference)` lifts a facet
  `resolve_ref` has read to another assembly through a UCSC chain file (`read_chain`, plain or gzipped)
  and returns a `Lifted`: the derived facet (`relation = liftover_to`, the Cat-VRS term) and a report
  with every parent row's target or its reason for staying behind. The chain's contig sizes are checked
  against both collections first (a primary contig of another size refuses it). A row's REF span must
  lie in one ungapped block of one chain; REF is read from the target, never carried over; minus-strand
  blocks reverse-complement the alleles; a target REF equal to an ALT swaps the two and re-indexes the
  genotype, one equal to no allele leaves the row unlifted. Indels on minus-strand blocks, symbolic
  alleles, pre-split rows and blocks are not lifted yet, each counted. Schema 0.0.8:
  `facets.derivation_inputs` names the chain by file name and sha256 (additive; spills from 0.0.7 are
  not reused). Minor: new exports (`liftover`, `read_chain`, `Lifted`, `Chain`).

- New `sex_chromosome_evidence(loaded)` (RM269): for each facet, what its calls say about X and Y, and
  an estimate of the karyotype. It measures GT ploidy as written per group (autosomes, non-PAR X,
  non-PAR Y, PAR, MT), the het share of non-PAR X calls written diploid with their AD allele balance,
  and the median DP of ALT calls on non-PAR X and on the X-degenerate Y (from GIAB v3.6
  stratifications, carried in `assets/`) over chr20's. It answers `x_copies` (one, two or more) and
  `y_present` (true, or unknown: call-site depth cannot show a Y absent), and from them a GA4GH
  Phenopackets `KaryotypicSex` value (`XY`, `XXY`, or `UNKNOWN_KARYOTYPE` with a reason), on GRCh37
  and GRCh38 whole-genome facets only; `XX` and `XO` wait for a coverage facet. X thresholds sit in the
  middle of the gaps the lead measured on 16 local genomes; checked on 27 PGP-HMS VCFs with
  self-reported sex, where every labelled man with a decided answer read `XY` and no woman read a Y
  (table in docs/ROADMAP.md RM269). A karyotype, not a sex, estimated from variant calls; not a
  cytogenetic result. Haploid genotypes and `ploidy_statements` are carried as the caller's assertion
  and never counted. Computed, not stored: no schema change. Minor: new exports
  (`sex_chromosome_evidence`, `SexChromosomeEvidence`, `KaryotypicSex`, `XCopies`).

- Normalization as a derived facet (RM6, second slice): `normalize(loaded, reference)` splits
  multi-allelic sites one row per ALT (the other ALT written `.`, each row `split_signal = marker`),
  left-aligns and trims indels whose REF matched the reference, drops exact duplicates (counted), keeps
  conflicting rows side by side with a warning, and sorts. `ad` is sliced, `gl` sliced only where the
  genotype holds no other ALT, `gp` withheld on split rows. Relation `normalized`; rules in
  docs/SCHEMA.md ("Normalizing"); no schema version change. Agrees with `bcftools norm -m-any
  --multi-overlaps . -f` on a synthetic file (sites, genotypes, AD, the GL it keeps), except that it
  drops the exact duplicates bcftools keeps. `rejoin_split` now leaves a group holding a row with no
  `source_ref` as written instead of failing on it. On six PGP-HMS uploads, chromosome 22: 235,911 of
  236,425 rows as bcftools writes them, the rest pre-split input left for `rejoin_split`. New opt-in
  test variable `JUST_VCF_TEST_REFERENCE_DIR` (`.env.template`). Found on the way: F11 (PL to `gl` one
  float step off) and F12 (uploads writing a deletion as ALT `-`).

- A symbolic SV's `end_pos` now reads INFO END: `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` and their subtypes
  end at END where the record gives one, else at POS + |SVLEN|, as SCHEMA.md's `end_pos` rule now says.
  Before, END was ignored there, so an SV with END and no SVLEN (a caller that writes none, and
  `write_vcf`'s own output) got `end_pos = pos`. An SVLEN declared `Number=1` is read too. This changes
  values on files that already load. END and SVLEN that disagree, and an END that is not read (`<INS>`,
  breakends, Delly's `<TRA>`), are counted in warnings. The per-row Python call that read SVLEN is now a
  Polars expression. No schema version change (a rule change, no column).

- GP within [0, 1] that does not sum to 1 on every row is now read as probabilities under a VCF 4.3+
  header, which defines GP so, with the rows counted in a warning (F10). Before, it was withheld as
  ambiguous, so just-vcf lost `gp` reloading its own `write_vcf` output of a phred GP. This changes
  values on files that already load: such 4.3+ files now get `gp`, and `source_alleles` on those rows.
  A 4.2 or older header, or none, still withholds it; a header without a version no longer counts as
  4.3 for the warnings. No schema version change (a rule change, no column).

- F9 closed after dogfooding on 153 PGP-HMS array exports: the row inference's floor is 60%, not 70%
  (FTDNA's X-only exports fit their build at 66.5–84.3%, every wrong build stays at or below 33.4%),
  and a VCF facet is not scored by its rows, so its refusal reads as before. F13 opened: an FTDNA
  export with part of its probes on the minus strand.

- A reference whose contig 1 is 247,249,719 bases is labelled `GRCh36`, so build-36 exports (23andMe
  v36, deCODEme) resolve against UCSC hg18 (where to get it: RM3). Like `GRCh37`, the label leaves an
  array's MT unread.

- `resolve_ref` infers an array's build from its own rows when the facet states none (F9): the share
  of sampled SNV rows whose genotype carries each collection's reference base names the build, with
  basis `inferred` and the scores in a warning, or the facet is refused with the scores. No column
  changed.

- VRS allele ids (RM271): `mint_vrs_ids(loaded, reference)` fills `calls.vrs_allele_ids` after
  `resolve_ref`, one VRS 2.x id per slot of `[ref] + alts`, equal to vrs-python's on every kind of
  allele tested and on 19,000 real PGP-HMS alleles; `vrs_withheld(calls)` says why an id is missing.
  Substitutions now wait for REF to be read, like indels (SCHEMA.md; no version bump, no column
  changed). vrs-python joins the dev dependencies as the test oracle.

- Schema 0.0.7 (RM3): `facets.ref_seqcol_digest` is new; `resolve_ref` fills `ref`, `ref_check`, and an
  array row's `alts` and `gt` from a reference.

- The CGI convergence tests (opt-in, PGP-HMS): one assembly's `var` and `masterVarBeta` give the same
  blocks and sites, and its `var` and `vcfBeta` agree on 4,138,184 sites, with 27,505 partial calls
  vcfBeta writes `.`, 356,513 loci vcfBeta writes as no-calls, and 1,665 (0.04%) left where vcfBeta
  joins neighbouring loci. vcfBeta covers every base `var` does not call reference: its silence is a
  reference call. `vcf_cgi` still says `absence_means = blocks`; the value that should replace it is
  open (RM2). The comparison found masterVarBeta writing two no-called stretches as `??`; it is now
  read as one `?`, as `var` joins them, so both files give the same blocks.

- Complete Genomics' native callsets load (RM2): `cgi_var` and `cgi_master_var` become one facet each,
  caller `CGAPipeline` at the file's `#SOFTWARE_VERSION`, `sample` its `#ASSEMBLY_ID`, `absence_means
  = blocks`, `callset_type = wgs` where `#TITLE` says whole-genome sequencing. Uniform loci become
  `ref` and `no_call` blocks; a variant locus becomes one call, its haplotypes joined from `var`'s
  sub-rows or read from `masterVarBeta`'s two allele columns. Indels stay unpadded (CGI writes no
  anchor base and REF only comes from the sequence): a deleted allele is `""`, and an insertion point
  sits at the base before it with `end_pos` null and `source_ref = ""`. Partial calls (`?A`) are kept
  verbatim; `phased`, `gl` and `gq` stay null (the allele scores are no likelihood, and `hapLink` is
  not read). No column changes, so `SCHEMA_VERSION` is unchanged.

- `just_vcf.table_samples(path)` lists the sample ids of a genotype table with a sample column (an
  Illumina Final Report of several samples, Color) in the order they first appear, the table
  counterpart of `vcf_samples`; `[]` for a table format without one. The refusal of a several-sample
  table now names it.

- `freebayes_varscan2_keyvalue` loads (RM2, SCHEMA Decision 8): PGP's `-orig` key=value table
  becomes one `caller_split` facet per caller, rows where that caller's genotype is not `NULL`, with
  `gt` over `[REF] + ALT`, the genotype text in `source_gt` and the caller's total depth in `dp`. Its
  VarScan2 facet keeps the genotype at sites both callers found, which a one-column merge gives to
  freeBayes. On the one pair on disk the table is a subset of its merge (2.04M of 5.30M rows, every
  chromosome, the gene-dense ones most): its freeBayes rows all match the merge's, and its VarScan2
  rows agree with the merge's wherever both have one. `callset_type` is inferred from the rows as for a
  VCF (RM4); that table's spread fits no class, so its facets say `absence_means = unknown`.

- Schema 0.0.6 (RM2's VCF side): `facets.ploidy_statements` is new, and the caller, its version, the
  vendor and the phasing method are filled from VCF headers. `REWRITE_VERSION` 6 and the schema bump
  orphan earlier cache entries (RM268).

- Privé's worldwide reference (RM5): `just_vcf.ancestry.build_prive_reference` joins the two public
  figshare files (group frequencies and 16 PC loadings, GRCh37) into one parquet, and
  `prive_proportions(loaded, reference_dir)` gives a facet's proportions over the 21 groups with
  block-bootstrap standard errors (200 blocks, 100 resamples, seeded). Ported from just-prs
  `ancestry/prive.py` (docs/PROVENANCE.md); a facet not on GRCh37 is unknown with a reason rather than
  lifted. On PGP-HMS data: a DRAGEN GRCh37 genome used 5,814,017 of 5,816,590 sites (3,426,634 of them
  absences read as reference) in 13 s, a 23andMe build 37 export 888,688; largest standard error 0.016
  in both. Which panels work, and how they were checked: docs/ANCESTRY_PANELS.md. New opt-in test
  variable `JUST_VCF_ANCESTRY_DIR` (`.env.template`). No schema change.

- Population inference behind the `[ancestry]` extra (RM5): `just_vcf.ancestry.infer_ancestry(loaded,
  panel_dir, panel)` places a facet on a reference-PCA panel (FRAPOSA's shrinkage-corrected projection,
  then a 20-neighbour vote and PC-centroid proportions), and `consensus` combines estimates over the five
  continental groups. Ported from just-prs `ancestry/` without its `PRSCatalog` wrappers or Hugging Face
  pull; a panel is a local directory, and one just-prs built reads unchanged (docs/PROVENANCE.md). The
  answer is an `AncestryEstimate`: the leading group, the vote, its margin, proportions and how many
  panel sites it rests on, split into observed and absent-read-as-reference; or None with a reason
  (`assembly_unknown`, `assembly_mismatch`, `panel_missing`, `too_few_sites`). The facet's own
  `assembly_label` picks the panel's assembly, and its `absence_means` decides whether an absent site
  is homozygous reference (`weak_reference`, or inside a `ref` block) or unknown; a no-call is never 0.
  `just_vcf` itself does not import it, so the core still imports without numpy. No schema change.

- `write_vcf(loaded, path)` writes a facet back out as a single-sample VCF 4.3, BGZF by default (RM6,
  first slice; new exports `write_vcf`, `VcfWritten`, `ContigNames`, `UnwritableRowsError`,
  `UnsortedRowsError`). It keeps GT with its per-haplotype phasing, GQ, DP, AD, GL, GP, DS, FT and PS,
  listing per row only the keys that row has; declares every FILTER, INFO and FORMAT key it writes;
  names the facet, its source digest and this package's version in the header, never the source
  path. REF is `ref`, else what the file wrote, never the genotype: a row with neither (an array before
  RM3), a REF mismatch, or no ALTs is refused with a count per reason, or skipped and counted with
  `resolved_only=True`. Rows RM270 flagged as split are written as held, tagged `INFO/JUST_VCF_SPLIT`
  and counted; blocks are counted and not written (a gVCF block needs a REF base the blocks frame does
  not hold before RM3). Contigs as stored, `chr`-prefixed (`MT` → `chrM`), or as the source spelled
  them. Two writes of the same frames give the same bytes. Round trips through `load`: a PGP-HMS VCF
  upload (956,064 calls) and a local DeepVariant genome (6,436,476 calls) came back with 0 key
  mismatches; htslib reads both outputs record for record, and the genome's output, reloaded and
  written again, gives the same body byte for byte. The PGP-HMS file's GP did not come back (F10).
  Minor: new functions and types only.

- Schema 0.0.5 (RM4): `facets.sorted_name_length_pairs_digest` is new, and VCF facets now fill
  `assembly_label` (basis `inferred`), `callset_type` and `absence_means` where the evidence settles them.
  Every earlier frame spill in the cache is orphaned by the version bump (RM268).

- A VCF facet now gets `callset_type` (RM4): `wgs`, `wes`, `panel` or `imputed` from the spread of
  its calls and its header, ported from just-dna-lite `detect_callset_scope` (docs/PROVENANCE.md),
  and null wherever the evidence falls between classes. `absence_means` follows: `weak_reference`
  for `wgs` without blocks, `blocks` wherever blocks exist, `unknown` otherwise. Before, every VCF
  facet without blocks said `unknown`, so a whole-genome VCF's facet changes value here (minor: no
  column changes). On PGP-HMS uploads: four Genos exome VCFs read `wes` (44,020–44,796 sites, 13.6%
  breadth, against the 75% a genome needs); DRAGEN genomes split SNV-only read `wgs` (3.46M and
  3.84M sites, 92–93% breadth) and `weak_reference`; two Gencove files (`##source=loimpute`) and a
  minimac upload (INFO R2, ER2) read `imputed`; a five-sample DELLY SV merge, an array-derived VCF of
  542,266 sites, an indel-only DRAGEN split (958,046 sites), a smaller SNV-only upload (831,137
  sites) and an all-sites file of the sex chromosomes stay unknown.

- A VCF facet's `assembly_label` is inferred from its `##contig` lengths when the header states no
  build (RM4): three or more primary chromosomes must match one of GRCh37, GRCh38 or T2T-CHM13 and
  none may match another or none, else it stays null. A stated label is never replaced; a header whose
  lengths disagree with it, or match two assemblies, gets a warning with the counts. New facet column
  `sorted_name_length_pairs_digest`: the seqcol attribute digest of the header's contig names and
  lengths, checked against refget's compliance vectors. `seqcol_digest` stays null, because its
  top-level digest needs per-sequence digests no header carries (docs/SCHEMA.md). Minor: one new
  nullable column; facet ids do not change.

- `load` reads eight more genotype tables (RM2), through a new loader driven by each format's spec:
  `ancestrydna`, `ftdna`, `ftdna_space`, `rsid_result_csv` (where MyHeritage exports land),
  `color_genotypes`, `decodeme`, `genos` and `illumina_final_report`. 18 of the 39 declared formats
  now load. Columns are found by name; a file whose columns lack what its format needs is refused
  with the new `TableLayoutError` (exported), for instance a Final Report with only Forward or Design
  alleles, which need the chip manifest to reach the plus strand. `load(sample=…)` also picks one
  sample of a table with a sample column (a Final Report, Color), and refuses several samples with
  no choice, as for a VCF. No REF is written; an absent site means unknown. AncestryDNA's doubled
  letters on haploid sites stay two alleles, the vendor's convention. Color's 0-based positions are
  shifted by one and its build read from the rows; deCODEme's `-` strand rows are complemented in
  `gt_alleles` (`source_gt` keeps the letters) and its build comes from the info member of its zip;
  Genos insertion sites sit at the base before them with `end_pos` null until RM3. Rows on
  chromosome 0, a column line repeated inside the file and unreadable genotypes are each one counted
  warning. Columns not carried are listed in `facets.dropped_fields` by their file names.
  `FormatSpec` gains `HeaderMode.SECTION` and a `section` field (the Final Report's `[Data]`). Minor:
  new formats, a new exception and a new spec field; nothing that loaded before changes. Measured on
  the PGP-HMS copy: 41 AncestryDNA, 103 FTDNA (7 of them two exports joined), 2 FTDNA space-separated,
  4 deCODEme (build 36 from the zip), 4 Genos, 1 Color and 1 RSID/RESULT table load with no error; of
  the 2 Final Reports, the GSA one loads (665,604 calls) and the Forward/Design one is refused.

- A CGI no-called span written with a haploid `.` (male X and Y) now goes to `blocks` like `./.`.
  polars-bio 0.36 returns a haploid `.` GT as null, so these 139,310 records of a PGP-HMS vcfBeta had
  stayed in `calls` with no genotype at all. The same polars-bio behaviour makes a haploid `.` in any
  VCF load with `gt`, `gt_alleles` and `source_gt` null rather than one null haplotype (open).

- `load` reads PGP-HMS's freeBayes+VarScan2 merges (`vcf_freebayes_varscan2`, RM2) as two facets in
  one `Loaded`, one per caller (SCHEMA Decision 8), each with `relation = caller_split` and its caller
  and version. A row goes to a caller when INFO/SF lists its index. In the one-column layout most PGP
  merges have, the VarScan2 facet holds only the sites VarScan2 alone found, and a warning counts the
  shared sites whose VarScan2 genotype the merge dropped. A `Loaded` can now hold several facets:
  `facets` has a row each, and `calls` and `blocks` run facet by facet in `facet_id` order. Not done:
  reading VarScan2's genotypes back from the `-orig` key=value table, which has no loader.

- `load` reads Complete Genomics' VCF (`vcf_cgi`, RM2). Its `<CGA_NOCALL>` spans and its ALT `.`
  records with no allele called go to `blocks` as `no_call` (to END, or over REF); its `<CGA_CNVWIN>`
  copy-number windows are left out with a count; half-calls keep their called allele. GL is read in
  phred units (gl = GL / 10) wherever the header names CGAPipeline: in every one of 126,604 rows with
  GQ in a PGP-HMS vcfBeta, GQ was the gap between the two best GL values. CGI's AD (`Number=2`, per GT
  slot) is not carried. The rules follow the declared alleles, so a CGI VCF that lost its `##center`
  line and sniffs as `vcf` loads the same way.

- A VCF's `ad`, `gl` and `gp` are now withheld where they cannot be indexed over the row's alleles:
  a row whose AD is not one value per allele, or whose PL, GL, GP or PP is not one per genotype of its
  ploidy, gets null there, with one warning per key and a count. A key declared with a fixed count
  (VarScan2's AD, `Number=1`, the ALT depth; CGI's AD, `Number=2`, reads per GT slot) is not carried
  and is listed in `dropped_fields`. Found loading the PGP-HMS `vcf_no_meta` file, where 141,814
  VarScan2 rows had put their ALT depth into `ad` as if it were per allele. Files whose vectors fit
  are unchanged.

- `load` reads `vcf_no_meta`, a VCF body under a bare `#CHROM` line (RM2). The loader synthesises
  `##fileformat` and declares the carried keys the rows use; `vcf_version` stays null. For every VCF,
  an undeclared INFO `END` or `SVLEN` is now declared too, so a block whose header forgot END keeps
  its extent instead of ending at POS, and `dropped_fields` also lists the keys the first 1,000 rows use
  without a declaration (polars-bio drops those unread, P1). Cached rewrites are made once more
  (`REWRITE_VERSION` 6). Dogfooded on the one PGP-HMS `vcf_no_meta` file (a freeBayes+VarScan2 merge
  stripped of its meta lines): 7,123,137 calls in 236 s over the SMB share; its INFO/SF split by
  caller is not applied (no `##sourceFiles` line says which index is which caller).

- `load` reads BCF (`bcf`, RM2). polars-bio reads the records; just-vcf reads the header out of the
  binary layout itself, and the first record's contig and position to check polars-bio's coordinates,
  as it does for text. polars-bio takes BCF only from a path named `.bcf`, so a BCF under another name
  or inside an archive is read from a copy in `JUST_VCF_CACHE_DIR`. Rows equal those of the same file
  as text VCF, except `source_gt`, which stays null: a BCF wrote no genotype text. Tested on BCFs
  written by pysam; no real BCF is on disk.

- A loaded VCF's facet now says who made it, from its header alone (RM2's `source` detector,
  `just_vcf/source.py`): `vendor` (the party the header names as delivering the file), `caller` and
  `caller_version` (the program that wrote the genotypes: GATK HaplotypeCaller or UnifiedGenotyper,
  DRAGEN, DeepVariant, freeBayes, VarScan2, CGAPipeline, Isaac/starling, CASAVA, Platypus, Manta,
  aengine, bcftools call, loimpute, Minimac), every row of RM2's header-evidence table plus
  `##bcftools_callVersion`. Tools that only touched the file (SelectVariants, ApplyVQSR, bcftools view)
  are not caller evidence. Two callers in one header leave `caller` null with one warning naming both;
  a `vcf-merge` of callers is not a conflict. Where the header says the content is array or imputed
  genotypes (Illumina GenotypingToVCF, the Open Humans and DNA.Land 23andMe conversions, Gencove,
  Minimac, Genes for Good), `callset_type` is `array` or `imputed`; nothing else sets it yet (RM4).
  `phasing_method` is filled from `##eagleVersion`. New facet column `ploidy_statements` (RM269 half
  1): the header's ploidy lines verbatim (`##referenceSexKaryotype=XY`, GATK `sample_ploidy=2`,
  `bcftools call --ploidy GRCh38`), with no vocabulary. Schema change: one new nullable column, minor.
  Checked against the 233 PGP-HMS pipeline VCF headers (CGI and freeBayes+VarScan2): every one names
  its caller, none conflicts.

- `resolve_ref(loaded, reference)` (RM3, charter 10) reads REF from the facet's assembly sequence,
  held in a gtars refget store (`ReferenceStore`; a FASTA, plain or gzipped, is added to the store at
  `JUST_VCF_REFERENCE_DIR` once). A VCF row gets `ref` over its `source_ref` span and `ref_check`
  `match` or `mismatch`; an array row gets `ref` from the reference, `alts` from its genotype's
  non-REF alleles (sorted) and `gt` into `[ref] + alts`. REF is never taken from the genotype. Before
  any base is read, each contig is matched with the reference by its stated length and md5, or, for
  arrays, by assembly label; a primary contig of another length refuses the facet
  (`ReferenceMismatchError`), and any other unmatched contig (hg19's chrM against GRCh37's MT) is left
  unread, counted in the warnings. I/D codes, no-calls and spans past a contig's end stay unread too.
  `chr`-prefixed and plain names meet through `canonical_chrom`. The facet keeps its id and gains
  `facets.ref_seqcol_digest` (schema 0.0.7: one new nullable column). Minor.

- A sites-only VCF (no FORMAT column, no sample) is refused by `load` with the new `NoSampleError`
  (exported), instead of failing inside the parquet spill with a polars conversion error (F8). Minor:
  a new exception; nothing that loaded before changes, facet ids included.

- The kit's scripts are named by their new names since kit v0.1.86 (`bin/py.sh`, `bin/move-to-tag.py`,
  `bin/claim.sh`) in `CLAUDE.md`, the seat texts, the inbox headers and the tooling seat's issues watcher.
  The old names still work as symlinks in the kit. The pin is at v0.1.87.

- `rejoin_split(loaded)` (RM270 D, the person's choice on desk #45) re-joins the rows a pre-split VCF
  wrote one per ALT into one site each, as a derived facet (`relation = split_rejoined`; the parent is
  untouched). It works from the rows alone, with no FASTA and no reads, so it gives back the genotype
  (`gt`, `gt_alleles`) and withholds the likelihood vectors (`gl`, `gp`, `ad`, `gq`), which split rows
  cannot rebuild. ALTs come out sorted by allele string. A position it cannot read as one site stays
  as written, its rows still flagged, with a warning per reason. Tested against the unsplit form of the
  same synthetic sites, and on a real genome: its 89,855 multi-allelic records split the bcftools way
  (185,402 rows), loaded and re-joined, gave back every one of the 88,713 sites carrying an ALT,
  matching the unsplit file; the 1,142 split hom-ref or no-call sites stay as two rows, correctly
  unflagged. 23 s on that 6.4M-call genome; with nothing flagged it passes every row through. Not run:
  a file split by bcftools itself, or by Hail or GATK. RM270 moves to the roadmap history; RM6 keeps
  its rule that its own split output writes `.` for the other ALT.

- A filter on a loaded VCF's `calls` that had split-flagged rows ran about 20 times slower than a full
  collect (169 s against 8.5 s on a real genome split one row per ALT), because the flagged positions
  were joined below the per-contig sort, which kept the filter from reaching the parquet scan. They
  join above it now, and not at all when nothing is flagged. A file with nothing flagged was not
  affected (1.7 s against 1.5 s for the same filter).

- The triage commands name `$BLUEPRINTS_KIT`, which the seats kit's session-start hook exports from kit
  v0.1.78 (kit #96), instead of a `$KIT` each session had to find by hand.

- The triage runbook, `docs/CONSUMER_TRIAGE_LOOP.md`, now points at the seats kit's `LOOP.md` (v0.1.77)
  instead of the frozen gist, and keeps only the local parameters, the intake routes and the legality
  rules. The inbox header pins the next id again (S3), for a reporter who cannot run the kit's `--next`.

- The triage seat has a second watcher, the kit's `watch-remote.sh --path docs/FEEDBACK.md`, for a report
  committed and pushed from elsewhere, which the inbox watcher cannot see once the file matches HEAD.

- The triage loop runs the seats kit's scripts (`classes/triage/` from kit v0.1.77) instead of copies in
  `scripts/`. `triage-state.py`, `triage-archive.py`, `item-next.py` and `tests/test_item_next.py` are
  gone; the kit's versions gave the same ledger, the same next `S` id and the same next `RM` id on this
  clone's documents. The commands now read `sh "$KIT/bin/py" "$KIT/classes/triage/<script>"`, with
  `$KIT` the pinned kit copy (`CLAUDE.md` §8). The kit's `item-next.py` also counts an id mentioned in a
  changelog as taken.

- Schema 0.0.4 (RM270, from S2): a VCF row that looks like one record of a multi-allelic site written one
  row per ALT gets `calls.split_signal` (`marker`, `slot_pattern` or `all_zero_beside_alt`), the
  file gets `facets.split_marker` when vt's `OLD_MULTIALLELIC` or a bcftools `--old-rec-tag` key tagged
  a record, and each signal is one warning with its count. In such a row a `0` can mean another ALT,
  and `gt_alleles` still reads it as REF: no value changed. Whether to withhold those `0`s is on the
  person's desk (#45). Measured: no signal on four unsplit WGS VCFs (22.2 million calls) or on two
  unsplit gVCFs. Not run: a real split file (only synthetic ones). The patterns are read from the
  parquet spill, about 1.2 s on a 30 s load of 6.4 million calls; a second parse of the VCF had cost
  12 to 17 s. A cached copy is rewritten once (`REWRITE_VERSION` 5),
  since the copy made for a refused header now keeps the marker keys.

- The clone is on the seats kit v0.1.69, whose `watch-file.sh` asks the remote for its default branch
  (kit #88), so the inbox watcher's command no longer names `--branch main`.

- The inbox watcher is the kit's `drivers/git/watch-file.sh` (kit #76); `scripts/watch-inbox.sh` is
  gone. Its line points at the uncommitted diff rather than naming pending ids, which the pass's
  `triage-state.py --pending` lists anyway, and an item a sibling leaves while no session holds the
  triage seat is now said at the next punch-in, where the old watcher stayed quiet about any edit that
  predated it.

- The pinned polars-bio stack (0.36.0, with datafusion-bio-formats, the noodles and bigtools forks,
  datafusion-bio-functions and OpenDAL at their locked revisions) was audited once for code that sends
  data off the machine, and stamped "no network exfiltration code" in `docs/TRUST.md`. Every network
  request starts from a `scheme://` path the caller passed; just-vcf passes local paths only.

- Triage answered S2 (just-dna-lite: a VCF split one row per ALT reads wrong, since a split row's `0`
  can mean another ALT, not REF). Reproduced: the loader reads such a file the same way, with no
  warning. Filed as RM270, pre-split multi-allelic input; it also binds RM6's split output.

- A report can reach the triage seat as a message: from another session on this machine, or on Zulip
  (`just-vcf/triage`) from a person or a seated repo. The seat files it into `docs/FEEDBACK.md` verbatim
  and answers there. Appending to the inbox stays the main route. `docs/FEEDBACK.md` says how,
  and the runbook has the intake steps.

- Triage answered S1, the first consumer item (just-prs: male X/Y ploidy conventions differ by caller,
  vendor and panel, and nothing records which). Nothing had shipped for it; it is filed as RM269, a
  karyotype finding and the caller's ploidy model, beside RM2's planned source detector.

- `scripts/item-next.py` counts an id as taken only where a heading, a reservation or a tombstone row
  owns it, so a sibling's id quoted in prose no longer sets the maximum (just-dna-format's `RM267`,
  quoted in RM3, made it hand out RM268; RM268 keeps its number). A reservation now lands in its anchor
  section instead of the first bullet list below it. `tests/test_item_next.py` covers both.

- The triage loop no longer syncs from the gist: its algorithm is read at the frozen revision
  `96b69533` through that revision's URL until the seats kit's triage role replaces it.

- The inbox watcher runs under the triage seat (`[seat.triage.watch.inbox]` in `.blueprints.toml`),
  started and stopped with the seat by its watchdog; a settle with nothing pending is dropped, as before. The `UserPromptSubmit` hook, `.claude/settings.json`
  that held it, `scripts/arm-on-prompt.py` and `scripts/wake-on-inbox.sh` are gone.

- The repo runs on the seats kit (`agent-seat-blueprints`, plugin pinned at v0.1.60, local scope): three
  seats, triage, upstream-liaison and a new lead, are taken with `/seats:seat <seat>` and declared in
  `.blueprints.toml`, and `team.toml` lists the people. `docs/TRUST.md`, the trust register, is a
  threat model per source with exfiltration of a private genome as the one threat; `CLAUDE.md` §2
  states its two prohibitions. `docs/seats/README.md`
  drops the old priming line and announce round, which the kit now covers.

- The charter is committed as `docs/CHARTER_DRAFT.md`. While it is a draft it is edited directly, with
  no amendment procedure; it becomes `docs/CHARTER.md` when the user signs it off.

- A triage seat (`docs/seats/TRIAGE.md`) owns the consumer inbox, and `docs/seats/README.md` sets out how
  seats work here. The triage loop is synced to gist revision `96b69533`: `wake-on-inbox.sh` and
  `arm-on-prompt.py` join `scripts/`, and a `UserPromptSubmit` hook in `.claude/settings.json` arms the
  watcher when a prompt cites the seat file.

- The seats pattern and the UPPER_SNAKE doc-name rule went out to the onboarding gist
  (`9b04fb4c`, revision `12382b8e`, 2026-09-30): §3.5, a new §3.8, a triage-seat note in §4, and the
  template.

- Every markdown file under `docs/` is named in UPPER_SNAKE: `dogfooding.md`, `previous_issues.md`,
  `polars-bio-pending-fixes.md` and `seats/upstream-liaison.md` were renamed, and links followed.

- VCF `calls` and `blocks` are spilled to parquet in the cache (`JUST_VCF_CACHE_DIR/frames/`) and read
  back one contig at a time in canonical order, so a sorted load needs the memory of one contig, not of
  the file: 3.6 GB instead of 11.2 GB for a 6.4M-call VCF. `load` now makes that pass itself.

- The loader's cached copy of a VCF polars-bio cannot read in place (bz2, zip, tar, a repaired header) is
  written as BGZF instead of plain text: about a quarter of the size and as fast to read.

- Schema 0.0.3: `gq` is `u16`; Illumina gVCF blocks (`ALT .` with `INFO/END`) go to `blocks`; GP's
  scale is read from values that settle it, whatever the header version says. Found by loading the 124
  PGP-HMS VCFs: 1.5 billion rows, no `end_pos` before `pos`, no genotype index out of range. A cached
  rewrite from older loader code is no longer reused.

- `just_vcf.load` reads single-sample and multi-sample (one sample chosen) VCF and gVCF into `calls` and
  `blocks`: `<NON_REF>` written as `<*>`, records whose ALTs are all `<*>` and whose GT asserts reference
  or nothing go to `blocks`, `end_pos` follows VCF 4.5's END rule, `dp`/`ad` come from FORMAT by
  namespace, GP's scale is checked against the file version, and REF goes to `source_ref` only.
  Headers polars-bio would misread are repaired in a cached copy (`JUST_VCF_CACHE_DIR`). The module is
  `just_vcf.loading` (was `just_vcf.load`, which the function of that name shadowed). `vcf_samples(path)`
  lists a VCF's samples; several samples and no choice raise `MultiSampleError`.

- The VCF loader parses only the FORMAT keys and the sample it carries, and when polars-bio refuses a
  file (a raw backslash in a quoted header value, a malformed value in a field the frames do not carry)
  it reads it again with a header of only the carried keys, and says so in the warnings.

- `just_vcf.load(path)` loads the 23andMe-layout genotype tables (23andMe tab and comma, Living DNA,
  SelfDecode, PLINK `--recode 23`, Genes for Good measured and imputed, and the preamble-less rsid
  tables) into the `facets`, `calls` and `blocks` frames. The genotype text is kept verbatim, no REF is
  written, and rows that do not fit are dropped and counted in `Loaded.warnings`, one line per reason.
  Other formats raise `UnsupportedFormatError`. Over the 503 PGP-HMS files of these formats: no
  errors, 432 million rows. Schema 0.0.2 loosens two "never null" rules the real files broke.

- `just_vcf.open_payload(sniffed)` reopens the payload `sniff` matched, replaying its compression and
  archive layers (nested zips and tar members included), so a loader reads exactly the bytes that were
  recognised.

- `just_vcf.schema` holds the frame contract of docs/SCHEMA.md v0.0.1: the `FACETS`, `CALLS` and
  `BLOCKS` schemas, the closed vocabularies as enums, canonical contig names (`chrM`/`M` → `MT`, array
  codes 23–26, `25` kept as `XY`) and the canonical row order. A test fails when the schema tables in
  the doc and the code disagree.

- `just_vcf.sniff(path)` recognises an input file from its content: it peels gzip/BGZF, bz2, xz, zip
  and tar layers by magic bytes, reads a bounded head and matches a declarative format registry
  (`just_vcf.formats`). The answer says which negative it is when nothing matched: unknown, unreadable
  or not variant data. The build is reported only when the header states it. First formats: 23andMe,
  VCF and BCF. See docs/FORMATS.md.

- VCF dialects that parse differently get their own ids: Complete Genomics `vcf_cgi`, PGP's merged
  `vcf_freebayes_varscan2`, `vcf_no_meta` (a `#CHROM` line without meta lines) and the
  `freebayes_varscan2_keyvalue` table. `##fileformat` may now come after other meta lines, and build
  hints read CGI and common reference file names. gVCF stays `vcf`: whether a file is a gVCF is decided
  from its rows later, since headers mislead both ways.

- Other genotype-bearing tables: Illumina GenomeStudio Final Reports (with and without a column
  line), Oxford `.gen` imputation output, Color variant sets, Illumina Nirvana JSON, GET-Evidence GFF
  (build 36 and b37), FTDNA Big Y, CASAVA SNP and indel tables and SOAPsnp consensus. `sniff` also
  names genetic-genealogy files that hold no positioned calls (Y-STR, Y-SNP panels, the rCRS/RSRS
  table, Genographic reports, ancestry segments) and GenBank ASN.1 submissions.

- Vendor genotype tables: AncestryDNA, Genos, Color genotypes, deCODEme (and its build-stating info
  file), National Geographic Genographic Geno 2.0 (with or without its column line), FamilyTreeDNA in comma and 2010-era space-separated
  layouts, and a neutral `RSID,CHROMOSOME,POSITION,RESULT` fallback for unbranded exports.

- 23andMe-shaped genotype tables: Genes for Good (unphased and imputed), 23andMe (including 2026
  wording and a spreadsheet re-save), Living DNA, SelfDecode, PLINK's 23andMe-style output and the
  Promethease tab-genotype report, plus two shape-only fallbacks for header-stripped and headerless
  rsid tables. `sniff` now normalises CRLF and bare-CR line endings before matching.

- Complete Genomics native files are recognised by `#TYPE` and their `>` header line: `cgi_var`,
  `cgi_master_var` and `cgi_summary`, format versions 1.6 to 2.5. `FormatSpec.header_prefix` names a
  marker on the column-name line.

- `scripts/sniff_corpus.py` sniffs every file under a directory and writes a TSV report with an
  aggregate by outcome and format; it is how the PGP-HMS corpus is checked against the registry.

- `scripts/pgp_participants.py` gathers PGP-HMS data per participant: PGP's own VCFs and Complete
  Genomics deliveries from the public Arvados cluster, plus the person's variant uploads, under
  `participants/<hu>/<source>-<id>/`. Same-person duplicates are fetched once, and the older by-type
  layout is migrated in place.

- `scripts/pgp_leech.py` downloads consented-public PGP-HMS genotype files into
  `$JUST_VCF_SAMPLES_DIR/pgp-hms/<data type>/<participant>/<download id>/`, with a sorted, resumable
  `manifest.jsonl`. It honours the site's 5 s crawl delay.

- gtars and refget join the core, for VRS allele ids and refget seqcol assembly identity.

- Package skeleton: uv library on hatchling, lean core (polars-bio, pydantic, platformdirs, typer,
  python-dotenv) with `[reference]`, `[liftover]` and `[ancestry]` extras.

- House rules (`CLAUDE.md`, charter, doc set) adopted from the repo ruleset gist, and the consumer
  triage loop adopted from its gist.
