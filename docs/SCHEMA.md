# Frame schema: proposal (RM8)

Status: **signed off 2026-09-30 as schema v0.0.1; now v0.0.30.** Every per-format loader (RM2) emits the frames
described below. Pieces found missing while building are added here as they come up, and each change
bumps the schema version (`just_vcf.schema_version` in the frame metadata).

The charter (docs/CHARTER_DRAFT.md) is itself still a draft, so each decision below cites the charter
invariant it leans on. If the charter changes, those decisions are the ones to reopen.

Each decision lists its options with what each one costs, and a recommendation. The recommended
options together make up the "At a glance" section at the end.

## Facts the draft rests on

Probed against polars-bio 0.36 on 2026-09-29 with a synthetic two-row VCF (one multi-allelic SNV, one
gVCF block):

- `pb.scan_vcf` with default options returns **1-based closed** coordinates: `POS=100` gives
  `start=100, end=100`, and a block with `INFO/END=300` gives `start=200, end=300`. The same file through
  `pb.register_vcf` + `pb.sql` returns **0-based half-open** (`start=99`). `scan_vcf` takes
  `use_zero_based`. The loader passes it explicitly and checks it against a known row. It never relies
  on the default.
- Multi-allelic ALT is joined with `|` (`G|T`). FILTER `.` decodes as `""`.
- With one sample, FORMAT fields come out as top-level columns (`GT: str`, `GQ: i32`, `PL: list[i32]`).
  With two or more they come out as one `genotypes` struct of per-sample lists (`GT: list[str]`,
  `PL: list[list[i32]]`). `scan_vcf(samples=[…])` selects samples.
- For an indel, `end = pos + len(REF) - 1`: `ACG>A` at 100 gives `end=102`, `A>ATT` at 200 gives
  `end=200`.
- INFO/FORMAT keys that the header does not declare are dropped silently (polars-bio P1).

More probes on 2026-09-30, after reading VCF 4.5 (hts-specs `VCFv4.5.tex` as of 2026-02-24):

- A 4.5 reference block with FORMAT `LEN=14` at 100 gives `end=113`, which is correct.
- `<DEL>` with `SVLEN=30` at 200 gives `end=229`. The spec's computed END is `POS + SVLEN = 230`,
  because a symbolic SV's POS is the base *before* the event (polars-bio P3).
- A partially phased GT `|0/1/2` comes back as `0/1/2`. The leading phase indicator is dropped, so the
  first allele's phasing is lost (polars-bio P4).
- ALT `.` (a monomorphic reference record) decodes as `""`, the same as FILTER `.`. The `*` allele is
  kept (`C|*`).
- **A column's name does not say its namespace.** When INFO and FORMAT both declare `DP`, INFO/DP is
  `DP` and FORMAT/DP is `fmt_DP`. When only FORMAT declares it, FORMAT/DP is `DP`. So a bare `DP`
  column means the cohort's combined depth in one file and this sample's depth in another.

## Decision 1: row grain

What one row of the calls frame is.

| Option | Cost |
|---|---|
| **A. One row per site, as the source stated it.** `alts` is a list; allele-level values are lists parallel to it | Joins on allele identity need an `explode` first. It matches polars-bio, VCF and `sink_vcf` one to one, and the genotype and likelihood vector stay whole |
| B. One row per allele (split multi-allelics at load) | Joins on VRS ids are direct. But a `1/2` genotype and its six-entry likelihood vector belong to the site, not to either allele, so splitting either duplicates them or rewrites them into per-allele approximations. That is a transformation of the evidence, done before anyone asked for it |
| C. Both, stored | Two copies that can drift |

**Recommendation: A.** The per-allele view is a lazy function over the frame (`explode` on the parallel
lists), not a stored shape. Splitting and left-aligning stay RM6 operations that produce a *derived*
facet (charter 5), not something the loader does silently. Re-joining a file that arrived split one row
per ALT is one too: `rejoin_split` (RM270), under `split_signal` below.

## Decision 2: how the genotype is written

**REF.** Charter 10 allows only a REF read from the facet's assembly sequence. So `ref` stays null
until RM3 has read that sequence, for every input, VCFs included. What the file wrote goes in
`source_ref`, which is null for sources that write none (arrays). RM3 fills `ref` from the sequence and
records the comparison in `ref_check`:

- `not_run`: `source_ref` is there and has not been compared yet;
- `match` and `mismatch`: the outcome. A mismatch keeps both values side by side, and neither is
  overwritten;
- `unstated` (0.0.22, F23): `source_ref` is made only of `N` (any case) where the reference reads a
  base. The source stated no base: DRAGEN's and Canvas's copy-number VCFs write REF `N` on every record,
  since the caller never reads the reference. `ref` is read as for any row; nothing was compared, so it
  is neither `match` (a check that never ran reported as passed) nor `mismatch` (a contradiction the
  source never made). A real base beside an `N` (`AN`, `NA`) states that base and is compared as
  usual. Where the reference reads `N` too (a gap), the letters agree and the row is `match`, as
  before: the id minted there is the one vrs-python mints over `N` bases (RM271);
- null: there is no `source_ref` to compare (arrays).

**Whether the source stated REF** (0.0.27, RM314) is `source_ref_read`, set by the loader on every row:
True where it read a REF from the source (any value: CGI's empty REF of an insertion point and a REF of
only `N` included), False where the source gave none it could read (an array row, and a site table's
row whose REF text is unreadable, in a facet whose other rows state theirs). It says whose alleles the
row holds: the source's, or ones `resolve_ref` derived from the genotype against the reference. Every
step carries it, since `normalize` and `liftover` clear `source_ref` on every row they move: a null
`source_ref` alone says nothing about a moved row. A reader that must tell an array row from a stated
one (`liftover`'s swap and minus strand, `mint_vrs_ids`' array codes, `resolve_ref`'s build inference)
reads the marker (`schema.array_row`); null means not known, which only a store migrated from before
0.0.27 holds ("Store migration"), and there the reader falls back to the rule before it, counted.

What each reader does with `unstated` follows one rule: **a sequence ALT on an `unstated` row is not
read** (`schema.unstated_sequence_alt`). It was spelled against the `N`, not against `ref`, so set
beside the reference's base it would be an allele the source never wrote (`N` → `NAC` read as `C` →
`NAC`). A symbolic ALT (`<DEL>`, `<CN0>`, ...), no ALT, and the REF slot are read as on a `match` row,
with `ref` standing in for the base the source left out. Every copy-number file in hand has only
those (merge audit 13, 2026-10-28, found liftover, the writers and `query` reading the sequence ALT;
`concordance` and `consensus` followed on 2026-10-31, then the graded-evidence readers,
`sex_chromosome_evidence`, the panel-site reading behind relatedness and ancestry, and phase blocks):

- `liftover` lifts it as a `match` row (the target's base is compared with `ref`, read from the
  source assembly; on a plus strand an SV's padding base must still agree, `ref_mismatch_after_lift`),
  unless an ALT is a sequence allele: then it stays behind as `source_ref_unstated`. Lifted, that ALT
  would be compared with the target's base and could swap with it, re-indexing the genotype (`N` → `G`,
  `0/0`, over `A` where the target reads `G`, would become `G` → `A`, `1/1`), and the lifted row,
  whose `ref_check` is null, would mint an id `mint_vrs_ids` withholds on the parent.
  `mismatch` is `source_ref_mismatch`.
- `write_vcf` and `write_vcf_zarr` write it, REF the base `ref` holds, ALTs as written, unless an
  ALT is a sequence allele: that row is unwritable (`ref_unstated`; `resolved_only=True` skips it,
  counted), since `N` → `NAC` written as `C` → `NAC` would load back as a stated `match`. `mismatch`
  is unwritable as `ref_mismatch`. A written row's `gl`, `gp` and `ad` are left out as on any row
  whose `source_alleles` are not the written `[REF] + ALTs` (the source's REF slot is the `N`).
- `mint_vrs_ids` mints the REF slot (the reference's own allele) and withholds every sequence ALT as
  `ref_unstated`: `N` → `NAC` read as `C` → `NAC` would be a delins the source never wrote. A symbolic
  ALT keeps its own reason (`sv_no_vrs_model`).
- `normalize` leaves it as written, counted ("the source REF states no base"): trimming an ALT spelled
  against `N` against the reference's base would rewrite an allele. Of two rows that differ only in
  how the source wrote them, an `unstated` one and a `match` one, the `match` one is kept (2026-11-03,
  `NORMALIZE_VERSION` 10; canonical order put `N` before `T` and kept the `unstated` row).
- `query` never answers from it for a sequence allele, neither `stated` nor `site_genotyped`: its
  sequence ALTs were spelled against the `N`, and a REF the source did not state says nothing about
  which base the site holds. An allele asked at its POS, spelled by it or not, is `overlapping_call`
  (carried unknown); read as stated, `N` → `G` with GT `0/0` would answer `hom_ref` for a base the
  source never named. `counts` by `ref_check` lists it, as does the
  CLI's `check` (`ref_check` counts, `--json` included), which groups by the column. `counts` by
  `variant_class` classes its ALT against `source_ref`, as `facets.variant_classes` counted it at load
  (2026-11-03, written out; it read `ref` before, which `resolve_ref` reads over the `source_ref`'s own
  span, so no count moved: the class reads lengths and letters only). `genotype_class` is a shape of
  the GT indices and reads it as written.
- `resolve_ref` counts it apart in its warning ("… with a source REF of only N, which states no base
  to compare"), never among the mismatches, and never as an IUPAC ambiguity.
- `concordance` compares none of its sequence ALTs: each is counted in `excluded` as `ref_unstated`
  (2026-10-31; before, `N` → `G` was compared as `ref` → `G`, so it met another facet's `T` → `G` as
  a concordance the source never stated). Nor is its genotype read for another facet's allele at its
  position (the `site` key): that allele stays one-sided, `absence = other_alleles`. A symbolic ALT
  of the row, a copy-number call, meets by type and extent as over a stated base.
- `consensus` takes none of its sequence ALTs as a stated allele, and reads its genotype for no other
  facet's allele at its position: that facet is silent there as `ref_unstated` (`CONSENSUS_VERSION`
  5). The row still stands at its position, so the facet's silence is not read by a block or its
  absence rule there: a whole-genome facet would otherwise read zero copies where it wrote a call.
- `genotype_evidence`, `genotype_evidence_at` and `reference_support` grade no genotype on it:
  `grade_basis = ref_unstated`, `confidence_kind = unknown`, no `genotype_index`, alleles, vector or
  confidence, its GP or likelihoods included, which are over `[N] + alts` as much as its GT is
  (2026-10-31; before, `N` → `G` with GT `0/0` was hom-ref, and `reference_support` answered
  reference at a base the source never named, the case `query` already refused). The row still covers
  its position, so `reference_support` answers `call` there (`call_at_position`, or
  `call_spans_position`), never the facet's absence rule; among calls of one span it ranks as one
  stating nothing. `consensus` and the atlas's confidence bands read the same grade (`atlas` takes
  the lowest confidence a facet states at a position, and this row states none); `consensus` already
  read no such row, so its output does not move. Before `resolve_ref` the row's `ref_check` is
  `not_run` and it is graded as written: the rule needs the REF read.
- `sex_chromosome_evidence` (`karyotype.measure`) reads no GT slot on a sequence ALT of it: a row with
  such a slot feeds neither the het share, nor the allele balance, nor the depth line (2026-10-31;
  before, `N` → `G`, `0/1`, on X was a het of two bases the source never named). Its ploidy as written
  still counts, being the caller's statement of how many haplotypes it saw, not an allele. A slot on a
  symbolic ALT counts as any symbolic call does: a called `<DEL>` with GT `0/1` is one more diploid ALT
  call and a het, on `N` → `<DEL>,G` as on `N` → `<DEL>` (2026-11-03; before, the second ALT made the
  whole row count as none). `N` → `<DEL>,G` with `0/2` or `1/2` has a slot on `G` and counts no ALT.
  An array's letter measures read no letter of it either: `N` → `C,G`, `1/2`, from a chip VCF, is
  neither a two-letter base call nor a letter het (2026-11-03), while its call as written still counts
  (`called`, `no_calls`, one letter or two), as its ploidy does. On a facet not yet through
  `resolve_ref` the rule cannot apply (`not_run`).
- `site_genotypes.read_site_genotypes`, the panel-site reading `relatedness` and `ancestry` share,
  reads no genotype from it at a panel site: the row is not usable, and a site whose every row is
  such a row is unknown, `basis = ref_unstated` (2026-10-31; before, `N` → `G`, `1/1`, at a site whose
  effect allele is `G` read two copies, `observed`, as a stated `C` → `G` does, while its `0/1` and
  `0/0` were `unusable` only because the letter `N` is neither panel allele). It is still a row at the
  position, so the facet's absence rule is not read there; a stated row beside it at the same
  position is the one usable row. `ancestry` counts such sites apart (`SiteDosages.n_ref_unstated`,
  `AncestryEstimate.n_sites_ref_unstated`); `relatedness` reads only sites with a count, as it does for
  every unknown. A symbolic ALT is read as before (it is no panel allele, so `unusable`); before
  `resolve_ref` the unstated rule cannot apply (`not_run`), but the REF the row states is still compared
  with the panel's reference allele (`panel_ref_mismatch`, below), and `N` is not it, so such a row is
  unknown there too (RM405; until then it was read as written, two copies).
- `site_genotypes.read_site_genotypes` compares the REF a row states (`ref`, else `source_ref`) with the
  panel's reference allele, and a row that states another one is not usable; a site whose every row is
  such a row is unknown, `basis = panel_ref_mismatch` (RM405, charter invariant 9). The row and the site
  disagree about the reference there, so the row's alleles are not the panel's however they are spelled:
  at an `A` → `AT` panel site a hom-ref deletion row, `AT` → `A` `0/0`, spells both haplotypes `AT`, the
  string of the panel's effect allele, and read as two copies of the panel's insertion until RM405 — the
  opposite of what the row says (its `0/1` read one copy, its `1/1` zero). It is still a row at the
  position, so the facet's absence rule is not read there. Only the spelling is compared: a row spelled
  another way at the same position (the same insertion against one more reference base, a differently
  trimmed allele, a symbolic ALT, a `*`) already named no panel allele and was already unknown, and
  comparing them after normalization would need the reference sequence, which a panel site does not carry.
  A row that states no REF at all (an array export before `resolve_ref`) is read from its haplotype letters
  as before. `ancestry` counts such sites apart (`SiteDosages.n_panel_ref_mismatch`,
  `AncestryEstimate.n_sites_panel_ref_mismatch`, `CountsEstimate.n_sites_panel_ref_mismatch`);
  `relatedness` reads only sites with a count. Where the panel's two alleles and the row's REF are each one
  base the REFs need not agree: a one-base haplotype is the base carried there, whichever allele is called REF. So an
  SNV-only panel's reading is unchanged, a site whose reference allele is not the assembly's included (Privé's
  reference has 252).
- `cis_phased_blocks` takes no slot of it into a block, its REF slot included: the GT indexes
  `[N] + alts`, so a `0` names no base either, as `genotype_evidence` reads it (2026-10-31; before,
  `reference_alleles=True` took the REF slot's minted id, so `N` → `G`, `0|0`, joined both blocks
  stating the reference's base). A slot that would be a member withholds its block `ref_unstated`,
  `withheld_allele` naming it as `gt_alleles` holds it (`N` on the REF slot). By default a REF slot
  joins nothing and the sequence ALT is already withheld (`mint_vrs_ids`), so the default blocks do
  not move. A row with only a symbolic ALT is read as before: its REF slot joins with
  `reference_alleles=True`, and its ALT withholds the block under its own reason (`sv_no_vrs_model`).
  `write_vcf` reads the phase columns, not the blocks, so what it writes does not move.
- `facets.variant_classes` (`callset.variant_class_counts`) cannot keep the rule: it is counted at
  load, before any REF is read, when every row's `ref_check` is `not_run`, and `resolve_ref` keeps the
  count. `N` → `G` counts as the `snv` its lengths make it, a reading that holds whatever base the `N`
  stands for; what it cannot show is that the site varies (over a reference `G` it is no variant). A
  whole-genome facet whose only SNV-shaped rows were spelled against `N` would so read its silence as
  reference for SNVs. No file in hand writes such rows: every copy-number file writes symbolic ALTs
  or none, and its `sv` count is as stated. A recount at `resolve_ref` would change a load-time count
  in a resolve step, and is not made (it counts only a facet load left uncounted, a genotype table,
  whose rows have no source REF, RM301) (`tests/test_unstated_ref.py` pins the count).
- `rejoin_split` leaves a split site as written, counted ("a source REF of only N, which states no
  base"), when a row of it spells a sequence ALT against an `N` (2026-11-03, `REJOIN_VERSION` 6;
  before, on a facet whose REF was read, the joined row took `ref_check = not_run`, which every reader
  reads as written, so its sequence ALTs became readable again, and `resolve_ref` refuses a facet read
  once, so nothing could mark it `unstated` again). On a facet not yet read every row is `not_run` and
  the join is made; `resolve_ref` then compares the joined REF as any other (F34 records what a join
  after `resolve_ref` costs a `match` row).
- No other reader: loaders, `rejoin_split` and `consensus` write `not_run` or null; `liftover` and
  `normalize` null it on a row they move or re-derive (`liftover` moves none with a sequence ALT); the
  facet guard (`tests/test_load_seams.py`) reads `facets` columns only.

A store written before 0.0.22 keeps its rows' `mismatch` on such a REF (the step to 0.0.22 never
rewrites a value; it names the facets holding those rows, "Store migration"), and the facet records
`RESOLVE_VERSION` 12, so the same facet resolved since (13 and later) is another REF state of it.

RM3 never fills `ref` from `source_ref` or the reverse. That would be filling a value from the source
that checks it.

Array exports write no REF at all (charter 10: REF never comes from the genotype), so a VCF-style index
genotype (`0/1`) cannot be assigned to them until RM3 has read REF and derived the alts.

**How RM3 fills these slots (`resolve_ref`).** It returns the same facet, same `facet_id`, with the
slots above filled, and leaves the `Loaded` it was given unchanged. That is not an overwrite in the
charter's sense (invariant 5): every column it writes is one this schema defines as "not read yet"
until the sequence is read (`ref` null, `ref_check = not_run`, an array row's `alts` and `gt` null),
nothing the source wrote is touched, and the result is fixed by the facet and its assembly's
sequence, not by a choice. The same holds for an array's `assembly_label` when the facet stated none
(null is "unknown", and the rows against the sequence settle it, below); a stated label is never
replaced. The alternative, a derived facet (`relation = ref_checked`), was rejected:
every facet would then stay `not_run` for ever and its checked twin would be a second identity for the
same calls. A facet already read is refused rather than read again. Since the id stays, the facet
records the rule that read it: `facets.resolve_version` is the `RESOLVE_VERSION` (0.0.20), so a rule
change that rewrites rows is visible on the facet, and the durable store refuses to take the same
facet in another REF state as `present`. The rows also depend on the chip manifests an array's `I`/`D`
codes and a mixed strand's withheld rows are read with (`JUST_VCF_MANIFESTS_DIR`), which the rule's
version does not fix: `facets.resolve_inputs` (0.0.21) digests the ones that read rows, so the same
array resolved without manifests and then with them is two states too. Rejected: digesting `RESOLVE_VERSION` into the `facet_id`,
as `normalize`, `liftover` and `rejoin_split` digest theirs, which would make every resolved facet the
second identity rejected above.

- A row with `source_ref`: `ref` is the reference over the same span, `pos` to
  `pos + len(source_ref) - 1`. `ref_check` compares case-insensitively (VCF REF bases are), so a
  lowercase `source_ref` matches; a reference ambiguity code against a concrete source base (VCF 4.5
  writes `R` as `A`) is a `mismatch` and counted apart. A mismatch keeps both values.
- An array row whose alleles are all single bases with at least one called: `ref` is the base at
  `pos`; `alts` are the called alleles other than REF, **sorted by allele string** (an array states
  no ALT order, so two files of one chip agree); `gt` indexes `[ref] + alts`, with null for an
  uncalled haplotype. A hom-ref row gets `alts = []`. `ref_check` stays null: there is no source REF.
- A Living DNA row whose genotype is two allele sequences written back to back (`CCA`, bases only, F4;
  the vendor states that encoding, so only `living_dna` facets are split): of every split into two
  pieces that start with the same base (VCF's padding base), keep those where one piece equals the
  reference over its own span from `pos`. Exactly one such split gives `gt_alleles`, in the order
  written; several (a repeat: `AAAA` over `AAA…` fits `A/AAA` and `AA/AA`) or none leave the row as
  loaded. A split row gets `ref`, `alts = [the other allele]`, `gt` and `end_pos` only when exactly one
  of its two alleles equals the reference over its own span: a biallelic site's REF is one of its
  alleles, so the other is ALT (`C/CA` over `CG…`). Where both do (`C/CA` over `CA…`, and every
  deletion, whose one-base ALT always equals the reference: an insertion and a deletion fit alike), or
  the call is homozygous (`CA/CA` shows one of the site's two alleles, so it cannot say whether the
  site is `CA>C`, which makes it hom-ref, or `C>CA`, hom-alt), `ref`, `alts` and `gt` stay null with
  `gt_alleles` set. Not split at all in a facet whose strand is `mixed` (F13). `ref_check` stays null.
  `normalize` aligns and trims a split row that got `ref` like any row whose REF was read (a padded
  MNV `CTA`/`CGA` becomes `T>G` one base on). The split itself never leaves an insertion that could
  move left: its inserted bases would end in the padding base, and the text would then fit a second
  split.
- An array row whose genotype is `I`/`D` codes (23andMe, AncestryDNA, a Final Report: `I` the allele
  with the inserted bases, `D` the one without), on an assembly a configured Illumina manifest maps
  its probes to (RM281, `just_vcf.probes`): matched with a manifest indel probe by an rsid among its
  `ids`, on the same contig. The probe's source sequence names the inserted bases and about 60 bases
  of flank each side; the site is located in the reference by those flanks, within 200 bases of the
  probe's own span around its `MapInfo` (the flanks with the bases between them: the reference
  carries them, a deletion site, `I` is REF; the flanks joined: an insertion site, `D` is REF). Taken
  only when the flanks are found at exactly one place, on the strand the manifest's `SourceStrand`
  gives. The site is then spelled with REF starting at the row's own `pos`, shifted along a repeat
  where the export placed it elsewhere in one: the reference bases from `pos` up to the indel come
  before both alleles, and where there are none both alleles end with the base after the indel (VCF's
  padding base, on the right; `normalize` moves it left as it aligns). A site before `pos` that no
  shift brings there, or more than 64 bases after it, stays unread. The row gets `ref` (read from the
  reference, never from the manifest), `alts` (the called alleles other than REF, as for any array
  row), `gt`, `end_pos`, and `gt_alleles` spelled as the two sequences, so `gt` indexes them like any
  row's; `source_gt` keeps the codes. A row whose rsids name more than one located site, or none, is
  left as loaded, each reason counted. Not affected by `strand_check`: `I` and `D` read the same on
  either strand. `ref_check` stays null. **Gated per chip** (`probes.ID_CALIBRATION`): a vendor's `I`
  is matched with Illumina's by rsid chip-wide only on a chip where that was measured to hold, the
  share of resolved homozygous rows that read hom-ref (`23andme_v5` 98.7%, `ancestrydna_v2` 98.4%,
  PGP-HMS, 2026-10-23). **Gated per probe** on `23andme_v3` and `23andme_v4` (76% chip-wide, the same
  sites hom-alt in every export): against the same people's Complete Genomics `var` (2026-11-07, 23 v3
  and 13 v4 people) the orientation runs per probe, not per chip. On v4, 433 homozygous rows over a CGI
  reference block read hom-alt, on 41 probes that read so in every export carrying them, against 1,268
  that read hom-ref; on v3 131 probes read as Illumina's and 45 the other way round, none both; 39
  probes are flipped on both chips and none flipped on one reads as Illumina's on the other. So
  `resolve_ref` reads a v3 or v4 code row only when its rsid is in the chip's orientation table
  (`probes.id_orientation`, the package's `id_orientation.json`, learned by `scripts/id_orientation.py`):
  `same` as written, `flipped` with `I` and `D` swapped before the probe reads them (`source_gt` keeps
  the codes as written; the warnings count the rows swapped). The table's rule
  (`MIN_ORIENTATION_PEOPLE` 3): `same` when at least 3 people's export reads the probe hom-ref over a
  reference block of their whole genome with no call carrying an ALT within 10 bases
  (`ORIENTATION_VARIANT_WINDOW`) and none reads it hom-alt over one; `flipped` the mirror; anything
  else, fewer people or both kinds of evidence, is not listed. Only reference-block evidence counts: a
  person whose genome has a reference block there is hom-ref, so the export's code says which code
  means the reference. A row the table does not list is left as loaded, counted
  `id_orientation_unverified` ("no WGS evidence of this probe's orientation"); one whose rsids it lists
  both ways likewise, under its own reason. A listed row is read only through the probes of the rsids
  the table lists, never through another rsid's probe the table says nothing of; one whose listed rsids
  name no probe is left as loaded, counted with the rows that have no probe (audit 17). While the table lists no probe of a chip, every code row of
  it is left as loaded and no manifest is read, as before. The table's orientations (not its counts)
  are folded into `facets.resolve_inputs` with the manifests (`probes.orientation_digest`), so a facet
  resolved by one table and by another are two REF states. Every other chip (`23andme_v1_v2` on 6
  rows; an `illumina:` Final Report, a platform family or an unknown chip, never measured) has its
  code rows left as loaded, counted `id_orientation_unverified`.
- **An insertion point** (a row over no reference base: `source_ref = ""` in CGI's native files and a
  CASAVA indel table; a Genos row with `end_pos` null) gets VCF's anchor base. Every loader places the
  point at the base before it (1-based `pos = begin` of a zero-length 0-based locus), so the anchor is
  the reference base at `pos`: `ref` is that base, it is written before every allele in `gt_alleles`,
  `alts` and `source_alleles`, in place (`gt` and the vectors stay indexed; a partly called `?A` becomes
  `G?A` and stays partial), and `end_pos = pos`. A point before a contig's first base (`pos` 0, a
  zero-length locus at `begin` 0) has no base before it: VCF's rule takes the base after, appended to
  every allele, at `pos` 1, the one case where `resolve_ref` writes `pos` (0 was the loader's
  placement of a zero-length locus there, not a position read from the file). The source wrote no REF
  base, so a CGI or CASAVA point's `ref_check` becomes null, never `match`; `source_ref` stays `""`,
  what the file wrote, and the alleles as written are the anchored ones less their first (last, at
  POS 1) base. A Genos point is then a spanned row (below). A point where no haplotype was called
  (`gt_alleles` all null: CGI's zero-length no-calls, 346,474 in one PGP-HMS masterVarBeta) is left
  as loaded, counted: it has no allele to anchor, and REF with no ALT would state a no-call at the
  anchor base. So is a point whose every called haplotype is the empty allele (CGI `""/""` and `""/?`,
  Genos `-/-`), counted apart (`RESOLVE_VERSION` 11): it says nothing is inserted between two bases,
  which is evidence about the gap, not a genotype at the base before. Anchored it read `REF=X`, no
  ALT, `0/0`, a hom-ref call the source never made, written to VCF beside the source's own call at
  that base (`G . 0/0` beside `G A 1/1`). No frame carries a statement about a gap without one: a
  `calls` row at `pos` is a genotype at that base, and a block spans bases. The row keeps the loaded
  `["", ""]`, which is the statement as the file made it, with `ref` and `end_pos` null. A point
  with an inserted allele on any haplotype (`""/GG`) is anchored as before: there the `0` is the
  haplotype without the insertion, as VCF writes it. Anchoring places the insertion where the file
  did; `normalize` left-aligns it.
  Measured on a PGP-HMS assembly's `var` against CGI's own vcfBeta of it (2026-10-26, GRCh37):
  263,689 of the 263,690 anchored points carrying an ALT have a vcfBeta record at the same POS with
  the same REF and the same ALT set; the one other has none there. Shifted one base either way, at
  most 18 agree, so `pos = begin` is the anchor.
- **A Genos row** (`reference.SPANNED_GENOTYPES`): Genos states each row's span (0-based half-open
  BEGIN/END) and spells its alleles on the plus strand, `-` the empty allele, and writes no REF. `ref`
  is read over `pos`..`end_pos`, whatever its length; `alts` are the called alleles other than REF,
  sorted by string, and `gt` indexes `[ref] + alts`, as for an array row. So `AT/GC` over a two-base
  span reads REF and gets an MNV, `T/-` a deletion with the empty ALT that `normalize` anchors, and an
  insertion site `-/A`, anchored above, `G/GA`. `ref_check` stays null.
- Left unread, each reason counted once: I/D codes no manifest probe resolves (above), whole
  no-calls (the probe's REF span is unknown), genotypes that could not be split, spans past the
  contig's end or at POS 0, insertion points where nothing was called, where nothing inserted was
  called (every called haplotype the empty allele), or past their contig's end, and
  every row of a contig that could not be matched with the reference (below), which includes the
  insertion points and Genos rows on it, left unanchored.

**Matching the reference to the facet.** Per contig the calls use, read through `canonical_chrom` on
both sides (so `chr1`/`1` and `chrM`/`MT` meet; array code `25` reads X). A GRCh37 or GRCh38 scaffold
also meets the reference under the other names NCBI's assembly reports give it (UCSC's
`chr1_KI270706v1_random`, GenBank's and Ensembl's `KI270706.1`, RefSeq's `NT_187361.1`; F19,
`ReferenceStore.contigs_by_chrom`), only where the reference contig's length is the report's and the
reference holds no contig of that name itself; the row keeps its source spelling in `chrom`. NCBI36's
report names its scaffolds by RefSeq accession, and gives a UCSC name to two of them only, the alt
haplotypes `chr6_cox_hap1` (`NT_113891.1`, 4,731,698 bases) and `chr22_h2_hap1` (`NT_113959.1`, 63,661),
which meet each other's name. It adds no other name for the rest (those GRCh37 kept, such as
`NT_113878.1`, already meet GRCh37's names):

- the facet stated the contig's length (`header_contigs`): the reference's length must equal it, and
  its md5 too where the header gives one;
- it did not (arrays): the facet's `assembly_label` must equal the reference's. The reference's label
  comes from its contig 1 length (GRCh36, GRCh37, GRCh38, T2T-CHM13), or from one the caller asserted
  when adding the FASTA. A reference holding two sequences named contig 1 (`chr1` and `1`) has no
  label from its lengths, since which is contig 1 is unknown. An asserted label is refused when any
  sequence named contig 1 has a length that names another assembly, the doubled contig 1 included;
  it is kept where every contig 1 length names it or names nothing. `GRCh37` cannot vouch for MT, since it covers hg19's chrM (16,571 bases) as
  well as rCRS (16,569), and `GRCh36` neither (NCBI36 and hg18 carry the 16,571-base chrM), so an
  array's MT stays unread. `T2T-CHM13` neither: `chm13v2.0.fa` carries the CHM13 cell line's own
  mitochondrion and the T2T analysis set's `chm13v2.0_maskedY_rCRS.fa.gz` carries rCRS, both 16,569
  bases.
- it stated neither lengths nor a label (an FTDNA export, a headerless table): the label is inferred
  from the rows (F9), and then matched as above. Per collection in the store, a deterministic sample
  of the facet's array SNV rows (at most 2,000 per chromosome on 1–22, X and Y, every k-th row by
  position; MT never) is scored: the share whose called alleles include the collection's base at that
  position, on the forward strand only. An SNV row here has no source REF, a span of one base
  (`end_pos = pos`) and single-base called alleles. A Genos insertion site, whose alleles are the
  inserted bases at the anchor before them (`end_pos` null), and a row called over more than one base
  are not SNVs at `pos` and are left out, as is an insertion point with an empty source REF. A row on a contig the collection lacks is not scored on it; a
  row past the contig's end counts against it. The best collection names its label when it was scored
  on at least 1,000 rows, reaches 60%, and stands 20 points above both the best collection of any
  other label (an unlabelled collection counts as another) and chance (the mean number of distinct
  called alleles over four). The facet then gets `assembly_label` with basis `inferred`, and the
  scores go in one warning line. Rows that do not settle it refuse the facet, with the scores in the
  error. Only array rows are scored: for a VCF without lengths or a build hint, `ref_check` would then
  confirm the very comparison that chose its build, so it is still refused.

**The strand of an array's genotypes (F13).** An array derives `alts` and `gt` on the reading that its
genotypes are on the forward strand, which every export claims. `resolve_ref` checks that claim on the
same row sample, against the collection it reads, through the heterozygous rows (two distinct called
bases): on a two-allele site a het carrying the reference base is safe on either strand (its other
allele is the complement, which reads the same flipped, or another base, which flipped would make three
alleles), and a het carrying the complement of the reference base and not the base is impossible on the
forward strand. With at least 200 such hets sampled, the facet's `strand_check` is `mixed` when more
than 2% of them carry the complement and not the base, else `forward`; with fewer it stays null (not
checked), the alleles are derived as before, and a warning says so. A VCF is not checked: its REF is
the source's own. In a `mixed` facet every array row keeps `ref`, and the rows that are not
strand-safe (homozygous calls, half-calls, and hets without the reference base) get `alts` and `gt`
null, each reason counted in the warnings: `AA` at a reference `A` is a forward hom-ref call or a
minus-strand hom-alt call of an A/T probe, and the rows cannot say which. No genotype is complemented
by the facet's rows alone, not even on a het that proves its probe minus: complementing exactly the
minus probes needs to know each probe's alleles.

A probe's own alleles decide it where a configured Illumina manifest gives them (RM281,
`just_vcf.probes.snv_catalog`): a withheld row of a `mixed` facet is matched with a manifest SNV probe
by an rsid among its `ids`, on the same contig, and the probe's two alleles are put on the plus strand
(the `SNP` column as written where `RefStrand` is `+`, complemented where it is `-`). The row is read
only when that pair holds the row's reference base (so the pair is on the facet's own plus strand,
whatever build the manifest maps to) and is not its own complement (`A/T`, `C/G`). Called alleles all
in the pair: forward, derived as written. All in the pair's complement: minus, `gt_alleles`
complemented, then derived; `source_gt` keeps what the export wrote. Otherwise, or with no probe (or
an rsid whose probes give two pairs), withheld as before; each outcome is counted in one warning.
`TT` at a probe whose plus pair is `A/G` is a minus-strand `AA` whichever column the vendor flipped
by, so this reads what F13's strand columns could not. Forward facets are not touched: reading them
by the pairs would rewrite rows of every export whose rsids a manifest shares, on evidence the strand
check already found sound.

An autosome (1–22) whose stated length or md5 differs refuses the whole facet
(`ReferenceMismatchError`): it is another assembly. Any other contig that does not match leaves its
rows unread, and the matching contigs are read: X, Y and MT, where assemblies of one build
legitimately differ (Complete Genomics' GRCh37 chrY has another md5 than Ensembl's at the same length,
F20; hg19's chrM against GRCh37's MT), an alt contig the reference lacks, a name the reference holds
twice. A length or md5 mismatch is counted per contig in the warnings, with what was stated and what
the reference holds. A facet of which nothing matches is refused. (`concordance` across two collections and
`liftover` keep their own rule, which refuses on X and Y too.) When a store holds several collections, the
one that matches the most rows is used; a tie is refused unless the caller names one.

**A damaged store refuses the facet (RM374).** The checks above compare what the facet states with what the
store recorded when it wrote each sequence (its length and md5); they cannot see a store whose files changed
afterwards. A store on a failing disk returned GRCh37 chr7 with md5 `9c02691b…` where it had recorded
`618366e9…`, 11,455 letters that are no base (R, Y, U) and plain substitutions; REF read from it showed only as
47 more `mismatch` rows. The file's modification time is still its write in October, its status-change time
2026-12-24, when /data was copied back: by its metadata a copy that kept the modification time, though whether
the bytes changed in that copy or decayed after it the metadata cannot say. So before any
base is read, every contig the facet's rows are read from is read back whole (`ReferenceStore.check_intact`)
and must hash to the sha512t24u digest the store keeps it under and the md5 it recorded. A contig that does
not, or cannot be read, refuses the whole facet with `DamagedReferenceError` (a `ReferenceMismatchError`),
naming each such contig, its length, both md5s and its count of letters outside ACGTN and outside the IUPAC
codes. Refused, not its rows left unread as for an X, Y or MT of another length: the reference is the primary
data, a store that returns bases it never recorded is to be repaired rather than read around, and rows left
unread would be kept in a spill under the collection's digest, which the repaired store keeps, and be reused
after the repair. Contigs no row is read from are not checked.

**Every reader checks (RM375).** The same check (`ReferenceStore.require_intact`) stands before every read of
the store's bases, and before a step reuses a spill an earlier run wrote: `resolve_ref` over the contigs REF is
read from; an array's build inference and its strand check over every contig they sample, in every candidate
collection (a damaged collection that would not be chosen still moves the scores, so it refuses too, rather than
being scored or dropped); `normalize` and `mint_vrs_ids` over the contigs the facet has rows on, though
`resolve_ref` checked them once; `write_vcf(blocks=True)` over the contigs a block's base is read from, before a
line is written; `liftover` over the source contigs its rows and blocks stand on and the target contigs the chain
sends them to; the I/D orientation reading (`_ungated_code_rows`); and `build_aadr_panel` over the contigs its
sites lie on. Each refuses with `DamagedReferenceError` naming every damaged contig. `ReferenceStore.fetch`
checks too, the first time an object reads a sequence, so a read none of these foresaw (a breakend's mate on a
contig no row stands on) is not unchecked either. The cost stays one read per sequence file: each check takes
the match kept for that file.

**A repaired store does not serve what its damaged state computed (RM375).** A repaired store keeps its
collection digest (the rebuilt GRCh37 has the digest the damaged one had), so a spill keyed by the collection
and the input alone is a cache hit after the repair. How such a spill gets written: by a version before RM374,
which read without checking (6 resolve and 6 VRS entries in each of the two caches RM347 compared), or by any
version once a kept match vouches for a file whose bytes decayed in place under unchanged metadata. So every
spill read from the store (`resolve_ref`'s, `mint_vrs_ids`'s, `normalize`'s and `liftover`'s) is keyed as well by
where the bytes it read are now (`ReferenceStore.read_key`): for each sequence with a file of its own, the
identity `check_intact` keys a kept match by (resolved path, device, inode, size, modification and status-change
times, with the recorded digest, md5 and length). A rebuild, a copy back or a move changes it, so a repaired
store never finds a generation its damaged state wrote, whichever cache dir holds it. An in-memory store's
sequence is named by its recorded digest, md5 and length (its bytes are the process's own, read in from a FASTA
whose content gave the digest, and every new store object reads them back first); a sequence on disk with no file
of its own, by the store object, so nothing outlives it. And `verify`, which always reads, forgets the kept match
of a sequence it finds damaged, so the next run reads that file again and refuses until it is repaired.

Rejected:

| Option | Why not |
|---|---|
| The verified md5s in the key | The recorded md5 is what the check compares against, and a spill is only written where the bases matched it (or where a kept match said so), so before the damage, during it under a kept match, and after the repair the key is the same: the stale result is served |
| `verify` finds and drops the entries made from a sequence it finds damaged | Works only where `verify` runs on the damaged store, under the same cache dir, before the repair. A store rebuilt without a `verify` first, or a cache under another `JUST_VCF_CACHE_DIR` (RM347's stale entries sit in two), still serves them |
| Keying on file identity | Chosen. Its cost: a store copied or moved, intact, recomputes every result read from it once, and the generations written under the old identity stay until `clear_cache` (the sweep retires entries by version, not generations) |

What it still cannot see: a file that decays in place after a run read it and before `verify` reads it serves
the same wrong bases to every reader that trusts its kept match, cached or not, as RM374 says below; the first
`verify` after it ends that, and the repair retires every result read from it. Nor a file that reads wrong for a
while and then right again with its metadata unchanged (a flaky read, not a changed byte): results cached while it
read wrong keep its identity, so they stay reachable after it reads right, until a rebuild or a copy changes it.

**When it checks.** A full read of each contig on every run would cost a genome's read per facet, so a match
is kept, once per sequence file, under the cache dir's `reference_checks/`, keyed by the file's identity
(resolved path, device, inode, size, modification and status-change times) with the digest, md5 and length the
store recorded and `VERIFY_VERSION`. The first run on a store reads each contig it needs once (150 s for the
whole of GRCh37 measured on a machine at load 100; a 51 Mb chromosome in 0.6 s on a quiet one); later runs take
the kept match. A file rewritten, replaced or copied back changes
its inode or status-change time even where its size and modification time were kept, and is read again: had
chr7 been damaged in the copy of 2026-12-24, a match kept before it would not have been taken. What the key cannot see is a file whose bytes change in place while its metadata stays (a disk
that decays under a file never rewritten): `ReferenceStore.verify`, and `just-vcf verify-reference`, never take
a kept match and read every sequence. Only matches are kept, so a refused store is read again on every run
and believed as soon as it is repaired. A sequence with no file of its own (an in-memory store) is checked
once per `ReferenceStore` object. A spill an older version wrote from a store that was already damaged is not
reused once the store is repaired: since RM375 the key names the sequence files' identity, which the repair
changes, and no generation written before RM375 is found at all. `RESOLVE_VERSION` and `MINT_VERSION` are not
bumped for it, since an intact store's rows do not change and a bump would move every facet's REF state in the
durable store. The four steps' layouts are (RM377): `RESOLVE_LAYOUT`, `NORMALIZE_LAYOUT`, `VRS_LAYOUT` and
`LIFT_LAYOUT` went from 1 to 2, so the stale-version sweep retires an entry written before RM375 that no run has
used since, once unused past the grace period, as it does any older layout's. That is all the bump retires. The
sweep goes by entry, and a run writing into an entry stamps it with its own versions, so an entry a run of layout 2
wrote into keeps its layout-1 generations beside the new one until `clear_cache`; so do the generations a store
moved, copied back or rebuilt leaves under its old file identity. They cost disk, never a wrong read: no key
reaches them. Rejected: leaving it all to `clear_cache`, which nobody runs unprompted, so a cache unused since
RM375 would hold its results forever.

| Option | Cost |
|---|---|
| A. VCF indices only (`gt: list[u8]`) | Impossible for arrays until RM3. The loader would have to either block on a FASTA or invent a REF |
| B. Literal alleles only (`gt_alleles: list[str]`, one entry per haplotype) | Works for every input at load time. But likelihood vectors are indexed by VCF genotype order, so they cannot be read without `[ref] + alts` next to them |
| **C. Both: `gt_alleles` always, `gt` when there is an allele list to index** | Two columns that must agree, enforced by a test. `gt` indexes the file's own allele list, `[source_ref] + alts`, whenever the source wrote a REF. So a VCF has `gt` at load time. Otherwise it indexes `[ref] + alts` once RM3 has read `ref` and derived `alts`, and until then it is null. RM3 never writes REF from `gt_alleles` |

**Recommendation: C.**

**`source_alleles`: what the vectors are indexed over.** A likelihood or posterior vector needs an
allele order, and REF is not always known when the row is loaded. An Oxford `.gen` row names `alleleA`
and `alleleB` and gives three posteriors, but does not say which allele is the reference. So each row
carries `source_alleles: list[str]`, the allele list in the order the source indexed its vectors:

- a VCF with full vectors (PL, GL, GP, AD): `[source_ref] + alts`;
- a VCF with only local-allele vectors (`LAA` with `LPL`, `LAD`, `LGP`, and no full vector):
  `[source_ref] + alts[LAA]`. Where both a full and a local vector exist, the full one is used, because
  the spec requires them to carry the same information;
- Oxford `.gen`: `[alleleA, alleleB]`;
- an array hard call with no vector: null.

`gl`, `gp` and `ad` (Decision 3) are indexed over `source_alleles` and are never reordered in place.
When RM3 reads REF and it turns out to be `alleleB`, `ref` and `alts` are filled and the vectors stay as
the source wrote them. A consumer that wants `[ref] + alts` order derives it, and that derivation gets
a test.

How the awkward cases land under C:

- **Half-call** (`1|.`, `0/.`): a null inside the list, e.g. `gt_alleles = ["G", null]`. The list
  length is the number of haplotypes the source wrote. It is not an asserted ploidy.
- **Whole no-call** (`./.`, `--`, `00`): every entry null. The row is kept when the source wrote it,
  because the source said it looked and could not tell, which is not the same as not looking.
- **Hemizygous X/Y in arrays**: kept exactly as written (`["A"]` or `["A", "A"]`). An array writing
  `AA` on male X is not saying "homozygous". The facet's ploidy handling is a known open issue, not
  something the loader corrects.
- **23andMe `I`/`D`**: kept verbatim as symbolic alleles at load. `resolve_ref` spells them as
  sequences where a configured chip manifest's indel probe resolves them (above, RM281); until then,
  and where none does, no VRS id is minted for them.
- **CGI partial no-call inside an allele** (`GC?`): kept verbatim in `gt_alleles` (`"GC?"`), with no VRS
  id. The `?` marks the bases CGI could not call. Because `gt` indexes `[source_ref] + alts`, a partial
  allele is in `alts` too (the native `var` and `masterVarBeta` files; CGI's VCF writes such a
  haplotype `.`).
- **No anchor base** (CGI native files): CGI writes an indel over its own span, without VCF's padding
  base, and REF only comes from the sequence. So an allele can be the empty string: a deletion of the
  whole span is `""` (`source_ref = "T"`, `alts = [""]` at `pos = begin + 1`). A locus of zero length
  (an insertion point) has `source_ref = ""`, sits at the base before it (`pos = begin`, where VCF puts
  the anchor) and has `end_pos` null until `resolve_ref` reads that base and writes it into every allele
  ("How RM3 fills these slots", above), as for Genos insertion sites. An empty
  string in `alts`, `source_alleles` or `gt_alleles` occurs only in such unanchored rows, and in
  `source_ref` on every insertion point, which keeps what the file wrote once anchored (its `ref` then
  holds the anchor); that is how RM3 finds the rows it has to pad. An insertion point CGI could not
  call stays a row with every haplotype null: it covers no base, so it cannot be a block, and it has
  no allele to anchor. One that calls only the empty allele stays unanchored too (above).
- **The empty allele has one spelling: `""`** (`schema.EMPTY_ALLELE`), VRS's zero-length literal, in
  every loader: CGI's unpadded indels above, an upload's ALT `-` (below), and Genos's `-` (an insertion
  site's empty REF allele, or a deletion's ALT; `source_gt` keeps the `-/A` the file wrote). Every reader
  takes `""` as a sequence allele of length zero: it is an `indel` in `variant_classes`, a site in RM4's
  count, the insertion point `resolve_ref` anchors, the deletion `normalize` anchors, and the allele
  `mint_vrs_ids` justifies (a resolved `CT>""` at 31 gets the id of `GCT>G` at 30). `write_vcf` refuses
  it, REF or ALT, until it is anchored (VCF has
  no empty allele), and `liftover` leaves it unlifted (`allele_not_sequence`): run `normalize` first.
  A `-` that a format uses for a no-call (FTDNA's `-A`, a Final Report's `-`) is no allele and stays
  a null haplotype.
- **The `*` allele** (VCF: "allele missing due to overlapping deletion") is kept as `"*"` in `alts` and
  `gt_alleles`. It says the haplotype is covered by a deletion called at another record. It is not
  a reference call, and it gets no VRS id. `0/2` over `ALT=C,*` must never be read as a het with a
  reference haplotype and nothing else.
- **A deletion written as ALT `-`** (some uploads, F12: REF holds the deleted bases at POS, with no
  anchor base) is read as the empty allele `""` in `alts`, `source_alleles` and `gt_alleles`, counted
  in a load warning. It is an unanchored deletion, which VCF has no allele for, and the anchor needs
  the reference base before POS, so the loader cannot anchor it. `normalize` anchors it once
  `resolve_ref` has matched its REF; until then `write_vcf` refuses it.
- **A monomorphic record** (ALT `.`) has `alts = []`, which is a stated "no alternate allele". A null
  `alts` means the source did not say, which only happens for non-VCF sources (an array row before
  RM3). ALT is a required VCF column, so polars-bio's `""` always means `.` and becomes `[]`.
- **`<NON_REF>`** is written as `<*>` in `alts`. VCF 4.5 makes them aliases.
- **`source_gt`**: the file's genotype text, byte for byte, on every row that had one. It costs one
  string column. In exchange, every derived column can be checked against what the file said, and no
  representation choice here ever loses information. It cannot be polars-bio's `GT` column, because
  polars-bio rewrites `|0/1/2` as `0/1/2` (P4). The loader has to get the raw text itself. `phased[0]`
  is read from that text, never from polars-bio's GT.

Phasing is per haplotype, not per row. Since VCF 4.4 each allele in GT carries its own phase
indicator (`|0/1/2`: the first allele is phased and the other two are not), and `PSL` gives each allele
its own phase set. So:

- `phased: list[bool]`, parallel to `gt_alleles`. An element is null where the source did not say
  (an array export).
- `phase_sets: list[str]`, parallel to `gt_alleles`: the raw value the file wrote, with no prefix. A
  `PS` integer is written as its decimal string on each phased haplotype; a `PSL` entry is taken as is.
  Unphased haplotypes are null.
- `phase_set_kinds: list[Enum{ps, psl, cgi_haplink}]`, parallel to `phase_sets`: which field the value
  came from. VCF 4.5 says PS and PSL "are not interoperable", so a PS `5` and a PSL `5` are different
  sets, and a CGI hapLink `5` is a third.
- **CGI's `hapLink`** (native `var` and `masterVarBeta`, kind `cgi_haplink`, just-vcf's own term) is
  an id on one haplotype of a locus, shared by the haplotypes of other loci on the same molecule: a
  linked slot has `phased = true` and the id verbatim in `phase_sets` (an integer before format 2.5,
  mostly `Phased_a_b_c` in 2.5); an unlinked slot has both null, since the file says nothing about it,
  and a row with no linked slot has all three columns null. Like a PSL name it is a molecule, not a GT
  slot; unlike PSL it is keyed per chromosome, `(facet_id, chrom, cgi_haplink, value)`: on a PGP-HMS
  assembly no id leaves its chromosome, and CGI's own VCF writes the same phasing as PS sets of two
  ids each (25,696 sets, 51,392 ids). A slot written `?` or partly called keeps its link.
- **The key of a phase set depends on its kind.** A PS is scoped to its chromosome ("on the same
  chromosome and have the same PS value"), so its key is `(facet_id, chrom, ps, value)`. `PS=100` on
  chr1 and on chr2 are two sets. A PSL name is global to the file ("records with different CHROM but
  the same phase-set name are considered part of the same phase set"), so its key is
  `(facet_id, psl, value)`, and one set can span chromosomes.
- A phased haplotype with no PS or PSL has `phased = true` and `phase_set` null (kind `ps`). It belongs
  to its chromosome's one implicit set (VCF 4.5: "All phased genotypes that do not contain a PS
  subfield are assumed to belong to the same phased set"), key `(facet_id, chrom, ps, null)`.
- **A PS the loader cannot read withholds the phase** (`phased` null where it was true, the phase-set
  lists null), never the implicit set: that set is for a record that wrote no PS, and one whose PS was
  not read did write one. The cases, each counted in a warning that says the phase was withheld: a PS
  value left out as not a whole number (Decision 9), and a negative PS (`-5`, `-1`), since VCF's PS is
  a non-negative integer (2026-10-25; the list arithmetic read `-1` as the implicit set). PS `0` is a
  set like any other. And a PS the header declares but the loader does not carry (a Type its version
  refuses, `PS Type=String` under 4.3; a key the retry left out, Decision 9): its values are skipped
  unread, so which records wrote one is unknown, and every phased record has its phase withheld
  (2026-10-25; it read `0|1:100` and `1|0:200` as one set across the chromosome). That includes a
  haploid call, phased by VCF's reading, which may have written a PS too. A record whose PSL names a
  set keeps it, since PS is ignored there. A file that declares no PS keeps VCF's rule: its phased
  records are in the implicit set.
- **How the VCF loader reads PSL** (VCF 4.4+, `Number=P`: one value per allele in GT). On a record
  whose PSL names a set, each slot is read from its own entry: a phased slot with a name is in that
  set (kind `psl`); a phased slot with `.` is in the implicit set above (kind `ps`, set null), since it
  has no PS subfield either; an unphased slot is in none, and a name written there is not read
  (counted: VCF 4.5 says an unphased allele has `.`). A PSL that is not one value per GT allele
  withholds the record's phase (`phased` null on every slot, counted), since the set each phased
  allele is in cannot be read. PS is ignored on a record whose PSL names a set (counted; VCF 4.5
  forbids both).
- **The first slot of a VCF 4.4+ record** has `phased` null, because polars-bio drops the leading
  indicator (P4). A PSL name there says it is phased: VCF 4.5 gives an unphased allele `.`, so the
  loader reads `phased[0] = true` from the name. Rejected: leaving it null, which withholds every PSL
  block whose first-slot allele is an ALT (`phase_unknown`), although the file stated the set. A `.`
  there says nothing (a phased allele may have no name), so it stays null.
- **PSO and PSQ** are carried beside PSL, on the slots in a PSL set: `phase_set_ordinals` (the
  traversal order along a derivative chromosome, which VCF 4.5 asks for when a set holds a
  symbolic SV or a breakend) and `phase_set_qualities` (PSQ, the phasing evidence of each slot,
  Decision 3). A list that is not one value per PSL entry is dropped and counted. PQ, the PS
  counterpart of PSQ, is not carried.
- polars-bio refuses a header that declares `Number=P` (P10), so the loader reads such a file
  through its rewritten copy with those keys declared `Number=.` (`REWRITE_VERSION` 9), with a warning;
  the count is checked against GT here. A PSL, PSO or PSQ declared `Number=1` is read the same way
  (`REWRITE_VERSION` 12, 2026-10-25): VCF 4.4 and 4.5 define all three as one value per GT allele, and
  a diploid row's two values do not parse under a single-value declaration, which failed the load.
  The per-row counts decide, as for `P`, so a haploid row and a diploid one both read. Another fixed
  count (`Number=2`) reads as a list already and is read as it is. Rejected: not carrying a key so
  declared, which would drop the values of every file whose rows are haploid (they load today), and
  judging the declaration by the first rows, since a later diploid row would still fail the load.

The VRS CisPhasedBlock is built from `phase_sets` at export, by `cis_phased_blocks` ("CisPhasedBlock
export" below). It is not stored per row.

**Genotype text that is not allele indices** (2026-10-25; the key=value table and Nirvana JSON, whose
genotypes the loader reads from text itself). A genotype is readable when each slot is an index or `.`,
separated by `/` or `|`. One that is not (`N/A`, `x`, `-`, `1:2`, `0/x`) is withheld whole: `gt`,
`gt_alleles` and `phased` are null, `source_gt` keeps the text, and a warning counts the rows. Its
readable slots are not read either: `0/x` as `[0, null]` would be the frame of `0/.`, a half-call the
file did not write, and the frame could no longer tell a slot the file left uncalled from one the
loader could not read. Withheld, the two stay apart: `gt` null with `source_gt` set is unreadable, a
list of nulls is a written no-call, and `gt` null with `source_gt` null is no genotype. The array
loaders withhold a genotype they cannot read the same way (`gt_alleles` null, the text kept).
Rejected: keeping the readable slots, which is the honest reading only if the text means what its
readable part seems to, and a text the loader cannot read is the evidence that it may not. The VCF
loader never reaches the case: polars-bio parses GT itself and refuses the whole file on `0/x`
(`HeaderRefused`, "Error reading FORMAT field 'GT'"), and since GT is never left out, the load fails.
Each genotype is counted under one reason at most: one not readable is counted as that
alone, and only a readable one is checked against the row's ALT list. So `1:2` or `x/5` on a one-ALT
row is unreadable, never also past the ALTs, though its digits name an allele the row lacks. The
indices are read from the text's digits, never from `gt`: `gt` is a `u8` list, so `1/300` on a row
with fewer than 300 ALTs reads `[1, null]` there and is still counted past the ALTs, and an index too
long for 64 bits is past them too (it failed the key=value table's load). The VCF loader counts the
same, with the same warning, from the GT text polars-bio hands back (2026-10-26; `0/300` loaded as
`gt [0, null]` unwarned), and its frame is the other loaders' (`gt [0, null]`, `gt_alleles` null
there). In a VCF 4.4+ file, which has no `source_gt` (P4), that row looks like the half-call `0/.`, and
only the warning's count says otherwise.

An index the row has but `gt` cannot hold (2026-10-26) is a third reason, counted apart in all three
loaders: on a row with 300 ALTs `0/300` names an allele that exists, yet `gt` reads `[0, null]` and
`gt_alleles` `[REF, null]`, the frame of `0/.` again, and it was counted nowhere, since it is not past
the ALTs. Its warning says `gt` cannot hold the index (255) though the row has the allele. A genotype
past the ALTs (`0/301`, `300/301` over 300 ALTs) is counted as that alone, so each genotype still
falls under one reason at most. Not done: widening `gt` to `u16`, which would hold
the index; that retypes a column every consumer reads, which §8 of CLAUDE.md makes a major change (a
retype, like a rename), allowed before 1.0 when the changelog says so. Put to the person as desk
#147, whose term ended on its default, 2026-11-25: `gt` stays `u8` with the warning, to be widened
together with any other breaking schema change so readers absorb one break, not two.

## Decision 3: graded evidence (charter 7)

The user's words: "a bayesian based fuzzy 0 (unknown) .. PHRED-like (confident genotype). … each
position is probably an n-vector of probabilities or log or something, tbd; No binary call-no call
definitely."

Sources give different quantities, and they are not interchangeable. PL and GL are **likelihoods**
(the probability of the reads given each genotype). GP and imputed dosages are **posteriors**, and
those already contain a prior (a population panel). Converting a posterior into a likelihood is wrong,
and so is the reverse without the prior. So:

| Option | Cost |
|---|---|
| A. One vector column, everything converted into it | Mixes likelihoods with posteriors under one name. That is exactly the kind of approximation the charter forbids |
| **B. Separate columns per quantity** | `gl: list[f32]`: log10 likelihoods (from PL as `-PL/10`, computed in Float64 and rounded to Float32 once, so PL and GL stating one likelihood load equal; or GL directly). `gp: list[f32]`: posterior probabilities (GP, Oxford `.gen` triples). Both are in VCF genotype order over `source_alleles` (Decision 2). Which of them is non-null says which quantities the source gave, and a row can have more than one. A consumer has to handle two columns, and the schema is honest about what each one is |
| C. Keep native columns (`PL`, `GL`, `GP`, `DS`) as-is | No normalisation at all. Every consumer then re-learns every caller's dialect |

**Recommendation: B.** Scalars that callers commonly give sit beside it: `gq: u16`, `dp: u32`,
`ad: list[u32]` (parallel to `source_alleles`), all nullable.

Sources for `gp`: `GP`, and `PP` converted as `10^(-PP/10)`. Both are posteriors, so this is a change
of scale, not a change of quantity. One trap: before VCF 4.3, `GP` was phred-scaled, and 4.3 made it a
probability. Real files do not follow the version: imputation tools write probabilities under 4.1 and
4.2 headers (9 of the 124 PGP-HMS VCFs). So the values decide when they can: any value above 1 means
phred (`gp = 10^(-GP/10)`), and values all within [0, 1] that sum to 1 on every row mean probabilities.
The warnings name a header that disagreed. Values that settle neither (within [0, 1] but not summing to
1) are left to the header: under VCF 4.3 or later, which defines GP as a probability, they are read as
probabilities and the rows that do not sum to 1 are counted in a warning (posteriors converted from
rounded phred, as just-vcf's own 4.3 export writes them, F10). Under 4.2 or earlier, or a header that
states no version, they leave `gp` null, with a warning. The FORMAT line's Description is not read: it
is free text, not a declaration. The loader never guesses the scale.

`dp` and `ad` come from FORMAT (this sample), never from INFO (all samples combined). INFO/DP and
FORMAT/DP are different quantities with the same name. The loader resolves each key by the header's
namespace and never by the column name polars-bio gives it.

A vector is carried only where it can be indexed: `ad` needs one value per allele, `gl` and `gp` one
per genotype of the row's ploidy (checked for haploid and diploid rows). A row whose vector has
another length gets null there, counted in the warnings. A key declared with a fixed count is a
different quantity under the same name and is not carried at all (VarScan2's AD, `Number=1`, is the
ALT depth; CGI's AD, `Number=2`, counts reads per GT slot); it is listed in `dropped_fields`.

CGI's native `masterVarBeta` states its counts per allele, not per slot, so it does fill `ad`, over
`source_alleles = [source_ref] + alts`: REF gets `referenceAlleleReadCount`, each ALT the
`allele<n>ReadCount` of the slot that carries it, and `dp` is `totalReadCount`. On a PGP-HMS file a
slot carrying the reference always counts what `referenceAlleleReadCount` does and both slots of a
hom ALT count alike; their sum passes `totalReadCount` (the same reads twice), so slots are never
summed, and since CGI counts a read for every allele it supports, `ad` can add up past `dp`. A row
that calls no haplotype (an uncalled insertion point, whose counts the file leaves empty), whose
counts are empty (a half-called reference), contradict that rule, or belong to a partly called
allele (`?A`) has `ad` and `source_alleles` null, counted in a warning by reason.

A dosage (VCF `DS`, the expected count of the second allele) is one number. It cannot be turned into a
posterior triple, because two unknowns do not follow from one number, so it gets its own column:
`dosage: f32`, with `gp` left null unless the source also gave GP.

`evidence_basis` says only where the row's evidence came from, not which quantities it has. `gl`, `gp`
and `dosage` already say that. It is an enum:

- `assay`: the source wrote a record at this position (a variant call, a monomorphic record, an array
  genotype, an imputed row);
- `ref_block`: materialised from a reference call. A gVCF block that carries PL is `ref_block` and still
  has `gl`. On a `calls` row it marks a row `liftover` derived from a reference call where the target
  assembly writes another base than the source (RM355, D9, "Lifting" step 3a): a `ref` block's base, or a `0/0`
  record naming an ALT whose lift adds the target's REF (a single-base `0/0` record with no ALT derives nothing since
  D17, RM378). The row states the source's base as an ALT on the target; no caller
  called it a variant. A reader tells a `blocks` record by the frame it came from, never by this value, and a
  derived `calls` row by membership of `schema.DERIVED_EVIDENCE` (exported), the set of values a row `liftover`
  derived takes, never by `ref_block` alone: `inferred_from_silence` (below) is in it too, and `reference_support` (by
  frame), `sex_chromosome_evidence` (`assay` only), `concordance` and `consensus` (by the set) read the two alike.
  `write_vcf` writes the mark as INFO `JUST_VCF_EVIDENCE=<evidence_basis>` (`ref_block` or `inferred_from_silence`; `Number=1`,
  `String`, declared in the header only where such a row is, and counted in a warning), so a reader that ignores
  the key still reads a valid record, and `load` reads any value of `DERIVED_EVIDENCE` back into
  `evidence_basis`; any other value of the key is none just-vcf writes and reads as `assay`, counted. Rejected: a FORMAT field, though the mark is about the one sample's
  evidence, since the record itself (its REF and ALT) is the derivation, as a split row's `JUST_VCF_SPLIT` is
  about the record; and a Flag, which leaves no room for another origin. `write_vcf_zarr` writes it as
  `variant_JUST_VCF_EVIDENCE` (`|O`, the value, missing on a caller's own record);
- `absence`: materialised from a whole-genome callset's silence (charter 11);
- `inferred_from_silence` (schema 0.0.30, RM367, D13): on a `calls` row, a variant `liftover` inferred from a
  whole-genome VCF's silence where the target writes another base, when asked to (`from_silence=True`, "Lifting"
  step 3b): no row or block covered the base, and the facet's silence read as weak reference. In
  `DERIVED_EVIDENCE`, written and read back as `ref_block` is; graded below a block (`genotype_evidence`'s
  `inferred_from_silence` basis). Not `absence`, which `genotype_evidence_at` materialises and never stores.

A hard call is a row whose `gl`, `gp` and `dosage` are all null. It has no value of its own in the
enum.

**What an array hard call gets** is the user's open "tbd". Options:

| Option | Cost |
|---|---|
| **A. No vector: `gl`, `gp` and `dosage` null** | Honest now. Consumers that need a number have none until C lands |
| B. A fixed pseudo-PHRED per chip (e.g. "Q20") | A made-up number that then looks measured. Rejected by the no-fabricated-values rule |
| C. A per-facet, per-region error rate measured by concordance with other facets of the same person (charter 8), turned into a vector later | The right end state, but it needs a second facet and the concordance machinery, so it cannot be ready at load time |

**Recommendation: A now, C as the path**, recorded as a facet-level measurement and not written into
rows by the loader.

## Decision 4: reference blocks and absence (charter 11)

gVCF `<NON_REF>` blocks and CGI `var` ref/no-call blocks are intervals. A WGS gVCF has hundreds of
millions of them.

| Option | Cost |
|---|---|
| A. Blocks as rows in the calls frame, with a `kind` column | Satisfies "one frame out" literally. Every variant query then scans the blocks too, and a block has no alts, no VRS id and no genotype in the usual sense |
| **B. Two frames per facet: `calls` and `blocks`** (the Hail VDS layout) | A second frame to know about. `blocks` is small in columns: `facet_id, chrom, pos, end_pos, kind (ref / no_call), gq, dp_min, gl, ploidy` (`ploidy`, the haplotypes the block's GT was written with, since 0.0.29). `gl` is the block's own likelihoods over `[REF, <*>]` (a gVCF block carries PL, e.g. `0,60,900`), because that *is* the graded reference evidence (charter 7). It is null only where the source gave none (CGI blocks) |
| C. Expand blocks to one row per base | Billions of rows. Rejected |

**Which VCF records are blocks:** a record goes to `blocks` only when every ALT is `<*>` (`<NON_REF>`
included), or when it has no ALT (`.`) and an `INFO/END` extent, which is how Illumina's gVCF writes a
reference block. Either way its GT must assert reference or nothing; a GT calling `<*>` stays a call. A record with `ALT=TC,<*>` is a variant call that also carries the `<*>` allele, and it
stays in `calls` with `<*>` in `alts`. A monomorphic record (ALT `.`) stays in `calls` too.
An `ALT .` record to `END` that carries a copy number (FORMAT or INFO `CN`) is a copy-number segment,
not a block (RM282): Canvas writes its copy-neutral segments so (`GT 0/0`, `CN 2`, 90 of 182 records
of a PGP-HMS Canvas file, which before RM282 loaded as 90 `ref` blocks and `absence_means = blocks`).
It states the region's copy number and nothing about the small variants in it, so it is a `calls`
row with `alts = []`, `end_pos = END` and `copy_number`, and the facet's absence stays `unknown`.

Complete Genomics' native `var` and `masterVarBeta` files state their blocks directly: a `ref` locus is
a `ref` block, and `no-call`, `no-ref` (an assembly gap) and `PAR-called-in-X` (chrY stretches whose
calls are on chrX) are `no_call`, as is a variant locus whose every haplotype is no-called. Each block
is `pos = begin + 1`, `end_pos = end`. A locus of zero length is never a block (above). The files tile
the genome, so `absence_means = blocks`.

Complete Genomics' VCF (`vcf_cgi`, or any VCF declaring its alleles) adds two block kinds, both
`no_call`: a `<CGA_NOCALL>` record spans POS to INFO `END`, and, where the header declares
`CGA_NOCALL`, a record with ALT `.`, no `END` and no allele called (`./.`, `.|.`, or a haploid `.`,
which polars-bio 0.36 returns as a null GT) spans its REF. Its
`<CGA_CNVWIN>` records are 2 kb copy-number windows, not genotypes, and are left out with a count. A
half-called reference span (`0|.`, ALT `.`) stays a call.

What a CGI VCF leaves out, CGI called reference: on a PGP-HMS genome its vcfBeta covers every base the
same assembly's `var` file does not call reference (0 bases missed of 317.7M, 2026-10-22), and it
writes no reference-called record. So a VCF whose caller line names CGAPipeline (`vcf_cgi`, and an
upload that lost its `##center` line) gets `absence_means = reference` when its rows show a whole
genome (`callset_type = wgs`, RM4). Otherwise (a region cut from one, or too few rows to tell) it keeps
`blocks`, with a warning: claiming reference for the regions a cut took away would read a deletion of
data as a reference call. The native `var` and `masterVarBeta` files keep `blocks`: they state their
reference calls as `ref` blocks, so nothing they omit was called.

A 4.5 block states its length per sample in FORMAT `LEN`. INFO `END` is deprecated and only a fallback
when `LEN` is missing. Blocks keep the source's `MIN_DP` as `dp_min`, and not the block's average `DP`.
A block with an average depth of 25 can still hold an uncovered base.

**Writing blocks back out** (`write_vcf(…, blocks=True)`, RM6). The frame holds no REF base, so a
block record takes the base at `pos` from the collection `resolve_ref` read the facet's REF from
(charter 10); a facet whose REF was not read is refused, and a block on a contig that collection
cannot vouch for (not in it, named twice, a stated length that differs) or past its end is counted
`block_ref_unread`, never written with a made-up base. The record is `REF <*>` (or GATK's
`<NON_REF>`), INFO `END = end_pos`, and FORMAT GT, GQ, MIN_DP (`dp_min`) and GL (`gl`) where the row
has them. The frame keeps whether a block called anything (`kind`) and the haplotypes its GT was written
with (`ploidy`, since 0.0.29, RM355: null where the GT showed none, `.` on a haploid no-call, or on a store
migrated from before it), so GT is written `0/0` for `ref` and `./.` for `no_call`, at the block's own
`ploidy`, else the ploidy its GL implies (k + 1 values for ploidy k), else the ploidy of the contig's calls, else
of the facet's; only those last two are the writer's choice, and `load` reads back the ploidy written. Blocks and calls are merged by position one contig at a time,
calls first where both start at one position. `load` reads the file back to equal `blocks` and
`calls` frames.

**A whole genome's no-call blocks are not left out of a file without blocks (RM382).** A load reads a VCF
that holds no block as a whole genome's silence (`absence_means = weak_reference`) wherever its rows show
one, so a no-call span `write_vcf(blocks=False)` left out came back as weak reference where the facet read
it as no call: stronger than the caller said. `write_vcf` therefore refuses (`NoCallSpansError`) a facet
whose `callset_type` is `wgs` when the file would hold no block (`blocks=False`, or every block
`block_ref_unread`) and any of its no-call blocks would be left out, its own or a masked span the header does
not restate. `blocks=True` writes them and keeps every reload honest; `drop_no_calls=True` leaves them out,
with a warning that says the reload reads them as weak reference. A facet of any other callset type is
written as before: the reload infers its type from the rows, which do not show a whole genome, and reads
that silence as unknown. The guard reads the facet's own `callset_type`, not a guess at the reload's, so a
whole genome its header states (a CGI `var` or `masterVar` file's), or a lifted one, is refused even where its rows are
too few for a load to call them one.

The other repair, writing the no-call blocks alone as `./.` records with `END` while leaving the `ref` blocks
out, was rejected though it keeps every reload honest too. It surprises the caller twice: each record needs
the reference base at its start, so a `blocks=False` write would need a resolved facet and its store, which it
never asked for; and one such record makes the file read as a gVCF (`absence_means = blocks`), so the whole
genome's silence everywhere else, its `ref` blocks' bases included, reloads as unknown. That is the reason the
masked spans are restated rather than written as records (below). A refusal changes no file and names both
ways out; the caller who drops the spans has said so.

A gVCF's positions outside every block are unknown in the facet too, and reload as weak reference from a file
written without blocks just the same, no no-call block involved (RM383). So a whole-genome facet whose `absence_means`
is `blocks` (a gVCF, a CGI `var` or `masterVar` file) is refused wherever the file would hold no block, whether or not
it holds a no-call block (`NoCallSpansError.outside_blocks`), and `drop_no_calls=True` leaves those positions out with
the rest. The guard reads `absence_means`, not a count of the gaps between blocks: the positions past a contig's last
block, and every contig with no block, are outside them too, and a contig's length is not always stated, so a count
could not show that none is left. Writing the gaps as `./.` records was rejected for the reasons above. A whole genome
read as `weak_reference` or `reference` is not refused for its reference blocks: its silence already reads as
reference, and those blocks reload as the weaker `absence`.

**Recommendation: B.** The charter's "one frame out" is amended to name the three frames (facets,
calls, blocks): a gVCF cannot fit in one calls frame. Every format lands in the same `calls` schema, and
a format that has blocks also fills `blocks`.

**Absence is a facet property, not rows.** The facet carries `absence_means`: `unknown` (arrays,
imputed content, VCFs of array data), `weak_reference` (whole-genome callsets without blocks of their own; a masked reference's no-call blocks, below, are not theirs),
`blocks` (gVCF, CGI's native files: only positions inside a `ref` block are reference), or `reference`
(CGI's VCF, above: every position the file omits was called reference by its producer). A position a
block covers is not omitted; its block says what it is. `reference` is just-vcf's own term (charter
2), and it is stronger than `weak_reference`, whose silence is only a caller not reporting a variant
there. Nothing is materialised
until a consumer asks for a position. When it does, the answer comes out as a `calls`-shaped row with
`evidence_basis = absence` or `ref_block`.

**A caller on a hard-masked reference saw no base inside the mask (RM332).** NCBI's GRCh38 analysis sets
(GCA_000001405.15, the no-alt and the full set, with or without the hs38d1 decoys) replace with `N` the
chrY PARs and the duplicate centromeric arrays and WGS contigs on chromosomes 5, 14, 19, 21 and 22, at
unchanged coordinates: 49 spans, 14,245,431 bases, NCBI's own list (`just_vcf/grch38_analysis_set_masks.txt`,
docs/PROVENANCE.md). A caller run on one wrote nothing there, and a plain whole genome's silence would
read as reference. So a VCF facet whose header states such an edition gets one `no_call` block per masked
span at load (`facet_id`, `chrom`, `pos`, `end_pos`, `kind = no_call`; no `gq`, `dp_min` or `gl`), and
every reader of blocks (`reference_support`, `genotype_evidence_at`, `query`, `concordance`, `consensus`,
the panel reads) answers there as at any no-call block, before any absence rule; `absence_means` does not
change (`weak_reference` stays, the blocks being no evidence of the caller's own), and outside the spans
the silence reads as before. A `calls` row inside a span is the caller's own statement and answers there,
as a row always does before a block; the load's warning counts such rows. Stated means: the facet's
`reference` (from `##reference=`, the caller's command line or every `##contig`'s `assembly=`) names an
edition built from those sets (`masked.names_masked_edition`: NCBI's set names, UCSC's `hg38.analysisSet`,
GIAB's and ENCODE's renamings, the 1000 Genomes' `GRCh38_full_analysis_set_plus_decoy_hla`, bwakit's
`hs38`/`hs38a`/`hs38DH`, the GATK bundle's `Homo_sapiens_assembly38`; of names joined by `/`, `GRCh38/hs38DH`, any one), or a `##contig` md5 equals the
masked chromosome's (NCBI's `M5:`), which masks that contig whatever the name says. Editions masked
further than the sets hold the same 49 spans, since masking only adds `N`, and are read so, with a warning
that what else they mask is not read (RM343, `masked.names_masked_further`): DRAGEN-GATK's
`Homo_sapiens_assembly38_masked` (the GATK bundle's FASTA with alt and HLA contigs masked; its dictionary states
NCBI's six md5s) and GIAB's `maskedGRC` sets (the no-alt set with the GRC's exclusions masked too: on chr9, chr13,
chr16, chr21 and chrX in v2 and v3, on chr21 alone in the first 2021 set; their chr21 has another md5, the other five
masked chromosomes NCBI's, all read, RM370). Never assumed: a
reference not named, written `<file>`, UCSC's `hg38.fa` or Ensembl's release-less file name changes
nothing (Ensembl's releases 79 to 109 write chrY's PARs as `N`, and that chrY's md5 is NCBI's masked chrY's,
measured on every release, RM370; a stated md5 is the only way such a file is told. Releases 76 to 78 write the PARs
and 78 runs, 203,744 bases, inside chrY's centromere model as `N`, another md5: since RM377 that md5 masks chrY with
those 80 spans, `just_vcf/grch38_ensembl_76_78_chrY_masks.txt`, measured against release 110 and checked by writing
them `N` over UCSC's unmasked chrY, which gives that md5, docs/PROVENANCE.md). A stated md5 is the sequence's identity,
so a contig whose md5 is a masked sequence's (`masked.masked_sequences`: the sets' six and Ensembl 76 to 78's chrY)
takes that sequence's spans whatever the name says: the analysis sets named beside Ensembl 76 to 78's chrY md5 mask
the sets' five and that chrY's 80 spans. The load warning names each edition whose spans it reads. Where
the header declares contigs, only the declared masked ones are read. A contig whose `##contig` line states
another length or md5, or is declared twice, is left as it is, with a warning; nothing is masked, with a
warning, where the header records a liftover (the rows were moved from another reference), where
`##reference=` and the caller name two references, or where the facet's assembly is not GRCh38. The
blocks are added to a facet with no blocks of its own, or whose producer omits what it called reference,
and whose header states no type other than `wgs`. That is decided before the rows are typed (RM4), so a
facet later read as an exome or of unknown type gets them too, where they say no more than its silence
already did. A gVCF's silence outside its blocks is unknown already, and its own blocks are left as they
are. The store's collection
is not a source for this: `ref_seqcol_digest` is matched to the facet by length unless the header states
md5s, and where it does those md5s answer. `ReferenceStore.masked_contigs(digest)` lists a collection's
sequences whose md5 is a masked chromosome's (RM343; Ensembl 76 to 78's chrY too, RM377): it says which sequences
are masked, never which edition or release a collection is, and `load` does not read it. Nor does anything else, so
the store records no edition or release of its own: `add_fasta` keeps no stated edition alias until a reader needs
one (RM377).

**Written out, the edition is restated, not the spans (RM342).** `write_vcf` writes the facet's `reference` as
`##reference=` (as held: a base name, `<file>`, names joined by `/`) beside the `##contig` md5s the facet
stated, and declares every masked contig, row or not. The span blocks are never written as records, with
`blocks=True` or not: written as `./.` blocks they would be blocks of the file's own, which a load reads as a
gVCF (`absence_means = blocks`), turning the silence everywhere else unknown. Where they are the facet's only
blocks, a load of the file derives the same blocks from the header (`VcfWritten.blocks_restated`); beside
blocks of the facet's own it derives none and reads the spans as outside its blocks, unknown either way, and
they are counted in `blocks_not_written` with a warning. A facet whose header named the edition but that the
load did not mask (a recorded liftover, two references named; the written header carries neither) gets no
`##reference` line, with a warning, so the reload reads the spans as the facet does. `write_vcf_zarr` writes the
same `reference` into `vcf_meta_information` and names the spans apart from the blocks a store lacks
(`blocks_restated`), since a store lacking any block reads its absence as unknown; it keeps no md5, so spans
stated by md5 alone are among the blocks it lacks. A contig is restated only where the reload masks the same
sequence the facet holds (`masked.span_blocks` names it by the spans held, `masked.restate` compares the two;
RM377): Ensembl 76 to 78's chrY written to a store beside the analysis sets' name would reload as the sets' chrY,
two spans of its 80, so its 80 blocks count among those the store lacks, not as restated.

**Absence is per variant class.** `weak_reference` and `reference` hold only for the classes in the facet's
`variant_classes`; for any other class, absence is unknown. A small-variant caller that wrote no
symbolic ALT says nothing about SVs. And a whole genome cut down to one class keeps
`callset_type = wgs` (the assay did not change) but gets a `content_filter` (`snv_only`, `indel_only`,
`sv_only`). Its absences say nothing about the classes cut away, even where a residue of them is
present (`bcftools view -v snps` keeps a multi-allelic site whose other ALT is an indel), and the cut
holds them back for the kept class too. That holds for an indel-only half as for an SNV-only one: it
reads `wgs` at a floor of its own (Decision 5), since the label says what was sequenced and the filter
says what was kept, and only the filter gates absence. The panel reads
(`just_vcf.site_genotypes`, and somalier's `--unknown`) take a weak or omitted reference as an SNV's
only where `absence_is_reference(facet, "snv", force=True)` is True, so an indel-only half's silence at
an SNV site is unknown. Its rows there say nothing either (RM302, the rule `concordance` and
`consensus` read rows by, RM299 and RM300): where `callset.class_gate(facet, "snv")` says the facet
carries no SNV (none among its `variant_classes` where it wrote alleles of another class, or its
`content_filter` cut SNVs away, even where a residue is left), `read_site_genotypes` reads no row of
it at a panel site, `basis = class_not_carried`, unknown and still a row there, so the absence rule
does not reach it either. An indel-only facet's hom-ref insertion row at a panel SNV's position has
the haplotypes REF and REF, both panel alleles, and read as zero copies of the panel's ALT. A facet
whose classes were not counted (null), or were counted and hold no allele of any class (`[]`,
`no_variant_allele`, below), is read as before. An array is read per probe instead (RM303,
`callset.reads_per_probe`): only its rows that probe an SNV (`callset.row_class_expr`), or whose class
cannot be told (an export read before `resolve_ref`), are rows at a panel site, whatever classes the
chip carries, and a site where it wrote rows but none an SNV probe's is `class_not_carried`: a hom-ref
insertion probe row (`DD`, a one-base REF twice) at a panel SNV's position read as zero copies.
`ancestry` counts such sites apart (`SiteDosages.n_class_not_carried`,
`AncestryEstimate.n_sites_class_not_carried`). `query`'s `carries` reads a row at the asked position
by the same rules (RM304): where no row states the asked allele and the rows there would read the site
as genotyped without it (`site_genotyped`, `carried=False` for an SNV), a facet `class_gate` says
carries no allele of the asked class, or an array whose rows reaching the span all probe another
class, answers `basis = class_not_carried`, `carried` unknown, still rows there, so no block or
absence rule reads the position. A row that states the asked allele is read as it is, as
`concordance` reads a matched allele. Blocks are read by RM303's rule ("A probe-shaped block speaks
for an SNV at its base only", below): a `ref` block answers `carried=False` only for an SNV; a one-base
`ref` block of a facet whose blocks are probe-shaped (`callset.blocks_per_probe`) is no block at all for
an insertion, a deletion or an MNV, so where only such blocks reach the span the answer is
`class_not_carried`, carried unknown, with no evidence basis (audit 19: `query` read them `ref_block`
until then); a longer block, and a caller's gVCF block, even one cut to one class, is read as before.

`absence_is_reference(facet_row, variant_class, force=False)` is the rule in code, for just-vcf and
for consumers that restore hom-ref themselves (just-prs, just-dna-lite). A position is absent when no
`calls` row and no `blocks` row covers it. It returns `True` only when
`absence_means` is `weak_reference` or `reference`, the class is present in `variant_classes`, and the facet has no
`content_filter`. `force=True` lifts the hold for the filter's kept class only. Every other case is
`None`, never `False`, including `blocks` (a gVCF decides per position, in its `blocks` frame). Any
hom-ref restoration from absence that just-vcf grows must ask it, and refuse a facet with a
`content_filter` unless called with `force=True`.

`absence_support(facet_row, variant_class, force=False)` gives the same answer with the gate that
decided it (`AbsenceReason`, just-vcf's own vocabulary), so a refusal says why. It reads as reference
under `whole_genome_silence` (`weak_reference`), `omitted_called_reference` (`reference`) and
`content_filter_forced` (either, on a filtered genome, for the kept class, with `force=True`). It is
unknown under `outside_blocks` (`blocks`); under `array`, `targeted` (an exome or a panel), `imputed`,
`callset_type_unknown` (a null type) or `absence_not_carried` (a whole genome: a derived facet whose
producer withheld what its absence means, as `liftover` and `consensus` do), from the facet's
`callset_type`, when `absence_means` is `unknown`; and
under `class_not_counted`, `no_variant_allele`, `class_not_called`, `content_filter_held` (the kept
class, without `force`) and `class_cut_by_filter`, which a class the filter cut gets even where the
facet wrote none of it (the cut is why). `no_variant_allele` is a facet whose classes were counted and
hold no allele of any class (`[]`: every row hom-ref, as a genotype table of hom-ref rows counts once
`resolve_ref` reads it, or a VCF of `ALT .` rows). Such a list names no class the facet lacks any more
than a null does, so it is unknown for every class, and apart from `class_not_called`, which says the
facet wrote alleles and none of the asked class (audit 18). Nor is it in `callset.CLASS_UNSAID`
(`class_not_called` and `class_cut_by_filter`), the gates under which `concordance`, `consensus` and
the panel reads do not read the facet's rows for the class either: its rows are read.
`absence_is_reference` is its `reads_reference`, so the two cannot drift.
`reference_support` ("Graded genotype evidence", below) is the hom-ref restoration just-vcf grows: per
asked position it answers from a call, a block or this rule, and never reads an absence as reference
where `absence_support` does not.

**On an array, an absence has a cause (RM281).** An array's absence stays `unknown`, but
`chip_absence(loaded, sites)` says why, per asked site (`chrom` canonical, `pos` 1-based), from the
probe set of the facet's `chip` on its `assembly_label` (`just_vcf.probes.probe_set`):
`absence_cause` is `in_export` (the export has a genotype there: an allele called in any of its rows
at the site, or a text it could not split), `no_call` (the chip probed the site and the export gives
no genotype: a no-call it wrote, `--` or AncestryDNA's `0 0`, every allele null; or, from the probe
set, a site the export has no row at, a no-call it dropped or a probe left out of this release) or
`not_on_chip` (no probe there). A written no-call is `no_call` with or without a probe set, since the
row shows the chip looked. The sites with no row get null when there is no probe set (chip or
assembly unknown, or nothing configured or learned), and every site when the facet is not an array
(an array is a `genotype_table` facet whose `callset_type` is `array` or null: a VCF, a site table, an
annotation export and a CGI callset are not, though they state no VCF version either); the answer
carries the reason. Neither cause is ever evidence of reference. A probe set is one of two kinds
(`ProbeSetKind`): `manifest`, the chip's own Illumina manifest when a Final Report names it
(`illumina:<manifest>`) and it is configured (`JUST_VCF_MANIFESTS_DIR`), its probes on that build
(`Chr 0` probes are unplaced and left out); or `learned`, the positions at least half of the exports
of that chip carry, written into the cache by `learn_probe_sets` from three exports or more, for a
vendor that publishes no manifest (23andMe and AncestryDNA write a row per probe, no-calls included).
Not the union: one mislabelled export would put its whole coordinate system on the chip. A
platform family named by marker overlap (`illumina_gsa`, `illumina_omniexpress`) has none: another
version's manifest would put probes on the chip that it may not carry. A learned set is as complete as
the exports it was learned from; `of_exports` and each site's `exports` count say how many. The cause
is computed on request, not stored: it changes when a probe set is learned or configured, and the facet
does not.

`content_filter` comes from the strongest evidence that settles it, and each weaker piece that
disagrees is a warning naming both sides; the strongest is kept:

1. **The rows** (`content_filter_basis = rows`): at least `MIN_FILTER_ALLELES` (10,000) ALT alleles of
   one class, and the other classes together at most `MAX_FILTER_RESIDUE` (1%) of all ALT alleles. At
   or above `MIN_UNFILTERED_RESIDUE` (5%) the rows show no filter, and they then overrule a header line
   or a file name that says otherwise (a `bcftools concat` of the two halves keeps the first half's
   `view -v snps` line). Between the two, or with fewer alleles, the rows do not settle it.
2. **A header line** (`stated`): a bcftools `view`/`filter` command line with `-v`/`--types`,
   `-V`/`--exclude-types` or an `-i`/`-e` expression that is a bare `TYPE` comparison and no soft
   filter (`-s`), or a GATK SelectVariants line with one select type. `##source=DRAGEN_SNV` is not
   one: it names DRAGEN's small-variant caller, which writes indels under the same line.
3. **The file name** (`file_name`), only when nothing above speaks: one class word between
   separators (`.snp.`, `.snps.`, `.snv.`, `.indel.`, `.indels.`, `.sv.`, `.cnv.`). `hard-filtered`
   is quality filtering and names no class. Warnings quote the word, never the name.

A genotype table has no REF, and so no ALT, at load, so its `variant_classes` is null there; its
absence is `unknown` anyway. `resolve_ref` counts them once it has read REF and derived the ALTs
(RM301, `RESOLVE_VERSION` 15), the same way into the same field: ALT alleles per class, each classed
against the REF read for its row, a hom-ref row none. A table and its VCF export of the same calls
so give the same classes. A row left unread carries no class: a no-call, a row on a contig not read,
and an `I`/`D` code no manifest resolved (RM281), so a table whose codes were left unread counts no
indel, and one whose codes were resolved counts an indel for each resolved row that calls the allele
that is not REF (a hom-ref code row holds no ALT, as its VCF export writes ALT `.`). Where REF was
read on no row, no ALT is known and the classes stay null, not `[]`. Without the count `class_gate`
answered `class_not_counted` for a table, so its SNV row at the base another facet's insertion is
anchored on still read as zero copies of the insertion (RM299, RM300). A table whose every read row
is hom-ref counts `[]`: `class_gate` answers `no_variant_allele` for every class, unknown, so its rows
are still read and its hom-ref row where another facet calls an allele is zero copies of it (audit
18). A table gets no
`content_filter`: an array's few indels are the chip's probe design, not rows cut down to one class,
and a rows basis would read most chips `snv_only` and so cut away the indel rows a chip did resolve.
The other loaders that read a REF and ALT count them as the VCF loader does: the
PGP key=value table, and CGI's native `var` and `masterVarBeta`, whose unanchored alleles (`""`, a
deletion's ALT or an insertion point's REF) are indels. Their content filter rests on the rows and
the file name; neither format has a header line that records a filtering command. Counting `""`
matters there: CGI writes every indel unanchored, so a genome counted without them would read
`snv_only`.

Measured 2026-10-22 on PGP-HMS uploads: the other classes are 0% of eleven `.snp.`/`.snps.` and
`.indel.`/`.indels.` halves (five with no header line to say so, Isaac and CASAVA; three cut by GATK
SelectVariants, three by `bcftools filter -i 'TYPE=…'`), 0.16% of a `bcftools view -v snps` DRAGEN
half and 0.48% of its `-v indels` half;
indels are 20.5% of an unsplit DRAGEN genome's ALT alleles (`##source=DRAGEN_SNV`) and 25.8% of a
local DeepVariant genome's. DRAGEN's `.cnv.` files and Manta's `.sv.` file hold under 10,000 alleles,
so their filter rests on the header or the name.

## Decision 5: the facet table and provenance (charter 5, 6)

Provenance that is constant across a file lives once in a `facets` frame. Each row of `calls` and
`blocks` carries only `facet_id`, plus the provenance that actually varies per row (`source_ref` and
`ref_check`, Decision 2).

`facets` columns, all nullable unless marked:

| Column | Meaning |
|---|---|
| `facet_id` (required) | deterministic: a digest of the source bytes, the archive member, the sample and the load options. Loading the same file twice gives the same id (charter 12) |
| `source_sha256`, `source_path`, `member` | what was read. The path is a label, not identity |
| `format_id`, `family` | from `sniff` |
| `vendor`, `caller`, `caller_version` | the RM2 `source` detector, from header lines only. Null = not identifiable, never guessed. `vendor` is the party the header names as delivering the file (`##center`, `##generatedby`), falling back to the format's own vendor (`vcf_cgi`); a caller's maker is not a vendor. `caller` is the program that wrote the genotypes; tools that only touched the file afterwards (GATK SelectVariants, ApplyVQSR, bcftools view) are not evidence. Two callers in one header leave both fields null, with a warning; so do two versions of one caller for `caller_version`, compared as written. A `caller_version` written as a path or a file name (`##DeepVariant_version=/home/<name>/…`) is `<path>`, as a step's version in `method_steps` is, and so is each such version a conflict warning quotes. `Strelka2` is named from `##source=strelka` only beside its germline `##content=strelka germline small-variant calls`, its version from `##source_version` (Strelka 2.7.0 on; to 2.6.0 the same program wrote `##source=starling` and reads as `Isaac Variant Caller`). Strelka 1's somatic caller writes the same source line with a 2.0.x version, so a somatic Strelka header, of either generation, leaves `caller` null (RM321) |
| `ploidy_statements` | the header's ploidy lines verbatim, in header order (RM269 half 1); for a PLINK 2 fileset, the sample's `.psam` SEX as `SEX=<value>` (RM360): a meta line whose key names a ploidy or karyotype (DRAGEN `##referenceSexKaryotype=XY`, CGI `##source_MAX_PLOIDY`), and each ploidy option of a recorded command line, prefixed with the line it came from (`GATKCommandLine HaplotypeCaller: --sample-ploidy 2`, `bcftools_callCommand: --ploidy GRCh38`). An option whose value is a path writes `<path>` for it. No vocabulary: reading a model out of these is the karyotype work's job. `[]` = a VCF header with none; null = not a VCF. just-vcf's own shape |
| `sample` | the sample column name, verbatim; for a CGI native file its `#ASSEMBLY_ID`, which CGI's VCF uses as its sample column. **Identifying**: PGP uploads carry real names here. Logs, warnings and error messages name the `facet_id`, never the sample |
| `assembly_label`, `assembly_label_basis` | e.g. `GRCh37`; basis is `stated` (header), `inferred` or null. A stated label is kept when the lengths disagree, with a warning (RM4, below). `inferred` has three sources: a VCF's contig lengths at load (RM4), an array's own rows scored against the reference by `resolve_ref` (F9, Decision 2), and a lifted facet's target collection (`liftover`, "Lifting"). A consumer tells them apart by `relation = liftover_to` for the third, then by `header_contigs`, which only the first has |
| `seqcol_digest` | refget Sequence Collection digest (charter 3). Null until computed; the label never stands in for it. No VCF header can give it (below) |
| `sorted_name_length_pairs_digest` | the seqcol `sorted_name_length_pairs` attribute digest of the header's `##contig` names (verbatim) and lengths: the coordinate system, not the collection. Null when a contig has no length or there are none |
| `ref_seqcol_digest` | the Sequence Collection `ref` was read from (RM3, `resolve_ref`). Null until REF is read. It is kept apart from `seqcol_digest`: the reference that checks the facet is not evidence of the facet's own collection, and filling one from the other would make that check agree with itself |
| `resolve_version` | the `RESOLVE_VERSION` of the `resolve_ref` that read REF (u32). Null until REF is read, and on a facet a store migrated from before 0.0.20 whose REF was read (not recorded). A derived facet keeps its parent's; a consensus its parents' where they share one, else null. `resolve_ref` keeps the `facet_id`, so this column, `ref_seqcol_digest` and `resolve_inputs` are what tell two REF states of one facet apart (the durable store refuses an add that meets a held facet in another). just-vcf's own shape |
| `resolve_inputs` | what else `resolve_ref` read rows with: a 16-hex digest over the chip manifests whose indel probes read an array's `I`/`D` codes and whose SNV allele pairs read a mixed strand's withheld rows (`probes.catalog_digest` of each, so the manifests' bytes and `PROBES_VERSION`, and for a chip read per probe, 23andMe v3 and v4, the orientations its table lists). Null until REF is read, where no manifest read a row (a VCF, an array with no code row and no strand withheld, or none configured), and on an array or consensus facet a store migrated from before 0.0.21 whose REF was read (not recorded). A derived facet keeps its parent's. A consensus has a digest of its parents' REF states instead (each parent's `facet_id`, `ref_seqcol_digest`, `resolve_version` and `resolve_inputs`), always set, since its `resolve_version` is null wherever they differ. With `ref_seqcol_digest` and `resolve_version` it is the facet's REF state (`store.REF_STATE`). just-vcf's own shape |
| `callset_type` | `wgs`, `wes`, `panel`, `array`, `imputed`, or null (RM4, below). A VCF gets `array` or `imputed` where its header says what the content is (Illumina GenotypingToVCF, a 23andMe conversion, Gencove, Minimac, Genes for Good: the `source` detector, RM2); otherwise RM4 infers it from the rows |
| `absence_means` | Decision 4 |
| `variant_classes` | `list[struct{variant_class, alleles}]`: the ALT alleles of each class the rows carry, counted at load (a genotype table's by `resolve_ref`, once its REF is read, RM301), in the order `snv`, `mnv`, `indel`, `sv`, a class with none left out. `snv` and `mnv` are sequence ALTs as long as their REF (one base, more); `indel` a sequence ALT of another length (the empty allele `""` included: an unanchored deletion, F12's `-`), whatever its length; `sv` a symbolic ALT or a breakend. `<*>`, `*`, `<CGA_NOCALL>` and ALT `.` are no class, and neither is an ALT of letters outside `ACGTN`, which is no VCF allele (Veritas's `CNV`, F15; counted in a load warning). `[]` = a facet whose rows carry REF and ALT and no variant allele, which names no class it carries or lacks (`class_gate`'s `no_variant_allele`, unknown, audit 18); null = not counted (a genotype table before `resolve_ref` reads its REF, or one whose REF was read on no row). just-vcf's own shape |
| `content_filter` | `snv_only`, `indel_only`, `sv_only`: the one class the rows were cut down to, or null when no evidence settles one. Never inferred for a facet whose `callset_type` is `array` (RM303): a chip is mostly SNV probes and its few indel probes are its design, not a cut, and its rows are read per probe. Decision 4 says what it does to absence |
| `content_filter_basis` | `rows`, `stated` (a header line records the filtering command) or `file_name` (only the name's words say so); null with a null `content_filter` |
| `phasing_method` | the tool and version of the one `phase` step in `method_steps` (`Eagle 2.3.5+htslib-1.4`, `DRAGEN 05.021.408.3.4.11`, `WhatsHap 1.7`). Null when the header records no phasing step, or more than one (with a warning). A caller counts as phasing its own calls only where the header declares FORMAT `PS` in that caller's own words (`method_steps`, below) |
| `reference` | the reference the header says the rows are against: the base name of `##reference=` (`hg38.fa`, `human_g1k_v37.fasta`; DRAGEN's `…/<dir>/reference.bin` gives `<dir>`), written `<file>` unless every word of it is a known reference's (`source._known_reference`: an assembly word such as `hg38`, `GRCh37`, `hs37d5`, `GCA_000001405`, `chm13`, `rCRS`, beside the bundles' descriptors and extensions; words split at `.`, `_`, `-`, `+`, `:`, `/` and spaces, and words glued in camel case or after a number read piece by piece, `GRCh37p13`, `1000GenomesGRCh37`), since a base name can carry a person's or a lab's name (`ALICESMITH-hg38.fa`, `PlantedGRCh37`); a bare number (`38`, as Broad's hg38 dictionary writes `AS:`) names no assembly and is withheld too. Names joined by `/` where nothing marks a path (no leading separator or URL, no file extension, every part a known name on its own) are one value, not cut (RM340: Genes for Good's `GRCh37/Mito:rCRS`, `GRCh38/hg38`); any other `/` is a path's (`plantedlab/hg38.fa`, `hg19/hg19.fa` give the file's name), and comparisons read the last of the joined names, as the cut did; or, with no such line, the one reference the call steps' command lines name (`--reference`, `reference_sequence=`, `--ref-dir`, freeBayes `-f`); or, with neither, the one `assembly=` every `##contig` line states (a `###reference=` or `###contig` line, F7's Veritas uploads, counts as one, as the build hints read it, RM340; RM331: GIAB's HG002 benchmark writes `human_GRCh38_no_alt_analysis_set.fasta` on each of its 195 lines and has no `##reference=`), with only the quotes the VCF spec allows trimmed, a path cut to its base name and withheld as `<file>` by the same rule, never mapped to a label. A bare value (not a path) that names only the species (`Homo sapiens`, `human`, in `##reference=` or `assembly=`) states no reference, as an empty one does: it is neither kept nor written `<file>` (RM340). Lines that state different values, or a reference only some lines name (an empty or species-only `assembly=` names none), leave it null with one warning counting the lines; no tagged line, no warning. Two references leave it null with a warning, and a null they leave stays null whatever the `##contig` lines state. Where `##reference=` or the caller's reference is kept and every `##contig` line states one `assembly=` written differently, a warning says so, but only where both are sequence file names (`.fa`, `.fasta`, `.fna`, `.2bit`, compressed or not) or neither is: `build37.fa.bz2` beside `assembly=B37` names one build two ways, and whether two such names agree is the build hints' question (`assembly_label`, which warns when the header names conflicting builds), not a mapping made here. Which header line gave the value is not recorded: every source is the header, so the column's meaning does not change. A `##reference=` that differs from the caller's command line is kept, with a warning unless a `lift` step is recorded: a lift the header does not name (Picard LiftoverVcf writes no line) shows up this way. Both checks compare the base names as written, before either is written `<file>`, so two different unknown files are two references; their warnings name no file. A label, never identity: `seqcol_digest` is that. just-vcf's own |
| `aligner`, `aligner_version` | the tool of the one `align` step: today only DRAGEN, where its command line says `--enable-map-align true`. Null when no header line records an alignment, which is most files: the callers that read a BAM do not copy its `@PG` lines |
| `stated_library` | the sequencing library (the read set) the calls were made from, as the caller states it at `load(..., stated_library=...)` or `load_rows` (RM320): a label, verbatim, never read from the file, never inferred. Null = not stated. Facets of one library share reads, so they are not independent evidence. Like `subject` it is a claim, not identity: `facet_id` does not digest it, and it can identify a person if the caller makes it so. Every derived step's facet inherits its parent's; a consensus its parents' where they all state the same, else null. just-vcf's own shape |
| `stated_aligner` | the aligner as the caller states it (`stated_aligner=...`, RM320), kept as written beside the header-read `aligner` and never mixed with it: neither fills the other. Where the header records an aligner that is not this one (compared case-insensitively, spaces at either end aside), both are kept and the load warns, one line per header aligner with a count of facets, choosing neither; a header that records none does not disagree. Null = not stated. Not in `facet_id`; inherited as `stated_library` is. just-vcf's own shape |
| `stated_route` | how the reads reached the reference the calls are on, as the caller states it (`stated_route=...`, RM320): `linear` (a linear aligner, onto it), `lifted_reads` (aligned to another assembly and the alignments lifted onto it before calling), `graph_projected` (aligned to a pangenome graph and projected onto it). A constrained vocabulary, `schema.STATED_ROUTES`, that grows additively, so a string; anything else is refused with `ValueError` before the file is read. A lift of the calls is no route: that is a `liftover_to` link (Decision 12), and a lifted facet keeps its parent's route. Null = not stated. Not in `facet_id`; inherited as `stated_library` is. just-vcf's own shape |
| `method_steps` | `list[struct{tool, version, role, options, line}]`: every step the header records, in the order the steps ran (charter 6). `role` is one of `align`, `call`, `filter`, `normalize`, `merge`, `lift`, `annotate`, `phase`, `other` (`schema.STEP_ROLES`, an open vocabulary, so a string). `options` are the step's key options as written (`-m -both`, `selectTypeToInclude=[SNP]`, `mode=SNP`), from a list kept per tool: inputs, outputs, sample names and defaults are not kept, a path or file name is written `<path>`, a reference or chain keeps its base name where it is a known reference's, as `reference` does, else `<file>`. A `tool` or `version` written as a path (`/home/<name>/bin/CrossMap`) is `<path>` too. `line` is the meta key it came from. One call step per caller name; command lines of the same caller add their options to it. Order is header order, except that steps whose line states a run date (GATK, DRAGEN, bcftools) are sorted by it among the places they hold, since htsjdk writes meta lines sorted by text. These are the steps the header records: a facet just-vcf derived (`normalize`, `liftover`, `rejoin_split`) keeps its parent's list, and what just-vcf did is in `links.provenance` (Decision 12). Each facet of a caller split (Decision 8) carries the whole file's chain, both call steps and the merge; `caller` says which half it is. `[]` = a VCF header that records no step; null = not a VCF. just-vcf's own shape (charter 2) |
| `derived_from`, `relation` | parent facet and how: `liftover_to` (Cat-VRS, written by `liftover`), or a documented just-vcf relation (`caller_split`, `merge`, `normalized`, `split_rejoined`, `appended_export`, and `imputed_from`, which only a caller states, Decision 12). `appended_export`, like `caller_split`, has no parent: a second export appended to a file after the first, in another layout (F3), loaded as its own facet beside the first's; `derived_from` stays null, since neither export was made from the other, and the two share `source_sha256` and `member` (below, "Two exports in one file"). A facet with several parents (`merge`) has `derived_from` null and its parents in `links` (Decision 12), which also links a caller split's facets and an appended export to the first; Decision 12 states how the two agree |
| `contig_map` | `list[struct{source, chrom}]`: how this file's contig names were mapped (Decision 7) |
| `header_contigs` | `list[struct{name, length, md5}]` from `##contig` lines. It is evidence for the assembly (RM4) and for the seqcol digest, not the digest itself |
| `vcf_version` | from `##fileformat`. It decides how `GP` is scaled (Decision 3) |
| `sample_meta` | the file's `##SAMPLE` and `##PEDIGREE` lines for this sample, verbatim. Pedigree becomes GA4GH Pedigree later (charter) |
| `dropped_fields` | INFO/FORMAT keys present in the file but not carried (Decision 9); a key `keep_fields` read into `calls.extra` is carried and not listed, one it asked for and could not read still is. For a delimited table, the file's own column names that no frame column carries (a Final Report's `GenCall Score`), or, where the file names none, the format's names for them; for CGI's native files and the key=value table, their columns and keys. `[]` = the loader read the file's fields and dropped none (every 23andMe-layout table: its four fields are all carried; `load_rows`, which refuses a column it does not carry). Null = the format has no notion of fields; no loaded format is one today. A derived facet keeps its parent's |
| `split_marker` | the declared split-marker INFO key(s), comma-joined, when any record was tagged as split off a multi-allelic site (vt's `OLD_MULTIALLELIC`, `write_vcf`'s `JUST_VCF_SPLIT`, a bcftools `--old-rec-tag` key). Null = no record was tagged, which is not "not split": see `split_signal` |
| `gl_source` | which FORMAT key a VCF facet's `gl` is read from, by the header's declarations: `gl`, `pl`, or `gl_over_pl` where both are declared (a row's `gl` is its GL, and its PL only where the GL is missing or does not fit the genotypes; which key a given row took is not kept). A key declared with a fixed count or a refused Type is not read, so it does not count; one the rows use undeclared, which the loader declares, does. CGAPipeline's phred-unit GL is `gl`: the value names the key, the scale is in a load warning. Null = the facet carries no likelihoods: not a VCF, or a header with neither key, and then `gl` is null on every row. A derived facet keeps its parent's. just-vcf's own shape |
| `derivation_inputs` | `list[struct{role, name, sha256}]`: the files a derived facet was made with besides its parent and its reference collection (`ref_seqcol_digest`). A liftover writes its chain (`role = chain`, the file's name, not its path, and the sha256 of its bytes). Null on a facet read from a file, but for a PLINK 2 fileset's load restricted to a site list (RM372), which writes the list (`role = site_list`, `name` null, `sha256` its digest, "A site list" under PLINK 2 filesets). just-vcf's own shape |
| `chip`, `chip_basis` | the genotyping chip an array export came from (RM4, `just_vcf.chip`), and how it is known: `stated` (the header names it: AncestryDNA's array version, a Final Report's `Content` manifest, Living DNA's genotype chip) or `inferred` (a 23andMe export's row count and internal-id profile both point at one generation; a preamble-less table in its layout is read so when it carries 23andMe's `i…` ids; an FTDNA or MyHeritage export, or a Final Report that names no manifest, whose rsids one Illumina manifest clearly holds, by marker overlap, its recall measured over the chromosomes the export carries, so an FTDNA X-only export reads its chip). An open vocabulary: `23andme_v1_v2` (the two are not told apart), `23andme_v3`, `23andme_v4`, `23andme_v5`, `ancestrydna_v1`, `ancestrydna_v2`, `living_dna_sirius`, `illumina:<manifest>` as a Final Report names it, and the platform families `illumina_gsa` and `illumina_omniexpress`, which only marker overlap names: a stated value carries the manifest, an inferred one the family. The overlap compares with every GRCh37 manifest of each family (GSA v1.0, v2.0 and v3.0; OmniExpress-12 v1.0 and v1.1, OmniExpress-24 v1.0 to v1.4; `chip.CHIP_VERSIONS`) and takes each family's best, but names the family: a family's versions share 92-100% of their sampled rsids, so the overlap does not tell versions apart, and the warning names the best manifest without claiming it. Null = unknown (a statement with no entry is quoted in a warning; an overlap that names no chip says why in one) or not an array. just-vcf's own shape |
| `strand_check` | `forward` or `mixed`: what `resolve_ref` found about the strand an array's genotypes are written on (F13, Decision 2). Null = not checked: not an array, REF not read yet, or too few heterozygous rows. Never read as forward |
| `subject` | the person the facet belongs to, as the caller labels them (RM273): supplied at `load(..., subject=...)`, never read from the file, never a sample name, never inferred. Null = not supplied. Every derived step's facet inherits its parent's. It is a claim, not identity: `facet_id` does not digest it, so one file loaded under two subjects gives one `facet_id` twice. It identifies a person if the caller makes it so: logs, warnings and errors name the `facet_id`, never the subject. Grouping by it and the check of the claim are under "Facets of one person" below. just-vcf's own shape |

No load timestamp: it would break determinism, and the file digest already says which bytes were read.

Where this table says when a column is null, `tests/test_load_seams.py` holds it per format: it loads
every format's example and fails on a null column without a stated reason. A column added here gets
its reasons there, or the loaders fill it.

**Assembly identity from a VCF header (RM4, checked 2026-10-22).**

- `seqcol_digest` cannot be computed from a header. The top-level digest is taken over the `names`
  and `sequences` attributes (refget 0.12's schema: `inherent: [names, sequences]`), and `sequences`
  holds each contig's refget sha512t24u digest, which needs the bases. A `##contig` `md5` is another
  digest of the same bases and does not convert. Filling it from the label, or from a table keyed by
  names and lengths, would be a lookup standing in for content (charter 3): the public seqcol server
  holds two different collections for UCSC hg38's names and lengths, and two for hg19's. So it stays
  null until RM3 reads bases.
- `sorted_name_length_pairs_digest` is conformant on its own: it is an attribute the seqcol spec
  defines, computed with refget's own functions (checked against the six compliance vectors refget
  ships, and against the public server seqcolapi.databio.org, where the digests computed from UCSC
  hg19's and hg38's `chrom.sizes` equal this attribute of two registered collections each). It gets
  its own column rather than `seqcol_digest`'s, because it identifies a coordinate system, which
  several collections share.
  Names are verbatim, so `chr1` and `1` headers give different digests, as seqcol intends.
- `assembly_label` is inferred from primary-chromosome lengths against GRCh36 (NCBI36, hg18), GRCh37,
  GRCh38 and T2T-CHM13 (domain constants, `just_vcf.assembly`; GRCh36's from NCBI's assembly report for
  GCF_000001405.12, carried in `assets/ncbi_assembly_reports/`): at least three must match one
  assembly and none may match another or none. No primary length is shared between any two of them.
  The mitochondrion only contradicts (GRCh37, GRCh38 and T2T-CHM13 share 16,569; hg19's 16,571 counts
  as GRCh37, and is GRCh36's only one, as hg18 and Ensembl 54 carry it: NCBI's report lists no
  mitochondrion). So a header with only chrM, or with two GRCh36 chromosomes, leaves it null, never
  the assembly with the nearer lengths. Fewer, or a mixture, leaves it null. A stated label (sniff's
  header hints) is never replaced; a disagreement is a warning.

**`callset_type` and `absence_means` for a VCF (RM4).** From the spread of the facet's calls on the
primary assembly (`just_vcf.callset`, ported from just-dna-lite `detect_callset_scope`): `wgs` needs
at least 1,000,000 sites and 75% of the span within 10 kb of a call, or, for a facet whose
`content_filter` is `indel_only` (a genome cut to its indels), at least 116,000 sites at the same
breadth (`MIN_WGS_INDEL_SITES`: 1,000,000 sits 4.3x below the 4.3M sites of the smallest genome
just-dna-lite measured, and a genome carries 0.5–0.6M indels, so 500,000 / 4.3 = 116,279, rounded
down). The filter is decided first (Decision 4), from the same rows, so the floor reads the facet's own
column; breadth keeps an exome cut to its indels out, since its sites cluster. An SNV-only or
SV-only facet keeps the 1,000,000 floor. Since 2026-11-07 (audit 16) `wgs` also needs calls on all
22 autosomes, as `wes` does: breadth divides the reach by the span the sites spread over per contig,
so 116,000 indels 100 bp apart on chromosome 1 alone measured 100% and read `wgs`. Rejected: breadth
over the assembly's length, which would move just-dna-lite's calibrated breadth, ported unchanged.
`wes` 10,000–400,000 sites on all 22 autosomes with at most 60% breadth; `panel` 50–5,000 sites
reaching at most 50 Mb. A region
extract of a larger callset reads as `panel`, which is what its absences then mean. `imputed` when the
header names an imputation tool or declares an imputation INFO key. Every sequencing class needs a
read-evidence FORMAT key (AD, DP, GQ, PL, GL, MIN_DP) in the header. A site is a row with a sequence
ALT (bases `ACGTN`) or none; rows whose ALTs are all symbolic do not count, so a genome-wide SV callset is not `wgs`.
Anything between the bands is null. A CGAPipeline VCF typed `wgs` gets `absence_means = reference`
(Decision 4). A gVCF is not a callset type: its blocks set
`absence_means = blocks`, whatever its scope. Otherwise `wgs` gives `weak_reference` and every other
type, null included, `unknown`. A lifted facet is `unknown` whatever its type ("Lifting"). Measured on PGP-HMS uploads: four Genos exomes at 44,020–44,796 sites
and 13.6% breadth, about 400 Mb reached.

CGI's native `var` and `masterVarBeta` are typed `wgs` where `#TITLE` says the file is a whole
genome. Where the header is silent (28 of 250 PGP-HMS files have no `#TITLE`), the same rule reads
the rows; the read-evidence gate counts as met, since the format is CGAPipeline's own output from
reads. Either way `absence_means` stays `blocks`: the files state their reference calls. Rejected:
typing `wgs` from the format alone, which a region cut from a native file would then claim too.

There is no `ref_basis` column. A non-null `ref` always came from the facet's assembly sequence
(charter 10), so the basis would have one value. Which collection it came from is `ref_seqcol_digest`.

## Decision 6: the `calls` columns

With Decisions 1–5 as recommended:

| Column | Dtype | Null means |
|---|---|---|
| `facet_id` | `str` | never null |
| `chrom` | `str` | never null (Decision 7) |
| `pos` | `u32` | never null. 1-based, VCF `POS` |
| `end_pos` | `u32` | the length of the REF span is unknown (a 23andMe `I`/`D` row, a Living DNA run-together indel before RM3, an insertion point before `resolve_ref` reads its anchor). 1-based, inclusive. Rule below |
| `ids` | `list[str]` | the source had no id. rsids, 23andMe `i` ids and VCF `ID` split on `;`, in the order written. A table's id field (SelfDecode joins several ids of one site so, RM333) has each id trimmed and empty entries and `.` left out; a field with no id left is null. A `;` splits wherever it stands, inside brackets or quotes too: no id field a loader reads holds one inside a name (RM341: of the 514 million ids in the 692 PGP-HMS uploads of the table formats `load` reads, 2 hold brackets, SelfDecode indel probe names with the gene in parentheses, and none a `;` inside them; no loadable format's example has one). Promethease's `Name` does (`rs1333049(C;G)`, an rsid with its genotype); it has no loader, and one would take the genotype out of the name before splitting |
| `ref` | `str` | the assembly sequence has not been read yet (charter 10). Only ever filled from the sequence |
| `source_ref` | `str` | the source wrote no REF (arrays), or a step moved the row (`normalize`, `liftover` clear it). What the file wrote, as written |
| `source_ref_read` | `bool` | not known: a row a store migrated from before 0.0.27 could not prove ("Store migration"). True where the loader read a REF from the source for the row, whatever its value; False where the source gave none it could read (an array row, a site table's row whose REF text is unreadable). Set by every loader, carried by every step, never cleared by a move (Decision 2, RM314) |
| `ref_check` | `Enum` | there is no `source_ref` to compare, or it is the empty REF of an insertion point whose anchor `resolve_ref` read (no base to compare). `not_run`, `match`, `mismatch` or `unstated` (a source REF of only `N` over bases the reference reads, Decision 2) |
| `alts` | `list[str]` | the source did not say (a non-VCF row before RM3), or RM3 withheld it: an array row of a `strand_check = mixed` facet whose genotype reads differently on the two strands keeps `ref` and has `alts` and `gt` null (Decision 2). `[]` = a stated monomorphic record (ALT `.`). Symbolic alleles and `*` kept verbatim, except `<NON_REF>`, which is written `<*>` |
| `source_alleles` | `list[str]` | the source gave no vector to index (Decision 2) |
| `vrs_allele_ids` | `list[str]` | parallel to `[ref] + alts`, gnomAD's convention: the REF slot first, then one per ALT in `alts` order. An element is null when it was withheld (charter 4); the whole list is null when nothing was minted. Minting rule below ("When an id is minted") |
| `vrs_errors` | `list[str]` | parallel to `vrs_allele_ids`: what minting itself reported for an allele it tried and could not mint (`no_contig`, `refused`). Null where minting succeeded or never ran. Only facts that minting alone learns go here; see "Why an id is missing" below |
| `gt_alleles` | `list[str]` | the genotype text cannot be split into haplotypes without the site's alleles (Living DNA writes an indel's two allele sequences back to back, `CCA`; `resolve_ref` splits those where one split fits the reference, Decision 2), or is not readable at all (an array's, the key=value table's or Nirvana's, Decision 2); `source_gt` keeps the text. Entries null per uncalled haplotype |
| `gt` | `list[u8]` | there is no allele list to index yet, or RM3 withheld it with `alts` (a mixed-strand array, Decision 2), or the genotype text is not allele indices (the key=value table, Nirvana JSON; `source_gt` keeps it, Decision 2). Indices into `[source_ref] + alts` when the source wrote a REF, otherwise into `[ref] + alts` after RM3 (Decision 2) |
| `source_gt` | `str` | the source wrote no genotype text (a BCF encodes GT in binary). The file's raw text, not polars-bio's rewrite of it |
| `phased` | `list[bool]` | the source says nothing about phase for the whole row (every array export), or `gt` is withheld as genotype text that is not allele indices (the key=value table, Nirvana JSON, Decision 2). Otherwise parallel to `gt_alleles`, with an element null where the source did not say for that haplotype |
| `phase_sets` | `list[str]` | parallel to `gt_alleles`. The raw PS, PSL or CGI hapLink value. Null for an unphased haplotype, and for a phased one in its chromosome's implicit set. Keyed by kind: PS and hapLink per chromosome, PSL per file (Decision 2) |
| `phase_set_kinds` | `list[Enum]` | parallel to `phase_sets`: `ps`, `psl` or `cgi_haplink`. Null where the haplotype is unphased |
| `phase_set_ordinals` | `list[u32]` | the row has no PSL set or its PSO gave no value. Parallel to `gt_alleles`: FORMAT `PSO`, the order a haplotype's alleles are met along a derivative chromosome, on the slots in a PSL set; null elsewhere and per `.` (Decision 2) |
| `phase_set_qualities` | `list[u16]` | the row has no PSL set or its PSQ gave no value. Parallel to `gt_alleles`: FORMAT `PSQ`, the phred quality of each slot's PSL phasing (encoded like PQ), on the slots in a PSL set; null elsewhere, per `.` (unknown quality) and out of 0..65535 |
| `gl` | `list[f32]` | no likelihoods given |
| `gp` | `list[f32]` | no posteriors given |
| `dosage` | `f32` | no dosage given |
| `imputation_r2` | `f32` | the source wrote no INFO `R2` or `DR2` on the row, or several values (one per ALT of a multi-allelic site), or `R2` and `DR2` that differ (each counted). The imputation tool's estimate of the squared correlation between the site's imputed dosage and the true genotype: minimac's `R2`, Beagle's `DR2`, as written (rule below, "Imputation quality") |
| `imputation_empirical_r2` | `f32` | the source wrote no INFO `ER2` on the row: minimac writes it only on the sites the chip typed. minimac's empirical, leave-one-out r² there, as written |
| `evidence_basis` | `Enum` | never null. Origin only: `assay`, `ref_block`, `absence` (Decision 3) |
| `gq` | `u16` | not given, or outside 0..65535 (counted in the warnings) |
| `hq` | `list[u16]` | no slot has a score. Parallel to `gt`: a phred-scaled confidence in each haplotype's call (VCF's reserved FORMAT `HQ`, haplotype qualities). From CGI's native files, `varScoreEAF` per haplotype, the lowest of a `var` haplotype's sub-rows (rule in "CGI's allele scores", below); from a VCF, FORMAT `HQ` per GT allele (rule in "A VCF's haplotype qualities", below). An element null on an uncalled (`.`, `?`) or partly called slot, where the source gave none, or outside 0..65535 (counted). `write_vcf` writes it as FORMAT `HQ` (`Number=2`; a haploid row as `51,.`; a row of more than two GT alleles left out, counted), `write_vcf_zarr` as `call_HQ` on the ploidy dimension |
| `dp` | `u32` | not given |
| `ad` | `list[u32]` | not given |
| `qual` | `f32` | not given. It is the confidence in what ALT asserts: that the variant is there on a variant record, and that no variant is there on a monomorphic record (`alts = []`, where VCF defines it as `-10·log10 P(variant)`). The same threshold therefore works on both |
| `filters` | `list[str]` | the source said `.` or has no filter column. `["PASS"]` is literal. Site-level |
| `sample_filters` | `list[str]` | FORMAT `FT`: whether *this sample's* genotype passed, separate from the site. Null = not given |
| `split_signal` | `Enum` | no sign that the row is one record of a multi-allelic site split one row per ALT. Otherwise why it looks so: `marker`, `slot_pattern` or `all_zero_beside_alt` (rule below). In such a row a `0` can mean another ALT, not REF |
| `sv_type` | `str` | the source wrote no INFO `SVTYPE`. Verbatim, an open vocabulary (`DEL`, `BND`, DRAGEN's `CNV` on a `<DEL>`, Canvas's `LOH`, BreakDancer's `ITX`). Never derived from ALT, which holds the allele type already (structural variants, below) |
| `cipos` | `list[i32]` | the source wrote no INFO `CIPOS`, or not one pair per ALT. Two offsets from `pos` per ALT, VCF 4.5's shape; an element null where the source wrote `.` (structural variants, below) |
| `ciend` | `list[i32]` | as `cipos`, from INFO `CIEND`: offsets from the end. Never filled from `cipos`, though VCF 4.5 says a missing CIEND matches it |
| `copy_number` | `f32` | the source wrote no FORMAT `CN`: this sample's copy number of the segment |
| `alt_copy_numbers` | `list[f32]` | the source wrote no INFO `CN`, or not one value per ALT. Parallel to `alts`: VCF 4.5's copy number of each ALT allele; a VCF 4.2 INFO CN (`Number=1`, the copy number of the segment) is the one-ALT list |
| `sv_claim` | `list[Enum]` | the source wrote no INFO `SVCLAIM`, or not one value per ALT; on a store migrated from before 0.0.24 whose load left SVCLAIM out (`dropped_fields`), not read. Parallel to `alts`: VCF 4.5's claim of each ALT allele, `D` (abundance: copy number changed, no junction claimed), `J` (a junction) or `DJ` (both), as written; an element null where the source wrote `.` or a value that is none of the three (counted). Never resolved from the allele's type (structural variants, below) |
| `svlen` | `list[u32]` | the source stated no INFO `SVLEN` on any of the row's symbolic SV alleles, or not one value per ALT (counted); on a store migrated from before 0.0.25, not kept on a row holding such an allele. Parallel to `alts`: each ALT's own length as the source stated it, `abs(SVLEN)` (VCF 4.5 says to read a negative one as positive), on the alleles 4.5 defines SVLEN for (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<INS>`, subtypes, `<CNn>`); an element null on any other ALT (a sequence allele, a breakend), where the source wrote `.`, and past 2^31 - 1, the largest a VCF Integer holds, so that every length kept writes back readable (counted). Never filled from END or `end_pos` (structural variants, below) |

**`extra`, opt-in (0.0.26, RM310).** Not in the table, and not in `CALLS`: a VCF or gVCF load given
`keep_fields` adds one more column after the ones above, `extra` (`struct`), one field per kept INFO or
FORMAT key, named `info.KEY` or `format.KEY` and sorted by name; a field is null where the record or the
sample wrote no value, and on every row where the key could not be read (named in a warning, still in
`dropped_fields`). Its shape differs per facet, so a frame without it is the shared schema; the rules
are Decision 9's ("B is built"). Each field read keeps its header declaration in
`Loaded.extra_declarations` (RM312), which the writers write it back under and which tells a step that
moves alleles whether a list runs over them.

**Imputation quality (`imputation_r2`, `imputation_empirical_r2`, 0.0.23, RM287).** An imputation
server's output states, per site, how well it thinks it imputed: minimac (Michigan, TOPMed) writes INFO
`R2` on every site, its estimated r² between the imputed dosage and the true genotype, and `ER2` on the
sites the chip typed, the empirical r² from leaving that site out and imputing it from the rest;
Beagle writes `DR2`, its estimate of the same r² as minimac's `R2`, one value per ALT (`Number=A`).
Before 0.0.23 the loader read these keys only as header markers (`callset.imputation_marker`) and listed
them in `dropped_fields`, so a site imputed at r² 0.2 and one at 0.99 looked the same on the row. Now
the VCF loaders read them (`loaders.vcf.IMPUTATION_QUALITY`):

- `imputation_r2` is the row's `R2`, else its `DR2`. A row writing both keeps them where they are equal
  and withholds the column where they differ, counted in a load warning: two tools' estimates, neither
  outranking the other. Which tool wrote the value is the facet's to say (`caller` and `method_steps`,
  where the header names the tool; `source` reads minimac's `##source` and Beagle's).
- `imputation_empirical_r2` is `ER2`, null on the sites the chip did not type.
- A row writing several values for a key (Beagle's `DR2` on a multi-allelic site) has that column
  withheld, counted: one column holds one value per row, as `dosage` holds `DS` only on a site with one
  ALT. A value that is no number is left out, counted. Values are kept as written, not range-checked.
- `normalize` withholds both on the rows it splits from a multi-allelic site (the r² is the site's, not
  one ALT's), as it withholds `dosage`; `rejoin_split` leaves them null on a joined row, as a load does
  on a multi-allelic record writing one per ALT; `liftover` carries them, a swapped row included (the r²
  of a dosage does not depend on which allele it counts). `write_vcf` and `write_vcf_zarr` do not
  write them: VCF reserves no key for them and VCF Zarr no field, so writing them is a decision of its
  own, not taken here.
- **The grade does not read them** (the lead's decision, 2026-11-05, listed for the person's veto):
  `genotype_evidence` grades an imputed row by GP, else DS, as before, so a site at r² 0.2 still grades
  as its GP says. The columns are additive; whether, and how, a grade discounts a low r² is open.

The builder's call, for the lead's veto: **two columns by quantity, not by key.** minimac's `R2` and
Beagle's `DR2` are one quantity estimated by two tools, so they share a column; `ER2` is another
quantity (measured, not estimated, and only on typed sites), so it has its own. Rejected: one column
per key (`r2`, `er2`, `dr2`), which gives two synonyms a reader has to coalesce and a new column for
every tool's spelling of the same estimate; and one column plus the key it came from, which takes `ER2`
for a second source of the same number and on a typed site would have to drop either `R2` or `ER2`. A
per-ALT list (as `alt_copy_numbers`) was not taken either: minimac writes one value per site, and
Beagle's per-ALT values meet only multi-allelic sites, which reference panels mostly split already.

**CGI's allele scores (`hq`, 0.0.19).** A Complete Genomics `var` or masterVarBeta file scores each
haplotype's call: `varScoreVAF` and `varScoreEAF` per `var` sub-row, `allele<n>VarScoreVAF/EAF` per
masterVarBeta slot, phred-scaled, empty on blocks and on `?` stretches. The loader reads EAF, the
equal-allele-fraction (diploid) model's score, which cgatools takes for germline comparison
(`calldiff --diploid` uses it instead of VAF); VAF is only compared, and a file where any
haplotype whose EAF is read into `hq` has two scores that differ says how many in a load warning (a
`?`, partly called or out-of-range haplotype's EAF is not read, so its VAF is not compared). In both PGP-HMS `var` files measured
(CGA 2.5.0.33 and 2.5.0.44, chromosome 22, 2026-10-24) the two are equal on every scored row, so the
choice moves nothing there. Per haplotype:

- a `var` haplotype of several sub-rows takes the lowest of their scores, cgatools' rule for the
  masterVarBeta it builds ("for multi-call loci, this is the minimum score across all calls",
  cgatools 1.8.0 command-line reference). 52% and 56% of the multi-row haplotypes in those files carry
  differing scores, and every called sub-row has one;
- a slot written `?`, or only partly called (`?A`), gets none: there is no one sequence for the score
  to speak for. masterVarBeta writes a score on a half-call's `?` slot too, which is not read;
- a score is a whole phred number, the rule a VCF's HQ follows (below): `30.0` reads as 30, a
  number with a fraction (`30.5`) is left out, never truncated or rounded, and text that is no finite
  number (`x`, `nan`) is left out too, each reason counted per value on a called haplotype in its own
  warning. A `var` haplotype one of whose sub-rows is left out so has a sub-row without a score, and
  gets none. Both PGP-HMS `var` files write only digits there (8,249,694 and 8,154,926 EAF fields,
  the VAF fields alike, counted 2026-10-25), so nothing moves on them;
- format 1.x's one `totalScore` is neither score, so those files leave `hq` null.

CGI's own VCF of an assembly writes `GQ` as the lowest of these per locus: on chromosome 22 of a
PGP-HMS assembly (hu1B2689), vcfBeta's GQ equals the lowest `var` haplotype score at 42,894 of the
42,895 fully called loci where both write one. Rejected: writing that lowest score into `gq`, which
VCF defines for a variant site's genotype and which `genotype_evidence` does not read for a reference
genotype, where CGI scores reference haplotypes as it does any other; and keeping the scores out of
the frame, which left every CGI `var` row unquantified (`gt_only`), so a `var` facet could never be
banded in the method-error atlas.

**A VCF's haplotype qualities (`hq`, 2026-10-24).** VCF reserves FORMAT `HQ` (`Number=2`,
`Integer`): "haplotype qualities, two comma separated phred qualities", one per haplotype of a diploid
genotype. The loader reads it into `hq`, value `i` for GT allele `i`, and never fills it from GQ or any
other key:

- **The Number.** `2`, VCF 4.4's `P` (one per GT allele, read through the `Number=.` copy, P10) and `.`
  are read. Any other declaration (`1`, `A`, `R`, `G`, another count) names another quantity under the
  key: not carried, listed in `dropped_fields`, with the load warning that names keys declared so,
  and a row writing more values than that Number allows (`51,40` under `Number=1`) does not fail the
  load. An HQ declared with a Type other than Integer in a VCF 4.3+ header is not carried either
  (Decision 9). An undeclared HQ the rows use is declared `Number=2`, as for any carried key.
- **Per row.** Values are read where there is one per GT allele. VCF's fixed count makes a writer pad
  a haploid row to two: `51,.`, as CGI's vcfBeta does on every haploid row (90,251 of 90,251 with HQ
  in a PGP-HMS vcfBeta, hu1B2689, whole genome, 2026-10-24), so values past the GT's alleles are allowed
  where they are missing, and the row reads `[51]`. Any other count (a haploid `51,40`, a diploid `30`,
  a polyploid row under `Number=2` with fewer values than alleles) leaves the row's `hq` null, since
  which allele each value speaks for is unknown; so does a record with no GT. Counted in one warning.
- **Per value.** `.` is no value. A value on an uncalled allele (`./1:20,30`) speaks for no sequence
  and is not read, the rule CGI's native `?` slots follow; counted. A value outside 0..65535 is left out,
  counted. A VCF 4.2 header can declare HQ `Float` or `String` (polars-bio holds only 4.3+ to the
  reserved Integer, Decision 9): a whole number is read as it is (`30.0` is 30), a number with a
  fraction (`30.5`) is left out, never truncated or rounded, since that would be a score the file did
  not write, and text that is no finite number (`x`, `nan`) is left out too, each reason counted in
  its own warning. A row left with no value is null (`.` and `.,.` alike).
- **Blocks** hold no `hq`; an HQ on a reference-block record is not read.

CGI's vcfBeta (`vcf_cgi`) writes HQ beside `EHQ`, "haplotype quality, equal allele fraction
assumption"; the native loader reads the equal-allele-fraction score (`varScoreEAF`, above). The VCF
loader reads HQ, the key VCF reserves, in every dialect, and EHQ stays in `dropped_fields`. In the
hu1B2689 vcfBeta the two are equal on all 4,210,685 rows with HQ (2026-10-24), so the choice moves
nothing there. A row with likelihoods, or with a GQ on a genotype carrying an ALT, is graded by those
first (`genotype_evidence`, below): HQ grades a VCF row only where neither does.

**`split_signal`.** A file split one row per ALT (bcftools `norm -m-`, Hail, GATK) can write the
other ALT of a genotype as `0`, so `1/2` at `A>G,T` becomes `1/0` at `A>G` and `0/1` at `A>T`, and
`gt_alleles` reads each `0` as REF (RM270). The loader flags such rows and changes no value. Within a
contig, over the rows that become `calls` (blocks never take part), first match wins:

1. `marker`: the row carries INFO `OLD_MULTIALLELIC` (vt, Glow) or `JUST_VCF_SPLIT` (`write_vcf`'s
   own tag, any value), or a value with five `|` fields under a key declared with bcftools'
   `--old-rec-tag` Description. A record bcftools only realigned has four and is not flagged. So a
   facet `normalize` split keeps `split_signal = marker` through `write_vcf` and `load`; a row RM270
   flagged by a pattern comes back as `marker` too, since the file now carries the tag.
2. `slot_pattern`: two or more non-reference rows at one `pos`, each GT slot non-zero in at most one.
3. `all_zero_beside_alt`: a fully called all-`0` row, of any ploidy, beside a non-reference row at
   the same `pos`. Every row of the position gets the signal.

A signal is evidence, not proof: an SNV and an indel on two haplotypes at one POS (`0|1`, `1|0`) fit
the slot pattern. Out of reach: Hail's split output, which sorts unphased calls (`0/1` + `0/1`); split
indels that left-alignment moved to another POS; and a split file where no position kept two rows.
Rows written with `.` for the other ALT (vt, Glow, vcflib, `bcftools --multi-overlaps .`) are already
half-calls. Each signal is one warning line with its count. The patterns are read from the loader's
parquet spill of `calls`, three columns, so they cost no second parse of the VCF.

**Re-joining: `rejoin_split(loaded)`** returns a derived facet (`relation = split_rejoined`,
`derived_from` the parent, which is never changed). Per position, the rows that carry a
`split_signal` (only those) become one site, from the rows alone, as `bcftools norm -m+` does:

- `source_ref` is the longest REF; every other must be a prefix of it, and each ALT is extended by the
  REF bases it lacks (`A>G` beside `AT>A` becomes `AT>GT`). No FASTA is read.
- `alts` are the distinct extended alleles, **sorted by allele string**: split rows do not say the
  source's ALT order, so a consumer compares ALTs as a set, or through `gt_alleles`.
- Each GT slot takes the one allele the rows place there; `0` when no row places an ALT and a row says
  `0`; null when every row is null there. bcftools' `0` and vt's `.` read alike.
- `hq` is joined per slot too: each slot takes the one score the rows give there, null where they give
  none or two different ones, or where the joined GT slot is uncalled; null when no slot keeps one. So
  a score copied whole to every row (bcftools copies a `Number=2` field) and one kept on a row's own
  slot only (vt's `.`, `normalize`) read alike (`REJOIN_VERSION` 5; before, `hq` was kept only when
  every row's whole list agreed, which `normalize`'s rows never do at a heterozygous site).
- `ids` and `filters` are unions (sorted; `PASS` only when no row failed a filter); `phased`, the phase
  sets, `dp`, `qual`, `sv_type` and `copy_number` are kept when every row agrees and null otherwise.
- The per-ALT columns, `cipos`, `ciend` (two values per ALT), `alt_copy_numbers` and `sv_claim` (one), are each
  row's values concatenated in the joined `alts` order; null when a row does not state them for each
  of its ALTs, or two rows giving one ALT disagree. `svlen` (one) is joined the same way, except that a
  row with none holds a null for its ALT rather than leaving the list unknown (a sequence ALT states no
  length), and the list is null where no element is left (0.0.25, `REJOIN_VERSION` 8).
- Withheld: `gl`, `gp`, `ad`, `gq`, `dosage`, `source_alleles` (split rows hold REF against one ALT,
  and the full vectors would need the reads, which is calling genotypes), `imputation_r2` and
  `imputation_empirical_r2` (one value per row cannot hold one per ALT, as at load), and `source_gt`
  (no file wrote the joined text).

A position stays as written, its rows still flagged, when it cannot be read as one site: two ALTs in
one slot, rows of different ploidy, a symbolic allele, REFs that are not prefixes of one another, an
index past a row's ALTs, a row with no genotype, a row with no `source_ref` (one `normalize` moved),
or a row whose sequence ALT was spelled against a source REF of only `N` (`ref_check = unstated`,
Decision 2; `REJOIN_VERSION` 6). Each reason is one warning with a count. A joined row's `ref` is null
and its `ref_check` `not_run`, so a facet whose REF was read is rejoined at a cost (F34). Not done:
grouping by the bcftools marker's original record, which would also catch split indels that
left-alignment moved to another POS.

**Normalizing: `normalize(loaded, reference)`** (RM6) returns a derived facet (`relation = normalized`,
`derived_from` the parent, which is never changed; its `facet_id` digests the parent's, the
collection read and the rule's version). It takes a facet `resolve_ref` has read, and reads more bases
from the same collection (`ref_seqcol_digest`) of the same store. In order:

1. **Split.** A row with two or more ALTs becomes one row per ALT, as `bcftools norm -m-any
   --multi-overlaps .`, vt and Glow write them: a GT slot holding another ALT is null (`.`), never
   `0`, so `1/2` at `A>G,T` becomes `1/.` and `./1`, and `1/1` gives `./.` on the uncarried ALT. Each
   split row has `split_signal = marker`: in the frame it is tagged as split, as vt's output is, and
   `rejoin_split` can join it again. `source_gt` is null (no file wrote the text). `hq` keeps a slot's
   score only where its GT slot is kept (REF or this row's ALT): a score speaks for the allele in its
   slot, and the loaders give an uncalled slot none, so `1/2` with HQ `51,40` gives `[51, null]` and
   `[null, 40]`, and a row left with no score has `hq` null (`NORMALIZE_VERSION` 8). Vectors:
   - `ad` is `[REF, ALT]`, sliced from the parent's: read counts per allele do not depend on the other
     alleles;
   - `gl` is sliced to the genotypes over `[REF, ALT]` (haploid `0, k`; diploid `0/0, 0/k, k/k`) only
     where no GT slot holds another ALT. Where one does, no entry of the slice is the genotype the
     caller chose, and the slice alone would point at one it rejected, so it is withheld;
   - `gp` and `dosage` are withheld: a posterior over part of the genotypes does not sum to 1, and
     rescaling it would change the values; so are `imputation_r2` and `imputation_empirical_r2`, which
     are the site's, not one ALT's (0.0.23);
   - `source_alleles` is the row's `[REF, ALT]` where any vector is kept, null otherwise.
   `<*>` beside concrete ALTs (DeepVariant writes it on every variant record of a gVCF, and
   `<NON_REF>`, loaded as `<*>`, in its VCF) names no allele, so it gets no row: the concrete ALTs are
   split as above, indexed over the parent's own allele list, so `ad` and `gl` are sliced exactly as
   for any other ALT and withheld where the slice would not hold the called genotype. A site left with
   one concrete ALT is an ordinary biallelic row, with `split_signal` null; `split_signal = marker` is
   set only where two or more concrete ALTs were split. Left as written, counted: a site whose
   genotype calls `<*>` (a haplotype carries some other allele, which no split row could hold), and a
   site holding any other symbolic allele (`<DEL>`, a breakend). bcftools' own `0/.` row for `<*>` was
   set aside: the loader would read it back as a reference block. `*` is split like any allele.
2. **Left-align and trim**, only on biallelic sequence rows whose `ref` was read from the facet's own
   collection and not contradicted: `ref_check = match`, or any row with `ref` set in a facet whose
   relation read every row's REF from that collection (`liftover_to`: REF is read from the target over
   the lifted span, and a row is kept only where it equals one of its alleles; its `ref_check` is null
   because the check it would record compared the source's REF on the source assembly), or, in a
   facet read from a file (no `derived_from`), a row with `ref` set and no `source_ref`, or an empty
   one, and `ref_check` null: `resolve_ref` is the only writer of `ref` there, and it read that REF
   with nothing from the source to compare it with (an array row, a Genos row, a Living DNA genotype
   split against the reference, F4; an insertion point's anchor, RM3). Drop a common last
   base, and when an allele runs empty, prepend the reference base before both and step `pos` back;
   repeat; then drop common first bases while both alleles keep one. At position 1 an allele keeps
   its last base. On a row this changed, `ref` is the new REF (read from the reference), `gt_alleles`
   and `source_alleles` follow the new spelling (same order, so the vectors stay indexed), and
   `source_ref`, `ref_check`, `source_gt`, `vrs_allele_ids` and `vrs_errors` are null: they described
   the representation the source wrote, at the position it wrote it. A `ref_check = match` here would be
   bases read from the sequence compared with that same sequence. `source_ref_read` stays: the row's
   alleles are still the ones the source stated, respelled (RM314). Rows whose REF was not shown to
   match pass through, counted, and so do rows whose ALT is no VCF allele. A deletion written without
   its anchor base, ALT the empty allele (an upload's `-`, F12; CGI's native deletions; Genos's `-`), is
   anchored on the base before when its REF was read (`CT>""` at 30 becomes `GCT>G` at 29) and then
   aligned like any deletion. At a contig's first base there is no base before, and VCF's rule anchors
   it on the base after its REF span (`CT>""` at 1 becomes `CTA>A` at 1), counted; only a deletion of
   the whole contig, with no base after either, stays as written, counted. An insertion point
   `resolve_ref` anchored (`source_ref = ""`, `ref_check` null, `ref` the anchor) is aligned as a row
   whose REF was read with nothing from the source to check (NORMALIZE_VERSION 9).
3. **Dedup and sort.** Rows that state the same thing are kept once, counted: equal in every column
   except the ones a move clears (`source_ref`, `ref_check`, `source_gt`, `vrs_allele_ids`,
   `vrs_errors`, `cipos`, `ciend`), which say how the source wrote a row, not what it states. So one indel written twice
   by the source, once already left-aligned and once further right, with the same genotype and
   evidence, is one row, and the one kept is the row that did not move, with its source REF, check and
   GT text. Which row is kept is read from `ref_check` first: `match`, then null (a REF read from the
   reference with nothing to compare: a row that moved, a lifted or an array row), then `not_run`,
   `unstated`, `mismatch`; then canonical order (`NORMALIZE_VERSION` 10, 2026-11-03; before, canonical
   order alone, so of `N` → `A` and `T` → `A` over a reference `T` the `unstated` row was kept and the
   stated `match` dropped, as `C` → `A`, a `mismatch`, was). Rows that state the same allele at one position and differ in anything else (genotype,
   phasing, the likelihoods, depths, quality, filters, ids) are all kept, with a warning (charter 8).
   Then canonical order (Decision 11).

Rows the loader flagged as one record of a pre-split site (RM270) pass through as written: run
`rejoin_split`, then `resolve_ref`, then `normalize`. Blocks pass through unchanged.

**Lifting: `liftover(loaded, chain, reference)`** (RM6) returns a `Lifted`: a derived facet
(`relation = liftover_to`, the Cat-VRS term verbatim; `derived_from` the parent, which is never
changed; its `facet_id` digests the parent's, the chain's sha256, the target collection and the rule's
version), and a `report` with one row per parent row, in the parent's order: the parent's `calls`
columns, then `lift_chrom`, `lift_pos` (1-based), `lift_strand`, `lift_swapped`, `lift_ref_added` (the target's
REF added before the row's alleles, step 3, RM352), `lift_reason` (null when lifted) and `lift_derived` (step 3a:
True where the lifted row is the variant derived from the parent's reference call), and `Lifted.silence` says what the
parent's silence gave where the references differ (step 3b). The report is CrossMap's
`.unmap` and bcftools' `--write-src` in one frame; it is a
result beside the facet, not a stored column. It takes a facet `resolve_ref` has read and a store
holding that collection and the target.

1. **The chain is checked against both assemblies.** Each chain header states its contig's size on
   both sides. Through `canonical_chrom` (and a scaffold's report names, as for REF above), the source sizes must equal the collection the parent's REF
   was read from and the target sizes the target collection. A primary contig (1-22, X, Y) that differs
   refuses the lift (`ReferenceMismatchError`: the chain is for another assembly); any other contig that
   differs leaves its rows unlifted. So UCSC's hg38ToHg19 chain lifts no MT row into GRCh37: its chrM is
   hg19's 16,571-base sequence, not rCRS. Without `target=`, the target is the one collection whose
   sizes match the chain's target side on every primary contig it shares and on at least one.
2. **Positions.** A row's REF span (`pos` to `pos + len(ref) - 1`) must lie inside one ungapped block,
   and inside no block with another target (blocks that send the same bases to the same contig,
   strand and offset count once: Ensembl's chains list them twice, F14). The span's start then moves by the block's offset; on a
   minus-strand block the forward start is the image of the span's last base.

   **2a. A base in a one-base gap** (2026-12-24, `LIFT_VERSION` 23, RM351). A gap of exactly one base on both
   sides of one chain (a `size 1 1` line: one source base, one target base, the blocks either side at one offset)
   is read as an aligned base, at that offset, for a single-base row: REF and every ALT one base, a site record with
   no ALT included. The target's base is then read and compared as on any row (step 3): equal to REF keeps the
   row, equal to an ALT swaps it, neither adds it as REF (RM352), or leaves it behind as `ref_mismatch_after_lift`
   where step 3 does. A `blocks` piece on that
   base lifts so too ("Lifting blocks"). Until 0.2.1 such a base was `no_chain_block`. Measured first by the pm on
   public GIAB HG002 v4.2.1, chr21 and chr22, through UCSC hg19ToHg38, at the sites confident in both benchmarks
   where the two references write the base differently: HG002's GRCh37 bases there, carried to that base, agree
   with GIAB's GRCh38 benchmark at 69 of 69 called sites and 58 of 58 reference sites; the opt-in
   `tests/test_liftover_gap_base_hg002.py` repeats the count, and finds one more called site, on a minus-strand
   block, which agrees too. Decisions, each with what was rejected:
   - Looked up per base; the chain's blocks are not merged across the gap, as bcftools +liftover merges them
     when it reads the chain (`--max-snp-gap`, default 1; `liftover.c`, `LIFTOVER_VERSION` 2026-02-06, read by the
     pm, not run). Merged, the gap would leave the axis, and so change which indels meet a gap (steps 2b, 2c).
   - Single-base rows only. An indel anchored on the base, or one whose REF span ends in it, keeps its reason
     (`no_chain_block`, `split_across_blocks`): where it goes in beside the gap, or what it takes out of it, is a
     question of the gap's bases, which 2b and 2c answer. An MNV across it is `gap_in_change` or
     `split_across_blocks` as before. Counted for RM356 (2026-12-25) over UCSC hg19ToHg38's one-base gaps (10,667 on
     the autosomes, X and Y, each in no other block and read by one mapping) and HG002's public files on GRCh37: of
     GIAB v4.2.1's benchmark records (autosomes) 1,736 reach such a base, every one a single-base row; of Illumina's
     2014 run's plain VCF (docs/PROVENANCE.md), 4,488 single-base rows, no indel anchored on the base, 3 indels whose
     REF span ends on it and 1 whose change covers it, and no MNV; of the same run's SV VCF (Grouper), no symbolic SV
     end and no breakend mate on such a base (it writes no bracketed mate), and 25 sequence deletions whose REF covers
     one. None of those indels has a benchmark record to check a lift against (GIAB's small-variant benchmark has none
     there, and no GRCh38 SV benchmark was at hand), so none was built: a rule no data can check is not worth the
     risk. And at none of the 10,215 of them whose target is the same contig do the two references write the same base, so the branch where the target's
     base equals the source's (step 3 keeping the row) has no real site; the synthetic tests alone reach it, and the
     opt-in `tests/test_liftover_gap_base_hg002.py` fails the day a chain writes one, to check it then.
     `scripts/gap_base_cases.py` repeats every count above from the chain, a store and the files.
   - One base, not longer equal gaps. On the same data a gap of 2 to 5 bases on both sides agrees at 16 of 16
     called sites but only 1 of 4 reference sites: few, but enough not to go past bcftools' own default of 1. They
     stay `no_chain_block`, and the opt-in test's control.
   - A base another chain's block covers lifts by that block, as before. In a net, a chain nested in a gap says
     the gap's bases align elsewhere; reading the gap too would give the base two targets. Two chains' one-base
     gaps that read the same base two ways are `multiple_targets` (blocks repeating a mapping count once, F14).
   - The chain's own positions only. `lift_positions` keeps `chain_gap` there: it reads no sequence that could
     check the base. pyliftover, as UCSC's liftOver, gives the base no target, so the test oracle (`tests/pyliftover_oracle.py`) does not
     read it either, for rows or blocks; its agreement with `liftover` expects these bases as ours alone.

   **2b. Across a gap of one chain** (2026-11-03, `LIFT_VERSION` 14). A sequence row (SNV, MNV,
   indel, an SNV written in context) whose span crosses a block edge still lifts where all of these
   hold, each failure its own reason:
   - its first and last bases lie in blocks (`split_across_blocks` otherwise: the span runs off a
     block into a gap's source-only bases or past the chain's end), and one chain holds every piece
     of the span a block covers, each piece whole inside one run of its blocks of that mapping
     (`split_across_chains` otherwise: another alignment, target contig or strand on the other side).
     A run is the chain's blocks of one mapping where each ends at or past the next one's start: a
     `size 0 0` gap line writes two abutting blocks that send every base to the same place, the axis
     counts them as one segment, and so a piece across their edge is held (`LIFT_VERSION` 17, merge
     audit 16: such a piece was `split_across_chains`, though one chain covered every base). The plan
     carries one merged block per run, exact since its blocks share the offset; rejected: carrying the
     blocks as they are, which reads their shared edge as a gap of no bases and leaves a change across
     it `gap_in_change`. Abutting blocks of two chains are still two chains. Another chain
     repeating some of those blocks (the same target contig, strand and offset, F14) changes nothing:
     the row is judged by every block of each mapping, never by the one the axis keeps for it, so it
     lifts alike in either order of the chains (`LIFT_VERSION` 15, merge audit 15: a chain repeating
     only the first of two blocks left the row `split_across_chains`, or in one order raised a
     `TypeError`, by which chain's block the axis happened to keep). Where several chains hold every
     piece, each gives the same lift, and the lowest chain id is read. A doubly mapped stretch
     anywhere in the span is still `multiple_targets`, judged first;
   - each ALT's change lies inside one block, or one run (`gap_in_change` otherwise). The change is the REF bases
     the ALT replaces after the shared first and last bases are set aside, or, for an insertion, the
     two bases either side of the point it goes in at; and for an indel in a repeat, every place it
     could equally sit, from its left-most placement (a common suffix trimmed first) to its right-most
     (a common prefix trimmed first). `CA` deleted from `GCACA` with the gap after the first `A` could
     be either `CA`, which on the target are not the same haplotype. Placements are judged inside the
     REF span, as step 2 judges every row;
   - every gap it crosses has fewer than `GAP_LIMIT` (50) bases on each side, `dt` (the source's own)
     and `dq` (the target's) (`gap_too_large` otherwise).

   The row then lands on the span's image, from the image of its first base to that of its last (on a
   minus strand the forward range between them), and REF is read from the target over it (charter 10).
   Each allele is the parent's REF carried across, each base on a block at its image, the gap's target
   bases where the chain puts them and its source-only bases dropped, with the allele's change put in
   at its left-most placement; reverse-complemented on a minus strand, and re-anchored there as above
   when it is a padded indel. So `A`+`CGT` → `A`, the anchor before a gap of three target bases `xyz`
   and `CGT` after it, lifts as `Axyz`+`CGT` → `Axyz`: the change against the source (`CGT` deleted) is
   the change against the target. The target's REF is then compared as in step 3: equal to the carried
   REF keeps the row, equal to a carried ALT swaps it, neither adds the target's sequence as REF before the carried alleles, as
   step 3 does (RM352: a flank base the target reads otherwise, as on any row), or leaves the row behind as
   `ref_mismatch_after_lift` where step 3 does.
   `gt_alleles` and `source_alleles` are carried allele by allele, never reordered (Decision 2), and
   `end_pos` follows the lifted REF. `normalize` on the lifted facet trims the gap's bases off and
   left-aligns the change on the target ("Normalizing", step 2). Decisions, each with what was rejected:
   - The change follows the target, the gap does not follow the person. Rejected: keeping the source's
     ALT as written over the target's REF (`Axyz`+`CGT` → `A`), which states the person lacks `xyz`
     too: the assemblies' own difference written into the person's genotype.
   - The lifted span is the source span's image, gap bases included. Rejected: keeping the source's
     allele lengths, padding each flank with whatever target bases lie next to the change's image
     (`zCGT` → `z`, the minus-strand re-anchoring's way); it reads target bases outside the image
     when the gap has source-only bases, and is the same haplotype `normalize` reaches from either.
     bcftools +liftover (`liftover.c`, `LIFTOVER_VERSION` 2026-02-06, `liftover_indel`, read
     2026-11-03, not run) likewise places an indel across a gap by lifting its two anchors.
   - A gap inside the change leaves the row behind. Rejected: bcftools' realignment through the gap
     (`clip_pad`, Needleman-Wunsch), which picks one of several haplotypes the record does not choose
     between. An indel whose change holds the gap, or whose room in a repeat does, is judged by its
     haplotypes instead (2c), and since RM352 (`LIFT_VERSION` 25) lifts even where none of them is the
     target's, with the target's sequence added as REF: an insertion at the gap itself, a deletion rolling
     across it, a deletion of the gap's source-only bases. Its copies are then stated as the source spells
     them, so the gap's own bases are read as the person's there, what the first decision above rejects for a
     change outside the gap; the haplotypes pick no placement, and the genotype names only the person's
     copies. An MNV whose change holds the gap has no haplotype reading and still stays behind. Measured: on public GIAB HG002 v4.2.1, chr21 and chr22, through UCSC hg19ToHg38 (measured 2026-12-24), 18 rows get an added REF: 17 indels judged by their haplotypes (2c), and 1 indel that was `ref_mismatch_after_lift`. Spelled on GRCh38 over a window around each and compared with GIAB's GRCh38 benchmark, inside the confident regions of both builds, 9 of the 10 that can be compared agree and 1 differs (the other 8 lie outside a confident region, the 1 other indel among them); the same windows without the lifted row differ at all 10, and the swapped rows agree at 1,508 of 1,513. The opt-in `tests/test_liftover_added_ref_hg002.py` repeats the count. No added SNV, and no confident added row outside 2c, was there to measure.
   - `GAP_LIMIT` is 50, both sides of each gap. The gap's target bases go into every allele as context,
     so the limit bounds how much sequence a lifted record states that its source never covered; no
     tool or chain fixes that number, so this is the conservative reading at VCF practice's indel/SV
     boundary (a change of 50 bases or more is an SV). Measured on the chains in hand (2026-11-03):
     one-sided gaps under 50 bases are 95% (`dt`) and 96% (`dq`) of UCSC hg19ToHg38's, 81% and 94% of
     hg38ToHg19's, 96% and 98% of Ensembl GRCh38_to_GRCh37's, 97% and 98% of hs1ToHg38's; two-sided
     gaps 20–68%. Rejected: bcftools' `--max-indel-inc` 250, which bounds how far it lets an indel's
     anchors drift while it realigns, another quantity; and no limit, which lets a record carry a
     target insertion of any size as reference.
   - One chain means one chain id. Rejected: any colinear pair of blocks on one contig and strand,
     which would lift across two alignments that happen to sit near each other. A chain listed twice
     (F14) still lifts once, and so does one whose blocks another chain repeats in part (both tested).
   - A row whose REF span lies inside one block lifts by step 2 as before, unless its indel's repeat
     meets a gap of the chain (2c). Until 0.2.0 (`LIFT_VERSION` 20) that held even where an insertion
     sat at the block's edge, next to a gap's target bases: `A` → `AT` on a block's last base was put
     before them, though the chain would allow after. Those two places are two haplotypes, so such a
     row now goes by 2c: kept or swapped where one of them is the target's, the target's sequence added as
     REF where none is (RM352).

   **2c. An indel in a repeat the assemblies differ in** (2026-12-23, `LIFT_VERSION` 21, RM335). An
   indel's room is every place its change could equally sit against the source: the change at its
   left-most placement, rolled left and right through the repeat as `normalize` aligns (a pure
   insertion or deletion; any other change stays put). A gap of one chain is a change too, the
   assemblies' own: its source-only bases taken out and its target-only ones put in, a shared first or
   last base set aside, rolled alike (a gap of more than `ROLLED_GAP`, 1,000, bases on a side is not
   rolled). Where the row's room and a gap's share a junction inside both (an insertion may sit at
   every junction of its room; a deletion's are those strictly inside its room, so a deletion that
   merely ends where a gap begins, as `Axyz`+`CGT` → `Axyz` above, is not met), carrying the change
   across says the person differs from the target by what they differ from the source, on top of the
   assemblies' own difference in that same repeat. Source run `TTTT`, target `TTTTT`, a person `G>GT`
   1/1, five Ts on both copies: carried, it lifts as `G>GT` 1/1 over five, which spells six (measured
   by the pm's survey on public GIAB HG002, chr21 and chr22, GRCh37 to GRCh38: 203 such rows lifted,
   none of the 198 inside GIAB's confident regions in its GRCh38 benchmark). Such a row is judged by
   sequences instead. Over a window holding the row's room, the gaps' it meets and its REF span, with a
   mapped base either side, each allele's haplotype is the source's bases there with that allele in
   place of REF, and the target's bases over the window's image through one chain (gap bases included)
   are compared with them: equal to REF's keeps the row, equal to an ALT's swaps it and the genotype
   indices follow, as in step 3. The person above is `GT>G` 0/0 on the target: their five Ts are its
   REF. Each allele, the target's REF and the carried `gt_alleles` and `source_alleles` are then the
   window's sequences on the target's forward strand with their shared last bases, then first bases,
   trimmed while one is left in each (`normalize`'s trim, inside the window; `normalize` on the lifted
   facet left-aligns past it), so a minus strand needs no re-anchoring: the window has a base either
   side. Equal to none (`G>GTT`, six Ts, against five), the target's sequence there is added as REF and
   every allele of the row kept as an ALT after it, `0/1` becoming `1/2` (step 3, RM352): the row spells
   the person's four and six Ts. A window no one chain maps, or one whose target bases hold an `N`, leaves
   the row behind as `gap_in_change`, its text widened. Where step 2's own reading of the REF span
   already fails for another reason (the span runs off a block, crosses another chain, a gap too large)
   that reason is kept, and the row is lifted only where the target's sequence is one of its haplotypes:
   an added REF never overrides it. Decisions, each with what was
   rejected:
   - A meeting is a shared junction inside both rooms, not any gap near the row. Rejected: any gap
     touching the room (the survey's first proposal), which also leaves behind a deletion beside a
     gap whose bases are no copy of it, a row step 2b lifts with one meaning.
   - The haplotypes decide, so the person's alleles follow the target where one of them is its
     sequence; the survey counted 351 swaps of 378 such indels on HG002 and none kept.
   - Equal to none adds the target's sequence as REF (2026-12-24, `LIFT_VERSION` 25, RM352; the survey's 27
     "additions" of 378 such indels on HG002; on GIAB HG002 v4.2.1's chr21 and chr22 through hg19ToHg38, 17 of the
     358 judged by their haplotypes, 341 of them swapped, measured 2026-12-24; 9 of the 10 of them confident in both
     builds agree with GIAB's GRCh38 benchmark, the 2b bullet above). Until then such a row stayed behind, because writing the target's REF in
     as a further allele "states a genotype over an allele the caller never weighed". The pm's proposal answers it:
     the genotype does not name that allele (`0/1` becomes `1/2`, the person's two copies), and the vectors stay over
     `source_alleles`, which give it no value, so `write_vcf` writes its slots missing (step 4). What it costs: the
     person's REF copy is stated as the source's sequence over the repeat, the assemblies' difference there read as
     the person's, as the caller's REF call says. Rejected: leaving them behind, RM335's choice.
   - A gap meets a row only through its own chain, one whose blocks hold the row's first or last base.
     A chain nested in another chain's gap (an inversion, a transposed stretch) lifts its rows through
     its own blocks, as before: the outer gap's room spans them, but it is no gap of theirs.
   - Not changed: an indel whose room ends at a chain's edge (unaligned bases, another chain) lifts by
     step 2 as before; such a room meets no gap of one chain. Measured first (RM337, 2026-12-24) on GIAB
     HG002 v4.2.1, its whole GRCh37 benchmark (autosomes 1 to 22, 585,850 records with an indel), through
     UCSC hg19ToHg38 (sha256 `5c0598e5…`, 962 chains on those autosomes of its 1,153 on the primary
     contigs; X and Y, which the benchmark leaves out, hold the rest), against UCSC's hg19 sequence:
     584,403 indels lie in one chain, and none has a room, its flank bases included, past the first or
     last block of every chain holding its REF span. The count's control, an insertion duplicating a
     chain's first or last base where that chain alone holds it, away from the contig's ends, is past the
     edge 1,922 times of 1,922; on chr21 and chr22, the first measurement, step 2 lifts 25 of those 44 as
     written (18 are `target_contig_unmatched`, their chains going to contigs the measured target lacked,
     one is `ref_mismatch_after_lift`): the case can arise, and these data hold none. What such a row
     should get, haplotypes compared up to the edge or the row left behind, stays undecided: nothing
     measured asks for either. The opt-in `tests/test_liftover_chain_edge.py` repeats the count over
     whatever contigs its inputs share and fails where it finds one. A substitution between the assemblies
     in the room is not a meeting either: the row's change still has one place, and the base is the
     target's reference, as anywhere a row does not cover.
3. **Alleles.** On a minus-strand block every allele (`alts`, `gt_alleles`, `source_alleles`) is
   reverse-complemented, in place, so the vectors stay indexed. `ref` is read from the target over the
   lifted span. Where it equals the parent's REF (carried across, complemented on a minus block), the
   alleles stay; where it equals an ALT, that ALT and the old REF swap places in the allele list and the
   genotype indices follow (`0/1` becomes `1/0`); where it equals none, it is added as REF (below). Array rows
   (`source_ref_read` False: the source stated no REF) take their ALTs from the genotype against the new
   REF, sorted, as `resolve_ref` derives them, and keep no `extra` list there but a fixed count, counted
   (no declaration maps a list onto ALTs derived again). Every other row swaps and complements as the
   stated row it is, every ALT kept, though `normalize` or an earlier lift cleared its `source_ref`
   (`LIFT_VERSION` 20, RM314: a Color, CGI or site-table row trimmed by `normalize` was read as an array
   row, so a homozygous call swapped lost its ALT; `LIFT_VERSION` 19, audit 20, had settled it for VCF
   facets alone, by `format_id`). A row whose marker is null (a migrated store's) is routed by that rule
   instead, counted in the warnings: none an array row in a facet the VCF loader read, else a row with no
   `source_ref` is one.

   **The target's REF added** (2026-12-24, `LIFT_VERSION` 25, RM352). Where the target's REF equals none of a
   row's alleles, it is REF, and the row's own REF, as lifted, becomes the first ALT before its ALTs in their order;
   every genotype index moves up one. `G>C` 0/1 on a target `A` is `A>G,C` 1/2: the same two bases, the genotype
   naming only alleles the caller weighed. `gt_alleles` and `source_alleles` are unchanged, and so are `gl`, `gp`
   and `ad`, over `source_alleles` (step 4). The report's `lift_ref_added` is true there and `lift_swapped` false.
   It holds wherever step 3's comparison runs: a row inside one block, a single-base row in a one-base gap (2a), a
   row across a gap (2b, a flank base the target reads otherwise), and an indel in a repeat (2c, its haplotypes).
   A re-anchored minus-strand indel adds the target's bases over its moved span, its new padding base first (`AC>A`
   whose C the target writes as `T` is `BA>BG,B`, B the target's base before), and a `*` keeps its slot after the
   row's own alleles. An array row, which states no REF, has its ALTs derived again from its genotype against the
   target's REF, as on a swap: `GC` on a target `A` is `A>C,G`, and its old REF, no allele of the genotype, is no
   ALT. Still left behind as `ref_mismatch_after_lift`: a row whose target REF holds an `N` (the target does not say
   its base, so there is no allele to add), and a row with no sequence ALT, which gets no added allele; a single-base
   `0/0` such row is a reference call, left behind as `ref_call_mismatch_after_lift` (step 3a, D17). bcftools +liftover does the same (`SWAP=-1`,
   docs/PROVENANCE.md). Until 0.2.1 every such row stayed behind as `ref_mismatch_after_lift`.

   **A `*` beside a sequence ALT** (2026-12-24, `LIFT_VERSION` 25, RM354) is carried in its slot as it is, the
   genotype indexing it as before: it has no bases, so it is never complemented, never re-anchored, never compared
   with the target's REF, and has no length or padding base of its own. Whether the row is an indel, whether its
   alleles share a padding base (re-anchoring above), what its change is across a gap (2b) and its room in a repeat
   (2c) are read from REF and the sequence ALTs alone. `A>AT,*` on a minus strand is re-anchored as `A>AT` is,
   `*` beside it. A `*` with no sequence ALT beside it still stays behind as `allele_not_sequence`. bcftools
   +liftover carries `*` too (docs/PROVENANCE.md). Until 0.2.1 every row with a `*` stayed behind so.

   **A minus-strand indel is re-anchored** when its alleles all start with one base (VCF's padding
   base): reverse-complemented, that base ends every allele instead, so it is dropped from each and the
   target's base before the lifted span is put in front, in all four allele lists alike. The row moves
   one base left (`pos` is the lifted span's start minus one; the span keeps its length) and REF is
   read over the moved span, its first base being the new padding base; the rest of it is compared
   with the alleles as above. So `A>AC` at source 100, on a block reversing the contig, becomes
   `B>BG` at the image of source 101, `B` being the target's base there.
   The new padding base is the target's, wherever it lies, even past the chain block: REF is read from
   the target, and the event is placed by the bases the block does cover. A minus-strand indel whose
   alleles share no first base (`A>T,AG`, an SNV beside an insertion; `AT>G`) needs no padding base,
   and lifts complemented in place like an MNV. A re-anchored indel is not left-aligned on the target
   by `liftover`: the shift that was leftmost on the source is rightmost on the target. Run
   `normalize` on the lifted facet to left-align it there ("Normalizing", step 2).
   **3a. A reference call over a base the target writes otherwise** (2026-12-24, `LIFT_VERSION` 24, RM355, D9;
   2026-12-25, `LIFT_VERSION` 27, RM378, D17).
   A single-base `0/0` record with no ALT says the person has the source's base there, as a `ref` block does
   over each of its bases ("Lifting blocks"). Where the target writes another base, a `ref` block's base becomes the
   variant the call implies (step 4), but **the record does not** (D17, which amends D9): it stays behind as
   `ref_call_mismatch_after_lift`, a reason of its own beside `ref_mismatch_after_lift`, counted in `Lifted.reasons`,
   the report's `lift_reason` and the warning per reason. It applies to a stated row (`source_ref_read`) whose REF is
   one base, with no ALT and every haplotype called `0`, and both bases A, C, G or T. A half-called `0/.`, which
   states one haplotype, an array's letters, the chip's genotype and no reference call, and a source REF of `N`
   (`unstated`, F23) stay `ref_mismatch_after_lift`. From `LIFT_VERSION` 24 to 26 (RM355, D9) the record lifted as
   that variant: REF the target's base, ALT the source's, every haplotype that ALT at the call's ploidy,
   `evidence_basis = ref_block`, the report saying `lift_derived`. D17 took it back on the measurement below: of
   HG002's 31 such records GIAB judges 12, and 1 agrees. A `0/0` naming an ALT the target's base is not (proposal item 3) lifts by
   step 3's rule instead, the target's REF added (RM352): `G>C` 0/0 on a target `A` is `A>G,C` 1/1, its alleles
   RM352's and never this step's one derived ALT. It restates a reference call against the target all the same,
   so it is marked `evidence_basis = ref_block` too, and the report says both `lift_ref_added` and `lift_derived`
   (`LIFT_VERSION` 25, decided at the merge of the two, 2026-12-25: marking it `assay`, as RM352 alone left it,
   would read as a caller's hom-ALT call, what the second decision below rejects). A `0/1`, a `1/1` or a `0/.` whose
   REF is added stays `assay`: a caller called an ALT there, or not every haplotype is the source's REF. A `0/0`
   whose target base is its ALT swaps (step 3) and stays `assay` as it always has, though it restates a reference
   call alike; that older rule is not changed here. **Both stay as they are after D17** (RM378): they rest on a
   single `0/0` record too, but the public HG002 files hold none to measure them by. Illumina's 2014 gVCF has
   329,731 single `0/0` records on chr21 and chr22, every one with no ALT, and no `0/0` record naming an ALT; its
   plain VCF of the same run has no `0/0` record at all; GIAB's benchmarks write no hom-ref rows. Lifted, neither
   case occurs (0 rows marked `lift_ref_added` and `lift_derived`, 0 `0/0` rows swapped), so neither agrees well or
   poorly, and neither is dropped on evidence that does not exist. A `no_call` block, and a base nothing covers, give nothing. Measured first by the pm on public GIAB
   HG002 v4.2.1, chr21 and chr22, GRCh37 to GRCh38: 342 sites confident in both benchmarks where HG002 is
   reference on GRCh37 and the two references differ (284 inside chain blocks, 58 in one-base gaps), every one
   a variant in the GRCh38 benchmark; read from confident regions, not from real blocks. The opt-in
   `tests/test_liftover_derived_hg002.py` repeats it through `liftover` (those 342 sites written as one-base
   blocks lift as 342 derived rows, every one GRCh38's genotype, while the reading D9 replaced agrees at none),
   and lifts Illumina's public 2014 HG002 gVCF (GATK 1.6, gvcftools blocks without PL, docs/PROVENANCE.md),
   whose blocks' ploidy is their own GT's (`blocks.ploidy`, schema 0.0.29): under RM355, through RM351's store of
   chr21 and chr22 alone, 821 rows derived, 790 from block bases and 31 from `0/0` records, and none stayed behind.
   Through the whole GRCh37 and GRCh38 store (RM374), 825, 793 and 32: the one more `0/0` record lands on GRCh38's
   chr10, which the four-contig store lacks, and three more block bases derive; the judged counts below are the same.
   Since D17 the 31 records stay behind as `ref_call_mismatch_after_lift` and only the block bases derive.
   - **From blocks** (790): 344 lie at the GIAB sites where the references differ by one base and both
     benchmarks are confident. At 341 GIAB's GRCh37 benchmark is reference and every derived row agrees with
     its GRCh38 benchmark; at 3 GIAB called a variant the block missed, and the derived row disagrees. Of the
     other 446, GRCh38's benchmark judges 14 and agrees at 9; 432 lie outside its confident regions or beside
     an indel.
   - **From `0/0` records** (31, under RM355), split by the record's FILTER: 12 PASS, of which GRCh38's benchmark
     judges 5 and agrees at 1 (GRCh37's says the caller's `0/0` itself was wrong at 3 of the 4 it judges); 19
     filtered (LowGQX, LowMQ), of which GRCh38's judges 7 and agrees at none (GRCh37's says the call was wrong at all
     6 it judges). 1 of 12 overall, 1 of 5 among PASS rows: D17 drops them all, PASS rows included.

   A derived row is as right as the reference call it restates: a block's base agrees where GIAB's own
   reference call does, and a single `0/0` record, often a caller's low-quality reference call at a site it
   could not resolve, agrees rarely. Decisions, each with what was rejected:
   - A single `0/0` record with no ALT derives no row (D17, the person, 2026-12-25: "drop it"). Rejected: keeping
     D9's row, false variants in a release; keeping PASS rows only, 1 of 5 being no better. The cost: where such a
     record is right, the lift loses the variant, as it did before RM355, and says so in its count.
   - The row is written and marked. Rejected: leaving the base behind, RM335's choice (0.2.1), where every row
     traces to a caller's own row; the lift then lost true variants. The cost, named in D9: the output holds
     rows no caller wrote, and a tool that ignores the mark (INFO `JUST_VCF_EVIDENCE` in a written VCF) takes
     them for calls.
   - A `0/0` record naming an ALT, its target REF added, is marked `ref_block` as a block's base is, though the
     caller wrote a record there (RM355 decided it for the single `0/0` record D17 dropped): what both state is a
     reference call, re-spelled against the target, and every reader of the mark (the karyotype lines,
     `consensus`'s weight, `concordance`'s flag) wants them alike. The report's `lift_derived` tells the record's
     rows from a block's, which have no parent row. Rejected: keeping `assay` (the
     proposal's reading), which tells the row from a caller's variant call nowhere; a new `EvidenceBasis`
     value, a schema version and a store migration for a distinction no reader asks for.
   **3b. Silence over a base the target writes otherwise** (2026-12-25, `LIFT_VERSION` 26, RM367, D13; schema 0.0.30).
   A whole-genome VCF without reference blocks writes nothing at most bases. Where `absence_support` reads its silence
   as reference for an SNV (`whole_genome_silence`, or `omitted_called_reference` for a producer that leaves out what
   it called reference), a base no `calls` row (`pos` to `end_pos`) and no `blocks` row covers says the person has
   the source's base there, and where the target writes another, they carry a variant on the target, as under a block
   (3a). `liftover(..., from_silence=True)` writes it: REF the target's base, ALT the source's (complemented on a minus
   strand), every haplotype that ALT, `evidence_basis = inferred_from_silence` (a new `EvidenceBasis` member, in
   `DERIVED_EVIDENCE`), no `gq`, `dp`, `filters` or likelihood: nobody measured the base. Off by default: the lift then
   writes none, counts them in `Lifted.silence` (`SilenceRead`: the reason, `sites`, `no_ploidy`, `two_images`) and says so
   in one warning. The silence is cut into stretches and lifted as one-base `ref` blocks are (the same chain axis, a base in
   a one-base gap read as aligned, 2a; a base no block or two mappings cover, or on a contig the target lacks, gives
   nothing), and only the derived bases are kept. One base: a gap of the chain is not filled, so an indel between the
   assemblies is never inferred (RM356). The ploidy is that of the last call before the stretch and the first after
   it, each its GT's length, where they agree; the one there is at a contig's end; and where they disagree (a male's
   X calls haploid beside its diploid PAR) the base is not written, counted as `no_ploidy`. A target base the chain
   reaches from another source base too (a block of any chain, or a one-base gap's base read as aligned, sends a second
   source region there: a stretch the source holds twice and the target once) is not written, on or off, and is
   counted as `two_images`, apart from `sites`: the silence of one region says nothing of the person's base there,
   which the other region may hold otherwise. A contig the facet wrote no call on gives nothing. Anything else is refused with `SilenceNotReferenceError`, carrying `absence_support`'s
   reason: an array, an exome, a panel, imputed content, a callset of unknown type, a gVCF (`outside_blocks`: its
   blocks state its reference, and 3a reads them), a file filtered to one kind of variant (`content_filter_held`,
   `class_cut_by_filter`). `force` does not open it: it is never passed.

   Measured before building (the proposal's test), and repeated through the option by the opt-in
   `tests/test_liftover_silence_hg002.py`: Illumina's public 2014 HiSeq run of HG002 (GATK 1.6 UnifiedGenotyper's plain
   VCF, which the loader reads as `wgs`, `weak_reference`; docs/PROVENANCE.md), GRCh37 to GRCh38 through UCSC's
   hg19ToHg38 chain, chr21 and chr22, against GIAB HG002 v4.2.1's benchmarks. Before the refusal of bases two source
   regions reach, the option wrote 919 rows (no silent base there lacks a ploidy, though the run calls 73 sites
   haploid on the two contigs). **Inside both builds' confident regions 11 of 353 are false (3.1%)**: 342 agree with
   GIAB's GRCh38 benchmark, every one of RM355's 342 GIAB reference sites (3a), and 11 do not; at each of the 11
   GIAB's GRCh37 benchmark has a variant the caller missed, and the run's own gVCF has there a PASS reference block at
   5, a filtered one at 3 and a no-call at 3, which a plain VCF cannot show. **566 of the 919 rows are unjudged**,
   outside a confident region (or beside an indel), where nothing checks them, and **160 of those 566 lie on a no-call
   or filtered reference block of the run's gVCF, against 7 of the 353 judged**. The false rate outside the
   confident regions is likely higher than 3.1%, and it is not measured. The control, the same facet less its rows
   on chr21:33,000,000-43,000,000, invents 161 rows inside the stretch, where HG002 carries a variant the cut
   silenced, and none of them real (GIAB's 71 reference sites on chr21 lie within 20 kb of 46 Mb). Of the 919, 96
   stood on a target base two source regions reach (12 of them beside a caller's SNV lifted from the other region);
   all 96 are unjudged and 93 of them lie on a gVCF no-call or filtered block. The refusal takes them out: 823 rows
   remain, the 353 judged unchanged, 470 unjudged, 67 of those on such a block. A row inferred from silence is as
   right as the caller's silence. Decisions, each with what was rejected:
   - Off by default, written only when asked, and marked (D13). Rejected: recovering by default, where most people's
     file would gain rows no caller wrote and some of them false; and leaving plain VCFs out, where they lose these
     variants.
   - Its own `EvidenceBasis` value, not `ref_block`: a block is a caller's reference call, silence is not, and every
     reader that weighs the two (the grade, `consensus`'s weight) must tell them apart. A schema version and a store
     migration (0.0.30) follow; no stored row could hold the value before. Rejected: `absence`, which marks the rows
     `genotype_evidence_at` materialises, never a stored one.
   - Graded below a block: `genotype_evidence` grades it `inferred_from_silence` (asserted, no vector, no number)
     before any quantity a step may have put on the row; a caller's unquantified call is `gt_only`, a bare block
     `block`. Below in that label only: no number orders it under a block. `consensus` reads it as a derived row, with
     its method's silence error, a hard reading as a derived row from a block without GQ or likelihoods is; a derived
     row carrying a low GQ votes more weakly than it (its GQ spreads the vote). It reads so as it reads the facet's silence
     itself, never as a call, and refuses the lifted facet beside its parent (one lineage, refused before a row is
     read). `concordance` flags it
     (`a_derived`, `b_derived`), `reference_support` answers `call` with that grade, `karyotype` reads `assay` rows
     only, `write_vcf` writes INFO `JUST_VCF_EVIDENCE=inferred_from_silence` and `load` reads it back.
   - The ploidy from the calls either side, never the contig's majority and never 2 by default. Rejected: the contig's
     one ploidy, which this run's 73 haploid calls on chr21 and chr22 would leave unknown everywhere; the contig's
     majority, which writes a male's non-PAR X diploid.
   - The count when off is the same work as when on: the whole silent genome is compared once between the two
     assemblies per lift of a plain whole-genome VCF, as a gVCF's blocks are (3a), and cached with the lift. Timed on
     the whole HG002 file with chr21 and chr22 in the store (the silence of 99 Mb of GRCh37 compared, two threads, the machine
     busy with other work): 134 s with the silence counted, against 129 s for the same facet with its silence unread.
     Rejected: counting only when asked, which leaves a plain-VCF user no sign of what the lift passed over.
   - A target base two source regions reach is refused, where 3a keeps both blocks lifted there (charter 8): a
     block is a caller's statement about its own region, silence is not even that. Rejected: writing the row beside
     whatever the other region gives, which on HG002 put 12 inferred rows beside a caller's SNV at one target base,
     and 93 of the 96 such rows on a base the run's own gVCF did not call.

4. **What a lifted row carries.** `source_ref_read` is kept (step 3 routes by it). `source_ref`,
   `ref_check`, `source_gt`, `vrs_allele_ids` and `vrs_errors` are null, and on a sequence row `cipos` and `ciend` too: they described the source's
   representation on the source assembly (the intervals are offsets a minus-strand block would
   reverse). A symbolic SV keeps them, mirrored on a minus strand ("Lifting symbolic SVs" below). `gt`
   indexes `[ref] + alts`. `gl`, `gp`, `ad` and the order of `source_alleles` are the parent's (Decision
   2: never reordered); on a row whose REF was added (step 3) they give no value for the added allele.
   **Lists over the alleles on such a row:** a Number R list (`ad`, a kept `extra` list) keeps its values for the
   row's own alleles and has none for the added REF; a Number A list (`alt_copy_numbers`, `sv_claim`, `svlen`, a kept
   `extra` list) gains a missing first value, for the old REF now ALT 1, whose value as an ALT the source did not state;
   a Number G list (`gl`, `gp`, a kept FORMAT `extra` list) keeps a value only for the genotypes of the row's own
   alleles, every genotype holding the added REF missing. The frame's `gl`, `gp` and `ad` are kept as the source gave
   them, over `source_alleles` (Decision 2), and `write_vcf` writes them so: AD with a missing first value, GL and GP
   re-placed in VCF's genotype order over one more allele at the ploidy the GT shows (`./.` and `0/1` diploid), a
   vector of another length left out, counted. A kept `extra` list is shifted in the frame (it is no `source_alleles`
   vector), and one that does not hold its declared count, or a G list on a call with no GT, is withheld, as on a
   swap. Its `dosage` is withheld, counted: it counted one ALT of what are now several. A swapped row's `dosage` counted the other allele: on a row with one ALT and a
   genotype that shows its ploidy (`gt` not null, its length, half-calls and `./.` included), it is that
   ploidy less the source's dosage (`0/1` DS 0.3 is 1.7, haploid `1` DS 0.9 is 0.1; `LIFT_VERSION` 25,
   RM353). Elsewhere it is null, counted: more than one ALT, no genotype (a GT of `.` loads as none), a
   dosage outside 0 to the ploidy (it contradicts the genotype), or an array row, whose ALTs are derived
   again. bcftools +liftover assumes a ploidy of 2 where none is stated; no ploidy is assumed here. So
   are its `alt_copy_numbers`, its `sv_claim` and its `svlen` null: the swapped ALT's slot holds the old REF,
   whose copy number, claim and length the source did not state (`LIFT_VERSION` 16 for the claim, 18
   for the length). Its `imputation_r2` and `imputation_empirical_r2` carry: the r² of a dosage does
   not depend on which allele it counts. A row
   lifted to another contig than its source's has `phased`, `phase_sets` and `phase_set_kinds` null: a
   PS set is keyed per contig, and two sets would otherwise merge. `ids`, `filters`, `qual`, `gq`, `dp`
   and `evidence_basis` are kept. Re-mint ids on the target with `mint_vrs_ids`.
5. **The derived facet.** `ref_seqcol_digest` is the target collection; `assembly_label` is the
   target's label, basis `inferred` (from the collection's lengths, which the chain's target side
   matched); `seqcol_digest`, `sorted_name_length_pairs_digest` and `header_contigs` are null (they were
   the parent's header); `reference` is null too, since it named the source assembly's file (the
   target is `ref_seqcol_digest`), while `aligner`, `aligner_version` and `method_steps` stay the
   parent's: the reads were aligned to the source, and what just-vcf did is in `links.provenance`;
   `contig_map` maps the target collection's names of the contigs the rows use;
   `derivation_inputs` names the chain; `absence_means` is `unknown`, because the rows the lift dropped
   and the regions no chain covers are absent from it without being reference (the XYY stress case
   below).

Not lifted, each counted in the warnings and named in the report's `lift_reason` (an open vocabulary,
`UNLIFTED_REASONS`): `ref_unread`, `source_ref_mismatch` (`ref_check = mismatch`; an `unstated` row
lifts as a `match` one, Decision 2), `source_ref_unstated` (`ref_check = unstated` with a sequence ALT,
spelled against the `N`, `LIFT_VERSION` 13), `allele_not_sequence` (the empty allele of
an unanchored deletion, which `normalize` anchors first; a `*` with no sequence ALT beside it, `<*>` and symbolic alleles the SV rule
below does not read, such as Delly's `<TRA>` or a symbolic SV beside a sequence ALT; an SV or segment
whose REF is longer than its padding base), `split_flagged` (run
`rejoin_split` first), `contig_not_in_chain`, `chain_contig_mismatch`, `no_chain_block`,
`split_across_blocks` (since `LIFT_VERSION` 14 narrowed to a span whose first or last base is in no
block), `multiple_targets`, `target_contig_unmatched`, across a gap of one chain (step 2b)
`split_across_chains`, `gap_in_change` and `gap_too_large`, `indel_minus_strand` (a
minus-strand indel or SV lifted to the target contig's first base, with no base before it to
re-anchor on), `ref_mismatch_after_lift` (since `LIFT_VERSION` 25 a target REF holding an `N`, a row with no
sequence ALT that is no single `0/0` reference call, an SV's or breakend's padding base, a reference block's base step
3a derives nothing from), `ref_call_mismatch_after_lift` (since `LIFT_VERSION` 27, D17: a single-base `0/0` record
with no ALT over a base the target writes otherwise, step 3a), for SVs `sv_end_unlifted`, `sv_ends_apart`,
`sv_ends_reversed` and `sv_length_changed`, and for breakends `breakend_not_lifted` (an ALT with
brackets that is none of the four forms, a breakend beside another kind of allele, or a REF longer
than one base), `breakend_mate_not_lifted`, `breakend_ends_apart`, `breakend_ends_reversed` and
`breakend_distance_changed`.

**Lifting symbolic SVs** (2026-10-26, `LIFT_VERSION` 9). A row whose every ALT is a symbolic SV the
loader gives an extent (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`, subtypes included) or `<INS>`, and
a copy-number segment (no ALT, `end_pos` past REF: Canvas's copy-neutral records), is lifted by its two
ends rather than its REF span, with one base of REF:

1. POS and `end_pos` are lifted as two single positions, each by step 2's rule (one block, one
   target). POS's failure is the row's reason as for any row; `end_pos`'s is `sv_end_unlifted`.
2. Both must land on one target contig and one strand (`sv_ends_apart`), in their order
   (`sv_ends_reversed`), and the lifted length `end_pos - pos` may differ from the source's by at most
   `SV_LENGTH_TOLERANCE` (5%) of it (`sv_length_changed`). This is liftoverSV's rule and default
   (`-p/--percent 0.05`: dropped on positions on different chromosomes, reversed order between the
   lifted positions, or a length change above 5% of SVLEN). Rejected: Picard LiftoverVcf's, which
   lifts the whole POS..END interval with `LIFTOVER_MIN_MATCH` 1.0, so one base of chain gap inside a
   200 kb deletion drops it; CrossMap's, which rewrites END from the lifted REF span and never lifts it
   (an SV comes out one base long); and bcftools +liftover's `--lift-end`, which lifts END under the
   same contig, strand and order checks but on failure keeps the record with END missing, an SV with
   no extent. A point (`<INS>`, length 0) stays a point.
3. On a plus-strand block the row lands at `image(POS)`..`image(END)`. On a minus-strand block the
   event's image runs the other way. A padded SV (a symbolic ALT, whose event is `[POS+1, END]`) lands
   with POS at `image(END) - 1`, the target's base before the event's image, and `end_pos` at
   `image(POS) - 1`: the length is kept, and the anchor is the target's base, as for a re-anchored
   indel (step 3); one that would be anchored before the contig's first base is `indel_minus_strand`.
   A segment (`[POS, END]` inclusive, as a block) lands at `image(END)`..`image(POS)`.
4. REF, one base, is read from the target at the new POS (charter 10). On a plus-strand block it is
   the source's anchor carried over, so it must equal the source's REF (`ref_mismatch_after_lift`
   otherwise, as liftoverSV and Picard drop a changed REF); on a minus-strand block the anchor is
   another base and nothing is compared, as a re-anchored indel's old padding base is not. The ALTs
   stay as written (Picard and bcftools leave a symbolic allele as it is on either strand);
   `gt_alleles` and `source_alleles` take the new REF where they held the old; `gt`, `sv_type`,
   `copy_number`, `alt_copy_numbers`, `sv_claim` and `dosage` carry. Nothing swaps. `svlen`
   (`LIFT_VERSION` 18) carries on an `<INS>`, whose stated length counts inserted bases, the sample's,
   which no reference holds; on a `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` or `<CNn>` it counts the source
   reference's bases the event spans, so it carries only where the lift kept the extent's length
   (`end_pos - pos`), on either strand, and is withheld (null, counted in a warning) where the length
   changed inside `SV_LENGTH_TOLERANCE`. It is never recomputed from the lifted `end_pos`: that is the
   value it would be checked against. Rejected: carrying every stated length as a property of the
   event, which leaves a lifted deletion sized (`concordance` reads `svlen` first) by a span the target
   reference does not have, beside an extent that says otherwise; and a length rescaled by the lift,
   which no source stated.
5. `cipos` and `ciend` carry on a plus-strand block. On a minus-strand block the new POS is the old
   END's image and the new END the old POS's, so each pair `[lo, hi]` mirrors to `[-hi, -lo]` and the
   two swap; where the source wrote no CIEND, VCF 4.5's rule (assume CIPOS) supplies the old END's
   interval, so both are set. Where it wrote CIEND and no CIPOS, its POS is precise and its END is
   not: the new END, the old POS's image, gets `ciend = [0, 0]` per ALT, since a null there would read
   as the new CIPOS by the same rule (`LIFT_VERSION` 10). Neither written stays neither.
6. Breakends (`N[2:123[`, `]2:123]N`, `.N`) are not this rule's: they lift by their own position and
   their mate's ("Lifting breakends" below).

Tested on the synthetic chain against the construction (each reason, both strands, a segment, the
5% boundary, `cipos`/`ciend` on both strands, a write and reload), and opt-in against pyliftover's
placing of both ends of 550 `<DEL>`s of 50 bases to 200 kb over the GRCh37 autosomes through
`hg19ToHg38` (`tests/test_liftover_chain.py`).

**Lifting breakends** (2026-10-26, `LIFT_VERSION` 11). A row whose every ALT is a breakend, one of
VCF's four forms (`t[p[`, `t]p]`, `]p]t`, `[p[t`, brackets paired, bases `ACGTN`) or a single
breakend (`t.`, `.t`), with a REF of one base, is lifted by its own position and each ALT's mate
(`just_vcf.breakends` reads the ALT; `concordance` reads it there too):

1. POS lifts as one base, by step 2's rule. The target's base there is the new REF, and must equal
   the source's REF, complemented on a minus-strand block (`ref_mismatch_after_lift`): the base at a
   breakend's POS is part of the joined sequence, not a padding base before an event as a symbolic
   SV's is, so it is compared on both strands, as an SNV's is.
2. Each ALT's mate position `p` lifts as one base through the chain blocks of the contig the ALT names
   (read with `canonical_chrom`), whichever contig that is, except a contig of the `##assembly` file
   (step 7). A mate with no single target (in no block,
   in several, on a contig the chain does not cover or whose size it states differently, or landing
   on a contig the target collection lacks) leaves the row behind as `breakend_mate_not_lifted`; a
   warning counts the mates by their own position's reason.
3. A mate on the row's own source contig is held to liftoverSV's three checks on its two ends: they
   land on one target contig (`breakend_ends_apart`); where both land on one strand, their order is
   kept on a plus strand and reversed on a minus one (`breakend_ends_reversed`); and their distance
   differs from the source's by at most `SV_LENGTH_TOLERANCE` (5%) of it (`breakend_distance_changed`).
   Ends on two strands have no order to keep. A mate on another source contig is checked by nothing
   more (liftoverSV's translocation).
4. The ALT is rewritten: the mate's contig as the target collection names it (`Contig.name`, so
   `chr2` or `2` as the target FASTA did), its position the image of `p`, and the form turned by both
   ends' strands (the table below). `t` is reverse-complemented when POS lands on a minus-strand
   block, so REF's base, now its complement, moves to the other end of `t` and any inserted bases are
   reverse-complemented on the other side of it; a flip of the mate alone leaves `t` as written.
5. `cipos` is about POS and mirrors (`[lo, hi]` to `[-hi, -lo]`) when POS lands on a minus-strand
   block; `ciend`, which `concordance` reads as the mate's interval (truvari's reading), mirrors per
   ALT when that ALT's mate does. Unlike a symbolic SV's, they never swap: POS stays POS. A breakend
   VCF placed at the left-most position of its interval is not moved back there on a minus strand.
6. `end_pos` is the new POS; `gt_alleles` and `source_alleles` take the new REF and ALTs where they
   held the old; `gt`, `sv_type`, `dosage` and the rest carry, the phase cleared on another contig as
   for any row. The lifted facet's `contig_map` lists every contig an ALT names, rows or none.
7. **A mate in angle brackets** (`C[<ctg1>:7[`, `]<ctg1>:214]A`; 2026-10-26, `LIFT_VERSION` 12, the
   lead's call) is not lifted, and does not hold the row back. VCF 4.3 §5.4.2 gives a large insertion
   as a join into "a contig from the assembly file", and §1.6.1 says an angle-bracketed ID points "to
   a contig in the assembly file (cf. the ##assembly line in the header)", a file of its own, not the
   reference. No chain covers it, and it is the same sequence on any reference, so step 2 places
   nothing: the contig, the position and the mate's side stay as written, and only POS lifts. The
   form then turns by POS's strand alone (the strand table below with the mate on a plus strand:
   `t[p[` on a minus POS becomes `[p[t`, `]p]t` becomes `t]p]`), `t` reverse-complemented as
   in step 4, `ciend` unmirrored. This is consistent with §5.4's four sentences: read through them, the
   lifted ALT on the target and the source ALT on the source describe one molecule, in one direction
   or the other, given the contig's sequence on both sides (checked per form and strand, and with
   inserted bases, in `tests/test_liftover_bnd.py`); a lift and its inverse give the row back. So the
   fallback the lead allowed, leaving such a row behind as `breakend_mate_in_assembly`, is not needed
   and no such reason exists. The contig is not in the lifted facet's `contig_map`, and the writers
   never declare it. A record whose own CHROM is such a contig (§5.4.2's circular insertion) is not
   on the reference either and stays behind as `contig_not_in_chain`.

Written back out, a breakend's mate is a contig of the file like CHROM (F30): `write_vcf` reads the
mate's contig canonically and writes it under the `contig_names` style's one canonical → written
mapping, the one CHROM is written under, and declares every contig a written ALT names in a
`##contig` line, rows or none (VCF 4.3 §1.4.7). `stored` writes the mate canonical (a lifted `chr2`
becomes `2`), `chr` writes `chr2`, and `source` writes it as `contig_map` spells it, so a lifted
facet's ALTs come back as the lift wrote them. Under `stored` and `chr`, a mate the style has no other
name for keeps its canonical name, as such a CHROM does. Under `source` (2026-10-26, the lead's call)
a mate is written as the source spelled that contig: as the facet spells it (`contig_map`, then
`header_contigs`) where it knows the contig, even where the ALT spelled it otherwise (CHROM `2` beside
an ALT's `chr2` writes `2`, so the file agrees with its own CHROM column), and as the ALT spelled it
where the facet does not (a chr-named file with no `##contig` lines writes `A[chr2:500[` and declares
`chr2`, where it wrote `A[2:500[`). A contig only ALTs name, spelled two ways by them (`chr3`, `3`), is
refused under `source`, as a contig its CHROM or header spells two ways is: which spelling the source
meant cannot be told. Single breakends and symbolic alleles are written as held.
So is a mate in angle brackets (`]<ctg1>:7]T`, VCF 4.3 §5.4.2's large insertion): `<ctg1>` is a
contig of the `##assembly` file, not of the reference (§1.6.1), so it gets no `##contig` line under
any style (2026-10-26; htslib warned "Invalid contig name" on the line it got before). Only the
written rows' mates are declared: a row `resolved_only` leaves out declares none.

Mate records stay consistent without pairing them: each lifts the same two points by the same
function, so the record at `p` lands where its mate's ALT now points, whatever the strands (checked on
676 lifted records of synthetic translocations through `hg19ToHg38`, every one). Manta's mates stated
a few bases apart (F28) are two points, and could straddle a chain edge; each is lifted as it says.
The frame keeps no MATEID, and none is needed.

*The strand table.* VCF 4.3 §5.4: `t[p[` "piece extending to the right of p is joined after t";
`t]p]` "reverse comp piece extending left of p is joined after t"; `]p]t` "piece extending to the
left of p is joined before t"; `[p[t` "reverse comp piece extending right of p is joined before t".
So each form states two sides: the side of POS whose sequence takes part in the join (left of POS
when `t` comes first, right when it comes last) and the side of `p` (right of `p` with `[`, left with
`]`): `t[p[` (L, R), `t]p]` (L, L), `]p]t` (R, L), `[p[t` (R, R). A minus-strand block reverses the
sequence around an end, so what lay left of it lies right of its image: the record's side flips when
POS lands on one, the mate's when `p` does, and the lifted form is the one stating the new pair.

| Source form | POS +, mate + | POS +, mate − | POS −, mate + | POS −, mate − |
|---|---|---|---|---|
| `t[p[` | `t[p[` | `t]p]` | `[p[t` | `]p]t` |
| `t]p]` | `t]p]` | `t[p[` | `]p]t` | `[p[t` |
| `]p]t` | `]p]t` | `[p[t` | `t]p]` | `t[p[` |
| `[p[t` | `[p[t` | `]p]t` | `t[p[` | `t]p]` |

A flip at POS alone moves `t` across the brackets and keeps their direction; a flip at the mate alone
turns the brackets and keeps `t` where it is; both give the full reversal (`t[p[` and `]p]t`, `t]p]`
and `[p[t`), which is how a mate pair's two records already relate. A single breakend's dot moves
with POS's side: `t.` becomes `.t'` on a minus block, `t'` being `t` reverse-complemented. The table
is checked against the sentences themselves: the tests read the novel sequence each ALT asserts from
the source and the target, and require the two to be one molecule, read one way or the other.

*Against the tools that lift VCF* (read 2026-10-26, none run):

- **liftoverSV** 0.3.1_beta (GPL-3, commit e62dcbf; `share/python3/liftoverSV/core/liftover_engine.py`,
  `LiftoverEngine._lift_square_bracketed_alt_notation`) is the one that lifts a breakend's mate: it
  lifts `p` through the chain, rewrites `contig:pos`, takes the anchor base from the target, and for
  a mate on the record's own contig (its `normalize_svtype` gives no `TRA`) drops the record when the
  ends land on two contigs, in reversed order, or at a distance changed by more than 5%. Followed
  here: the mate's lift, the rewrite, and the three checks. Not followed, each where it contradicts
  the spec or this rule: its `ChainLifter.lift` (`io_tools/chain_lifter.py`) keeps pyliftover's
  contig and position and drops the strand, so a breakend on a minus-strand block keeps its brackets
  and `t`, which §5.4 contradicts (the table above); its order check ignores strands, so a pair lifted
  correctly through one inverted block, whose order must reverse, would be dropped (here order is
  checked only where both ends share a strand, reversed expected on minus); and it takes the target's
  anchor base without comparing, which this lift compares, as it does for a symbolic SV on a plus
  strand.
- **bcftools +liftover** (MIT, `freeseek/score` `liftover.c`, `LIFTOVER_VERSION` 2026-02-06,
  `process`): `bcf_is_symbolic` tests only `<` and `*`, so a breakend is read as a sequence allele and,
  on a minus-strand block, `reverse_complement` turns the whole ALT string: its IUPAC table (`rev_nt`)
  maps `[` to `]`, so the brackets turn as the both-minus column does, but the mate's `contig:pos` is
  reversed with them (`A[2:100[` becomes `]001:2]T`) and never lifted.
- **Picard LiftoverVcf** (`picard/util/LiftoverUtils.java`, `reverseComplement(Allele)`) returns a
  symbolic allele unchanged, and htsjdk counts breakends as symbolic (`Allele.wouldBeSymbolicAllele`:
  `wouldBeBreakpoint`, `wouldBeSingleBreakend`): the ALT is kept verbatim on either strand, the mate
  unlifted.
- **CrossMap** (`cmmodule/mapvcf.py`, `crossmap_vcf_file`, commit 2fefee4): `is_dna` fails on a
  bracket, so the ALT is appended verbatim, the mate unlifted.

Tested on a synthetic chain with plus- and minus-strand blocks (`tests/test_liftover_bnd.py`): each
form under each pair of strands, a mate on another contig, a mate in a gap and on a contig the chain
does not cover, each same-contig check, single breakends on both strands, inserted bases, two ALTs,
the intervals, a write and reload, and a lift through the inverse chain giving back every record.
Opt-in (`tests/test_liftover_chain.py`): 800 synthetic translocation records over the GRCh37
autosomes through `hg19ToHg38`, each end where pyliftover puts it, the form by the table, and
`hg38ToHg19` giving all 676 lifted records back.

Measured 2026-10-26 on the PGP-HMS Manta files (aggregates only). hu1C1368 (GRCh37 to 38): 1,216 of
1,228 breakend records lift (4 with POS and 4 mates on minus-strand blocks); behind, 10
`breakend_distance_changed`, 1 `breakend_mate_not_lifted`, 1 `no_chain_block`. Lifted back through
`hg38ToHg19`, 1,215 return and 1,213 are their source record exactly; the 2 that are not have one end
that pyliftover also sends elsewhere on the way back (the two chains are not each other's inverse
there). `concordance` of the returned facet against the source: 607 adjacencies `match`, 7 `only_b`
(both records left behind), 1 `only_a`. hu416394 (GRCh38 to 37): 1,043 of 3,350 lift (7 POS and 7
mates on minus-strand blocks); behind, 1,310 `ref_unread` (1,147 on decoys, 163 on F25's scaffolds),
748 `breakend_mate_not_lifted` (691 mates on decoys, which UCSC's chain does not cover, 20 on F25's
scaffolds, 37 in chain gaps), 233 `no_chain_block`, 12 `breakend_distance_changed`, 4
`breakend_ends_reversed`. Back through `hg19ToHg38`, 1,038 return, 1,030 exactly, the 8 others again
ends pyliftover sends elsewhere; `concordance`: 518 `match`, 4 `only_a`, 1,157 `only_b`. About 30 s per
file for load, `resolve_ref` and both lifts.

**Lifting blocks** (2026-10-26, `LIFT_VERSION` 8). A `blocks` row's span (`pos` to `end_pos`) is cut
on the axis step 2 judges a row's span on: the chain's blocks, cut wherever the set of targets
changes, so at every gap on either side, every block edge and every change of offset. Each piece
inside one chain block with one target lifts by that block's offset, as a row's start does (on a
minus-strand block the piece's forward start is the image of its last base); a block has no alleles,
so nothing is complemented. A block that maps whole to one interval of the same length lifts as one
block; one that crosses a gap or an edge becomes one block per piece, never one block stretched over
the gap, and never merged with its neighbour even where the two pieces touch on the target (a source
deletion leaves two adjacent target intervals whose bases were not adjacent). A piece on another
contig or a minus-strand block lifts like a row (rows there are lifted too). `kind`, `gq`, `dp_min`
and `gl` carry unchanged onto every piece: they are the block's own evidence, and `gl` is over
`[REF, <*>]`, which a lift does not reorder. **A `ref` piece is cut again at every base where the
assemblies differ** (2026-12-23, `LIFT_VERSION` 22, RM335): the target's base there (complemented on a
minus strand) is not the source's, so the block's "reference" names a base the target does not have,
and the rows disagree with it there: a hom-ref `A>C` row at that base lifts swapped, as `C>A` 1/1,
where the source reads `A` and the target `C`. The base leaves the block; the bases either side lift as pieces
of their own. **The base becomes a `calls` row** (2026-12-24, `LIFT_VERSION` 24, RM355, D9; step 3a): REF the
target's base, ALT the source's (complemented on a minus strand), every haplotype that ALT at the block's
ploidy, `gq` the block's, `dp` its MIN_DP (the least depth over the block, so a floor at this base), no `gl`
(the block's likelihoods are over the source's `[REF, <*>]`, no vector over these two alleles), no filter,
`evidence_basis = ref_block`. The block's ploidy is the one its own GT was written with (`blocks.ploidy`,
schema 0.0.29), else its likelihoods' (k + 1 values for ploidy k), else unknown: then, as where a base on either
side is not A, C, G or T, the base stays behind as `ref_mismatch_after_lift`, counted in bases, as every such
base did before. A store migrated from before 0.0.29 holds no block ploidy, so its gVCFs without PL derive no
block rows until loaded again. Rejected: assuming diploid where nothing says, as bcftools assumes 2 (the
proposal's item 4 rejects it too), and the contig's calls' ploidy, the writer's choice when it writes a block
back, which a caller writing a male's X haploid beside diploid blocks would contradict. Such rows have no parent
row in the report; the warnings count them. A base in a one-base gap of one chain (step 2a, `LIFT_VERSION`
23, RM351) is a piece of its own at the offset of the blocks either side, compared so too: kept where the target writes
the source's base, a derived row where it does not. Found by comparing each lifted piece's
source and target bases, so a base the two write alike stays in. RM335 rejected writing at that base the
row a hom-ref call would give, which "states a call no caller wrote"; D9 (2026-12-24) takes it, marked. A
`no_call` piece claims no base and lifts whole. The frame keeps no block REF, so there is nothing to
re-read or carry: `write_vcf(..., blocks=True)` reads each block's first base from the facet's
`ref_seqcol_digest`, which on a lifted facet is the target (charter 10). A piece in no chain block, in
more than one target, on a target contig the collection lacks, or on a source contig the chain does
not cover or covers at another size stays behind with the row reason of the same name, and is counted
in bases: `Lifted.block_reasons` (bases per reason) and a warning line per reason with the pieces and
bases. Lifted pieces are sorted into canonical order per target contig. Two source regions the chain
sends to one place give overlapping lifted blocks; both are kept and counted (charter 8), and every
reader of blocks finds both where they cover a position (`reference_support`, `genotype_evidence_at`,
`concordance`, `consensus`; one answers where one must, by `reference_support`'s order). The lifted
facet's `absence_means` stays `unknown`: a position no lifted block or row covers says nothing, which
is what `blocks` would say too (`absence_is_reference` answers `None` for both), and `unknown` keeps
one rule for every lifted facet. Checked against pyliftover base by base on synthetic blocks over the
GRCh37 autosomes through UCSC's `hg19ToHg38` (opt-in, `tests/test_liftover_chain.py`).

**Lifting bare positions: `lift_positions(positions, chain)`** (RM318). A chip's manifest or a list of sites is
coordinates with no alleles, so there is no facet, no REF and nothing for `liftover` to compare. This looks
each position up in the chain alone, with no reference store, and returns a `LiftedPositions`: `positions`, the
caller's frame, every row in its order with its columns, duplicates included, then five columns
(`positions.POSITION_COLUMNS`); `reasons`, the rows per reason; and `warnings`. It is never a substitute for `liftover`
where alleles exist.

- `lift_chrom` (`str`): the target contig, spelled as the row's own contig name is (below); null where it did not lift;
- `lift_pos` (`u32`): 1-based, counted on the target contig's forward strand whatever the block's strand;
- `lift_strand` (`str`): `+` or `-`. On `-` an allele or a probe's sequence there reads as its complement on the target;
- `lift_check` (`enum` (`RefCheck`)): `not_run` on every lifted row: no sequence was read on either side, so nothing shows that the positions are on the chain's source assembly. Null where it did not lift;
- `lift_reason` (`str`): null where it lifted, else why not.

A position lifts where exactly one mapping covers its base (blocks that repeat a mapping count once, F14). The
reasons (`positions.UNLIFTED_POSITION_REASONS`, an open vocabulary): `position_missing` (no contig or no position), `position_invalid`
(below 1), `contig_not_in_chain`, `chain_sizes_disagree` (the chain gives the contig two sizes, so it names two
sequences), `past_contig_end` (past the contig's size in the chain), `outside_chains` (no chain spans it), `chain_gap`
(inside a chain's span, between its blocks), `multiple_targets` and `target_sizes_disagree` (the chain gives the contig it
sends the base to two sizes, by canonical name, as `liftover` reads its target contigs). `outside_chains` and `chain_gap` are the
report's `no_chain_block` told apart. A base in a one-base gap of one chain stays `chain_gap` here, though `liftover` lifts a
single-base row there (step 2a): nothing is read that could check the base.

Contig names are read through Decision 7's alias table, so `chrM`, `M` and `MT` reach one contig. `lift_chrom` is the
row's own spelling where the target is the same contig; otherwise the target's name with the row's `chr` prefix or
without one (`chr1` → `chrX`, `1` → `X`). An accession names one assembly's sequence, so it is not carried over: the target
gets its plain name. An alt or a scaffold is named as the chain names it. UCSC's hg19 chain starts from a
mitochondrion of 16,571 bases, not rCRS; positions lifted from a mitochondrion of another size than rCRS's are counted in a warning. Checked against
pyliftover on a synthetic chain (`tests/test_lift_positions.py`), and once, 2026-12-16, on 192,000 random positions through each of
UCSC's `hg19ToHg38` and `hg38ToHs1` and Ensembl's `GRCh38_to_GRCh37`, with no difference.

**The second opinion on positions: `tests/pyliftover_oracle.py`** (RM328, RM336, RM350; D8). A test helper, not library
API: pyliftover comes with the `dev` group, and the library never imports it. Its `liftover_pyliftover` and
`lift_positions_pyliftover` run `liftover` and `lift_positions` through their placement seams with each position looked
up by pyliftover's `convert_coordinate` over the same chain file: every base of a REF span, each end of an SV, each
breakend and its mate. A span is placed where every base has one place and the places run on, one contig and strand; a
base with two places is `multiple_targets`, and a span some of whose bases have a place, but not one running place for
all, is `split_across_blocks`, as `liftover` places it. The chain's blocks are pyliftover's own parse of the file (each
`LiftOverChain`'s `(source start, source end, target start)` blocks, framed as `read_chain` frames its own, row for
row: tested on every synthetic chain and on UCSC's hg19ToHg38, hg38ToHg19, hg38ToHs1 and hs1ToHg38). On them run
`liftover`'s steps that read the chain's gaps and edges: a span across a gap of one chain (step 2b), an indel in a
repeat the assemblies differ in (step 2c), and the cutting of `blocks` at the chain and at each base the assemblies
differ at ("Lifting blocks"), but not step 2a: a base in a one-base gap has no target by pyliftover, so a row or a block's
base there stays `no_chain_block`, `liftover`'s alone. The chain's size check, REF read on the target, the swap and every reason after the
placement are `liftover`'s code too, so what the agreement tests (`tests/test_pyliftover_oracle.py`) compare is the
placement alone. They run in the ordinary suite: `liftover` on its own suites (`test_liftover`, `test_liftover_bnd`, and
`test_liftover_repeats` run again with the oracle as the lift), `lift_positions` on its synthetic chains, and opt-in on
synthetic rows and blocks over GRCh37's chr21 and chr22 through hg19ToHg38 (2026-12-24: 693 rows, 7 carried across a
gap, 7 judged by their haplotypes, 121 `gap_in_change`; 791 blocks cut into 1,404 pieces; since RM355 (2026-12-25)
the 419 bases the oracle's placement finds where the assemblies differ are each a derived row, the same 419 in both
lifts, where they were left out) and on 20,000 random positions through each of the four UCSC chains, all alike. Since
step 2a (RM351) the two differ by design at one-base gaps' bases: the agreement tests check that the difference is exactly
those bases, counted from the chain's lines, each a lifted row, a one-base piece, a derived row (55 more in `liftover`'s
lift of those blocks, 474 in all) or `ref_mismatch_after_lift` in `liftover`'s lift and `no_chain_block` in the oracle's. The oracle's derived
facet digests its own `ORACLE_LIFT_VERSION` beside `LIFT_VERSION`, so its `facet_id` and spill are never the core's.

Where the oracle differs from the core, by design, so the tests name the rows:

- **pyliftover refuses a chain file that gives one contig name two sizes** (its own `Exception`, the whole file); the
  core reads it, and where that contig is one of 1-22, X and Y `liftover` refuses the lift as for any primary contig
  whose size differs (step 1); any other contig's rows stay behind and the rest lift (`chain_contig_mismatch` on the
  source side, `target_contig_unmatched` on the target side; `lift_positions`: `chain_sizes_disagree` and
  `target_sizes_disagree`, for every contig). None of the four UCSC chains above gives a contig two sizes. Names that
  differ only in spelling (`chrM` beside `MT`) are two names to pyliftover, which reads them, and are compared by
  canonical name, as the core does.
- **Its positions are looked up one base at a time in Python**, which is why it is an oracle and not a lift (D8).
  Measured on hg19ToHg38 (2026-12-24, one process, `nice 18`): `lift_positions_pyliftover` about 36 s per million
  positions, against `lift_positions`' 4 s (the chain read apart: 3.4 s by pyliftover, 0.7 s by `read_chain`); a lift's
  placement of call rows (80% SNVs, 20% deletions of 2 to 30 bases, four bases a row) about 270 s per million rows,
  68 µs a base, against the core's 5.5 s, about half of it inside `convert_coordinate`. Looking up a span's two ends
  only would be wrong, not just faster: 27,664 of hg19ToHg38's 52,672 gaps inside a chain have as many source as target
  bases, so the bases either side sit at one offset while the bases between have no target, and a chain nested inside a
  span gives two targets between its ends. A gVCF's blocks are not looked up base by base: they are cut on pyliftover's
  blocks as `liftover` cuts them (1,147,887 synthetic blocks over GRCh37's chr21 and chr22 in 32 s, against
  `liftover`'s 33 s, the same 1,151,084 pieces).

**`end_pos`.** It is named apart from polars-bio's `end` because that value is wrong for symbolic SV
alleles (P3), so the two must not share a name. The rule follows VCF 4.5's computed END:

1. Take `abs(SVLEN)` for each allele (the spec says to read a negative SVLEN as positive). An SVLEN
   declared `Number=1` is read as the one-ALT list it is; one that is not one value per ALT cannot be
   matched to its alleles and is not read.
2. For each allele compute an end:
   - `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` and their subtypes, and the copy-number alleles `<CN0>`,
     `<CN2>`… (Canvas, the 1000 Genomes SV release; RM282): the record's INFO `END` where it gives one,
     else `pos + abs(SVLEN)`. POS is the base before the event, so `<DEL>` at 200 with `SVLEN=30` ends
     at 230. END is the record's stated end (VCF 4.5 deprecates it but defines it as this very
     maximum, and a missing SVLEN is to be inferred from it); where the two disagree, END is followed
     and the records are counted in a warning. SVLEN first, as FORMAT `LEN` comes before END for a
     block, was set aside: END is a coordinate the writer stated, while `pos + abs(SVLEN)` depends on
     POS being the base before the event, which a caller counting POS as the first base breaks. An
     SVLEN past 2^31 - 1 is not read for the end either, as `svlen` leaves it out (audit 19): without
     END the allele then ends at its anchor, since an extent from it would be written back as an END and
     an SVLEN past a VCF Integer, a file polars-bio refuses;
   - `<INS>` and breakend alleles: the anchor, `pos`, whatever END says;
   - `<*>`: `pos + LEN - 1`, because a block includes POS, else END;
   - a sequence allele: `pos + len(source_ref) - 1`.
3. `end_pos` is the largest of these over the site.

END is read only for those SV types, `<*>`, `<CGA_NOCALL>` and ALT `.` blocks. Another symbolic
allele's END is not known to lie on this contig (Delly's `<TRA>` writes the partner's position on CHR2
there), so it keeps its REF span. A record whose END is not read and differs from the REF span is
counted in a warning.

Where REF is not known yet (an array `I`/`D` row) `end_pos` is null. A single-position array call has
`end_pos = pos`.

**Structural variants (RM282).** An SV or CNV VCF (Manta, DELLY, Canvas, DRAGEN's `.sv`/`.cnv`,
Sniffles) loads as any VCF does: its symbolic ALTs (`<DEL>`, `<DUP:TANDEM>`, `<INV>`, `<INS>`,
`<CNV>`, `<CN0>`…) and breakends (`A]2:7000]`, `.A`) are kept verbatim in `alts`, each counted as an
`sv` allele in `variant_classes`, its extent is `end_pos` (above), and what the caller wrote about the
event goes to seven columns, each just-vcf's own shape (VRS has no Allele for these; charter 2):

- `sv_type` is INFO `SVTYPE` as written. VCF 4.5 deprecates it as redundant with ALT, but callers
  write a type ALT does not say: DRAGEN's copy-number caller writes `SVTYPE=CNV` on `<DEL>` and `<DUP>`
  (an abundance claim, VCF 4.5's `SVCLAIM=D`, not an adjacency), Canvas `LOH` on `<CN0>,<CN2>`.
  Rejected: deriving it from ALT where SVTYPE is absent, which would mix stated and derived values in
  one column.
- `cipos` and `ciend` hold two offsets per ALT. VCF 4.2 declared one pair for the record
  (`Number=2`), and every ALT of a record shares its POS, so that pair is repeated for each ALT; a
  record with no ALT (a copy-neutral segment) keeps its one pair; any other count is withheld and
  counted. Rejected: storing the values as written, which leaves every consumer to read the facet's
  `vcf_version` to know what a list of two means on a two-ALT record. A missing `ciend` stays null:
  VCF 4.5 says to assume CIPOS, and a consumer applies that rule, the frame does not fill it.
- `copy_number` is FORMAT `CN`, the sample's total; `alt_copy_numbers` is INFO `CN`, per ALT under
  VCF 4.5 (its own example: `<CNV>,<CNV>` with `CN=1,2` and FORMAT `CN` 3). The two are kept apart:
  neither is filled from the other, nor from a `<CNn>` allele's name.
- `sv_claim` is VCF 4.5's INFO `SVCLAIM` (`Number=A`, 0.0.24), one claim per ALT as `alt_copy_numbers`
  holds one copy number: `D` an abundance claim (read depth or allele frequency, "no evidence to
  support changes in breakpoint structure"), `J` an adjacency claim, `DJ` both (a simple, isolated
  deletion or tandem duplication); the values are `schema.SvClaim`'s, the spec's tokens verbatim. 4.5
  requires it on `<DEL>` and `<DUP>`, makes it optional elsewhere (`<CNV>` implies `D`, `<INV>`,
  `<INS>` and a breakend `J`), and has non-SV alleles write `.`. A `.` is a null element, and so is a
  value that is none of the three (counted); a count that is not one per ALT leaves the record's list
  null (counted). Nothing is resolved from the allele's type: a null claim stays null. A `<DEL>` or
  `<DUP>` with none is read as implying both only on a facet that predates SVCLAIM (a file before VCF
  4.4, which added it, and a load that did not leave it out); on a 4.4 or later file, or a facet whose
  `dropped_fields` list it, its claim is unknown. What reads it: `concordance`'s decompose ("Symbolic
  alleles against breakends"). Rejected: a claim column per
  record, which a multi-ALT record whose ALTs claim differently (VCF 4.5's mobile-element example
  links such records by EVENT, one claim each) cannot hold; and filling `.` from the type, which would
  make a stated claim and a derived one look alike. A VCF 4.3 file has no definition for SVCLAIM and is
  read under its own declaration; a 4.4 or 4.5 file declaring it with another Type than String is
  refused by polars-bio's reader, so the key is not carried, with a warning and the key in
  `dropped_fields`.
- A VCF 4.3 header declaring `CN` with a Type other than the Integer 4.3 reserves (it is Float from
  4.4 on) is refused by polars-bio's reader, so that key is not carried, with a warning and the key in
  `dropped_fields`; an undeclared `CN` the rows use is declared as the file's version reserves it.
  `write_vcf` writes VCF 4.3, so it declares `CN` Integer and leaves out, counted, a copy number that
  is not a whole number. It writes `SVCLAIM` only where it writes VCF 4.5 (a facet holding a PSL
  phase set): 4.3 has no SVCLAIM, so a 4.3 export leaves the claims out, counted in a warning, and a
  reload of it holds none, so `concordance` then decomposes a `<DEL>` or `<DUP>` that claimed
  abundance only. Rejected: writing 4.5 whenever a row holds a claim, a version decision for every SV
  export (leaving it out is the lighter choice, listed for the lead's veto), and SVCLAIM declared in a 4.3 file, which
  gives a 4.5 key a meaning the version the file states does not define.
- `svlen` is INFO `SVLEN` (`Number=A`, 0.0.25), each ALT's own length as the source stated it
  (2026-12-05, RM282: the gap the loaders exposed, which the schema's sign-off leaves to the build).
  Until 0.0.24 SVLEN went into `end_pos` and nowhere else, so an `<INS>`'s inserted length, each ALT's
  own length on a record of several, and a source SVLEN that disagreed with END were lost. The value is
  `abs(SVLEN)`, as VCF 4.5 says to read a negative one, on the alleles 4.5 defines SVLEN for: `<DEL>`,
  `<DUP>`, `<INV>`, `<CNV>` and `<INS>`, subtypes included, and the copy-number alleles `<CNn>` read as
  `<CNV>` is. An element is null on any other ALT (4.5 has a breakend and every other allele write
  `.`), where the source wrote `.`, and past 2^31 - 1 (counted); the list is null where no element is
  left, and where SVLEN is not one value per ALT (counted: neither `svlen` nor `end_pos` can match it
  to its alleles). An SVLEN on a sequence allele is not kept: the sequence is its length, and 4.5
  gives such an allele none. Measured 2026-12-05 on the five PGP-HMS SV and CNV files (aggregates):
  the two Manta files write SVLEN on sequence-written records (hu416394 4,366, hu1C1368 4,256; not
  kept) and on symbolic ones (1,406 and 713; kept), and on none of their `<INS>` (251 and 1,049:
  Manta leaves an imprecise insertion's length unstated), so on both an `<INS>` pair still meets by
  type and distance only; the Veritas file, the Canvas, DRAGEN and Veritas `.cnv.` files write no SVLEN. Where SVLEN and END disagree, both are kept as stated: `end_pos`
  follows END, as above, and the load's warning says `svlen` keeps the SVLEN. `svlen` is never filled
  from END or `end_pos` (the rule against filling a value from the source that checks it), so a
  `<DEL>` with END alone has none. Rejected: one length per record, which a multi-ALT record cannot
  hold (`<DEL>,<INS>` with `SVLEN=-100,40`); a signed value as written, which would keep VCF 4.3's
  sign convention (negative for a deletion) beside 4.5's unsigned one in one column; keeping
  a sequence allele's SVLEN, which states twice what REF and ALT already say; and keeping lengths up to
  `u32`'s 2^32 - 1 (until audit 19), which `write_vcf` wrote under `Type=Integer`, signed 32-bit in the
  spec, as a file polars-bio refuses to read back ("number too large to fit in target type"). The cap is
  2^31 - 1 (`loaders.vcf.SVLEN_MAX`), and the column stays `u32`, as `pos` is: narrowing it to `i32`
  would be a schema change for no length a contig holds. A longer length arrives only through a header
  declaring SVLEN Float (polars-bio refuses an Integer past the cap on load).
- `write_vcf` writes INFO `SVLEN` beside END (2026-10-26), since VCF 4.5 requires it on a symbolic SV
  allele. Where the row holds `svlen`, that list is written as stated, an `<INS>`'s length included,
  `.` where an element is null (a length-type ALT left so is counted in a warning). The fallback
  below applies per row, not per ALT. Where `svlen` is null, the END-restated rule written before 0.0.25:
  `end_pos - pos` on each length-type allele (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`), `.` on
  the record's other ALTs, and on a record with several length-type ALTs only where VCF 4.5 says they
  share one length (copy-number alleles alone, or `<DEL>`/`<DUP>`/`<CNV>` beside FORMAT CN); elsewhere
  left out and counted rather than written as one ALT's length for another. Under VCF 4.3 it is
  `Number=.` and negative for a deletion, as 4.3's examples write it; under 4.5 `Number=A` and
  unsigned. A reload reads the export's SVLEN as stated, so a row whose `svlen` was null and got the
  END-restated length comes back holding it, equal to its extent; a stated length, a disagreeing one
  included, comes back as it was. Rejected: filling a null element of a stated list from END, which
  would write a derived length beside stated ones in one field, where a reader cannot tell them apart;
  and SVLEN from `end_pos` on every ALT, which writes a length a `<DEL>` beside a longer `<DUP>` does
  not have. `write_vcf_zarr` writes `svlen` as `variant_SVLEN` on `alt_alleles`, as it writes
  `alt_copy_numbers`, with no END-restated fallback (`variant_length` holds the extent).

Each of these is null on a row that is no SV. `normalize` leaves symbolic sites as written; on a
sequence site it splits, each row keeps its own ALT's pair, copy number, claim and length, and a row it moves loses
`cipos` and `ciend` (offsets from the POS the source wrote), as a lifted sequence row does. `liftover`
lifts a symbolic site by both ends and keeps its intervals ("Lifting symbolic SVs"). `concordance`
compares SV calls across facets by type and extent, and breakends by both ends and the join, as
truvari does ("Concordance between two facets", RM282).

Measured 2026-10-23 on the PGP-HMS SV and CNV files (aggregates): a Manta `.sv.` file, 9,373 calls
(4,366 sequence-written indels, 3,350 breakends, 848 `<DEL>`, 558 `<DUP:TANDEM>`, 251 `<INS>`); a
Canvas `.cnv.` file, 182 records, 92 copy-number calls and 90 copy-neutral segments; a DRAGEN
`.cnv.` file, 586 calls (450 `<DEL>`, 136 `<DUP>`, every one with `SVTYPE=CNV` and a FORMAT `CN`);
two Veritas files (F7's `##CHROM` shape, which loads since 2026-10-22), 5,614 SV calls and 2,632 CNV
rows whose ALT is the bare word `CNV` (F15: no class, no extent, `end_pos = pos`).

**When an id is minted (RM271, `mint_vrs_ids`).** An id is the VRS 2.0 Allele id of the fully
justified allele, on the refget sequence (`SQ.…`) of the contig in the collection REF was read from
(`facets.ref_seqcol_digest`). Every slot of `[ref] + alts` gets one: the REF slot is the reference
allele, which VRS writes as a `ReferenceLengthExpression` over REF's span (length and
`repeatSubunitLength` both `len(ref)`), as vrs-python does for REF = ALT. An ALT is normalized as the
spec says: trimmed of shared bases; a substitution keeps a `LiteralSequenceExpression` on the trimmed
span; an insertion or deletion is rolled over its whole region of ambiguity and becomes a
`ReferenceLengthExpression` when it is a deletion or an insertion that continues a repeat, and a
`LiteralSequenceExpression` otherwise. Inside VRS objects coordinates are 0-based interbase; `pos`
stays 1-based, and `reference._span` is the one conversion (charter 13).

An allele is minted only when its row's `ref` was read from the sequence (`resolve_ref`) and the
source did not contradict it (`ref_check` is `match`, or null on an array row). On a row whose source
REF states no base (`unstated`) only the REF slot is minted; its sequence ALTs are `ref_unstated`.
Substitutions too: `mint_vrs_ids` refuses a facet whose REF was never read. The rule the draft had, minting a
substitution from a table of contig accessions per assembly without reading bases, was not built:
no such table exists, and a contig `resolve_ref` could not match has no accession that was shown to
be the facet's own. Array rows mint once `resolve_ref` has derived their `alts`. Minting has been
compared with vrs-python on the same store for every kind of allele (tests) and on real PGP-HMS VCFs
(docs/ROADMAP.md, RM271).

gtars rolls an indel (`normalize_allele`), chooses its state (from 0.12.1, which returns the repeat
unit of a `ReferenceLengthExpression`, our G1, under VRS 2.0's rule) and computes sha512t24u. The
reference allele and substitutions, and the canonical JSON (keys sorted, no whitespace, inherent
properties only: an RLE's `sequence` is not digested), are just-vcf's, in one place (`just_vcf.vrs`),
and tested against vrs-python. The ids are VRS 2.0's: VRS 2.1 takes the smallest repeat unit of an
insertion into a repeat, and RM316 decides when to follow it.

**Why an id is missing** is not a stored column. Most of the reasons are already facts in the frame,
and a stored copy of them drifts: RM3 fills `ref`, and a stored reason still says "unchecked". So the
reason is computed by one function, `vrs_withheld(calls)`, which returns the lazy `calls` frame with a
`vrs_withheld` column: one reason per slot of `[ref] + alts`, parallel to `vrs_allele_ids`, null where
an id exists. A row with neither `ref` nor `alts` (an array row whose REF was not read) has one slot.
It checks in this fixed order and the first hit wins:

1. **What the allele is**, read from the allele string: `unspecified` (`<*>`), `spanning_deletion`
   (`*`), `sv_no_vrs_model` (an allele `variant_classes` counts as `sv`: `<DEL>`, `<CNV:TR>`, `<CN0>`,
   breakends, `.`-anchored single breakends; RM282), `symbolic` (a symbolic allele that names no
   variant: Complete Genomics' `<CGA_NOCALL>` where it stays a call), `partial_call`
   (CGI `?`), `array_code` (23andMe `I`/`D` where the source wrote no REF), `not_sequence` (anything
   else outside `ACGTN`, such as an ambiguity code in ALT).
2. **Pipeline state**, read from the row: `array_code` (an array row with an `I`/`D` genotype, whose
   REF stays unread), `telomere` (`pos` 0), `ref_unresolved` (`ref` and `source_ref` both null),
   `ref_unchecked` (a source REF, but `ref` not read: a contig the reference could not match, or a
   span past the contig's end), `ref_mismatch` (`ref_check = mismatch`); then, per ALT slot,
   `ref_unstated` (a sequence ALT on a row whose `ref_check` is `unstated`: spelled against an `N`).
3. **What minting reported**, the `vrs_errors` element: `no_contig` (the collection has no single
   sequence for the contig) or `refused` (gtars refused the allele; its message is counted in the
   warnings). After `resolve_ref` neither is expected: `ref` was read from that very sequence.
4. Otherwise `not_run`: nothing forbids minting and it has not happened yet.

`mint_vrs_ids` counts the withheld slots per reason in the facet's warnings, one line per reason.

The reasons form an open vocabulary (a `frozenset[str]` with a validator, stored as `str`), not a
`pl.Enum`: every new kind of facet brings reasons, and an Enum would change the frame's dtype each
time. A new reason is an edit to one function, with no schema change. When a frame is exported for
readers without the library, the function's result is written out as a column at that point.

`u32` holds every human contig, T2T chr1 included (248,387,328). Closed vocabularies are `pl.Enum`.
`format_id` stays `str`, because `FORMATS` grows additively.

The schema carries a version in the Arrow/parquet metadata (`just_vcf.schema_version`), bumped by the
same rule as the package: a new nullable column is minor, and a rename or retype is major.

## Decision 7: contig names

| Option | Cost |
|---|---|
| A. Verbatim per source (`chr1`, `1`, `23`) | Every cross-facet join has to know every spelling |
| **B. One canonical spelling in `chrom`, the mapping recorded per facet in `contig_map`** | A mapping table to maintain. Canonical: `1`–`22`, `X`, `Y`, `MT`. `chrM`/`M`/`MT` are mapped explicitly, never with a `^chr` strip. PLINK's codes `23`→`X`, `24`→`Y`, `25`→`XY`, `26`→`MT` only where the format writes them (PLINK's text tables, the array exports, a panel's integer chromosome, a human VCF PLINK wrote); any other VCF, BAM, coverage file, site table or caller's rows keep a contig `23` as named (RM357, RM364). T2T-CHM13v2.0's GenBank and RefSeq accessions (`CP068277.2`→`1`, `NC_060948.1`→`Y`, `CP068254.1`→`MT`; RM286), and GRCh37.p13's and GRCh38.p14's assembled molecules' (`CM000663.1`, `NC_000001.11`→`1`; F19) and NCBI36's RefSeq ones (`NC_000001.9`→`1`; NCBI36 has no GenBank accessions; RM4) map by the NCBI assembly reports, versions verbatim. Other contigs (alts, decoys, `chrUn_*`, scaffolds by any name) keep their source name |
| C. The seqcol's own names | Needs the seqcol at load time, and it is not always known then |

**Recommendation: B.** Array code `25` (the X pseudo-autosomal region) is kept as its own contig, `XY`
(PLINK's name for it), and not mapped to `X`, because that would drop the PAR fact. `contig_map`
records `25 → XY`. It ranks after `MT` (Decision 11). A PLINK 2 fileset maps the four codes in its own loader, and only where its `.pvar` declares no
chromosome set ("PLINK 2 filesets").

**PLINK's codes belong to the formats that use them** (RM357, S13). PLINK numbers X, Y, the PAR and the
mitochondrion 23 to 26, and its `--recode 23` table and the array exports (23andMe's layout, AncestryDNA,
FTDNA, Final Reports) write them so; `schema.PLINK_CONTIG_CODES` holds them apart from the spellings in
`CONTIG_ALIASES`, and only those loaders read with them (`canonical_chrom(..., plink_codes=True)`), their
`contig_map` too. A VCF, a BAM or a coverage file names its contigs in its own header, where `23` is a
genome's 23rd: a cow's or a dog's, which have 29 and 38 numbered autosomes. Read as `X`, its calls would sit
beside the file's own X. A load whose rows or header name a contig numbered past 22, bare or `chr`-prefixed (a dog's
`chr23`, which the table never stripped), warns, once, with the count (`schema.past_autosomes_warning`): the file is no human genome, and what just-vcf reads by a human
genome's layout (the build from contig lengths, the karyotype, the callset type) does not describe it. A VCF so
numbered gets no inferred `callset_type` (the rules count a human genome's autosomes and span), so `absence_means` is
`unknown`; a type its header states stands. Site tables, CGI's native files, the key=value table and Nirvana's
JSON follow the same rule (RM364): each producer writes a human genome's names, but the loaders keep the chromosome
field as written, so such a file can name a contig past 22 (one converted or edited by another tool), and then no
callset type is inferred from its rows; CGI's `#TITLE` stating a whole genome stands.

**A VCF PLINK wrote** (RM364) is the one VCF read with the codes. PLINK 1.9's `--recode vcf` names X, Y, XY and
MT 23 to 26 by default (its `--output-chr` default is `26`, "always numeric"), and PLINK 2's `--export vcf`
writes them so under `--output-chr 26` (its default, `MT`, writes X, Y, XY and MT by name;
https://www.cog-genomics.org/plink/1.9/data, https://www.cog-genomics.org/plink/2.0/data). Their headers say
who wrote them; the docs do not show the header, but plink-ng's source does (read, never run: 1.9's `plink_data.c`,
2.0's `plink2_data.cc`, `AppendVcfHeaderStart` and `AppendChrsetLine`): `##source=PLINKv1.9` and
`##source=PLINKv2.0`, and PLINK 2 adds a `##chrSet` line whenever the chromosome set is not the human default. So
`schema.plink_numbered_vcf` reads the codes where `##source` names PLINK and no `##chrSet` line is present, the
rule a `.pvar` is read by ("PLINK 2 filesets"), and the load says so in one warning where a code was read (a PLINK 2
file naming X, Y and MT, its default, gets none). `--output-chr chr26` writes the codes with a prefix ("'chr' followed
by a numeric code", cog-genomics.org/plink/2.0/data): `chr23` to `chr26`, read under the same rule as the bare codes
(`schema.PLINK_CHR_CODES`, RM368), in a VCF, a VCF Zarr store and a `.pvar` alike; `--output-chr chrM` (or `chrMT`)
writes code 25 as `chrXY`, read as `XY` under the same rule (`schema.PLINK_CHR_NAMES`, RM376; its `chrX`, `chrY` and
`chrM` are names every reader takes). Under `contig_names=source` the writer writes a coded contig by name, as it does
the bare codes, and a prefixed one by its prefixed name where every reader takes one (`chr23` as `chrX`, `chr26` as
`chrM`; RM376), so the file keeps the source's one spelling; `XY` has none and is written `XY`. PLINK 1.9 never writes `##chrSet`, so its `--dog` VCF passes that
rule: a contig numbered past 26, in the header or the rows, says the set is not human's, and every contig then stays as
named, with the past-22 warning. **Lengths tell some of the rest** (RM368). A coded contig whose stated length is longer
than any human contig its code numbers is no human X, Y, XY or MT (`assembly.codes_longer_than_human`, against the
longest X, Y and mitochondrion of the four human assemblies in `assembly.ASSEMBLY_LENGTHS`: 156,040,895, 62,460,029
and 16,571 bases; XY on X's coordinates), and every contig stays as named, with a warning saying so. The bound is one
way only: PLINK writes a contig's length as its last position plus one, so a contig shorter than the human one says
nothing (the bound allows that one base). A non-human set cut to contigs 1 to 26 is told by its 26, an autosome of
megabases against a mitochondrion's 16,571 bases. **What still cannot be told:** a non-human PLINK 1.9 VCF cut to 1 to
25, or whose 23 to 25 lie within X's and Y's lengths with no 26, reads as human: nothing in the file says otherwise,
and the rows read as X, Y and XY. The facet's
`header_contigs` keep the names as written; whatever reads them beside the rows (the writer's `##contig` lines,
`concordance`'s declared contigs, `resolve_ref`'s stated lengths) reads them through `schema.header_chrom`, by the
facet's `contig_map`. `RESOLVE_VERSION` was not raised for `resolve_ref`'s use of it (RM368): it checks only contigs
with rows, which every reading names alike, and differs only for a coded `##contig` with no row of its name beside rows
on its contig under another, which no PLINK file writes. PLINK 1.9 writes a contig's length as its last position plus
one, so `resolve_ref` refuses such a VCF on its autosomes' lengths (`length_mismatch`), as it does any header whose
lengths are not its assembly's. A human VCF
written with PLINK's numbering by any other tool keeps its `23` as `23`, with the past-22 warning: which genome
numbers a contig so is not the loader's guess. Non-human assemblies themselves are the open scope question of S12.

## Decision 8: PGP freeBayes + VarScan2 merges

PGP's merged VCFs say which caller made a row in INFO/SF, and in about half the files, where both
callers found a site, VarScan2's genotype is gone (docs/PGP_HMS.md). The `…-orig` key=value table in
the same collection still has both.

| Option | Cost |
|---|---|
| A. One facet, caller `freeBayes+VarScan2`, SF passed through | Charter 8 wants disagreement between methods measured. Two callers in one facet hide it |
| **B. Two facets split on SF (`relation = caller_split`), sourced from the `-orig` table where present** | The loader needs to read the key=value table (it is already a declared format). Where only the merged VCF exists, its split loses VarScan2 on shared sites, and the facet has to say so |
| C. Merged VCF only, split on SF | Always loses VarScan2 on shared sites, even when the `-orig` table would have kept it |

**Recommendation: B.**

**Built 2026-10-22, from the merged VCF only.** `load` returns both facets in one `Loaded`, in
`facet_id` order, each with `relation = caller_split` and its own `caller` (read from the merge's
`##sourceFiles` names, `.FB.` and `.VS.`; null where they do not say). A row belongs to a caller when
INFO/SF lists its index; a record whose SF lists no caller's index (SF absent, or naming an index no
`##sourceFiles` line declares) belongs to no facet, and a load warning counts it. With a column per caller, each facet reads its own column. With one data
column, the column holds the first caller's genotype wherever that caller found the site, so the
VarScan2 facet holds only the sites VarScan2 alone found, and a warning counts the shared sites it
lost. `derived_from` stays null: the merged file is not loaded as a facet of its own (that is option
A), so there is no parent row to point at.

**The `-orig` key=value table, built 2026-10-22.** It loads the same way, as two `caller_split`
facets (`caller_index` 0 and 1 in the facet id, as for the merge), each holding the rows where its
caller's genotype is not `NULL`. It is not a second copy of the merge: on the one pair on disk it holds
2.04M of the merge's 5.30M rows, on every chromosome, the gene-dense ones most, and every row carries
gene annotation, so it reads as a gene-annotated subset. Within it, its freeBayes rows are the merge's,
and its VarScan2 facet keeps the genotypes the one-column merge lost (1.75M shared sites there). So
the two loads complement each other: the merge's VarScan2 facet has VarScan2's lone sites genome-wide,
the table's has VarScan2 at shared sites inside the subset. Nothing links the two loads: their facet ids
differ, and `derived_from` stays null on both, since neither file is made from the other. A table
facet's `callset_type` is inferred from its rows as for a VCF (RM4); the one on disk fits no class, so
it says `absence_means = unknown`.

**Two exports in one file (F3, built 2026-10-22).** One PGP-HMS upload is a headerless 23andMe-shaped
export followed by an export with one allele per column (AncestryDNA's data layout, without its
preamble). Both are one person: of the 164,378 ids both call, 164,275 have the same genotype
(99.94%). `load` returns them as two facets in one `Loaded`, as for the caller splits above: the
first under the file's options, the second with `relation = appended_export` and `part = 1` in its
facet id. Each is read by its own layout's rules (the second: `0` in an allele column is no call,
`source_gt` the two fields joined, chromosome codes 23-26 read as X, Y, XY, MT), and they are never
merged into one facet (charter 8). The second export is recognised by the rows: the file ends in at
least 1,000 rows of one other width, after other rows, and their first five are all in the two-allele
layout. A run of any other layout is not read, with a warning. Both facets keep the file's
`format_id`: the format names the file `sniff` read. Rejected, each with its cost:

- a registered headerless two-allele format id for the second facet: a new public id for a layout no
  file on disk has on its own (a headerless file of that shape sniffs `unknown`), added only to name
  half of one file; the facet's `format_id` would then name a file nobody gave;
- `format_id = ancestrydna` for it: the shape would stand in for a vendor statement the file never
  makes;
- `derived_from` pointing the second facet at the first: that column is lineage, and charter 5
  prefers a direct facet over a derived one, which would demote one export below the other for no
  reason in the data;
- reading the second export's chip with the 23andMe rule: that rule reads 23andMe's internal ids,
  which the second layout does not number. Its `chip` stays null;
- giving the second facet the build the file's preamble states (`assembly_label_basis = stated`): the
  preamble is the first export's, and nothing in the file states the second's build. Its label stays
  null until `resolve_ref` scores its own rows against the reference (F9, basis `inferred`).

## Decision 9: INFO and FORMAT fields the schema does not name

| Option | Cost |
|---|---|
| A. Drop them | Lean frame. Loses caller-specific fields (DRAGEN, CGI `CGIANN_*`) |
| **B. Drop by default and list them in `facets.dropped_fields`; opt in with `keep_fields=[…]` into an `extra: struct` column** | `extra`'s struct shape differs per facet, so it is not part of the one shared schema. That is fine while it stays opt-in and the name says so |
| C. Always keep everything as `list[struct{key, value: str}]` | One schema, but millions of rows times dozens of stringly keys on WGS |

Kept keys are named with their namespace (`info.DP`, `format.DP`), because the bare token is ambiguous
(see the probe above). Some fields VCF 4.5 reserves are not genotype calls, and they land here too:
base modifications (`M5mC` and the rest of `M[0-9]+[ACGTUN]`), copy number (`CN`, which is a float
since 4.4), and tandem repeat counts (`RUC`, a float with an interval that can be open above). A
methylation or copy-number facet is plausible later. Nothing here rules it out, and nothing here
designs it.

**Recommendation: B.** Under P1, a key missing from the header never reaches the loader at all. The
loader builds complete headers for the formats it synthesises (`vcf_no_meta`, the key=value table).

**A carried key the reader cannot follow is not carried** (2026-10-24), in three cases, each with a load
warning that names the key and with the key in `dropped_fields`:

- declared with a Number it is not read under: a vector over the alleles or genotypes with a fixed
  count (`AD`, `PL`, `GL`, `GP`, `PP`), or HQ with any Number but `2`, `P` or `.`;
- declared with a Type other than the one its VCF version reserves, in a 4.3, 4.4 or 4.5 header
  (`HQ` `Type=Float`; `CN` `Type=Float` under 4.3, which reserves it Integer). polars-bio's reader
  holds a definition per version and refuses the whole header for such a line; it checks only the
  Type, and nothing under 4.2. A key it has no definition for in that version (`DS`, `MIN_DP`, `LEN`
  before 4.5, `PSL`/`PSO`/`PSQ` before 4.4) is read under any Type, except a text key below;
- a text key (`FT`, `PSL`, INFO `SVTYPE`) declared with a Type other than String, in any version
  (2026-10-25): its values (`PASS`, a set name, `DEL`) do not parse as an Integer, a Float or a
  Character, and under VCF 4.2, where polars-bio refuses no Type, the first one failed the whole read. The warning names the key
  and its Type.

polars-bio parses every key its header declares, requested or not, so a value that does not parse
under such a declaration (`51,40` under HQ `Number=1`) would fail the load. The loader's retry reads a
copy whose header leaves all three out, and the rows' values under them are skipped unread, whatever
they are (2026-10-25). Under VCF 4.3, 4.4 and 4.5 leaving the line out is not enough: polars-bio's
reader applies its own definition of the version's reserved keys to one the header does not declare,
and parses a single value (DP, GQ, PS, CN, INFO END) as the record is read, requested or not, so DP
`Type=Float` under 4.3 loaded with `30` and failed the whole load with `30.5` ("invalid digit found in
string", naming no key). So where the version holds a definition of a key left out, the copy declares
it `Number=.` with the Type the version reserves (`skipped_declarations`, `REWRITE_VERSION` 16): the
reader checks only a line's Type, and it parses a list value only when the value is requested, which
a key not carried never is. Rejected: declaring it `Type=String`, which the reader refuses as it
refused the file's own line; removing the key's slot from every record, which rewrites the data
polars-bio reads and costs a pass over each sample column; and writing the copy as VCF 4.2, whose
reader holds no definitions, which would read the whole file under another version (GT's leading
phase indicator, P4).

The same holds for a reserved key the loader never carries (2026-10-26): the structural copy keeps
only the carried keys' lines, so FORMAT MQ or INFO DP, declared by the file or used undeclared, was
read under the version's definition, and MQ `60.5` under 4.3's Integer failed the retry. So the copy
declares every key the version reserves and the copy does not declare otherwise `Number=.` with the
reserved Type (`READER_DEFINITIONS`, the pinned noodles fork's own table; `REWRITE_VERSION` 17), every
one, not only those the rows read ahead use, since a later record may use another and a declared key
no record uses costs nothing. Two are not declared: GT, which the reader parses as a genotype whatever
its line says, and a Flag (INFO DB, SOMATIC), which the reader holds under no Number but 0. So under
4.3+ the reader holds a reserved Flag as one whatever the file declares, and a Flag written with a
value (`DB=1`) fails every read with `HeaderRefused`, even where the file's own line makes the value
valid (`##INFO=<ID=DB,Number=1,Type=Integer>`): the reader refuses that line, the copy leaves it out
like any key not carried, and the reader reads `DB` as its Flag ("invalid flag"). polars-bio's error
names no key, so the refusal names it from the records read ahead (2026-10-26): `INFO/DB written with a
value`, with `HeaderRefused.key` set where it is one key; where no record read ahead writes a Flag with
a value, it says so and lists the version's Flags. Under 4.2, whose reader holds no definitions, the
copy reads such a key as text and the file loads. Rejected: dropping the value from the copy's records,
which rewrites the data polars-bio reads, as for the keys above.

GT is never left out (2026-10-25): a facet without genotypes is not a calls facet, and GT's values are
genotype text whatever its line says. Declared `Integer`, `Float` or `Character`, it is read as written
through a copy whose header declares it `Type=String`, in every version, with a warning naming the Type.
Under 4.2 polars-bio read it so already; under 4.3, 4.4 and 4.5 it refused the header, and the retry
that left GT out had no row with a genotype. A BCF is read as stored, with no copy, and polars-bio
refuses a BCF header whose GT is not String in every version, so such a BCF is refused with
`HeaderRefused` naming GT and its Type.

One more case is found only by reading (2026-10-25): a carried key declared as its version reserves it,
with a value that does not parse under that declaration (HQ `Integer` with `30.5,40` or `x,40` under
VCF 4.2). Where the structural copy is refused too and polars-bio's error names the key, the copy is
written again without it and read again; the key is not carried, with a warning that names it and
polars-bio's reason, and it is in `dropped_fields`. Each key is left out once at most, and GT never, so
the retries end. polars-bio names the key only for a list-valued field (HQ, AD, PL, INFO SVLEN…): a
single-value one (GQ `30.5` under `Integer`, an INFO END) fails inside the reader with no key named,
and the load is refused as before, since which key failed would be a guess.

An INFO value takes the same path as a FORMAT one, in every version (2026-10-26). polars-bio parses a
record's INFO only when an INFO column is read, and the pass the retry wraps read none where the
carried INFO keys were ones it counts nothing of (SVTYPE, a split marker), so the first read of INFO
was the spill's, after the retry: INFO DP `Type=Integer` holding `30.5` beside SVTYPE failed the load
with polars' raw `ComputeError`. That pass now reads every INFO column the spill reads, in the same
pass over the file. The value is in a key not carried, so the structural copy, which leaves DP's line
out, loads the file with DP in `dropped_fields`; one in a carried key is left out by name or refused
as above.

**An INFO key read as one value may be declared a list** (2026-12-30, RM407). A header declaring END, SVTYPE or
`JUST_VCF_EVIDENCE` with another Number than 1 makes polars-bio give a list per record. One value is read as it is; a record
writing several states no single value, so none is read, and each key's records are one warning with their count. The
imputation quality keys have the same rule already ("Imputation quality").

**A carried integer key declared `Float` or `String` keeps only whole numbers** (2026-10-25). VCF 4.2
reserves no Type, and a later version none for a key it holds no definition of (MIN_DP; LEN before
4.5; PSO and PSQ before 4.4), so such a header can declare GQ, DP, MIN_DP, LEN, PS, AD, PSO, PSQ, HQ or
INFO END, SVLEN, CIPOS or CIEND `Float` or `String`. A whole number is read as it is (`30.0` is 30); a
number with a fraction (`30.7`) is left out, never truncated or rounded; text that is no finite number
(`x`, `nan`) is left out; and a whole number past what the value was read through holds exactly
(2^53, a 64-bit float) is left out too. Each key and reason is one warning with its count. A PS left out
withholds the phase of a phased record (`phased` null where it was true): a phased record without PS
is in its chromosome's implicit set, and saying so would be a claim the file did not make. A PS not
carried at all (any of the cases above) withholds the phase of every phased record (Decision 2). PL and
PP declared `Float` are read as the numbers they are; a fraction there is a likelihood, not a count cut
short.

**Whole is decided from the digits the file wrote, never from a float** (2026-10-25). polars-bio reads
a `Float` as a 32-bit float, and no value it hands back can be certified whole, at any magnitude: a
32-bit float has 24 significant bits, so `30.0000001` (30 + 1e-7, under half the step of 1.9e-6 at
30) and `5000000.1` (under half the step of 0.5 above 2^22) both come back whole, and above 2^24 the
whole numbers themselves are rounded (PS 123456789 came back 123456792). A threshold such as 2^22,
from which the step is 0.5 or more, catches the large values only: below it a fraction finer than half
the step still rounds away (`30.0000001`), and a file can write as many digits as it likes. 64 bits
only moves the problem (`30.00000000000000001` is 30.0 there).
So every copy polars-bio reads declares these keys `Type=String` where the file says `Float` and its
version lets polars-bio read the line (`retyped_whole`; `REWRITE_VERSION` 15), and the text is judged
by its digits (`_whole_value`): whole when the fraction digits, past the exponent's shift, are all
zeros (`30.000`, `1e2`, `120e-1`), its number then the 64-bit parse, exact below 2^53. Rejected: a
magnitude threshold on the 32-bit value (2^22, 2^24), which keeps `30.0000001` as 30, a value the file
did not write; and leaving every Float-declared integer key out, which drops the whole numbers most such
files write. A BCF stores a `Float` as a 32-bit float, so its value is the file's own; whole where it
has no fraction, and left out from 2^24 as before. A key its version refuses as `Float` (PS under 4.3)
is not carried (above).
One load warning names the keys a copy so declares, each with its declared Type (`FORMAT/DP
(Type=Float)`), as GT's retype has one; a key not carried is named by its own warning instead, and a
BCF, whose header is not rewritten, gets none.

**B is built: `load(path, keep_fields=[...])`** (0.0.26, 2026-12-11, RM310, from S3 and S4 in the
consumer inbox). A VCF or gVCF load given `keep_fields=["info.DP", "format.JDP"]` carries those keys in
one more `calls` column, `extra`, after the shared ones:

- **Names.** Each is a namespace, `info` or `format`, a dot and the key exactly as the header declares
  it (`info.DP` is the header's INFO/DP, `format.DP` its FORMAT/DP), so the clash polars-bio's flat
  read has (P5) cannot arise. The struct's fields are named so and sorted by name, whatever order the
  caller listed them in: the same set of names gives every file the same shape. Refused with
  `ValueError` before the file is read: a single string instead of a list, a name with no namespace,
  another namespace or an empty key, a name given twice, a key the frames carry as a column of their
  own (`loaders.vcf.CARRIED_COLUMNS`: FORMAT GT, GQ, DP, AD, PL…, INFO END, SVLEN, SVTYPE…; the message
  names the column), and a split marker, which `split_signal` carries. A format that is not a VCF or
  gVCF has no INFO or FORMAT fields, so any name for it is refused too; an empty list is no request.
- **Values.** As polars-bio reads the header's declaration: Integer `i32`, Float `f32`, String and
  Character text, a Flag a boolean (true where the record writes it, false where it does not); a list
  wherever Number is not 1 (`A`, `R`, `G`, `.`, a count above one), a Flag excepted. An INFO value is
  the record's, repeated on its call row; a FORMAT value is the chosen sample's. A gVCF's reference
  blocks are not calls and `blocks` gets no `extra`.
- **What could not be read.** A key the header does not declare is a text field of nulls, named in one
  warning (polars-bio reads no undeclared key, P1, and asked for one it panics); it is never an error,
  since one list serves many files. A key declared in a way the reader refuses (a FORMAT `Type=Flag`,
  which VCF does not allow; a Type the file's version reserves otherwise, as for a carried key above) is
  not read, a typed null field, named in a warning with the reason. A key holding a value polars-bio
  cannot parse is left out by the retry like a carried one, where polars-bio names it. Where it names
  none (a single value, INFO DP `30.5` under `Integer`) and kept keys are declared, every kept key is
  left out at once and the file read again, with one warning naming them: a file that loads without
  `keep_fields` loads with them, never failed by an opt-in. Rejected: refusing the load, which would
  make `keep_fields` a way to fail a file that loads; guessing which kept key failed. Every key not read
  stays in `dropped_fields`; a key read leaves it.
- **The cache.** The structural copy declares the kept keys, and its directory is named by them as
  well as by the keys a retry left out (`structural_dir`), so a load with `keep_fields` never reads a
  copy a load without them wrote, where the kept keys are undeclared and would read null, unwarned. A
  load without `keep_fields` names the copy as before, so no `REWRITE_VERSION` bump. The kept keys are
  in what `read_records` asks polars-bio for, so in the cached stats' key, and the stats pass reads every
  kept column, so a value polars-bio cannot parse fails there, where the retry is, not in the spill. The
  spill's generation is named by its bytes, so a load with another list writes a generation of its own.
- **Identity.** `keep_fields` does not enter `facet_id`, which identifies the data: the rows are the
  same, `extra` aside. Two loads of one file with different lists are the same facet with different
  `dropped_fields`.
- **The declarations (RM312, 2026-12-11).** Each kept key read keeps its header declaration, its
  Number, Type and Description (the Description's quotes and escapes undone), as an `ExtraDeclaration`
  in `Loaded.extra_declarations`, sorted by name as `extra`'s fields are. A key not read (not declared,
  not followable, left out by a retry) has none: its field is null on every row. polars-bio refuses a
  declaration with no Description in every version, and a VCF 4.1 `Number=-1` (both checked
  2026-12-11), so every key read has one; a Number or Type outside VCF's would be left undescribed
  rather than fail the load. A BCF's declarations are its text header's. The
  declarations describe fields, not a facet: every step that passes `extra` on passes them with it
  (`resolve_ref`, `mint_vrs_ids`, `normalize`, `rejoin_split`, `liftover`), and a derived facet keeps
  its parent's. They are taken as each part's read is done, its retries with it, so a key a retry left
  out is not described, and a key some part read is: in a two-caller merge (Decision 8) whose second
  part's retry left a key out, the first part's values keep their declaration (audit 20: they were
  taken after every part, which left those values undescribed and so unwritten). A field is read through its declaration only where the declaration reads as the field's
  dtype (`extra_declared`); a struct widened across files (`Person.of`) or built by hand is not, and
  nothing is guessed for it. Minor and additive: a new optional field of `Loaded`, defaulting to none;
  no frame changes, so no `SCHEMA_VERSION` bump and no store step, and `facet_id` is untouched.
  Rejected, each for its cost: a `facets` column (RM310's reasoning stands: a column of the shared
  schema for an opt-in one, and every loader's facet row and the facet guard would have to decide it);
  polars field metadata on the struct, which polars has no place for and which would not survive a
  `select` or a parquet spill; the declaration folded into the field's name (`info.DP:1:Integer`), a
  rename of every field, which is major; parquet key-value metadata on the spill, which is lost at the
  first step that builds a new frame; and a frame of their own keyed by `facet_id`, which every step
  that derives a facet would have to re-key, for values that are the same before and after.
- **Past the load.** A step that keeps rows one to one passes `extra` as it is: `resolve_ref`,
  `mint_vrs_ids`, `normalize`'s left-alignment and trimming (the alleles keep their order). A step that
  splits, joins or reorders a row's alleles reads each list's declaration (RM312):
  - **Number A** (one value per ALT) and **Number R** (REF's value, then one per ALT) follow their
    alleles. `normalize`'s split row takes its ALT's value (`[A[k-1]]`) and REF's beside it for R
    (`[R[0], R[k]]`); `rejoin_split`'s joined row takes each split row's value in the joined `alts`
    order, as it joins `alt_copy_numbers`, and for R the REF value every row states alike, a row whose
    list is null giving a missing value for each of its alleles, as a row with no `svlen` does (audit 20:
    such a row withheld the whole list, so `AF=0.5,.` split by `normalize` and joined back lost 0.5); `liftover`'s
    swapped row exchanges REF's value with the swapped ALT's for R. A Number A list holds no value for
    REF, so on a swapped row the ALT that became REF loses its value (it has no place in a list over
    the ALTs) and the old REF, now that ALT, has none: missing there, counted. A list that does not
    hold its declared count (the parent's ALTs, `<*>` included, or one more for R) is withheld on the
    row, counted; a list left with only missing values is null, as a source writing `.` reads.
  - **A fixed count** (`Number=2`) stands on a split or swapped row, as a scalar does: it is the site's
    or the sample's, not an allele's. A joined row keeps it, as a scalar, where its rows agree.
  - **Number G on a swap** (RM313, 2026-12-12): `liftover`'s swapped row reorders a FORMAT list over
    the genotypes by the permutation the swap implies. REF and ALT `k` change places, so the value of
    each genotype moves to the genotype its alleles name once 0 and `k` are exchanged, in VCF's order
    (haploid `a` at `a`, diploid `j/k` at `k(k+1)/2 + j`, any ploidy by the spec's nested order), at the
    ploidy the call's GT shows. The whole vector moves, so a distribution stays one. A list whose length
    is not the genotype count at that ploidy over the row's alleles (`<*>` included) is withheld,
    counted with the per-allele lists that miss their count; one on a call whose GT shows no ploidy (no
    GT, or `.`, which reads as none) is withheld under its own count. An INFO list declared G stays
    withheld: it is the site's, and no one call's GT tells its ploidy. Rejected: inferring the ploidy
    from the list's length, which guesses where the file stated a genotype; withholding G on a swap too
    (RM312's rule), which drops a vector the swap leaves whole. `gl`, `gp` and `ad` stay unreordered for
    another reason that does not hold here: they are indexed over `source_alleles`, which keeps the
    source's order beside them (Decision 2), while `extra` has no index of its own and a Number R list
    already follows `[ref] + alts`.
  - **Number G on a split or a join, `.`, and any list with no declaration** are withheld on the row
    and counted in one warning, as before. A slice of a G list for one ALT is part of a vector over the
    genotypes that may be a distribution (a posterior over part of the genotypes is not one, which is
    why `normalize` withholds GP), and a join cannot rebuild the cross-ALT genotypes, as `rejoin_split`
    does not rebuild GL. A `.` list may or may not run over the alleles.
  - `resolve_ref`'s split of a concatenated genotype (an array's, which no load keeps a field for)
    withholds every list, declared or not: its alleles are ones no file wrote.

  A scalar stands on a split row (an INFO value is the site's, a FORMAT value the sample's); a joined
  row keeps a scalar where its rows agree, else withholds it, counted. `normalize` drops duplicates on
  the schema's columns alone, never on `extra` (audit 20, 2026-12-12: two records differing only in a
  kept value were kept as two rows, so a derived facet's rows depended on `keep_fields`); where the
  duplicates disagree on a kept value, the row kept withholds it, counted, as a joined row does, and a
  value they agree on stays. `normalize` and `liftover` key
  their spill by the declarations as well as by their input's bytes where the input carries `extra`, so
  a generation written before RM312 (which withheld every list) is not reused; `normalize`'s key also
  holds the rule it carries `extra` by (`_EXTRA_RULE`, 2 from the duplicate rule above), and `liftover`'s
  the rule it carries them under (`EXTRA_RULE`, 2 since RM313's G lists), so a generation an earlier rule
  wrote is not reused either; `rejoin_split`'s key is its result's bytes already. No step version is bumped
  for `extra`: `keep_fields` does not enter `facet_id`, and how a step carries `extra` does not enter a
  derived facet's id either; without `extra` the rows are the same.
- **Written back out (RM312).** `write_vcf` writes each field under its own declaration line, after
  the writer's own INFO and FORMAT keys, its values in the INFO column (`KEY=value`, a Flag as its bare
  key where set; an unknown Flag, null where `rejoin_split` withheld one its rows disagree on, is
  written not set, since VCF has no missing Flag, and counted per field in one warning: audit 20, it
  was written so silently; `write_vcf_zarr`'s boolean array has no missing value either, and says the
  same) or the sample column, a list comma-joined with `.` per missing element. Text is
  percent-encoded where VCF 4.3 gives a character a meaning (`%`, `;`, `=`, `,`, `:`, tab, line ends),
  and a text value that is `.` is written `%2E`: polars-bio decodes each, and reads a bare `.` as
  missing (checked 2026-12-11). A load with the same `keep_fields` reads the file back to the same
  values and declarations. A field is left out, named in one warning per reason, where it has no
  declaration, one that does not read as its dtype, a key VCF 4.3 does not allow (a 4.2 file's), or a
  key the written version (4.3, or 4.5 with a PSL phase set) reserves with another Type, which
  polars-bio refuses on reading the file back (a 4.2 file's INFO AF declared Integer), or a key the
  writer writes itself from the frames (FORMAT DP, INFO CN, any key it can write, used or not), which a
  load cannot keep but a hand-built `Loaded` can declare: written, it replaced the writer's own value
  and the header declared the key twice (audit 20). A guessed
  declaration would read back as the file's own. `write_vcf_zarr` writes the same fields as
  `variant_KEY` and `call_KEY` arrays, the Description the array's, a Number A list on `alt_alleles`, R
  on `alleles`, G on `genotypes`, each as wide as its dimension, any other on `KEY_dim` (on the
  array's own `call_KEY_dim` or `variant_KEY_dim` where the writer's own `KEY_dim`, or the other
  namespace's, is another width), as it writes CN, AD and GL, and a fixed Number above 1 recorded in the array's
  `.zattrs` as `just_vcf_number`, since its own dimension cannot tell a count from `.` (RM380: the store reads it
  back so; another tool's store of that shape stays `.`); a value that is the spec's own sentinel
  (an Integer -1 or -2, text `.` or empty) is written missing, counted, and in a list only that element,
  in its place, the rest of the list kept (audit 20: the whole list was blanked, so `XL=p,%2E` lost `p`).
- **Other steps.** `Person.of` holds several facets' calls as one frame, and one `keep_fields` list
  over many files gives several shapes (each file's declarations type its fields; a key one file does
  not declare is text there; a facet loaded without the list has none): where the shapes differ it
  reads them as one struct of every field, null on a facet without it, a field's type widened where the
  facets' types differ (an Integer beside text reads as text), with one warning. Rejected: refusing to
  group them, which made a person of an array and a genome loaded with `keep_fields` impossible, and
  `consensus` with it; dropping `extra`, which loses what the caller asked for. `consensus` builds new
  rows from its parents' genotypes, and `extra` is not among them, so a parent with it gives the
  consensus a plain parent gives (`tests/test_keep_fields_steps.py`). The store refuses a `Loaded`
  carrying it (`StoreError`): `loaded()` reads every facet's calls as one frame, which two shapes
  cannot be, and stripping it would leave `dropped_fields` saying the keys were carried.
- **Why not first-class columns for INFO/DP or FORMAT/JDP** (S3's question): a column promises one
  quantity, and INFO/DP is a different count per caller (DRAGEN counts non-informative reads, GATK reads
  before its filters, bcftools raw pileup depth), while JDP is DRAGEN's alone. A genotype threshold
  reads `dp`, FORMAT/DP; pointing `dp` at site depth would be a major change and the wrong quantity.

## Decision 10: multi-sample files

The charter is about one person. A trio VCF or a PGP two-column merge has more than one sample column.

| Option | Cost |
|---|---|
| **A. One facet per sample. With more than one sample, the caller names which (`samples=[…]`); without that the loader refuses and lists the sample names** | One extra argument for multi-sample files. Nothing is loaded by accident |
| B. Load every sample as its own facet by default | Easy to end up holding a relative's genome without asking for it |
| C. Keep samples as a struct of lists (polars-bio's native shape) | Breaks the one-schema rule |

**Recommendation: A**, except for PGP merges (Decision 8), where the columns are one person split by
caller.

## Decision 11: canonical order (charter 12)

Frames are emitted sorted by `facet_id`, then contig rank, then `pos`, `end_pos`, `source_ref`, `alts`. Contig rank
follows the seqcol order when it is known. Otherwise it is `1`–`22`, `X`, `Y`, `MT`, `XY`, then the remaining
names sorted as strings. Nulls sort last. Every loader gets a test that loads a shuffled input and
compares it with the sorted one.

## Decision 12: the `links` frame (charter 5, RM275)

The facet graph's edges are a fourth lazy frame, `Loaded.links`, one row per link between two facets.
`facets.derived_from` holds one parent; a merge or a consensus has several, and two facets read from one
source are related without either being made from the other. The person chose a small links frame
over a list column on `facets` (2026-10-23, E4). just-vcf's own shape (charter 2), except for the
relation terms GA4GH defines.

| Column | Meaning |
|---|---|
| `from_facet_id` (required) | the facet the link starts at: for lineage, the facet the step read |
| `to_facet_id` (required) | the facet it ends at: for lineage, the facet the step made |
| `relation` (required) | one of the relations below. An open vocabulary (`pl.String`); `just_vcf.links.RELATIONS` lists the documented values |
| `provenance` | `struct{step, step_version, derivation_inputs}`: the public function that made the link (`load`, `rejoin_split`, `normalize`, `liftover`), or on a relation a caller states the tool the caller names (`imputed_from`, below), the version of its rule as a string (the `REJOIN_VERSION`, `NORMALIZE_VERSION` or `LIFT_VERSION` its `facet_id` digests; null for `load`, which has no versioned rule and digests none), and the files this step read besides its parent and its reference collection, in `facets.derivation_inputs`' shape (a liftover's chain; `[]` when it read none) |

**Direction.** A lineage link points from the parent to the facet made from it, as Cat-VRS reads
`liftover_to`: from the defining allele to the one related to it (the term verbatim, charter 2). So
`facets.derived_from = P` on facet `C` is the link `P → C` with `C`'s relation.

**Relations.**

| Relation | Kind | Written by | Meaning |
|---|---|---|---|
| `liftover_to` | lineage | `liftover` | Cat-VRS's term, verbatim: `to` is `from` lifted to another assembly |
| `normalized` | lineage | `normalize` | just-vcf's: `to` is `from` split, left-aligned, trimmed and deduplicated |
| `split_rejoined` | lineage | `rejoin_split` | just-vcf's: `to` is `from` with its pre-split sites joined again |
| `imputed_from` | lineage, stated | the caller, through `state_imputed_from` | just-vcf's: `to` is an imputation server's output made from `from`, the chip (or low-pass genome) that went in (RM287). Never inferred. `provenance.step` is the tool the caller names, `step_version` its version, `derivation_inputs` the reference panel (`role` `reference_panel`, `sha256` null unless the caller has the panel's digest) |
| `merge` | lineage, several parents | none yet | just-vcf's: `to` was made from every `from` linked to it by putting their rows together (a merge) |
| `consensus` | lineage, several parents | `consensus` | just-vcf's: `to` holds a posterior per allele computed from every `from` linked to it (RM280); the parents keep their own calls |
| `caller_split` | kin | `load` | just-vcf's: two facets split by caller from one merge (Decision 8), the merge itself no facet |
| `appended_export` | kin | `load` | just-vcf's: `to` is the export appended to a file after `from` (Decision 8, "Two exports in one file") |

GA4GH defines no term for the others; Cat-VRS's relations relate alleles across assemblies and
molecules (`liftover_to`, `transcribed_to`, `translated_to`), and only the first fits a facet.

**A stated lineage: `imputed_from`** (2026-11-05, RM287). An imputation server makes the imputed file
from a chip export, and the file does not say which export went in, so just-vcf cannot write this link
and never guesses it. `state_imputed_from(imputed, chip, tool=, tool_version=, panel=, panel_sha256=)`
records the caller's statement: the imputed facet keeps its `facet_id`, calls and blocks (its rows are
what the server wrote), its `derived_from` becomes the chip's `facet_id` and its `relation`
`imputed_from`, its `derivation_inputs` gain the panel, and the link `chip → imputed` is added with the
chip's own links. A `None` stays unknown: no panel listed, no version written. Refused: a facet stated
as its own parent, an imputed facet with lineage already (state it on the facet read from the
server's file), a chip made from the imputed facet, and two subjects. The facet was still read from a
file of its own (`links.STATED_RELATIONS`), which `normalize` honours. What reads it:
`person_karyotype` and `Person` take the two as one callset (below, "Facets of one person" and
"Weighed against each other"), `Person` checking the statement itself once, the chip against the
imputed facet, and `consensus` refuses them together, as any parent beside its child.
`ancestry.consensus` reads no facet lineage at all: its witnesses are panels.

The builder's calls, for the lead's veto: the provenance carries the tool in `step` (for a step just-vcf
ran, the function's name) rather than in a new column, and the panel as a `derivation_inputs` entry
though it is not a file the library read; and setting `derived_from` on a facet read from a file, which
`link_disagreements` needs as written, rather than a link with no facet column. A store that already
holds the imputed facet refuses the stated one (`StoreConflictError`: its `facets` and `links` rows
differ under the same id, RM305) and keeps no link, since a held facet is never rewritten; the
statement goes in before the facet's first add, or the stated facet into a new store.

**Kin links.** A caller split's facets are linked in every pair, from the lower `facet_id` to the
higher: the merge they came from is not a facet (Decision 8, option A), so there is no hub to link
them to. An appended export is linked from the first export to the appended one, file order. Neither
is lineage: `derived_from` stays null on both ends.

**How `links` and `facets` agree** (`just_vcf.links.link_disagreements`, tested on every step):

- `derived_from` set: exactly one lineage link ends at the facet, from `derived_from`, with the
  facet's `relation`;
- `derived_from` null and `relation` `merge` or `consensus`: two or more links of that relation end at
  the facet, and no other lineage link;
- `derived_from` null and a kin `relation`: no lineage link ends at the facet, and a link of that
  relation names it;
- both null: no lineage link ends at the facet.

`facets.derivation_inputs` and a link's `provenance.derivation_inputs` can differ, so the rule above
does not compare them: as the steps write it today, the facet's is carried from parent to child
(`rejoin_split` and `normalize` copy the parent's row, so a facet normalized after a liftover still
names the chain), while the link's names only the files its one step read. Whether the facet's
column should be per step too is open.

**What a `Loaded` holds.** A plain load: no links, except the kin links of a load that returns two
facets or more. A derived step returns its parent's links and the one it adds, so a facet three steps
from its file still says how each step got there when only the last `Loaded` is kept; its links can
name facets its own `facets` frame does not hold. `resolve_ref` and `mint_vrs_ids` keep the facet's
`facet_id` and pass its links through. Links are sorted by `from_facet_id`, `to_facet_id`, `relation`,
each key once (charter 12).

Rejected:

- a `parents: list[str]` column on `facets`: one row per facet cannot carry a provenance per parent,
  and a kin pair would be written twice;
- links only into the facets of the `Loaded` at hand: a chain `load → normalize → liftover` would lose
  its first step's link the moment the middle `Loaded` is dropped;
- a kin link from a star's hub: a caller split's merge is no facet, and inventing one would be the
  option Decision 8 rejected;
- the reference collection in `provenance.derivation_inputs`: it is a seqcol digest, not a file, and
  the `to` facet's `ref_seqcol_digest` already names it;
- just-vcf's own package version in `provenance`: a new release would change the links of facets
  whose `facet_id` it does not change.

## Other VCF 4.5 points the loaders have to respect

None of these changes a column. Each is a rule a loader follows, and each gets a test.

- **REF may be a reduced IUPAC code.** The spec requires an ambiguous reference base to be written as
  the alphabetically first concrete base (`R` becomes `A`). When RM3 checks a source REF against a FASTA
  that holds `R`, a mismatch there is expected and is not a coordinate error.
- **POS 0 and N+1 mark telomeres.** `pos` allows 0. No VRS id is minted for either.
- **For a symbolic SV, POS is the base before the event.** For `<*>` the block includes POS. The
  `end_pos` rule above follows both.
- **GQ is conditional** on the site being variant. It is not the confidence of a reference call.
- **Percent encoding.** `%3B`, `%3D`, `%2C` and the rest can appear in INFO values and must be decoded.
  Whether polars-bio decodes them has not been checked yet.
- **Ploidy is whatever GT says.** GT can have one allele (haploid Y, male X, MT) or three and more, and
  the genotype order for `gl`/`gp` follows the spec's general formula for any ploidy. Without GT, the
  spec says to assume diploid.
- **`ID` is a `;` list**, split into `ids`.

## Stress case: XYY with a Y deletion the reference does not have

A person with 47,XYY (Jacobs syndrome) carries a deletion on Y. Their Y is shorter than the
reference's, and the deleted region lies where GRCh38 Y has no sequence at all (an unassembled gap,
all `N`), while T2T-CHM13 has it. Facets: a GRCh38 short-read VCF, a T2T HiFi VCF, and the T2T facet
lifted to GRCh38. How the draft holds up:

- **Ploidy.** A caller run with a "male means haploid Y" model writes one allele per Y site, although
  this person has two Ys. `gt_alleles` keeps what the file wrote, because list length is never an
  asserted ploidy (Decision 2), so nothing is silently "corrected". **Open:** nothing in the draft can
  *say* the karyotype. It is a fact about the person, measured from evidence (Y depth near 2x, X depth
  near 1x). It is not a fact about any one facet. Since 2026-11-03 `person_karyotype` weighs the
  facets' answers against each other, with each callset's answer as its provenance ("Sex-chromosome
  evidence", below); here the T2T facet and its GRCh38 liftover are one callset, the short-read VCF
  another. Since RM269 each facet's own evidence can be measured (below); it reads this person's
  X as one copy and Y as present, so `XY` from the VCF alone: the Y depth of a variant-call VCF does
  not separate one Y from two (`y_copy_count` stays null). With a coverage facet of the same person
  the X-degenerate Y reads near 1.0 of chr20's depth, two copies, and the answer is `XYY`.
- **The deleted region, absent from the GRCh38 VCF.** The GRCh38 facet is WGS without blocks, so
  `absence_means = weak_reference`, and a question about a site in the deletion gets "weak evidence of
  reference". For a deletion on both Y copies, that is wrong. **Open:** absence has to be conditioned
  on a coverage facet (charter: coverage is a facet). Zero depth there turns "weak reference" into "no
  evidence". The draft names the coverage facet but does not yet say how absence reads it.
- **The same deletion on T2T.** Called against T2T, it has a REF from real sequence and can get a VRS
  id (or, if it is written as `<DEL>`, `symbolic`). Lifting it to GRCh38 fails, because the target is
  a gap. The derived facet has no row for it. **Open:** a lift that drops a row has to be counted on
  the derived facet (the Glow-style liftover status in LANDSCAPE). Otherwise "absent in the lifted
  facet" reads as "absent in the person".
- **A GRCh38 REF that is `N`.** A site inside the gap has no base to compare, and `ref_check`
  compares against `N`. Where the source REF is `N` too, the id is minted: gtars and vrs-python both
  justify an allele over `N` bases and agree on the id (tested, RM271). Were gtars to refuse, the
  refusal would land in `vrs_errors` as `refused`.

None of this changes a column today. It marks where the person-level layer and the coverage facet have
to connect.

## A facet from a caller's rows: `load_rows` (RM317)

A caller that keeps its own normalized rows has no file to load. `load_rows(rows, *, assembly=None,
absence_means=None, variant_classes=None, callset_type=None, subject=None, stated_library=None, stated_aligner=None,
stated_route=None)` makes them a `Loaded` with one facet, for whatever
reads one. It adds no column and no term. What the caller leaves out is recorded as unknown, and what the rows contradict is
refused with `ValueError`, counted by reason, never showing a row.

**The rows** have `chrom`, `pos` and a genotype (`gt_alleles`, or `gt` beside `source_ref` and `alts`), and may have
`end_pos`, `ids` and `split_signal` (`rows.ROW_COLUMNS`). Any other column is refused, and `ref` by name: it holds only what
`resolve_ref` read (charter 10). A list column holds its own type: `ids`, `alts` and `gt_alleles` strings, `gt` integers of
any width. Any other inner type is refused, never cast: a Boolean `gt` would read a called flag as an ALT, a float one would
truncate. A blank `chrom` is no contig name and is refused. A `source_ref` holds A, C, G, T and N, in either case, or nothing (an insertion point); other letters
are refused. `pos` is 1-based, and 0 only for an insertion before a contig's first base (an empty `source_ref`, VCF 4.5's
telomere, as CGI writes it). `end_pos` defaults to the last base of `source_ref`, and to null on an insertion point (an empty `source_ref`,
as CGI's files write one), whose anchor `resolve_ref` reads; one given before it, or before `pos`, is refused, and so is a position past `u32`'s
4,294,967,295. Each row is of one kind:

- with a `source_ref`, its alleles are the source's: `gt` and `gt_alleles` fill each other, `source_ref_read` is true,
  `ref_check` is `not_run`, and rows that look split one per ALT are flagged (RM270);
- without one it holds an array's observed letters. `source_ref`, `alts` and `gt` stay null and `source_ref_read` is false, as for a 23andMe
  file. The letters go to `source_gt` too. Array letters must be given this way: written as `source_ref` and `alts` they are taken as a source's
  statement. A homozygous row written so is refused (an ALT equal to `source_ref`); a heterozygous one cannot be told from a record
  until `resolve_ref` compares it (`ref_check`).

**The statements:**

- `assembly` fills `assembly_label`, basis `stated`. It is not checked until `resolve_ref` reads REF. A label just-vcf does not give is kept, with a warning.
- `absence_means` is `unknown` unless stated. `weak_reference` and `reference` are refused for an array, an exome, a panel or imputed
  content. `blocks` is refused, since no block is taken.
- `variant_classes` are the classes the rows were kept for. The facet's column still holds what was counted, so an absence reads
  as reference only for a class that is stated and that some row carries (Decision 4). An allele of an unstated class is refused. One class
  alone is a `content_filter`, basis `stated` or `rows`, except on an array, and so are 10,000 alleles or more all but 1% of one class,
  whatever was stated and with nothing stated, as for a file. Such a facet's absences are held back unless `force=True`. Left out, the column is null until
  `resolve_ref` counts it, so an `absence_means` other than `unknown` is refused without the classes it speaks for. Rows of letters are counted by `resolve_ref` (RM301).
- `callset_type`: state `array` for a chip. Without it an indel probe's row is read as any row is, not for its own probe alone (RM303).
- `stated_library`, `stated_aligner`, `stated_route`: as `load` takes them (RM320, Decision 5). With no header there is no
  recorded aligner to disagree with.

**Identity.** The facet names no source: `source_sha256`, `format_id` and `family` are null. `facet_id` digests the rows in
canonical order, their contig spellings and the statements, but not the `subject` or the stated library, aligner and route. The same rows in any order give one id and equal frames, on
polars 1.x and 2.x. Two facets with no `source_sha256` share no known source, so a person's relatedness check compares them
(before, `(null, null, null)` counted as one source).

**What reads such a facet.** Each function was run on a file's facet and on its rows handed back through `load_rows` (`tests/test_load_rows.py`,
`tests/test_ancestry.py`), and on rows with nothing stated:

| Function | On such a facet | Where a fact is unstated |
|---|---|---|
| `infer_ancestry`, `prive_proportions` | supported: the file's estimate | no assembly: no estimate, `assembly_unknown`; absence: an absent site is not used |
| `relatedness`, `pairwise_relatedness`, `same_person`, `people` | supported | no assembly: `unknown`, `assembly_unknown` (`same_person` `None`); absence: as above |
| `resolve_ref` | supported | no assembly: rows with a `source_ref` are refused (`ReferenceMismatchError`); letters are inferred from at least 1,000 SNV rows (F9), or refused |
| `normalize`, `mint_vrs_ids`, `liftover` | supported after `resolve_ref` | REF not read: refused, naming `resolve_ref` |
| `rejoin_split` | supported | |
| `concordance`, `pair_counts`, `method_atlas`, `consensus` | supported | no assembly and REF not read: refused. With a label alone, `concordance` warns that the assembly was not checked by content. No `caller` is known, so method rates need `default_rate` |
| `absence_support`, `reference_support`, `genotype_evidence_at`, `query` | supported | absence: unknown, `callset_type_unknown` (or the stated type's reason). Rows of one class: `content_filter_held` without `force`. Letters before `resolve_ref`: `carries` says `alleles_unresolved` |
| `genotype_evidence` | supported | no quality can be given, so every row is `gt_only` with no confidence |
| `sex_chromosome_evidence`, `person_karyotype` | supported | no assembly: withheld, `no_build`; no callset type: withheld, `not_wgs`. No depth can be given, so a whole genome has no depth line |
| `cis_phased_blocks` | answers, always empty | phase cannot be given |
| `write_vcf`, `write_vcf_zarr`, `Store` | supported; a store needs `subject` | REF not read: a row is written with its `source_ref`, as a file's is; letters are refused, `ref_unresolved` |
| `state_imputed_from` | supported, on either side | |
| `chip_absence`, `learn_probe_sets` | not supported: every cause null with the reason, and passed over | no vendor export or chip is named |

## PLINK 2 filesets (RM358)

A PLINK 2 fileset is three files: the `.pgen` genotype matrix, the `.pvar` variants (VCF-shaped: `##` lines,
then `#CHROM POS ID REF ALT` and optional `QUAL`, `FILTER`, `INFO`, `CM`) and the `.psam` samples. polars-bio reads
it (`scan_pgen`), one row per `.pvar` variant with the chosen samples' genotypes, and `loaders.pgen` makes each
sample a facet of the frames above, with no column and no term added. `load(path)` takes the `.pgen`, recognised
by its magic bytes and a PLINK 2 storage mode; the companions are found beside it by its name, as polars-bio finds
them, so a `.pgen` inside an archive or a compression layer, or not named `.pgen`, is refused
(`PgenFilesetError`). One sample is loaded at a time, chosen by its IID (`load(path, sample=…)`, listed by
`pgen_samples`), as Decision 10 has it; a `.psam` whose IIDs repeat is refused, since no IID then names one
sample. PLINK 1 filesets (`.bed`, `.bim`, `.fam`) are not read: polars-bio does not read them, and
`plink2 --make-pgen` converts one.

**Whose REF.** A `.pvar` writes REF and ALT, but REF there is the reference's only where PLINK 2 knew it. Its
`.pgen` header says so in the control byte's bits 6-7 (pgenlib: `00` not stored, `01` every REF is the
reference's, `10` every REF is provisional, `11` one flag per variant): a PLINK 1 import makes A2, by PLINK 1's convention the
major allele, the REF. The rule:

- a row whose REF the header states as the reference's (`01`, or its flag clear under `11`) is a VCF row:
  `source_ref` and `alts` from the `.pvar`, `gt` the hardcall's indices, `ref_check = not_run`,
  `source_ref_read` true. `resolve_ref` compares that REF with the reference, `match` or `mismatch`, as for a
  VCF;
- every other row (`10`, `00`, a flag set under `11`) is a row of observed letters, as an array's:
  `gt_alleles` holds the hardcall's alleles and `source_ref`, `alts`, `gt` and `ref_check` are null,
  `source_ref_read` false. `resolve_ref` reads REF from the reference and derives the ALTs from the letters, so
  an A1/A2 guess is never compared and confirmed. `00` is such a row though PLINK reads it as known: the file
  itself states nothing (charter 9). Letters are read only at a site whose every allele is one base. At an
  indel, an MNV or a symbolic allele, which allele is REF decides the span (`AT`/`A` is a deletion from `AT` or
  an insertion after `A`), and a lone `A` would read as one base at `pos`, a reference call where the person
  may carry the deletion; so the genotype is left unread there (`gt_alleles` null, `end_pos` null, counted), and
  `resolve_ref` reads nothing for it;
- a `.pvar` without a `#CHROM` line is in BIM column order, whose allele columns are A1/A2, so every row of it is
  a row of observed letters whatever the header says.

`variant_classes` is counted at load only where every row states its REF; otherwise `resolve_ref` counts it once
REF is read (RM301), over every row it read, stated and derived, so a facet whose rows are partly letters is not
counted from the stated part alone. Its `content_filter` then stays null, as for any genotype table `resolve_ref`
counts. On such a facet `resolve_ref` also checks the strand of the rows of letters (F13), as an array's.

**A `.pvar` ALT of `.`** (PLINK 2's missing allele, written for a site monomorphic in the sample) is refused by
polars-bio 0.37.0 for the whole fileset ("malformed ALT allele list"); the load fails with polars-bio's error.
That is an upstream gap, not worked around here.

**Genotypes.** A PGEN hardcall is two alleles or missing. A missing one is a no-call of both, `[null, null]`, as
VCF's `./.`. A call over a second ALT (`0/2`, `1/2`, `2/2`, pgenlib's multi-allelic patch track) reads like any
other, as indices where REF is stated and as letters where it is not (`tests/test_load_pgen.py`, on a record written
byte by byte from pgenlib_misc.h's layout, RM360).

**Ploidy is the `.psam`'s SEX, never the pair** (RM360). PLINK 2 writes a haploid call (a male's X outside the
pseudo-autosomal regions) as a homozygous pair, and polars-bio reads it so (`[1, 1]`): the pair is not the file's
statement of ploidy, the sample's SEX is. PLINK 2 refuses a VCF with chrX unless a sex is given, so a fileset made
from a VCF carries one. Read as PLINK 2 reads it: `1`, `M`, `m` male; `2`, `F`, `f` female; anything else (`0`,
`NA`, no SEX column) unknown, never female. The value is kept verbatim in `ploidy_statements` (`SEX=1`), the
statement the rows were read by, and SEX leaves `dropped_fields`.

- **Male:** the homozygous and missing calls on X and Y outside the PARs load with one allele (`gt` `[1]`,
  `gt_alleles` `["T"]`, a no-call `[null]`), counted. The PARs are the build's (`assembly.PAR_BOUNDS`) where the build
  is known; rows on `XY` (PLINK's 25, `--split-par`'s `PAR1` and `PAR2`) are PAR whatever the build. With no build,
  X and Y are read as PLINK reads them for a male, haploid throughout, since PLINK keeps a PAR row apart only on
  XY; where the fileset has no XY row either, a warning says X rows inside the PARs, if any, are read haploid too.
  A het there keeps its two alleles, counted: one allele cannot hold it. A stored dosage on such a row is left out,
  counted: its scale on a haploid call is not stated here.
- **Female:** the pairs are diploid, as written.
- **Unknown:** the rows are as written, and `karyotype` withholds the X and Y ploidy and heterozygosity of the
  facet (`ploidy_unstated`), never reading ploidy from the pairs.
- **MT, any sex** (RM369): PLINK reads MT haploid for every sample, so in a human set (`pgen_human`, code 26 too) the
  homozygous and missing MT calls load with one allele, counted; a het, a heteroplasmy PLINK keeps, keeps both,
  counted, and a stored dosage there is left out. Under a `##chrSet` 26 is a contig of its own and keeps its pairs.

`phased` is read for a heterozygous call only, `[true, true]` or
`[false, false]` (PGEN keeps phase for hets alone; a fixed-width file has none, so its hets read unphased); a
homozygous call says nothing about phase, and `phased` is null. A phase set (mode 0x11's) is not read: polars-bio
does not emit it, so every phased het is in its chromosome's implicit set. `dosage` is the ALT dosage the file
stores, on a biallelic row whose REF is stated; polars-bio derives a `DS` from the hardcall where none is stored,
which is not the file's and is not read, and a stored dosage on a row of letters or a multi-allelic row is left
out, counted (the ALT it counts is not known, or is one of several). A row with a stored dosage and no hardcall
keeps the dosage beside its no-call.

**What a fileset does not state** is unknown: `qual`, `filters`, `gq`, `dp`, `ad`, `gl` and `gp` are null on
every row, there are no blocks, and `caller`, `method_steps`, `phasing_method`, `gl_source` and `vcf_version` are
null. `callset_type` is `imputed` where the `.pvar` header names an imputation (an `R2` INFO declaration survives a
`.pvar` written from an imputed VCF), else null: with no read evidence RM4 types nothing else, so `absence_means`
is `unknown`. `vendor` is the format's, `PLINK 2`, as `plink_23`'s is `PLINK`. `sample` is the IID.
**`.pvar` INFO** (RM360): polars-bio reads none, so the loader reads the column itself, a row per variant met by
its index and checked by its CHROM and POS (a line that names another is not read, counted), fields split at
whitespace as polars-bio splits them, a value of `.` missing: INFO END is a symbolic allele's extent where REF is
stated, by the VCF loader's rule (`end_pos`), and R2 or DR2 and ER2 fill `imputation_r2` and
`imputation_empirical_r2` on every row (an r² does not depend on which allele is REF), several values on one row
withheld and counted, as for a VCF. SVLEN is read too where REF is stated (RM369): a symbolic SV allele without END ends at POS + |SVLEN|, and `svlen` keeps the length as stated, by the VCF loader's rules (an SVLEN that is not one value per ALT read by neither, counted). A
headerless `.pvar` has no INFO read, nor a `.pvar.zst` whose header declares none of END, SVLEN, R2, DR2 and ER2
(RM380: its rows would be decompressed once more beside polars-bio's own parse, minutes on the 84M-variant
HGDP+1kGP release; a warning says so). `dropped_fields` names the `.pvar` columns not read
(`pvar.QUAL`, `pvar.FILTER`, `pvar.CM`), each INFO key the header declares and the loader does not read
(`pvar.INFO/AF`), or `pvar.INFO` whole where the header declares none, and the `.psam` columns but IID and SEX
(`psam.PAT`, `psam.MAT`, …). `facet_id` digests the `.pgen` and its companions' bytes (and a `.pgi`'s), since the
alleles and the samples are in them.

**The build** is read from the `.pvar` header by the VCF's rules: `##reference=` and `##contig` `assembly=` by
the build hints, `##contig` lengths by RM4's inference, `facets.reference` by the source detector's rule, and
`header_contigs` and `sorted_name_length_pairs_digest` from the `##contig` lines. A header with none of them, a
headerless `.pvar` leave the build unknown, never a default. A `.pvar.zst`'s header is read the same way (RM380),
its head alone decompressed by polars (`scan_lines`, told by its magic bytes); one whose head is not UTF-8 text is
not read, with a warning, and leaves the build unknown.

**Contig names.** PLINK's codes `23`, `24`, `25` and `26` are X, Y, XY and MT (Decision 7), read by the shared
PLINK table (`schema.PLINK_CODE_NAMES`, `plink_codes=True`, RM357; `chr23` to `chr26` too, `--output-chr chr26`'s
spelling, RM368) only where the set is human's (`loading.pgen_human`): the `.pvar` declares no chromosome set, no
contig is numbered past 26 (a headerless `.bim` PLINK 1.9 wrote for a dog numbers X 39; past-22 warning), and no coded
contig is longer than the human one its code numbers, by its `##contig` length where the header states one and by
its highest position in every case, so a headerless `.pvar` or `.bim` is read so too (a warning says why). Under any
`##chrSet` line the codes are contigs of their own, as written, with a warning (no form of the line is read as human,
so a human set declared that way keeps its codes too: unknown, never a guess). A headerless non-human `.pvar` or
`.bim` cut to contigs 1 to 25 within those lengths cannot be told from a human one, as for a VCF. A reader asked a coded name
(`query(...).carries(chrom="23")`, `query.asked_chrom`) reads a fileset's facet by its format where its rows name no
code (PLINK 2 names X `X` by default): `23` is X unless the facet shows another set, a code kept as itself in its
`contig_map`, a contig numbered past 26, or a `##contig` too long to be human (`loading.fileset_reads_codes`, RM368).
The facet keeps no `##chrSet` line, so a non-human set declared by one whose rows name no code and nothing past 26
(a mouse's) reads as human there, where before RM368 `23` was contig 23 in it; and a VCF PLINK wrote keeps no trace of its `##source`, so its facet with no coded row reads
`23` as contig 23. Either would take a facet field recording the reading.
**A site list** (RM372): `load(path, sample=..., sites=...)` keeps only the rows at a list of sites, a frame or a
parquet or tab-separated file of `chrom` and `pos` (1-based) and optionally both `ref` and `alt`. Contigs are met as
the rows read them (`schema.canonical_chrom` on the list; PLINK's codes are not read there, so a list naming `23`
names contig 23, and a fileset's 23 is met as X where its rows read it so). With alleles, a row is kept where both of
the site's are among its REF and ALTs as the `.pvar` writes them, in either order, so a swapped pair is kept and
another variant at the position is not. Each kept row reads as it does in a load of the whole fileset: its `.pvar`
index, which the per-variant REF flags and the INFO lines are met by, is taken before the restriction, and how the
fileset's contigs are read (`pgen_human`, the codes) is decided on every variant. The facet is another facet: the
list's digest enters `facet_id` and `derivation_inputs` (`role = site_list`), `variant_classes` counts the kept rows
and no `content_filter` is inferred from them, and a warning counts the rows kept and the listed sites with no row.
Every variant is still decoded: polars-bio's PGEN reader can be handed no list of sites it reads in time (its
pushed-down `is_in` checks each variant against the list one value at a time, 7 to 12 ns per variant per value,
docs/POLARS_BIO_PENDING_FIXES.md P34), so the list is a join after the scan, and what it saves is everything after:
the rows not kept are never written, counted or sorted. Any other format given `sites` is refused (`SiteListError`)
before it is read, never loaded whole in its place.
`plink2 --split-par` names X's pseudo-autosomal rows `PAR1` and `PAR2`, which PLINK reads as its code 25: under the
same rule they load on `XY`, the contig code 25 maps to, so `resolve_ref` places them on X and `karyotype` reads
them as PAR; `contig_map` keeps the names (RM360). They are not mapped to X with a flag column: `XY` is that flag
already, and a new column would be a schema change for one format. A row on chromosome `0` has no position and is dropped, counted, as the array loaders drop one.

## Facets of one person (RM273)

The person chose "supplied, checked" (Part 2 interview, E1): the caller says whose a file is, the
library checks the claim and warns, and it never infers a subject or moves a facet to another one.

- **Supplied.** `load(..., subject=...)` writes the label into `facets.subject` on every facet the file
  loads as (Decision 5). Derived steps copy their parent's row, so the label carries down. Nothing
  else writes it.
- **Grouped.** `Person.of(*loaded, check=...)` gathers facets that all carry one subject: their
  `facets`, `calls` and `blocks`, concatenated in `facet_id` order, which keeps the canonical order
  (Decision 11), and `links`, every link the given loads carried, once each in `canonical_links`
  order (Decision 12). `people(*loaded, check=...)` returns one `Person` per subject, sorted by subject. A
  facet without a subject, or two subjects handed to `Person.of`, is refused with `SubjectError`; one
  `facet_id` given twice is refused, since its rows would count twice.
- **Checked.** `check` is a relatedness test over two facets, each handed in as a `Loaded` of that one
  facet, answering `True` (one person), `False` (two) or `None` (could not tell). Facets of one source
  (the same `source_sha256`, `member` and `sample`: a file, the facets derived from it, or the facets
  one file loads as) are one person's data by construction and are not checked against each other,
  and neither are facets joined across files by one-parent lineage (an imputed facet and the chip
  its caller stated, `imputed_from`, Decision 12), whose rows are not independent evidence: checked,
  they would agree by construction and count as a confirmation. Every other pair of such callsets is
  checked once, each standing as its facet read from a file with no lineage (the chip, not its
  imputation), else its lowest `facet_id`. The caller's statement is checked too, once per stated
  link, its two sides against each other: the chip's file (the chip, or where it is not given a facet
  the library made from it) against the imputed facet's, each standing as the facet read from its
  file (2026-11-05, merge audit 15; before, a chip of another person stated as the source went
  unchecked). Its row is read as any other: `different` makes the person `False` and is warned, an
  unknown or a check not run keeps it from `True`. A statement whose chip is not among the facets
  has nothing here to be checked against and makes no row. A step the library ran (a liftover, a
  normalize) is not a statement and is never checked against its parent. `Person.checks` holds one row per pair (`facet_id`, `other_facet_id`,
  `outcome`: `same`, `different`, `could_not_tell`, `not_run`), and `Person.one_person` is their Kleene
  AND: `False` when any pair is `different`, `True` only when every pair is `same`, `None` otherwise,
  one source alone included. `different` and `could_not_tell` pairs are warnings naming both facet ids;
  the facets stay where the caller put them. The default check is `just_vcf.relatedness.same_person`
  (RM274): KING-robust kinship over the package's site panel, `True` when its interval lies above the
  same-person floor, `False` below it, `None` across it or when the pair cannot be compared (no shared
  assembly, too few shared sites). `check=None` runs none and leaves every pair `not_run`, which is not
  a pass.
- **Coverage facets** (RM278). `read_coverage(..., subject=...)` and `alignment_coverage(...,
  subject=...)` write the label on the `CoverageFacet` (`subject`, nullable, not digested into its
  `facet_id` and not in the cache spill's key). `Person.of(*loaded, coverage=[...])` and
  `people(*loaded, coverage=[...])` carry them on `Person.coverage`, in `facet_id` order. One without
  a subject, under another subject than the facets, or (in `people`) under a subject no facet carries
  is refused with `SubjectError`; one given twice with `ValueError`. The label is their only check: a
  depth file holds no genotype, so no relatedness test reads one and `Person.checks` has no row for it.
- **One source under two subjects** (a file loaded twice under two labels) is allowed: `people` warns
  in each person concerned, naming the facet ids. Two samples of one VCF under two subjects (a trio)
  are different sources and draw no warning.
- **The label is not identity.** `facet_id` does not digest it, so it cannot split one file's data into
  two ids, and relabelling changes no `facet_id`, its own or a derived one's. A derived step's cache
  key digests the facet row, subject included, so one step run on one file under two labels writes two
  cache generations: disk, never correctness (rejected: stripping the subject from that key in
  `just_vcf.cache`, a shared module, for a cost only relabelling pays). The subject identifies a person if
  the caller makes it so; warnings and errors name facet ids, never the subject. Rejected: a subject
  inferred from relatedness (the person's option b), which E6's relatedness may suggest but never
  assign; a subject read from the sample name, which is a file's label, often a real name, and the
  same for different people across files.

## Relatedness and pedigrees: computed or supplied, not stored (RM274)

Neither is a column of `facets`, `calls` or `blocks`. Relatedness is computed on demand from two facets'
`calls` (and `blocks`, for a gVCF's absences) and returned; a pedigree is a document the caller
supplies, read into frames of its own. docs/RELATEDNESS.md has the method.

- **`RELATEDNESS_FRAME`** (`pairwise_relatedness`, `just_vcf.somalier`; one `Relatedness` model per
  row): `facet_a`, `facet_b`, `method` (`king_robust` or `somalier`, an open vocabulary), `band` (a
  `pl.Enum`: `same_person`, `first_degree`, `parent_child`, `full_siblings`, `second_degree`,
  `third_degree`, `unrelated`, `unknown`; a first-degree kinship reads `parent_child` or
  `full_siblings` where the IBS0 share's interval lies wholly on one side of KING's cutoffs, and
  `first_degree` where it does not, the kind not told),
  `reason` (why `unknown`: `assembly_unknown`, `assembly_mismatch`, `no_panel`, `too_few_sites`,
  `no_heterozygous_sites`, `between_bands`, `variant_sites_only`; an open vocabulary), `assembly_label`, `panel`, `kinship`
  and `kinship_se` (KING's scale, one person 0.5), `ibs0` and `ibs2` (shares of the shared sites), the
  counts `n_sites`, `n_het_a`, `n_het_b`, `n_het_both`, `n_ibs0`, `n_ibs2`, `n_vrs_compared`,
  `n_vrs_differ`, `somalier_relatedness` (somalier's own value, verbatim), and `n_sites_excluded_region` (the panel
  sites the caller's `exclude_regions` left out, RM398; null for somalier) and `filtered_absence_facets` (which of the two is a genome cut to its SNVs whose
  silence at a shared site was read as reference, RM400; null for somalier). A pair not compared at
  all (no shared assembly, no panel) has null counts: not measured is not zero. The bands are
  just-vcf's own terms (KING's inference criteria); GA4GH's KIN ontology names stated relationships,
  not degrees measured from genotypes.
- **`PEDIGREE_INDIVIDUALS`** (`pedigree_id`, `individual_id`, `sex`) and **`PEDIGREE_RELATIONSHIPS`**
  (`pedigree_id`, `individual_id`, `relation_id`, `relation_label`, `relative_id`): a GA4GH Pedigree as
  the caller supplied it, the KIN term and sex value as written. `individual_id` is `relation` of
  `relative_id`, the standard's direction.
- **`EXPECTED_KINSHIP`** (`expected_kinship(pedigree)`): one row per pair of the pedigree's
  individuals, in its order: `pedigree_id`, `individual_id`, `relative_id`, `relation_id` and
  `relation_label` (the first statement relating the two, verbatim, null when none does), `basis`
  (`stated`, `derived` through parent links, or `assumed`: no biological path, founders taken as
  unrelated), `expected_kinship` (null unless the pedigree allows one value), `expected_bands` (every
  band the allowed values fall in, least related first; a first-degree value is `parent_child` for a
  listed parent link, `full_siblings` for two shared listed parents or a stated sibling term, and
  `first_degree` reached any other way) and `expected_reason` (why there is none:
  `term_without_degree`, `more_than_two_parents`, `statements_conflict`; an open vocabulary). Which KIN
  term allows which kinship is just-vcf's own reading (KIN has no kinship values); the
  `just_vcf.pedigree` docstring lists it.
- **`PEDIGREE_CHECKS`** (`check_pedigree(pedigree, *people_or_loaded)`): `EXPECTED_KINSHIP`'s columns,
  then `facet_a` (the individual's) and `facet_b` (the relative's), the measured `band`, `kinship`,
  `kinship_se`, `ibs0`, `n_sites` and `relatedness_reason`, and `agreement` (`agrees`: every band the
  measured interval reaches is allowed; `disagrees`: none is; `cannot_tell`), with `reason` for
  `cannot_tell` (`person.PEDIGREE_CHECK_REASONS`: `no_facet`, a pedigree reason, a relatedness
  reason, `between_bands` when the interval reaches allowed and other bands, or `kind_not_told`
  when it lies wholly in the first degree and the IBS0 count does not tell the kind the pedigree
  needs; an open vocabulary, checked where the row is built). The two first-degree kinds are bands of
  their own here, and `first_degree` on either side stands for both: a parent link measured
  `full_siblings` disagrees, one measured `first_degree` (the kind not told, a thin IBS0 interval or
  no count) is `cannot_tell`, `kind_not_told`; it read `between_bands` until 2026-10-26, which said the
  kinship crossed a band boundary when it did not. A pedigree individual is matched to facets by its
  `individual_id` as `subject` (RM273), each source once as `Person.checks` stands it; one row per pair
  of those facets, one row with null facets when an individual has none. The pedigree is never changed
  and nothing is relabelled (charter invariant 8). `people(..., pedigree=...)` runs it and warns each
  person in a disagreeing pair, naming facet ids and bands, never a subject.
  Last, `n_sites_excluded_region` and `filtered_absence_facets`, as in `RELATEDNESS_FRAME`.

## Sex-chromosome evidence: computed per facet, not stored (RM269)

`sex_chromosome_evidence(loaded)` returns one `SexChromosomeEvidence` per row of `loaded.facets`. Like
`vrs_withheld()`, it is a function over the frames, not a column, so it adds nothing to the schema and
needs no version bump. Rejected: a struct column on `facets`, which would cost a full scan of `calls`
at every load, orphan every cache spill with its version bump (RM268) and freeze today's thresholds
into stored data. Nothing person-level is stored either: `person_karyotype` (below) weighs a
`Person`'s facets against each other on request.

What it reads, over `assay` rows no filter failed (`filters` and `sample_filters` null or `["PASS"]`;
null is VCF's "filters not applied"). A row `liftover` derived from a reference call (`evidence_basis = ref_block`,
RM355) is not read: it is hom-ALT at the block's ploidy, so it would count a ploidy no call was written with, add a
hom-ALT the het share was never asked about at a base the assemblies differ at, and give the block's MIN_DP as a
depth (2026-12-24, D9):

- `ploidy`: rows by the number of haplotypes their genotype was written with, per group (autosomes,
  non-PAR X, non-PAR Y, PAR, MT). What the source wrote, not a measured ploidy.
- `x_heterozygosity`: on non-PAR X, the het share of fully called two-allele genotypes with an ALT
  (rows with a `split_signal` left out), the count of one-allele ALT genotypes (the caller's
  assertion, never counted as evidence), and the median het allele balance from `ad`.
  `y_heterozygosity`: the same on the X-degenerate Y, reported only.
- `depth`: the median `dp` of ALT-carrying rows on non-PAR X and on the X-degenerate Y, each over the
  same median on chr20.
- A row whose source REF states no base and which spells a sequence ALT (`ref_check = unstated`,
  Decision 2) carries no ALT for the two lines above (2026-10-31): its genotype was spelled against
  the `N`. Its ploidy as written still counts.
- `caller` and `ploidy_statements`, the facet's own columns, carried through unread, but for one rule: a facet of
  a format that writes every call as two alleles (`PAIRED_HARDCALL_FORMATS`, PLINK 2's `pgen`) whose
  `ploidy_statements` states no male or female `.psam` SEX has its non-PAR X and Y groups left out of `ploidy`, no
  heterozygosity, and the reason `ploidy_unstated` (RM360): its pairs say nothing of ploidy.

It answers `x_copies` (`one`, `two_or_more`) and `y_present` separately, so a facet whose Y line is
unusable still says how many X copies it holds, and `inferred_karyotypic_sex`, a GA4GH Phenopackets
`KaryotypicSex` value (charter invariant 2: the vocabulary is the standard's, the field is
just-vcf's, since Phenopackets has no place for an inference). From calls alone only `XY`, `XXY` and
`UNKNOWN_KARYOTYPE` are estimated, the last always with a reason: `y_present` is `True` or unknown,
never `False`, because depth at called sites cannot show a Y absent (a man's GATK genome read below the
present band, close to the two-X range), so `XX` and `XO` wait for a coverage facet. The PAR bounds and the X-degenerate
Y come from GIAB's stratifications for GRCh38; for GRCh37 the PARs are Ensembl's (NCBI's published
PARs, which the sequence bears out where GIAB's do not) and the X-degenerate Y is GIAB's described Y
less XTR and ampliconic, between those PARs; for T2T-CHM13 from GIAB's (PAR, XTR) with
the T2T consortium's X-degenerate class, and for GRCh36 from NCBI36's PARs as Ensembl 54 records them
with GRCh37's X-degenerate Y lifted through UCSC's hg19ToHg18 chain (docs/PROVENANCE.md); a label
with none of these (NCBI35, or one a caller wrote) answers unknown (`unsupported_build`). The
thresholds were measured on GRCh37 and GRCh38 genomes only, so a T2T-CHM13 facet, or a GRCh36 one
that is not an array, is grouped and measured, and its estimate withheld (`uncalibrated_build`, RM286, RM269) until callsets of known
karyotype on it are measured. A coverage facet on such a build is set aside with the same reason.
T2T-CHM13 was measured on 201 samples of the 1000 Genomes T2T-CHM13v2.0 callset (2026-12-06, RM286):
the calls' X depth ratio read 0.419-0.484 in 100 reported men and 0.774-1.000 in 101 reported women,
the X het share 0.464-0.791 in the women (the men's X is written haploid), and the X-degenerate Y
depth ratio 0.424-0.500 in 99 men, every one under the GRCh37/38 present edge of 0.52. The callset
calls chrY in men only, as every T2T callset with DP found does, so the Y line has no two-X side to
place an edge against and the estimate stays withheld. The samples and the full distributions are
in docs/ROADMAP.md RM286.
A whole genome whose `content_filter` cut its SNVs away (`indel_only`, which reads `wgs` since RM4,
Decision 5; or `sv_only`) is measured and reported the same way, its estimate withheld as
`filtered_content` (2026-11-06): the het share and the call-site depths were calibrated on unsplit
genomes, where SNVs are about 80% of the alleles, and on indels alone they are other quantities, from
another site set. The gate reads the class the filter keeps (`just_vcf.schema.CONTENT_FILTER_KEEPS`),
so an `snv_only` half, whose het share is the calibrated quantity, is estimated as an unsplit genome
is. The result carries the facet's `content_filter` (null by default). Rejected: estimating an indel
half on the unsplit bands, which no indel-only genome of known karyotype has checked.
Rules and thresholds: `just_vcf/karyotype.py` and docs/ROADMAP.md RM269.

`sex_chromosome_evidence(loaded, coverage=…)` takes a coverage facet (RM278) of the same person and
build, paired by the caller. Its `coverage` field (`just_vcf.karyotype.CoverageRatios`, module-level
like the result's other nested models) holds the length-weighted median read depth over non-PAR X,
over the X-degenerate Y and over chr20 (zero-depth intervals left out on chr20 and X, where they are
assembly gaps; kept on the Y, where zero is the signal), from intervals wholly inside each region and
described at every base, and the two ratios. It is a third X line and a second Y line, and the only
line that counts past two: copy number puts each copy at half chr20's depth, so it reads one, two or
three X (0.5, 1.0, 1.5) and none, one or two Y (0, 0.5, 1.0), each within 0.125, and anything
between or beyond those bands is unknown (`intermediate`). Each line allows a range of counts (the het
share one, or two or more; the calls' X depth one, two, or above 1.25 three or more; the calls' Y
depth one or more) and the answer is what all of them allow: none in common is `lines_disagree`, as
is coverage showing no Y where the calls' depth shows one. Where it is one number it is
`x_copy_count` or `y_copy_count` (nullable ints; `x_copies` and `y_present` keep their meaning).
The counts name `XO`, `XY`, `XYY`, `XX`, `XXY`, `XXYY`, `XXX`, `XXXY`, and `OTHER_KARYOTYPE` for
three X with two Y, which Phenopackets does not list. Without a count, the earlier reading stands:
two or more X read two and a Y the calls show reads one, so the calls alone still name `XY` and `XXY`
(they cannot tell XY from XYY); three or more X that nothing counts are `copies_uncounted`. No XXX or
XYY genome was measured: the bands are copy number alone. A coverage facet without a build, or on
another one, is set aside with `coverage.reason` (`coverage_no_build`, `coverage_build_mismatch`),
and the answer is the calls' alone. So is a coverage facet whose chr20 depth is too uneven for a whole
genome (`coverage_uneven`: under 75% of its bases within half to twice the median, an exome's or a
panel's shape), and one that states no mean depth (`coverage_no_mean`: quantized bins or a thresholds
file, whose counts are not depths; 2026-11-03). The field defaults to null, so nothing changes without coverage.

**At the person level**, `person_sex_chromosome_evidence(person, pairs=None, array_y=None)` answers
for each facet of a `Person` (RM273) with one of the person's coverage facets paired to it, and the
result's `coverage_pairing` (`just_vcf.karyotype.CoveragePairing`: `coverage_facet_id`, `basis`,
`candidates`, `detail`; null from the facet-level function) says which and why. Each answer is
exactly what `sex_chromosome_evidence` gives that facet with that coverage facet. Pairing is by build,
since nothing in the frames records which alignment a callset was called from: the person's one
coverage facet on the facet's `assembly_label` is used (`only_one_on_build`); of several there, the
one `measure_coverage` finds usable (`only_usable_on_build`, the others named with their reasons);
two or more usable is `several_on_build`, none usable `none_usable_on_build`, none there
`none_on_build`, none at all `no_coverage`, and in those cases no coverage facet is used and the
answer is the calls' alone. `pairs` (a facet's `facet_id` to a coverage facet's, or None) states the
pairing instead (`stated`). The vocabulary is `just_vcf.karyotype.COVERAGE_PAIRINGS`. Rejected: picking
one of several usable coverage facets (the deepest, the first), a guess that would hide another
person's BAM labelled with this subject, which `lines_disagree` otherwise shows; pairing on the BAM's
read-group sample against the VCF's sample column, a file's label that is often a real name and the
same for different people (the reason the subject is never read from it); a blend of several coverage
lines.

**Weighed against each other**, `person_karyotype(person, pairs=None, array_y=None)` returns one
`PersonKaryotype` (2026-11-03, RM269): the person's facets grouped into callsets, one answer per
callset, and one for the person. It combines what `person_sex_chromosome_evidence` returns and changes
none of it (the result carries that tuple, verbatim, as `evidence`). Computed, not stored.

- **A callset** is the person's facets joined by one-parent lineage
  (`just_vcf.links.SINGLE_PARENT_RELATIONS`: `liftover_to`, `normalized`, `split_rejoined`, and
  `imputed_from` where the caller stated an imputed facet's chip, read from `links` and from
  `facets.derived_from`) back to one file as loaded, its root (the chip, for an imputation), which names it
  (`root_facet_id`). The lineage is read over every id the links name, so a `load → normalize →
  liftover` chain joins its first and last facets when the person holds neither the middle nor, at
  all, the root (`root_loaded`). A callset answers once (`just_vcf.karyotype.CallsetKaryotype`): the
  member that says the most stands for it (a named karyotype over an X or Y line alone over nothing),
  the root where it does, else the member nearest the root, then the lowest id (`basis`: `only_member`,
  `root`, `nearest_answering`, `none_answered`; `just_vcf.karyotype.CALLSET_BASES`), and its answer is
  that member's, verbatim, with `members` listing every facet of the callset the person holds. Members
  that say different things withhold the callset (`basis` and `reason` `members_disagree`), never
  resolved toward one of them. A member whose answer is withheld is neither agreement nor
  disagreement.
- **Kin facets are separate callsets.** A `caller_split` pair (freeBayes and VarScan2 from one PGP
  merge, Decision 8) or an `appended_export` pair are two witnesses: neither was made from the other.
- **A merge or a consensus is set aside** (`set_aside`, `just_vcf.karyotype.SetAsideFacet`, reason
  `multi_parent`), and so is anything lifted, normalized or rejoined from one
  (`descends_from_multi_parent`): its rows are its parents', so counting it would count them twice. A
  facet is one when its `relation` is `merge` or `consensus` or such a link ends at it. Its parents stay
  callsets of their own.
- **The person's answer ranks no callset over another.** The karyotype is named when every callset that
  names one names the same and no callset's X or Y line contradicts it; `supported_by` lists the
  callsets that named it. A karyotype stands for its X and Y counts (`XY` one and one,
  `OTHER_KARYOTYPE` three and two, as `estimate` names them), and a callset whose karyotype is withheld
  can still state a line that contradicts it: `x_copies`, `x_copy_count`, `y_present` and
  `y_copy_count` each allow a range of counts, and ranges every callset's answer allows must overlap. So
  a 23andMe export's two-letter X (`x_copies = two_or_more`, its Y not read) against a genome's `XY` is
  a disagreement, and against a coverage-measured `XX` it fits but is not support. Withheld, the reason
  is `facets_disagree` (two independent callsets say different things; each one's answer is on
  `callsets`), `members_disagree` (a callset contradicts itself: one piece of evidence that does so is
  not set aside for the others to answer), `all_withheld` (no callset names one; each one's reason is
  on `callsets`) or `no_callset` (every facet was set aside); `just_vcf.karyotype.PERSON_KARYOTYPE_REASONS`.
  `x_copies` is weighed by the same rule over the X lines alone, with its own reason and supporters,
  so it can be known when the karyotype is not (just-prs's dosage, S1).
- **The lead's call, open for the person's veto: no answer outranks another.** A measured answer (a
  genome's calls and depth, a coverage facet's counts) against an estimated one (an array's letters)
  that differs is `facets_disagree`, as two genomes that differ are; a genome's calls-only `XY` against a
  coverage facet's `XYY` on another callset likewise. Whether a measured answer should outrank an
  estimated one is open, with no desk number (RM269).

Rejected: ranking callsets by kind or depth (a measured genome over an array, a coverage-backed answer
over a calls-only one; left open above, not decided by default); letting a self-contradicting callset
fall silent while another answers, which would resolve its disagreement away (charter 8); comparing
karyotypes alone, which reads a withheld array's stated two X beside a genome's `XY` as no
disagreement; a merged answer pieced together from several members' fields, which no member said.

An array facet (`callset_type = array`) gets its own lines, on the result's `array` field
(`just_vcf.karyotype.ArrayLines`, null for every other facet), read from `gt_alleles` as the export
wrote them, so no REF and no `gt` are needed: rows, called rows, written no-calls, one-letter rows, two-letter base
calls and their hets, per autosomes, non-PAR X and the X-degenerate Y. X copies come from the het
share of two-letter base calls on non-PAR X over the autosomes' het share (`x_het_ratio`): one X at
most 0.1875, two or more from 0.5625, the central half of the gap between 0 (one X, genotyping errors
only) and 3/4 (two X, the neutral expectation of X diversity against an autosome's). An X written
with one letter on most called rows is the vendor's decision (23andMe), counted, never read
(`caller_asserted_only`). Y comes from the X-degenerate Y probes' called share over the autosomes'
(`y_call_ratio`): absent at most 0.25, present from 0.75. Whether it is read is decided per facet by
its `vendor`: a vendor that no-calls Y for the samples it calls female makes the line its own sex
call, and the file cannot tell that mask from a chip that saw no Y. By default
(`sex_chromosome_evidence(…, array_y=None)`) the line is read for a vendor in
`just_vcf.karyotype.ARRAY_Y_VENDORS`, AncestryDNA alone, whose PGP-HMS exports call what the chip
measured (its women call 0.8–9.9% of the Y probes, 23andMe's none), and for no other vendor nor a facet
whose `vendor` is null (the person's decision, desk #136, 2026-10-26). `array_y=True` reads it for
every array facet, `array_y=False` for none; a person with an AncestryDNA and a 23andMe facet gets the
first's Y read and not the second's under the default. Not read, `y_reason` is `vendor_asserted`, the
`detail` says whether the vendor's default or the caller turned it off, and the karyotype is unknown. An export with no no-call row
on the autosomes drops its no-calls, so its rows are not its probes and its Y share says nothing:
`y_call_ratio` is null and `y_reason` `no_calls_not_written`. A no-call row is one written so (`--`,
a letter null, `autosome_no_calls`); a row whose genotype could not be read (`gt_alleles` null, a
code no loader reads) is not called but says nothing of the export's no-calls (2026-10-25: one such
row read a no-call-dropping export's Y). Arrays never count copies, so
they name at most `XO`, `XY`, `XX` and `XXY`. They are estimated on GRCh36 as on GRCh37 and GRCh38
(`just_vcf.karyotype.ARRAY_ESTIMATE_BUILDS`), where a genome is not: their bands are no measured
threshold, and GRCh36's 23andMe exports read as the GRCh37 ones do (RM269). Computed, not stored: no schema change.

The build is the facet's `assembly_label` as the frames carry it, whatever in the library filled it:
the source's own statement at load, the header's `##contig` lengths at load (RM4), an array's rows
scored against the reference by `resolve_ref` (F9), or a liftover's target. The estimate never infers
or defaults one, and a facet without one answers `no_build`. An array table that states no build
(FTDNA, a bare rsid table, a Final Report) therefore answers `no_build` as `load` returns it and is
estimated on `resolve_ref`'s output, which carries the build its rows gave. The result says where its
build came from: `assembly_label_basis` (the facet's column verbatim), `assembly_label_source`
(`stated`, `contig_lengths`, `rows`, `liftover`; `just_vcf.karyotype.ASSEMBLY_LABEL_SOURCES`), read
off the facet's columns by Decision 5's rule (`relation = liftover_to`, then a length in
`header_contigs`, then `ref_seqcol_digest` on a facet that is no VCF), and null for a label no rule
accounts for (one a caller wrote into the frame, which is still used), and `ref_seqcol_digest`, the
collection REF was read from. These three are carried and decide nothing. Rejected: a `reference`
argument that runs F9's inference inside the estimate (a REF read hidden in a karyotype call, and a
second path to a build `resolve_ref` already records), and widening `assembly_label_basis` to name the
three inferred sources (a dtype change and a schema bump for what the columns already tell apart).

## CisPhasedBlock export: computed on demand, not stored (RM284)

The person chose columns with an export on demand: phase sets stay the three `calls` columns of
Decision 2, and `cis_phased_blocks(loaded, reference_alleles=False)` returns a lazy frame of VRS 2.x
`CisPhasedBlock`s when asked. It adds no column to the three frames and needs no version bump. Rejected:
a stored block table, which every load would pay for and every change to an allele id would orphan.

| Column | Dtype | Null means |
|---|---|---|
| `facet_id` | `str` | never null |
| `chrom` | `str` | a PSL set, which is keyed per file and may span chromosomes |
| `phase_set_kind` | `Enum{ps, psl, cgi_haplink}` | never null |
| `phase_set` | `str` | the chromosome's implicit set (phased, no PS) |
| `haplotype` | `u32` | a PSL set or a CGI hapLink, each one haplotype itself (a hapLink block keeps its `chrom`). For a PS set, the GT slot: slot `h` of every record in the set is one molecule |
| `sites` | `u32` | never null. Records whose slot is in the set on this haplotype |
| `members` | `list[str]` | the block is withheld. Otherwise the member Alleles' VRS ids, sorted, each once |
| `cpb_id` | `str` | the block is withheld. Otherwise `ga4gh:CPB.` + the sha512t24u of `{"members":[<Allele digests, sorted>],"type":"CisPhasedBlock"}`, as vrs-python identifies a block of inline Alleles |
| `withheld` | `str` | the block has an id. Otherwise why not (below) |
| `withheld_chrom` | `str` | the block has an id, or is `too_few_members`. Otherwise the contig of the first slot that withheld it |
| `withheld_pos` | `u32` | as `withheld_chrom`: that slot's record position, 1-based |
| `withheld_allele` | `str` | as `withheld_chrom`, and null for an uncalled slot: that slot's allele as `gt_alleles` holds it |

- **Members** are the non-reference alleles the haplotype carries. A `0` on a record split one row per
  ALT (RM270) or under an overlapping deletion says "not this ALT", not "the reference base", so REF
  slots join only with `reference_alleles=True`. `*` never joins: its deletion is a member at its own
  record.
- **Withheld, never shortened** (charter 4). A block missing one of the haplotype's alleles would carry
  an id that looks like the haplotype's. So the first slot in row order that cannot be stated gives the
  reason for the whole block: `phase_unknown` (the slot's `phased` is null, as on slot 0 of every VCF
  4.4+ record, P4, and its allele would be a member: a REF slot by default is not), `uncalled`,
  `not_indexed` (no `gt` index), or the allele's own `vrs_withheld` reason (`not_run` before
  `mint_vrs_ids`, `symbolic`, …; `ref_unstated` on every slot of a row whose source REF states no
  base and which spells a sequence ALT, its REF slot included, Decision 2). Then `too_few_members`:
  VRS requires two members. The vocabulary is
  `phasing.CPB_WITHHELD_REASONS`, open like `vrs.WITHHELD_REASONS`. On a whole imputed genome this
  bites: an implicit set is a chromosome, and one symbolic ALT on it withholds the haplotype's block
  (a phased Genes for Good upload: 45 of 46 blocks withheld `symbolic`).
- **A CGI hapLink** is one molecule: one block per id and chromosome, `haplotype` null, whichever
  slot each allele sits in, so `var` and `masterVarBeta` (whose slot orders differ) give the same
  blocks. A linked haplotype CGI wrote `?` withholds its block `uncalled`. A locus with every haplotype
  no-called is a block, not a `calls` row, so whatever links it carried are not in `calls`.
- **Haploid calls** (no separator, so phased in VCF's reading) sit in their chromosome's implicit set
  even in a file nobody phased. On one copy (male X outside the PARs, Y, MT) that is true by ploidy, so
  they make a block. Rejected: leaving out haploid rows, which would drop a true statement to guard
  against a caller that writes a two-copy region haploid.
- **Which allele withheld it**: `withheld_chrom`, `withheld_pos` and `withheld_allele` name the slot
  that gave the reason, the first in row order: its record's contig and position, and the allele
  as `gt_alleles` holds it (null for an uncalled slot). On a whole-chromosome implicit set this is
  how a reader finds the one symbolic ALT that withheld the block. Null when the block has an id or
  is `too_few_members`, which no single allele causes.
- **A PSL record's slots are split by kind**: its named slots are in their PSL sets, its `ps` slots
  (phased, PSL `.`) in the chromosome's implicit set, and only those make the record part of it.
- **Order**: by the set's first row in `calls`, then kind, set name and haplotype.
- An IRI is not an Allele to vrs-python 2.3: a block whose members are written as `ga4gh:VA.…` strings
  digests to another id there. Resolve the members to Alleles before identifying it again.

## Coverage facets: read depth beside the frames (RM278)

A coverage facet says how deep the reads were, interval by interval: what was callable (charter, "a
facet too"). `read_coverage(path)` reads a depth tool's output; `alignment_coverage(path)` runs
polars-bio's `depth()` over a BAM or CRAM, the substrate's own alignment processing, used as is. Both
return a `Coverage`: a `CoverageFacet` model and a lazy `intervals` frame. It is not a fourth frame of
`Loaded` and changes no column of the three, so `SCHEMA_VERSION` stays.

`intervals` (`COVERAGE_INTERVALS`), sorted by contig rank, `pos`, `end_pos`:

| Column | Meaning |
|---|---|
| `chrom` | canonical (Decision 7) |
| `pos`, `end_pos` | 1-based, inclusive, like `calls` and `blocks`. A BED's `start` is `pos - 1`; `samtools depth` and `samtools coverage` positions are taken as written |
| `depth_mean` | mean depth over the interval's described bases; null for a quantized bin |
| `depth_min`, `depth_max` | the lowest and highest depth at any described base. Null where the source bounds nothing (a regions mean); `depth_max` null for an open bin (`4:inf`) |
| `bases` | how many of the interval's bases the source described; fewer than its length means a window only partly described |
| `label` | a quantized bin's or a named region's label, verbatim |

`CoverageFacet`: `facet_id` (a digest of the source, the format, the options and `COVERAGE_VERSION`),
`format_id` (`per_base_bed`, `regions_bed`, `quantized_bed`, `thresholds_bed`, `mosdepth_summary`,
`samtools_depth`, `samtools_coverage`, `alignment_depth`: named by shape, since mosdepth's per-base BED
and bedtools' `genomecov -bg` are one shape), `source_path`, `source_sha256`, `assembly_label` and its
basis, `contig_lengths`, `resolution` (`base`, `window`, `bin`, `region`, `thresholds`), `window`,
`options` (the read filters `depth()` ran with), `zero_filled`, `dropped_fields`, `warnings`, `subject`
(the caller's label, "Facets of one person" above), `thresholds` (a thresholds facet's thresholds,
ascending; null otherwise), `quantize` (the bin edges a quantized facet was cut at by
`alignment_coverage`; null otherwise). just-vcf's own shape (charter 2): GA4GH has no coverage model.

**Rows of another width** (RM289, RM291). `read_coverage` reads each row of a file as the format's
fields: a row with more is read as its leading ones, a row with fewer reads the ones it lacks as null,
and a blank line reads as a row of nulls. The facet's `warnings` count them, one line per reason, never
one per row: the rows that carry more fields than the format's (with the most any row carried), the
rows that carry fewer (with the fewest), the blank lines. In a `samtools depth` file read with
`kind=CoverageFormat.SAMTOOLS_DEPTH` stated, the fields past the third are the depth columns of further
alignment files, so that line says how many depth columns the rows carried and that the first was read
(unstated, such a file is refused). The lines give counts only: a `samtools depth -H` header names the
alignment files, which can carry a person's name. A quantized row short of its label field is counted
with the short rows, not as a renamed bin; one whose label is written empty is counted as a renamed bin.
Rejected: a warning per row, which a whole-genome file would turn into millions of lines.

**Quantized runs from the depth pass** (RM278, 2026-11-03). `alignment_coverage(path,
quantize=(0, 1, 4, None))` adds `Coverage.quantized` to the windows it returns: a second coverage
facet, `format_id = alignment_depth`, `resolution = bin`, `window` null, `zero_filled` false,
`quantize` the edges, its own `facet_id` (the file's identity, the read filters and the edges; no
window, since no run depends on it). Its intervals are what `read_coverage` gives for the
`.quantized.bed.gz` mosdepth writes with `--quantize 0:1:4:`, on the same reads: mosdepth's semantics,
read in mosdepth.nim (`get_quantize_args`, `linear_search`, `make_lookup`, `gen_quantized`):

- Edges ascend strictly; None as the last is mosdepth's trailing `:` (an open top, `inf`). A bin is
  `[lower, upper)`, labelled `lower:upper` or `lower:inf`. A base whose depth is under the first edge,
  or at or above a closed top, falls in no bin and is in no run, as mosdepth writes none.
  `MOSDEPTH_Q<n>` renaming is not read: a renamed bin bounds no depth. Rejected: a string in mosdepth's
  own syntax (`"0:1:4:"`), which a user could paste from a command line but which carries three
  shorthands (`:1`, `60`, a trailing `:`) for one tuple to state.
- A base `depth()` wrote no row for is depth zero, as the windows read it, and takes zero's bin. A
  depth polars-bio wrapped negative (Int16, above) is in no run, and the pass's one warning, carried on
  both facets, says so.
- **One read of the file.** Without `quantize` the windows are summed by Polars' streaming engine as
  before. With it, `depth()`'s rows are taken batch by batch (`collect_batches`, one execution of the
  source) and each batch is folded into window partials, by the same expressions, and into runs, which
  are joined across batch edges at the end; the windows are the same as a call without bins, under the
  same `facet_id`. The runs of a whole genome are held until then: as many as the bins change, plus one
  per batch, a batch being 1,000,000 bases (`_BATCH_ROWS`, about 3,100 for a human genome). Not
  measured on a whole-genome BAM yet.
- **The spill** holds both (groups `intervals` and `quantized`), and the edges enter its key only when
  given, so the spills written before stayed valid with no `COVERAGE_VERSION` bump. A call with other
  edges, or none, after one with edges reads the file again; one spill does not serve another's
  parameters, as with `window`.
- **The lead's call, for veto:** mosdepth's `gen_quantized` loops to a contig's second-to-last base and
  ends its last run at the contig's end, so a last base whose bin differs from the one before it is
  written in that run's bin. Here every base takes its own bin, so such a contig's last run differs
  from mosdepth's by that one base. Rejected: copying the quirk, which writes a wrong bin for a base to
  match a file byte for byte.
- **The lead's call, for veto:** the quantized facet is `alignment_depth` with resolution `bin`, not
  `quantized_bed`, since `format_id` names what a facet was read from (a BAM through `depth()`) and
  `resolution` already says what an interval states. A quantized facet states no mean, so the depth
  measures set it aside (`coverage_no_mean`, above), file or computed.

**A thresholds facet** (`thresholds_bed`, resolution `thresholds`; RM278, 2026-11-03) is mosdepth's
`.thresholds.bed.gz`, written with `--thresholds 1,10,20` and `--by` (mosdepth refuses the first
without the second). Its header is `#chrom start end region` and one `<n>X` column per threshold,
ascending (`write_header`, `threshold_args` in mosdepth.nim); each row is a `--by` region, 0-based
half-open, its name or the literal `unknown` where the region has none, then per threshold the number
of the region's bases at a depth of that threshold or more (`write_thresholds`). A count of bases is
not a depth, so it is kept apart:

- `intervals` holds the regions with `depth_mean`, `depth_min` and `depth_max` null, `bases` the
  region's length and `label` the region column verbatim, `unknown` included. Kept verbatim since a BED
  region may be named `unknown`; the regions file of the same run has no name column there, so its
  `label` is null where this one reads `unknown`.
- `Coverage.thresholds` (`COVERAGE_THRESHOLDS`) holds the counts in long form: `chrom, pos, end_pos,
  label` of the region, `threshold`, `bases_at_or_above`, one row per region and threshold, sorted by
  contig rank, `pos`, `end_pos`, then the file's order of regions sharing those, then `threshold`. It
  is null on every other facet.
- A row is taken as written, with one exception: a count above its region's length, or a count that
  rises with the threshold, is not what mosdepth writes, and the file is refused. A BAM with no read
  at all writes 0 at every threshold, `0X` included (mosdepth's `tid == -2`), and it reads so.
- **What the depth measures give it.** `callable_sites` answers null, `no_bounds`, at every position;
  `measure_coverage` (`sex_chromosome_evidence`'s coverage line) sets the facet aside with
  `coverage.reason = coverage_no_mean` and no ratio, and the answer is the calls' alone, never a
  zero depth. The same reason now sets aside a quantized facet (`bin`), whose bins state no mean
  either; before, such a facet measured nothing with no reason, counted as usable, and beside a
  windows facet of the same build made `person_sex_chromosome_evidence` answer `several_on_build`.
- **The lead's call, for veto:** a count equal to the region's length at threshold `t` bounds every
  base of it at `t` or more, and a count of 0 bounds every base under `t`. Both are exact, and
  `callable_sites` could read them; they are left unused, so a thresholds facet answers callable
  unknown everywhere. Rejected for now: writing them into `depth_min`/`depth_max`, where a reader of
  depth would take a threshold for a measured depth.
- **The lead's call, for veto:** without its header (tabix drops it unless run with `-h`), a
  thresholds file of one threshold has five columns ending in a whole number, as a regions file of
  whole-number means does (mosdepth writes means with decimals, `12.50`). Such a file is refused unless
  `kind=CoverageFormat.REGIONS_BED` states it, and one of several thresholds is refused outright, since
  only the header names the thresholds. Rejected: reading the five-column file as a regions file, which
  puts a count of bases in `depth_mean`.

Rules:

- **A position no interval covers is unknown, never zero.** A file may be a region cut, and `samtools
  depth` leaves zero-depth bases out unless run with `-a`. The exception is `alignment_depth`, whose
  BAM header names every contig: its windows tile them and an uncovered base is zero
  (`zero_filled = True`).
- **Per-base sources become windows while they stream** (`window`, default 1,000): the folded sums,
  bounds and described bases are exact, and a whole genome is about 3.1 million rows whatever its depth.
  `window=None` keeps every source row, read whole, for small files. Regions, bins and summaries keep
  their own intervals.
- **The kind is read from the content**, compression from the magic bytes. A `samtools depth` with
  several depth columns is refused (one alignment file per facet), as is anything whose rows are not
  positions, and a thresholds file without its header (above). A headerless three-column file whose third column always
  exceeds the second is refused too: a BED3 of intervals and a `samtools depth` near a contig's start
  (chrM, thousands deep) look the same. `kind=` states the format where the content cannot.
- **The build** is stated by the caller, or inferred from contig lengths where the source gives them
  (an alignment header, mosdepth's summary). Otherwise it is null.
- **An indexed alignment file is not hashed**: `source_sha256` is null and `facet_id` digests its
  header, its index and its size. Rejected: the sha256 of the bytes, which would read a 30x BAM a
  second time over the network for a name. **One with no index is hashed** (2026-10-26):
  `source_sha256` is its bytes' sha256, which `facet_id` and the spill key digest beside its header
  and size. Its header and size alone named it, so a BAM rewritten in place with the same header and
  byte size but other reads was served the first one's windows under the first one's `facet_id`. The
  cost is one more read of the file on every call, spill or not; an index is what a pipeline leaves
  beside its BAMs. Rejected: not spilling an unindexed file, which reads it in full by `depth()` on
  every call and still gives two such files one `facet_id`.
- **An alignment file is read once.** `alignment_coverage` spills its windows to the cache
  (`coverage/<key>/`, kind `coverage_spill`, with a manifest, swept and cleared as the loader's spills
  are, docs/ROADMAP_HISTORY.md RM268), and a later call with the same inputs reads the spill. The key
  digests the file's header, index and size (its sha256 too, with no index), `window`, `min_mapping_quality`, `filter_flag`, `quantize` when given (quantized runs, above),
  `COVERAGE_VERSION` and the polars-bio version, so a spill made with other parameters, or by another
  `COVERAGE_VERSION` or polars-bio, is never served. `assembly_label` is left out: no window depends on
  it, and the facet built on a reused spill still carries the build the call states. The spill trusts
  the file's identity exactly as far as `facet_id` does: two indexed files with one header, index and
  byte size would share it. `clear_cache(source=bam)` matches the spill by path, but hashes an existing file to
  look for digests too, which is one full read of the BAM. Rejected: keying by the just-vcf release,
  which would read every BAM again at each upgrade where `COVERAGE_VERSION` already says when the
  windows change.
- **polars-bio 0.36 writes depth as Int16 by a wrapping cast** from a 32-bit count. A negative depth is
  left out of its window (`bases` drops) and counted in a warning; a depth past 65,535 wraps to a small
  positive value that cannot be told apart.

**Callable.** `callable_sites(coverage, sites, min_depth=…)` adds `callable` and `callable_reason` to a
frame of `chrom, pos`; `callable_at` asks for one position and returns a `Callability` (truthy only
when callable). `True` when the covering interval's `depth_min` reaches `min_depth` and every base was
described; `False` when its `depth_max` is under it, likewise; otherwise null with a reason:
`no_interval`, `no_bounds` (a mean, a renamed bin or a thresholds region bounds no base), `straddles`, `partly_described`.
`min_depth` has no default: what depth makes a base callable is the caller's choice. It is evidence
beside `absence_means` (Decision 4) and changes no answer `absence_is_reference` gives.

Rejected, each with its cost:

- A fourth frame on `Loaded`, filled by `load`: changes the load contract, the sniff registry and the
  cache spill of every format, for evidence that belongs to an alignment, not to a callset. It can
  move there when a person-level layer pairs facets.
- Coverage rows in `blocks`: a block is a caller's reference or no-call statement; reads reaching a
  base are not a call, and `absence_means = blocks` would then read depth as reference.
- Keeping `depth()`'s run-length blocks as they come: 498 million runs on a 27 GB BAM (RM278), where
  windows with exact bounds answer the same questions. `alignment_coverage` reads `depth()`'s
  per-base mode, which peaks lower than its block mode (docs/ROADMAP_HISTORY.md RM278).

## Graded genotype evidence: computed on demand, not stored (layer 7, charter 7)

The frames keep each quantity as the source wrote it (Decision 3). `just_vcf.evidence` reads them into
one graded value a consumer can rank and compare across sources, and stores nothing: it is a function
over `calls` and `blocks`, like `sex_chromosome_evidence`, so no column changes and `SCHEMA_VERSION`
stays. The shape is just-vcf's own (charter 2): VRS 2.x has no genotype model and GA4GH defines no
graded-evidence value. Rejected: a stored column, which would freeze today's rules (the prior, the GQ
reading) into every cache spill and need a version bump each time they move.

An imputed row's per-site r² (`imputation_r2`, `imputation_empirical_r2`, 0.0.23) is not read by any
grade: an imputed row grades by its GP, else its DS, whatever the tool's r² says (the lead's decision,
2026-11-05, for the person's veto; Decision 6, "Imputation quality").

`genotype_evidence(loaded)` gives one row per `calls` row and per `blocks` row (`GENOTYPE_EVIDENCE`):
`facet_id`, `chrom`, `pos`, `end_pos`, `evidence_basis` (the origin, Decision 3: `assay` or
`ref_block`), `block_kind`, and

| Column | Meaning |
|---|---|
| `grade_basis` | which quantity the value rests on (below). Never null |
| `gl_source` | on a row graded `gl`, the facet's `gl_source`: `gl`, `pl`, or `gl_over_pl` where the header declares both (the row took its GL, else its PL, and the frame does not keep which). Null on every row of another basis, which rests on neither key |
| `confidence_kind` | `quantified` (a number), `asserted` (a genotype stated without a quantity) or `unknown` (none stated). It follows from the basis, and is a column so that a null `confidence` is never read as a low one |
| `genotype_alleles` | the alleles `genotype_probabilities` and `genotype_index` index: `source_alleles` for a vector (Decision 2: never reordered; for a VCF row that is `[source_ref] + alts`), `[source_ref or ref] + alts` for a genotype, which is what `gt` indexes (`ref` where `source_ref` is the empty REF of an insertion point `resolve_ref` anchored, whose alleles then start with the anchor), and `[null, "<*>"]` for a block, whose REF base the frame does not keep |
| `genotype_probabilities` | `list[f64]`, one probability per genotype in VCF genotype order at the row's ploidy; null where the source supports no vector |
| `prior` | how the vector was made: `source` (GP as given, under whatever prior the source used), `flat` (GL/PL normalized with every genotype equally likely beforehand, just-vcf's choice), `even_remainder` (GQ alone, below) |
| `genotype_index` | the genotype `confidence` speaks for: the top one of a vector (the first on a tie), or the called one (`gt`, haploid or diploid). 0 for reference asserted by a block or by absence |
| `confidence` | phred-like: `-10·log10(1 - p)` of that genotype, from 0 (no confidence; a flat three-genotype vector gives 1.76) up. Null where nothing quantifies it, never 0 for unknown. Infinite where the source gave every other genotype probability zero (a rounded GP `0,1,0`); it is computed in log space, so a PL of 3,000 gives 3,000 and not infinity by rounding |

**The bases**, the first that applies to a row:

- `ref_unstated` (0.0.22, F23): a row whose source REF states no base and which spells a sequence
  ALT (`ref_check = unstated`, Decision 2). Its genotype and any vector were spelled against the `N`,
  so nothing is graded: unknown, no `genotype_index`, alleles, vector or number. A row with only
  symbolic ALTs, or none, is graded by the bases below.
- `gp`: a usable GP vector, as written.
- `gl`: a usable likelihood vector, normalized under a flat prior. GL and PL are one quantity on two
  scales and load into one `gl` column (Decision 3), so there is one basis for both; the row's
  `gl_source` says which key the facet read (`facets.gl_source`). Rejected: a `pl` basis beside `gl`,
  which would split one quantity in two, change what `gl` means to a consumer already filtering on it,
  and have no answer for a facet declaring both keys, whose rows do not keep which key each took.
- `gq`: a fully called genotype carrying an ALT, with a GQ. VCF defines GQ as conditional on the site
  being variant ("Other VCF 4.5 points" above), so by default GQ grades no reference genotype and no
  reference block; `gq_on_reference=True` lets it, as single-sample callers compute it. The called
  genotype gets `1 - 10^(-GQ/10)` and the rest is spread evenly over the other genotypes, which the
  source did not rank (`prior = even_remainder`); `confidence` is GQ. No vector beyond diploid, or for a
  block, whose ploidy the frame does not keep without its likelihoods.
- `hq`: a fully called genotype whose every slot has a haplotype score (`hq`, CGI's allele scores,
  "CGI's allele scores" above), of any ploidy, reference genotypes included: CGI scores a reference
  haplotype's call as it does an ALT's, so the `gq` basis's restriction to genotypes carrying an ALT
  does not apply. `confidence` is the lowest score, since the genotype is wrong where any haplotype is
  (CGI's own VCF writes GQ so, above). No vector and no `prior`: one number per haplotype ranks no
  other genotype, and Decision 3 rejects a made-up distribution. `genotype_alleles` and
  `genotype_index` name the called genotype. A half-call or a partly called slot has no score, so the
  row stays `gt_only`. A VCF's FORMAT HQ ("A VCF's haplotype qualities" above) grades the same way,
  and keeps its place in this order: a VCF row with usable GP or GL is graded by them and one with a
  GQ on a genotype carrying an ALT by GQ, whatever its HQ; HQ grades the rest, which by default
  includes a reference genotype with a GQ (`gq` grades none, unless `gq_on_reference=True`, which
  puts GQ first there too). Rejected: HQ before GQ, which would rank a per-haplotype score above the
  caller's own score of the genotype it called.
- `dosage`: only a dosage. One number gives no vector (Decision 3), so no vector and no number.
- `gt_only`: a genotype with at least one allele called and no quantity: asserted, unquantified. A
  half-call (`0/.`) is here even with a GQ: there is no one genotype for GQ to grade.
- `block`: a `ref` block with no quantity the block rule reads (CGI's native blocks, or a block lacking
  what `block_grade` asks for): reference asserted, unquantified.
- `no_call`: the source wrote that it looked and called nothing (`./.`, a `no_call` block) and gave no
  vector: unknown. A no-call that carries likelihoods is graded by them (a gVCF `./.` block with PL
  `0,0,0` is `gl` at 1.76).
- `absent_reference` and `absent_unknown`: only from `genotype_evidence_at` (below).
- `inferred_from_silence` (RM367): a `calls` row `liftover` inferred from a whole-genome VCF's silence
  (`evidence_basis = inferred_from_silence`, "Lifting" step 3b), graded so before every basis but `ref_unstated`,
  whatever quantity a later step put on it: the genotype it names asserted (`genotype_alleles` and `genotype_index`
  as for `gt_only`), no vector, no number. Below a block, whose caller stated the reference call; and not `gt_only`,
  which a caller's own unquantified call is. Rejected: `absent_reference`, which names reference at a position no
  row covers, where this row states an ALT.

A vector is usable when it has one value per genotype at the row's ploidy (GT's, else diploid as the
spec says, ploidy 1 to 4), at least two genotypes, no missing value, and for GP no negative value and a
positive sum. Otherwise the row falls to the next basis; nothing is patched.

**Asked positions.** `genotype_evidence_at(loaded, sites, variant_class=…)` answers a one-facet
`loaded` at each `chrom, pos` (`GENOTYPE_EVIDENCE_AT`): one row per record that covers the site (a
`calls` row from `pos` to `end_pos`, or its `pos` alone where the span is unknown; a `blocks` row over
its span), graded as above, with the record's span as `record_pos`, `record_end_pos`. A site inside a
called deletion is not absent. Every block over a site is found, overlapping ones included: a
gVCF's and CGI's blocks tile the genome (none of 10.8M CGI `var` blocks or 14.6M DeepVariant blocks
overlaps its predecessor), so the block over a site is the last one starting at or before it, an
as-of join; not every gVCF's quite do (927 of the 9.24M blocks on the primary contigs of PGP-HMS
hu416394's bcftools gVCF reach the next block's start, measured 2026-10-26), and a lifted facet's
do not (two source regions a chain sends to one place give overlapping blocks, "Lifting blocks"),
and a block that reaches its successor goes through a range join instead (`intervals.covering`). A site's rows come by record start, origin and end, then by what each states
(block kind, basis, confidence, alleles, genotype), so records over one span come out in one order
whatever the file's. Only the matched records are graded, so a panel's answer does not grade a
genome's every row. A site nothing covers gets one row, `evidence_basis = absence`:
`absent_reference` (asserted, no number, `genotype_index` 0) where `absence_is_reference(facet,
variant_class, force=force)` is True, else `absent_unknown`; `force` lifts a content filter's hold for
the class it kept, as there. Decision 3 rejected a made-up number for an
unquantified call, and that holds for absence too. `absence_means` comes along on every row, so a
CGI `reference` silence and a `weak_reference` one stay apart. `coverage=` with `min_depth=` adds
`callable`, `callable_reason` and the depths of `callable_sites` beside the answer; they change no
basis, because reads reaching a base are not a call (coverage facets, above).

Measured 2026-10-23 on PGP-HMS facets, each asked at the packaged relatedness panel's 15,289 SNVs:

| Facet | Bases of its rows | Panel sites |
|---|---|---|
| 23andMe, AncestryDNA, Living DNA, Genes for Good (array and its 23andMe-layout imputed export, which writes no probabilities) | `gt_only`, `no_call` 0.0–1.9% | 26–51% `gt_only`, rest `absent_unknown` |
| Genos exome VCF (GATK, gVCF-banded) | `gl` 44,784 (confidence p10/p50/p90 102/581/2,473), `no_call` blocks 259,070 | 46% `gl`, 25% `no_call` block, 29% `absent_unknown` |
| CGI `var` (whole genome, hu1B2689) | since 0.0.19 `hq` 4.02M (68/374/1,037 at p10/p50/p90), `gt_only` 205,177 (half-calls and partly called slots), `no_call` 356k calls; `block` 7.7M, `no_call` 3.1M blocks. Before 0.0.19 every call row was `gt_only` (4.2M) | 60% `gt_only` before 0.0.19 (not asked again since), 38% `block`, 2% `no_call`; none absent |
| CGI VCF of the same genome | `gl` 4.16M (3/357/1,022 at p1/p50/p90), `gt_only` 48,655, `no_call` blocks | 60% `gl`, **5,763 `absent_reference`: the same 5,763 sites its `var` file calls with a `ref` block** |
| DRAGEN `.snp.` half (GP) | `gp` 3.86M (41/48/175) | 62% `gp`, 38% `absent_unknown` (its `content_filter` holds absence back unless `force`) |
| DRAGEN `.indel.` half | `gp` 956,057 | all `absent_unknown`: an SNV question, an indel-only cut |
| Isaac/Starling GRCh38 VCF | `gq` 4.63M (45/137/235) | 62% `gq`, 38% `absent_reference` |
| PGP freeBayes + VarScan2, the two caller facets | freeBayes `gl` 4.85M (42/97/97), `gt_only` 114,598; VarScan2 `gq` 340,150 (16/42/141) | freeBayes 59% `gl`, 40% `absent_reference`; VarScan2 2% `gq`, rest `absent_unknown` |

No PGP facet carried both GQ and likelihoods on a reference genotype, so the GQ reading was checked on
a local DeepVariant gVCF (aggregates only): on 1.32M hom-ref calls GQ is within 1.5 of the confidence
their PL gives (clipped at 99, the highest GQ DeepVariant wrote on them) for 96.6%, which is what `gq_on_reference=True`
assumes. On its 13.6M reference blocks only 26.9% agree, median difference 49: a block's GQ is the
band's floor (at most 50 there), its PL is not, so a block graded by its likelihoods (median 291) states more than its
weakest base supports. Which of the two should grade a block was put to the person (desk #94); its term
ended on its default (2026-11-22), so a block is graded by its likelihoods, as written.

**The block rule** (`block_grade=`, `BlockGrade`, on `genotype_evidence`, `genotype_evidence_at` and
`consensus`) is built for that answer to be a one-line default change. It governs `ref` blocks only;
a `no_call` block is graded by its likelihoods, or is `no_call`, under every rule.

| Rule | A `ref` block is graded | Lacking what it reads |
|---|---|---|
| `likelihoods` (the default) | by its likelihoods (`gl`); without usable ones, by its GQ where `gq_on_reference=True` | `block` |
| `gq` | by its GQ (`gq`, `prior = even_remainder`), whatever `gq_on_reference` says; the vector is spread over as many genotypes as its likelihoods give where it has usable ones, else none | no GQ: `block` |
| `lower_of_gq_and_likelihoods` | by whichever states less confidence in hom-ref: GQ against `-10·log10(1 − p_0)` of its likelihoods under a flat prior, the likelihoods on a tie; `grade_basis` says which (`gq` or `gl`) | either missing: `block` |

Genotype 0 is compared, not the likelihoods' top genotype: a block's GQ speaks for hom-ref, and where
its likelihoods put another genotype first they state less confidence in hom-ref than any GQ but a few
phred. A block lacking what its rule reads is `block`, reference asserted with the number withheld,
never graded by another rule's quantity (CLAUDE.md, no silent fallback).

**Reference-supported positions (RM3).** `reference_support(loaded, sites, variant_class=…)`
materialises what a one-facet `loaded` says about the reference allele at each asked position
(`chrom` canonical, `pos` 1-based), from calls, blocks and absence at once: one row per distinct
position (`REFERENCE_SUPPORT`), in canonical order (contig rank, then position) whatever order the
sites came in, as a lazy frame. It takes `gq_on_reference`, `block_grade` and `force` as
`genotype_evidence_at` does, and grades a covering record exactly as `genotype_evidence` does: the
grade columns are that frame's (`grade_basis`, `gl_source`, `confidence_kind`, `genotype_alleles`,
`genotype_probabilities`, `prior`, `genotype_index`, `confidence`). What it adds is the one answer per
position, what that answer rests on, and why:

| `support` | When | Grade | `reason` |
|---|---|---|---|
| `call` | a `calls` row covers the position (from `pos` to `end_pos`, both inclusive), a row `liftover` derived included (`evidence_basis` in `DERIVED_EVIDENCE` on a `calls` row: from a reference call, RM355, or from silence, RM367, graded `inferred_from_silence`; it states the source's base, an ALT on the target) | as `genotype_evidence`: `genotype_index` 0 states hom-ref, any other an ALT on some haplotype, null none; on a row with a `split_signal` a `0` may be another ALT (Decision 2), so `rejoin_split` first | `call_at_position`, `call_spans_position` |
| `block` | a `blocks` row covers it (both ends inclusive) | a `ref` block by `block_grade`, `genotype_index` 0; a `no_call` block by its likelihoods, else `no_call` | `ref_block`, `no_call_block` |
| `absence` | nothing covers it, and `absence_support` reads the silence as reference | `absent_reference`, asserted, `genotype_index` 0, no number | `whole_genome_silence`, `omitted_called_reference`, `content_filter_forced` |
| `none` | nothing covers it, and the silence says nothing | `absent_unknown`, unknown, no genotype | the `AbsenceReason` (Decision 4): `outside_blocks`, `array`, `targeted`, `imputed`, `callset_type_unknown`, `absence_not_carried`, `class_not_counted`, `no_variant_allele`, `class_not_called`, `content_filter_held`, `class_cut_by_filter` |

`absence_means` comes along on every row, so a producer's reference call by omission (`reference`) and
a caller's silence (`weak_reference`) stay apart on an `absence` row. That is the absence's own grade,
below every record's: Decision 3 makes up no number for an unquantified statement, and a silence is
one. A number would have to come from the method's own false-negative rate per region (RM279's atlas),
not from a constant; until the person asks for one, none is given. `records` counts the records
covering the position (0 for `absence` and `none`). Where several do, one answers: a call starting at
the position, else the call starting nearest before it, else the block starting nearest before it
(a lifted facet's blocks can overlap), the shortest first, a `no_call` block before a `ref` one; among calls of one span, one stating an ALT before one
stating nothing before one stating hom-ref, then a quantified one before an unquantified one, the
least `confidence` first, then by allele list (and, past that, the genotype, the basis and the
vector), so no tie depends on the order a join emits rows. A GATK gVCF does start a
`ref` block inside a deletion's span, and a reference statement must not hide a variant stated at the
same base. Rejected: one row per covering record, as `genotype_evidence_at` gives, which leaves every
consumer restoring hom-ref to pick among them, each by its own rule. The asked positions and the facet
row are read up front; every join over `calls` and `blocks` is pre-filtered to the asked contigs, and
only the covering records are graded (`genotype_evidence_at`'s matching, shared).

## The cache under the lazy frames (RM268)

The frames `load` and the derived steps return are lazy scans over files in `cache_dir()`
(`JUST_VCF_CACHE_DIR`). Not part of the schema, and no version bump; the rules are here because a
frame stops working when its files go.

- Entries are directories under `vcf/` (rewrite copies, kind `rewrite_copy`), `keyvalue/` and `cgi/`
  (the decompressed payload the key=value and Complete Genomics loaders read while they spill, kind
  `work_copy`, emptied when the load ends, failed or not), `frames/` (spills: `frames_spill`,
  `rejoin_spill`, `resolve_spill`, `vrs_spill`, `normalize_spill`, `lift_spill`), `coverage/`
  (`coverage_spill`), `stats/` (a VCF load's warning counts, `scan_stats`, below) and `readings/` (the N-way
  reading's long frame, `readings_spill`, RM323: "An N-way reading"). Beside each is
  `<name>.json`, its manifest, and `<name>.lock`, an OS file lock the writer holds while it writes.
  The manifest names the root source (sha256 and resolved path), which every derived facet carries
  down from its parent, so a genome's derived spills go with its copies. An entry read from several facets
  (`readings_spill`) names every parent's root source (`source_sha256s`, `source_paths`, fields an older version
  ignores), and goes with any one of them.
- An entry of an older version is removed when the step that owns its kind next runs (`load` for
  copies and load spills). Older means no version key ahead of the running version's and at least
  one behind, compared numerically (`0.0.9` is behind `0.0.11`); a key the running version has and
  the entry lacks counts as behind (the entry predates the key). An entry with any key ahead, a key
  the running version does not know, or a value that is not a number is a newer install's, or may
  be: kept. Two installs of different versions share the platform user cache, and the older one must
  not remove the newer one's live spills; the newer one retires the older one's. Rejected: sweeping
  every version other than the running one, which made two installs delete each other's spills on
  every load.
- The older install may still be running, with frames over its entries: two sessions on one cache
  dir at two `SCHEMA_VERSION`s hit this on 2026-10-23, when the newer one's sweep removed a generation
  the older one's live frame read and its next `collect` failed (`FileNotFoundError` on
  `calls-00000.parquet`). So an older entry goes only when (a) no process holds its lock, and (b) its
  `last_used` is older than the grace period, `JUST_VCF_CACHE_GRACE_DAYS` (7 days unset; `0` sweeps
  at once, as before; a value that is not a non-negative number is refused, not defaulted). Both are
  judged again under the entry's lock, so a step that ran between the sweep's scan and its removal
  keeps its entry. A step that writes or reuses a generation moves `last_used` (installs from before
  this rule too), so a frame stays safe for the grace period after its step last ran. Nothing marks a
  `collect`: a frame kept open longer than that, whose step never ran again, can still lose its
  files. An entry with no manifest takes the newest modification time in it as its last use. The
  sweep logs how many older entries it kept, and `CacheClearReport.recently_used` lists them. A
  writer that starts waiting on the lock while the sweep holds it finds the lock file gone and writes
  the entry afresh.
  An entry with no manifest predates the index: removed only by that sweep, where its name shows an old
  version or where it must be old (a `vcf/` entry, below `REWRITE_VERSION` 7; a `keyvalue/` or `cgi/`
  one, from before those copies were indexed).
- A manifest this version cannot read (a newer version's, with a kind or field it does not know) makes
  its entry unknown origin: kept, never swept, and it does not stop `load`. Kinds are checked where
  an entry is written.
- A spill entry, `load`'s and each derived step's (`rejoin_split`, `resolve_ref`, `normalize`, `mint_vrs_ids`, `liftover`), holds one
  directory per generation. A run writes into a staging directory inside the entry, under the entry's
  lock, and renames it to `<key>/` when it is complete, `<key>` being a sha256 of the content the
  result was computed from (the staged input's bytes, or for `rejoin_split` and `load` the result's,
  and the facet row; for a step that reads the reference store, also where the bytes it read are now,
  `ReferenceStore.read_key`, RM375) and of the generation's shape (the step's versions, as its manifest records them,
  and the set of file groups it holds), and `result.json` in it listing its files by group, each file's
  size and sha256 as the commit read them back, and the step's row warnings. A run whose key is
  already there checks each file against its size and sha256 (F45, `SPILL_LAYOUT` 3; read once per
  process while the file is unchanged), reuses that generation if all match and writes nothing; one whose
  file differs is removed and written again, with a warning naming the file: a bit flipped in a parquet file
  at rest reads back through polars mostly as other rows with no error (176 of 200 single-bit flips in
  RM379's probe), and neither polars 1.44 nor 2.1 writes or checks parquet's page CRC (checked 2026-12-25).
  The digest is read back after the write, so it covers damage at rest or in a copy, not a write that went
  wrong on its way to the disk. The rewritten copies under `vcf/` and the `stats/` results carry none; a run on other rows under the same
  `facet_id` (a filtered `Loaded`) commits a second generation beside the first. No run rewrites or
  removes a complete generation, so a frame an earlier run returned, in this process or another,
  keeps working. A staging directory left by a writer that died, and a generation missing a file or
  holding other groups than its step's, are removed by the next run. A step that adds or drops a group,
  or changes a version, so writes a generation of its own beside the old one and never reads the old
  shape: a lift generation 45126a2 wrote, without the `mate_contigs` group 0d3599a added at the same
  `LIFT_VERSION`, made 0d3599a's `liftover` fail with a `KeyError` while the key covered the input
  alone. Rejected: keying reuse on the facet id and versions alone, which would
  hand a filtered `Loaded` the full facet's rows; reading a missing group as empty, which would hand
  back a `contig_map` silently missing the mates' contigs; and replacing the files in place, which broke the
  earlier frame (`Invalid thrift` on its next `collect`). The manifest's `SPILL_LAYOUT` key (3) retires,
  through the sweep, entries written before generations (1) and entries of generations without digests (2) that
  no run has used since; an entry a run writes into keeps its older generations beside the new one until
  `clear_cache`. A frame's files are parts of whole contigs in
  canonical order, consecutive contigs grouped up to `loading.SPILL_PART_ROWS` rows
  (`loading.canonical_batches`), so the frame is one scan with no sort however many contigs it has:
  `load`'s and `rejoin_split`'s (F27), `resolve_ref`'s, `normalize`'s and `liftover`'s (F24; a lift's
  report in parts of whole source contigs, in the parent's order within each). Each of these steps
  names its layout in its versions (`FRAMES_LAYOUT`, `REJOIN_LAYOUT`, `RESOLVE_LAYOUT`,
  `NORMALIZE_LAYOUT`, `LIFT_LAYOUT`), so a generation an older version wrote with a file per contig is
  never read, and the sweep retires its entry. `RESOLVE_LAYOUT`, `NORMALIZE_LAYOUT`, `VRS_LAYOUT` and
  `LIFT_LAYOUT` are 2 since RM377: the same files, the generation keyed by the store's files too (RM375,
  above), so the sweep retires the entries written before RM375 too. `mint_vrs_ids`'s generation holds its staged input
  (`calls`) as it came and the `ids` beside it by position, one part per group of consecutive runs of
  one contig in row order, by the same bound (`loading.bounded_groups`); `VRS_LAYOUT` names that layout,
  so a generation written a pass per run, its id parts cut every million rows, is not read (it would
  read the same, but is written once more under the key). `liftover`'s generation holds five groups,
  the lifted `calls`, the `report`, the lifted `blocks`, the `block_report` and the `mate_contigs`
  lifted breakends name; its key is the bytes of
  the staged parent `calls` and `blocks` (the blocks since `LIFT_VERSION` 8, when they began to be
  lifted; before, only their count), and takes the chain's file name and the two collections' labels,
  which its warnings name. `Lifted.reasons` and `Lifted.block_reasons` are read back from the two
  reports, so a reused generation answers as the run that wrote it. Its spill, once
  `frames/<facet_id>-<SCHEMA_VERSION>-lift/` with no manifest, removed and rewritten on every run, is
  now `frames/<facet_id>-<SCHEMA_VERSION>/` like the others; the old name is swept by `liftover`.
- `load` sinks `calls.parquet` and `blocks.parquet` into its stage on every run, as before, and keys
  them by their own bytes: the same file sinks to the same bytes, so a reload, in this process or
  another, finds the generation and touches nothing. Measured 2026-10-22 on a PGP-HMS VCF (4,065,482
  calls, 145 MB of spill): two loads in two processes wrote byte-identical files, and hashing them
  takes 0.09 s (`content_key` over the two files, warm page cache) against a load of over a minute.
  A reload never skips the sink. Rejected: reusing a complete spill by
  `facet_id` without sinking, which would hand a load the rows an older loader wrote whenever a fix
  to a loader does not bump `SCHEMA_VERSION`; and writing under a temporary name and renaming over
  the old files, which swaps the files under a frame that is mid-`collect`.
- A rewrite copy under `vcf/` is read only while `load` sinks its spill; no frame `load` returns reads
  it, and a complete copy (its `.complete` marker present) is never written again, so it needs no
  generations.
- A VCF load's warning counts and the facet fields they feed (`contig_map`, `absence_means`, the GP
  scale, the ploidy) come from one polars-bio pass over the records (`loaders.vcf.scan_stats`), separate
  from the sink. Its result is stored as `stats/<key>/stats.json` (kind `scan_stats`), so a reload reads
  the records once, to sink them (F26), and once more where the pass met a reference block, whose
  sink is a read of its own (a file without one gets an empty `blocks` and no second read, RM403). A count
  that needs a key the header does not declare is given as 0, not looked for (`loaders.vcf.ZERO_WITHOUT`). `<key>` is a sha256 of everything the pass depends on
  (`loaders.vcf.stats_key`): the bytes polars-bio reads (the copy's, hashed on every load, or the
  source's when it is read as it is) and the file's name; the source's digest and member, which fix
  the header the loader parsed; the keys and sample column asked for, the registration options, the
  header's VCF version, the keys left out of the copy and those the retry left out; the part (a
  merge's caller index, `SF` selection); `READER_DEFINITIONS`; `STATS_VERSION`; the polars and
  polars-bio versions; and a digest of the source of `loaders/vcf.py`, `loaders/text.py` and
  `loaders/vcf_zarr.py`, so an edit that forgets the `STATS_VERSION` bump costs a pass, never a stale
  count. A VCF Zarr store's pass is stored the same way (RM362), keyed by the store's content digest
  (`store_sha256`, which fixes its arrays and attributes, and so the header and the filter flags read
  from them), the keys and sample asked for, and the same versions (`loaders.vcf_zarr.stats_key`). The manifest carries
  `STATS_VERSION`, `POLARS_BIO_VERSION`, `POLARS_VERSION` and that code digest, `STATS_CODE`, and
  `load` sweeps older ones like its other kinds. A digest has no order, so an entry whose code digest
  differs is swept unless one of the three numbered versions is ahead (`loaders.vcf.STATS_DIGESTS`);
  that may sweep a newer install's entry of the same numbered versions, and costs it one pass. The entry is read and written under its lock, through the pass: a second session
  loading the same file waits, then reads the first one's result; the file is written under a
  temporary name and moved into place. A file that does not read whole, or answers another key, is
  counted again and rewritten. Only a pass that succeeded is stored: a read polars-bio refuses is met
  again on every load, and retried as the first load did. A stored result means the spill's read of
  the same bytes, under the same request and polars-bio, is the read that already succeeded, so the
  sink, still under `_damage_named`, is now where a cached load would meet a damaged block. Rejected
  (F26): keying the load's generation by its inputs instead of its staged bytes, which would make a
  reload a lookup but hand back the rows an older loader wrote whenever a fix forgets its bump.
- `clear_cache` removes what the caller names, even under a live `Loaded`; that frame's next
  `collect` then fails. It skips an entry whose lock is held, and touches nothing outside `vcf/`,
  `keyvalue/`, `cgi/`, `frames/`, `coverage/`, `stats/` and `readings/`: the reference store under `reference/` is
  not a cache of a genome. A source's cached stats carry its digest and go with its copies.
- Rejected: a size cap with least-recently-used eviction. `last_used` is when a step wrote or reused an
  entry, not when a frame last read it, so a cap could evict under a live frame without anyone asking.

## The durable store (RM276)

The person chose both (Part 2 interview, E13): a directory per person holding parquet per facet, the
links and a manifest, read lazily; and a VCF Zarr export of one facet's calls (below). The store
adds no column and needs no version bump; it holds the four frames as they are. just-vcf's own
layout (charter 2): GA4GH defines no on-disk store for a person's callsets.

```
<dir>/manifest.json                    store_layout, schema_version, subject, created; per facet its
                                       facet_id, added, the warnings its load gave, and each of its
                                       four files' size and sha256 (files)
<dir>/facets/<facet_id>/facets.parquet, calls.parquet, blocks.parquet, links.parquet
<dir>/.lock                            the OS file lock every add and migration holds (just_vcf.cache's)
```

The manifest also lists the store's migrations (`migrations`, below), empty until one runs, and names
the directory its facets are under (`facets_dir`). Layout 1 keeps the facets under `facets/`; a
migration's commit moves them to `facets-<schema version>/` (RM309, "Store migration" below), which
layout 2 names, and a just-vcf that reads only layout 1 refuses such a store, since it would look under
`facets/` and its next add would rewrite the manifest without the directory's name. Layout 3 (F45) adds
each facet's file digests (`files`) and keeps the facets under either directory, `facets/` until a
migration moves them. A store is created at layout 3, and an add that writes a facet moves a layout 1 or 2
store to it; a just-vcf that reads only layouts 1 and 2 refuses it, since its next add would rewrite the
manifest without the digests. A manifest naming any other directory than its layout allows is refused.

`loaded()` checks every facet's files against `files` before it returns: the size of each, and the sha256
of its bytes, read once per process while the file is unchanged (its device, inode, size and times). A
facet whose files differ is refused with `StoreDamagedError`, naming the facet and its files: a store
cannot be rebuilt once its sources are gone, and a bit flipped at rest mostly reads back as other rows
with no error. The cost is one read of the store per process: RM322's 10.5 GB store hashed in 106 s cold
and 47 s from a warm page cache on this machine under load (sha256 ran at 0.47 GB/s on a file the page
cache held, beside 0.74 GB/s for the read alone). `loaded(verify=False)` checks only the sizes, for a
caller that reads little of the store; `person` takes the same flag. `verify()` reads every file again
and reports each facet as verified, damaged (with its files) or unverified. A facet added before layout
3 has no digests: it is read unverified, and `loaded()` adds a warning naming it. Nothing fills its
digests in from its files as they are now, which would only record what is there, damaged or not. A
re-add of a held facet and `migrate_store` check the held facets' files first, so a damaged facet is
neither compared as other rows nor migrated; a migration records the digests of the files it writes.

The manifest's warnings are redacted as `query` returns them (`FacetRedactor`: the facets' sample,
source path and member, and anything shaped like a path): it is the store's one plain-text file, and
a load warning may quote a sample or a file name.

- **Where.** `Store.open(path, subject=...)` creates the store in the directory the caller names,
  absent or empty, and never anywhere else: a store holds whole genomes. Opening an existing one
  with `subject` given checks it is the store's.
- **One person, one schema version.** The subject is named at creation. `add` refuses a facet with
  no subject or another one (`SubjectError`, naming facet ids, never the subject), and a `Loaded` of
  another `SCHEMA_VERSION` (`StoreVersionError`). A store of another version opens, so its manifest
  can be read, but its frames are not read and nothing is added: versions are never mixed, and nothing
  is migrated on read. The refusal names both versions and what to do: `migrate_store(path)` for an
  older store ("Store migration", below), upgrading just-vcf for a later one. A later `store_layout`
  is refused.
- **Facets accumulate (charter 5).** A facet's directory is written once and never rewritten or
  removed, except by a migration, which rewrites every facet's files with the same facets and rows.
  Adding a facet the store holds, by `facet_id`, is a no-op that writes nothing when its rows are the
  held ones, and refused with `StoreConflictError` before anything is written when they are not
  (RM305, desk #149's default). Several steps keep the `facet_id` while changing rows: `resolve_ref`,
  `mint_vrs_ids`, `state_imputed_from`, and a loader that was fixed (a load's id is the source's bytes,
  member, format and options, with no loader version); and a step that mints a new id (`normalize`,
  `liftover`, `rejoin_split`, `consensus`) derives it from its parents' ids, not their rows, so it
  inherits the same blind spot. A `present` there kept the held rows while the caller thought the new
  ones stored. Two checks, in order:
  - *REF state*, first, for its message, which names the cause: `store.REF_STATE`
    (`ref_seqcol_digest`, `resolve_version` and `resolve_inputs`). One in another state (held as
    loaded and given resolved, or the reverse, or read by another `RESOLVE_VERSION`, from another
    collection or with other chip manifests) is refused naming the facet and both states.
  - *The rows*, every other difference: the facet's four frames as the add would write them against
    the held files, frame by frame, each side a row count and an order-free digest of every row (each
    row's 64-bit hash, its two halves summed), computed in one `collect_all` in this process. The
    refusal names the facets and, per frame that differs, the row counts held and given; never a row,
    a sample name or a path. Left out of the comparison (`store.COMPARED_WITHOUT`): `facets.source_path`,
    a label and not identity, which differs when the same file is read from another directory. No frame
    holds a time. The same rows in another order compare equal (a load writes canonical order, so two
    orders would be another defect, not a reading this check is for).

  A held facet's files are never rewritten, so the other reading goes into a new store. Rejected:
  replacing the held facet (charter 5; a replace is the person's call, not an add's); comparing
  version stamps (`MINT_VERSION`, a loader version), which miss any change nobody bumped a constant
  for; and storing a digest in the manifest at the first add, which would save the read of the held
  files but compare across polars releases, whose row hash is not stable, and so refuse a re-add after
  an upgrade. The cost: a re-add of a held facet reads the held files and the given frames once each,
  streamed as one lazy aggregate per frame with no in-memory fallback on polars 1.44 or 2.1
  (`tests/test_store.py`), so a gVCF's rows are never held whole. A facet a migration filled unknown
  (below) reads otherwise than the same source loaded today, so that load is refused too.

  The links are kept per facet, so adding one never touches a file another facet owns: each facet keeps the
  links of the `Loaded` it came with that end at it or at one of its lineage ancestors, so a facet
  added without its parent still names it. `loaded()` reads them all back once each, in Decision 12's
  order. Rejected: one `links.parquet` for the store, which every add would rewrite.
- **Atomic per facet, safe under concurrent adds.** An add holds the store's lock from its check of
  what is present to its last manifest write: each facet is sunk into a staging directory, synced,
  renamed to `facets/<facet_id>/`, and committed by rewriting the manifest (temporary name, then
  `os.replace`). Since the lock spans the whole add, a staging directory or a facet directory the
  manifest does not name is a dead writer's when found under the lock: the next add removes it.
  `open` reports one without taking the lock, so it may be an add still running. Rejected:
  sinking outside the lock and locking only the commit, which lets concurrent adds overlap but leaves
  no safe moment to remove a dead writer's staging directory.
- **Lazy reads.** `loaded()` returns one `Loaded` over every facet, scans of its files in `facet_id`
  order (the canonical order, Decision 11), the links each once, and the facets' warnings each once,
  then one line per set of values a migration filled unknown (below); an empty store gives empty frames. `person(check=...)` is `Person.of` over it; an empty store has
  no person (`StoreError`). A frame read from a store keeps working after later adds. A read takes no
  lock and never waits, during an add or a migration alike (what it is promised during a migration is
  under "Store migration").
- **Deterministic (charter 12).** The same `Loaded` sinks to the same parquet bytes under one polars
  release. The manifest holds times and differs between two stores of one input.

### Store migration

`migrate_store(path, keep_previous=False)` rewrites a store written under an older `SCHEMA_VERSION`
to this one and returns a `StoreMigration`: the steps applied, the facets rewritten, and every value
it filled unknown (`FilledUnknown`: the step, the frame, the columns, the facet ids, the reason). The
same record goes into the manifest's `migrations`, and `loaded()` repeats each `FilledUnknown` as a
warning, so a null a migration left is never read as one a load wrote. Nothing migrates on read.

The steps are `just_vcf.store_migration.MIGRATIONS`, one per version bump since the store shipped
under 0.0.14 (merge 6830fb7, between 0.0.14's merge and 0.0.15's), each a pure function per frame,
applied in order from the store's version. A bump that changed no stored frame would get an identity
step; 0.0.25 → 0.0.26 is the first (`calls.extra` is opt-in and never stored). `blocks` and `links` have not changed since the store shipped, so no
step touches them. Each step states its dtypes as they were at its version, and the suite checks the
chain runs from 0.0.14 to `SCHEMA_VERSION` and ends in exactly `schema`'s frames, so a bump without
a step fails it.

| Step | Frames | What it does | Filled unknown, on which facets |
|---|---|---|---|
| 0.0.14 → 0.0.15 | calls | adds `phase_set_ordinals`, `phase_set_qualities` (null) after `phase_set_kinds` | facets whose `dropped_fields` list FORMAT `PSL`, `PSO` or `PSQ`: their PSL sets were left out, so `phased`, `phase_sets`, `phase_set_kinds` lack them and the two new columns are null for not read |
| 0.0.15 → 0.0.16 | facets | adds `reference`, `aligner`, `aligner_version`, `method_steps` (null) after `phasing_method` | VCF facets (`format_id` a VCF loader's): `method_steps` null means not read, not "not a VCF"; the other three null mean not read; `phasing_method` keeps the earlier rule's value |
| 0.0.16 → 0.0.17 | calls | casts `phase_set_kinds` to the enum with `cgi_haplink` | CGI `var` and masterVarBeta facets: `phased`, `phase_sets`, `phase_set_kinds` null for hapLink not read; masterVarBeta facets: `ad`, `source_alleles` for read counts not read |
| 0.0.17 → 0.0.18 | facets | adds `gl_source` (null) after `split_marker` | VCF facets: null means not recorded, not "no likelihoods" |
| 0.0.18 → 0.0.19 | calls | adds `hq` (null) after `gq` | CGI native facets, and facets whose `dropped_fields` list FORMAT `HQ`: `hq` null for not read, so their rows grade `gt_only` |
| 0.0.19 → 0.0.20 | facets | adds `resolve_version` (null) after `ref_seqcol_digest` | facets whose REF was read (`ref_seqcol_digest` set): null means not recorded, not "REF not read", so the store refuses the same facet resolved today as another state of it |
| 0.0.20 → 0.0.21 | facets | adds `resolve_inputs` (null) after `resolve_version` | array facets (`family = genotype_table`) whose REF was read: null means not recorded, not "no manifest", so the store refuses the same facet resolved today with manifests as another state of it; consensus facets: null means the parents' REF states were not recorded, so the store refuses the same consensus built today |
| 0.0.21 → 0.0.22 | calls | casts `ref_check` to the enum with `unstated` | facets whose REF was read and that hold a row with a source REF of only `N` and `ref_check = mismatch`: kept as `mismatch` where today's rule reads `unstated`, so `liftover` leaves those rows behind; the facet records `RESOLVE_VERSION` 12, so the store refuses it resolved today. A caveat may name rows as well as facets (`Caveat.rows`), and this is the first that does |
| 0.0.22 → 0.0.23 | calls | adds `imputation_r2`, `imputation_empirical_r2` (null) after `dosage` | facets whose `dropped_fields` list INFO `R2`, `ER2` or `DR2` (imputation output, and anything derived from it): the two columns null mean not read, not "the source wrote none" |
| 0.0.23 → 0.0.24 | calls | adds `sv_claim` (null) after `alt_copy_numbers` | facets whose `dropped_fields` list INFO `SVCLAIM` (a VCF 4.5 SV file, and anything derived from it): `sv_claim` null means not read, not "no claim", so `concordance` does not decompose their `<DEL>` and `<DUP>` (each counted as a claim not read) until the source is loaded again |
| 0.0.24 → 0.0.25 | calls | adds `svlen` (null) after `sv_claim` | facets holding a row with a symbolic `<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>` or `<INS>` (`Caveat.rows`): SVLEN was read into `end_pos` and not kept, so `svlen` null there means not known, not "stated none"; `concordance` sizes their `<INS>` pairs by type and distance only and `write_vcf` writes no `<INS>` SVLEN until the source is loaded again (into a new store: the store refuses the reloaded facet as other rows, RM305) |
| 0.0.25 → 0.0.26 | none | nothing: `calls.extra` (`keep_fields`) is opt-in and a store never holds it | none |
| 0.0.26 → 0.0.27 | calls | adds `source_ref_read` after `source_ref`, filled where the stored row proves it (the step reads each row's facet): True on a row holding a `source_ref`, and on every row of a facet the VCF loader read (it reads REF on every record); False on every row of a genotype table (`rsid_table` and `table` loaders, which read no REF), and on a row with no `source_ref` in a facet read from a file (no `derived_from`, or a stated lineage; not a consensus), where no step has cleared it; null otherwise | facets a step made from another format (a normalized or lifted Color, CGI, site-table, Nirvana or key=value facet, a lifted consensus) holding a row with no `source_ref` (`Caveat.rows`): such a row may be a stated row the step moved or one whose source stated no REF, so `source_ref_read` is null for not known and `liftover` routes it by the rule before 0.0.27, counted, until the source is loaded again and the steps repeated |
| 0.0.27 → 0.0.28 | facets | adds `stated_library`, `stated_aligner`, `stated_route` (null) after `aligner_version` | none: no load before 0.0.28 could take a statement, so null reads as a load today that states none |
| 0.0.28 → 0.0.29 | blocks | adds `ploidy` (null) after `gl` | VCF facets holding a `ref` block (`Caveat.rows`): a block's GT was read only for `kind` before, so `ploidy` null means not kept, not "no GT written"; `liftover` then takes such a block's ploidy from its likelihoods alone and derives no variant from a block without them (RM355). Load the source again to keep it |
| 0.0.29 → 0.0.30 | calls | widens `evidence_basis`: `EvidenceBasis` gains `inferred_from_silence`, appended last | none: no row written before 0.0.30 could hold the value |

A step never invents a value: an added column is null, except where the stored row itself proves its
value (0.0.27's `source_ref_read`, the first step that reads each row's facet), and where that null (or a value an older loader
left) reads differently from what a load of the same source gives today, the facets it applies to are
named, with the reason. Loading the source again is the only way to get those values, into a new store:
the migrated one refuses it beside the facet it holds, as rows that differ (RM305). Rejected:
deriving `gl_source` from whether a facet's rows have `gl` (it would still guess GL against PL), and
writing `method_steps = []` for a VCF facet (`[]` says the header was read and recorded no step).
Rejected too (the lead, 2026-11-05, RM276): a value of their own for a migrated VCF facet's
`method_steps` and `gl_source` (a `not_recorded` member of `gl_source`'s enum, a marker step in the
list). It would widen an enum and a struct list that every reader handles, for a state only a migrated
store holds and that loading the source again ends; the manifest's `migrations` record and `loaded()`'s
warning already name each such facet, with the reason.
A value changed by a rule under one version ("No version change" below) is not a bump, so it gets no
step: a store keeps the values its load gave until the source is loaded again.

- **Refused, with nothing written** (`StoreVersionError`): a store of a later version (no downgrade:
  upgrade just-vcf), and one of a version no store was written under (before 0.0.14, or not a version).
  A store at this version is left as it is: nothing applied, `migrated` null.
- **Written beside, checked, then swapped.** Under the store's lock, every facet is written into
  `.migrating-<pid>-<random>/facets/<facet_id>/`, with the same sink as `add`, and checked against its
  old files: this version's schema exactly, the same row count, and the old columns' values unchanged
  (a digest of every row, the new files cast back to the old dtypes). Only then are the new manifest
  and a `READY` marker written; the marker names the old facets directory. The swap: the old manifest
  is copied to `.previous-<old version>/`, the new facets moved to `facets-<new version>/`, a directory
  no manifest of the store named before (a store migrates to a version once), and the new manifest,
  which names it, moved over the old: that one atomic replace commits the migration. Only then is the
  old facets directory moved to `.previous-<old version>/` under its own name, so a kept copy reads as
  the old store did, which is removed (kept with `keep_previous=True`), and the migration's directory
  last.
- **A reader during a migration (RM309).** A reader takes no lock and is never kept waiting. It reads
  the manifest once, and every directory a manifest names holds that manifest's files for as long as
  the manifest is live: the old one until the commit, the new one from the commit on. So `loaded()`
  gives the old version's manifest beside its files, which a just-vcf of the new version refuses by
  their version (an older just-vcf, of the old version, reads them), or the new manifest beside the new
  files; never a manifest beside files of another version, and never a manifest whose files are not
  there. A frame is read lazily, when it is collected: one read before the commit and collected after
  the old files went fails with polars' file error, kept or not (`keep_previous` moves them under
  `.previous-*`); it never reads the new files under the old version's stamp. Shown by
  `tests/test_store_migration.py`, which reads the store as both versions before and after every move
  of the swap. Before RM309 the swap moved the old `facets/` aside and the new one in before the commit,
  so an old version's reader found no facets between the two moves and the new version's facets under
  its own manifest after the second, and a frame read before a migration read the new files after it.
  Rejected: a shared lock for readers. `loaded()` returns lazy scans, so a lock held while it builds
  them is released before any file is read and protects nothing a later collect reads; the readers that
  met the race run earlier releases, which would never take it; an add holds the store's lock for a
  whole sink, so a reader would wait on adds it never needed to wait on, or give up after a timeout;
  and the lock on Windows is `msvcrt.locking`, which has no shared mode.
- **Cut off, finished or undone on the next call.** A migration directory without `READY` is a
  migration cut off before every facet was checked; the store is as it was, and the next
  `migrate_store` removes it. One with `READY` is finished by the next `migrate_store`, each move
  skipped where it is already done; one cut off after its commit, with only the cleanup left, is
  cleaned up and its record, read from the committed manifest's `migrations`, is what that call
  returns, so the call does not read as nothing applied; the old facets directory, which the committed
  manifest no longer names, is found from the marker. A migration a just-vcf before RM309 made ready
  (its marker names no old directory, its staged manifest no facets directory) is finished the same
  way, its new facets moved to `facets-<new version>/` rather than into `facets/`. `open` reports a
  `.migrating-*` or `.previous-*` directory with a warning. Rejected: renaming the old `facets/` aside and relying on a crash never landing between the
  two renames; parking old facet directories under `facets/`, where an add would take them for a dead
  writer's and remove them.

### VCF Zarr export

`write_vcf_zarr(loaded, path)` writes one facet's `calls` as a VCF Zarr 0.4 store (Zarr format 2),
the version polars-bio's `scan_vcf_zarr` reads. It is an export at the edge, beside `write_vcf`, and
follows its rules for the rows: REF is `ref`, else `source_ref`, never the genotype; a row VCF
cannot hold is refused, counted per reason, unless `resolved_only=True` (an array facet whose REF was
not read writes no row until `resolve_ref` has run). The path must not exist; the store is written
beside it and renamed into place.

- **Blocks are not representable.** The VCF Zarr spec has no reference or no-call blocks, so a
  facet's `blocks` stay in the parquet store: counted in `blocks_not_written`, in a warning and in
  the root's attributes, never written as calls.
- **Arrays.** `contig_id` (and `contig_length` where the header gave lengths), `variant_contig`,
  `variant_position` (1-based), `variant_length` (`end_pos - pos + 1`, so a symbolic ALT keeps its
  span), `variant_allele` (REF then ALTs), `variant_id` with `variant_id_mask`, `variant_quality`,
  `filter_id` (`PASS` first, then the others sorted) and `variant_filter`; `sample_id`,
  `call_genotype` and `call_genotype_phased` (true where every separator after the first slot is
  `|`, as `write_vcf` writes GT; false, counted in a warning, on a row phased by a CGI hapLink or with
  a slot in a VCF 4.5 PSL set: the spec has one phase flag per call, read as PS's set or the
  chromosome's implicit one, and no field for either, so `true` would put the row in the wrong set); `call_HQ`
  where any row has `hq`, on `call_genotype`'s `ploidy` dimension (VCF 4.4's `Number=P` reading of HQ,
  one value per GT allele): `-1` on a slot with no score, `-2` past the row's ploidy, so a haploid
  `[51]` is stored `51, -2` and a row of more than two alleles is written whole, where `write_vcf`'s
  `Number=2` HQ cannot hold it; an `hq` not one per GT slot (no loader writes one) is left out,
  counted; and, where any row has them, `call_GQ`, `call_DP`, `call_AD`,
  `call_GL`, `call_GP`, `call_DS`, `call_PS` (PS-kind sets as integers), `call_FT`, `call_CN`,
  `variant_SVTYPE`, `variant_CIPOS`, `variant_CIEND`, `variant_CN`, `variant_SVLEN` and
  `variant_JUST_VCF_SPLIT`. AD, GL
  and GP are written only where they are indexed over the written REF and ALTs: a lifted row whose REF the
  lift added (RM352), which `write_vcf` writes with the added allele's slots missing, has them left out here,
  counted, not re-placed (not built). **A dimension has one
  size** over the store (audit 20, 2026-12-12): `alleles` and `alt_alleles` from the widest row's
  alleles, `genotypes` from the widest list on it (GL's, GP's or a kept Number=G field's), and every
  array on one is padded to it with the fill value; AD was sized from its own widest row, narrower than
  `variant_allele` where the widest row had none, and GL, GP and a kept G list each from their own. An
  AD that is not one value per written allele (no loader writes one) is left out on its row, counted. A
  store whose dimension two arrays give two sizes, or a row longer than its array, is refused before it
  is written, never shipped.
  `variant_CIPOS` and `variant_CIEND` (2026-10-26) hold `cipos` and `ciend` as the frame does, two
  offsets per ALT in ALT
  order, `<i4` on a dimension of their own (`CIPOS_dim`, `CIEND_dim`; the spec lets a `Number=.` field
  name any). An offset of -1 or -2 is a real value there but the spec's integer missing and fill, which
  a reader can only take as "no value" (the spec does not say so; it fixes the sentinels for every
  integer field): such a row's interval is written missing, counted in a warning. Rejected: writing it
  anyway, which stores a value the reader reads as another; and a float array, which keeps every value
  but declares an Integer field Float. `variant_CN` holds `alt_copy_numbers`, `<f4` on `alt_alleles`
  (the spec's `Number=A` dimension), a fractional value as it is, where `write_vcf`'s VCF 4.3 leaves it
  out. `variant_SVLEN` (0.0.25) holds `svlen`, the source's own lengths, unsigned, `<i4` (`<i8` past
  `2^31 - 1`) on `alt_alleles` as `variant_CN` is; unlike `write_vcf` it writes no END-restated
  length where `svlen` is null, since `variant_length` already holds the extent. Rejected: leaving it
  out as `sv_claim` is left out, which would drop an `<INS>`'s length, the one the extent cannot say.
  polars-bio reads all four back as lists, sentinels as stored.
- **Breakend mates** (2026-10-26, F32) follow `write_vcf`'s rule ("Lifting breakends" above): the
  mate's contig inside a breakend ALT in `variant_allele` is read canonically and written under the
  `contig_names` style CHROM is written under, and every contig a written row's ALT names is listed
  in `contig_id`, rows or none (no `contig_length` for one the header does not state, written
  missing). Under `source` a mate keeps the source's spelling, and a contig only ALTs name, spelled
  two ways by them (`chr3`, `3`), is refused with a `ValueError` before anything is written, as
  `write_vcf` refuses it, where the store wrote both as held. A mate in angle brackets (`<ctg1>`, a
  contig of the `##assembly` file) is written as held and listed nowhere, and a row `resolved_only`
  leaves out lists no mate. The writer's own helpers do it (`writing._mate_chroms`,
  `writing._contig_names`, `breakends.mate_renamed`), so the two exports cannot drift apart.
- **Missing and padding** are the spec's: `-1` and `-2` for integers, the NaNs `0x7F800001` and
  `0x7F800002` for floats, `"."` and `""` for strings. The last chunk is padded whole, as Zarr v2
  stores it. polars-bio hands the integer sentinels back as they are.
- **The root's attributes** name the facet (`facet_id`, `source_sha256`, `format_id`,
  `derived_from`, the schema version), never its `source_path`. `vcf_meta_information` gives the
  `fileformat` `write_vcf` would write for the facet: VCF 4.5 where a row holds a PSL set, else 4.3.
- **Written with the standard library alone**: JSON metadata, `vlen-utf8` strings, `gzip` chunks
  with no timestamp. So it needs no extra, and two writes of one frame give the same bytes (charter
  12). polars-bio's reader takes `gzip` or no compressor and refuses `zlib` (checked 2026-10-23).
  Rejected: bio2zarr, which converts VCF files, so the frame would go out through `write_vcf` and
  back in through text, with cyvcf2 and numpy as dependencies; and the `zarr` package behind an
  extra, for a format whose metadata is a few JSON files.
- **Cost**: the columns written are held in memory and encoded in Python, chunk by chunk. Measured
  2026-10-23 on a PGP-HMS participant's largest VCF facet: 37,559,140 rows in 378 s, a 454 MB
  store, which polars-bio counts back in 2.4 s. The same person's 11 facets (60 M calls, 27 M
  blocks) make a 1.26 GB parquet store, each add taking seconds after its load.

### Loading a VCF Zarr store (RM359)

`load(store)` reads a VCF Zarr 0.4 store in Zarr format 2 (format id `vcf_zarr`), the one polars-bio reads,
whoever wrote it. polars-bio returns its records; `loaders.vcf_zarr` turns them into the records the VCF
loader reads, so `calls` and `blocks` come out by the VCF rules, and the facet is a VCF's. A store of
another version, or of Zarr format 3, is recognised by `sniff` and refused with `VcfZarrStoreError`, and so
is a zipped store (reason `zipped`, RM362): polars-bio 0.37.0 reads a store only as a directory. A
sites-only store is refused with `NoSampleError`, and several samples need `sample=`, as a VCF does
(`vcf_samples` lists a store's). `keep_fields` reads the store's own INFO and FORMAT arrays into
`extra` as a VCF's keys are read (RM362): `info.DB` is `variant_DB`, `format.JDP` is `call_JDP`, each with
the declaration the header below writes for it (`Loaded.extra_declarations`), its sentinels read as nulls
and its list cut to the row's count by that Number; a key the store has no array for is all null, with a
warning, and a key its header reads as a split marker is refused, as for a VCF. The text reader's refusals of a declared Type do not apply, since the arrays are typed. A Number
the store's dimensions do not name (a fixed count such as 2) is declared `.`, so a round trip through
`write_vcf_zarr` gives such a key back with `Number=.`. The arrays not kept are named in `dropped_fields`
(`INFO/DB`, `FORMAT/JDP`).

- **The facet's identity** is the store's own: `source_sha256` is a digest over every file in the store
  (its relative path and its sha256, sorted by path), so a copy is the same facet and a changed chunk or
  attribute is another; `member` is null, since a store is read in place. The root's `just_vcf`
  attributes describe the facet the store was written from and fill nothing here: not `facet_id`, not
  `source_sha256`, not `derived_from`. A loaded store is a source, with no parent.
- **The header is the store's**: `vcf_meta_information` as written (`write_vcf_zarr` writes only
  `fileformat`, so `vcf_version` is the version it states, 4.3 or 4.5, not the source's), a contig per
  `contig_id` with its `contig_length`, a FILTER per `filter_id`, and an INFO or FORMAT key per array,
  Number from its last dimension. A store keeps only the header lines its `vcf_meta_information` holds,
  so `sample_meta`, `ploidy_statements` and `method_steps` are filled from what it states and are
  otherwise null, unknown, never the `[]` a VCF header read whole gives; a vendor, caller, reference or
  aligner likewise. `write_vcf_zarr` writes `fileformat` alone, so from its stores all of these are
  null. `dropped_fields` names the INFO and FORMAT arrays the frames do not carry; unlike a VCF's, it
  leaves out no carried key for a declaration polars-bio's text reader refuses, since a store's arrays
  are typed (a VCF 4.3 store's float `call_CN` is carried). A store of VCF 4.4 or later has `phased[0]`
  withheld on every row, with a warning: its phase flag says nothing of a leading phase indicator.
- **Contigs** are read by the standard library from `contig_id` and `contig_length`, since polars-bio
  does not return them; it reads a store with no compressor, gzip or zlib (what `write_vcf_zarr`
  writes). A store compressed otherwise (bio2zarr's Blosc) has `header_contigs` null, the lengths'
  build evidence unknown, with a warning.
- **What the round trip keeps.** Every `calls` column `write_vcf_zarr` writes comes back as it wrote it
  (`tests/test_load_vcf_zarr.py` compares column by column, and a guard there requires every `CALLS`
  column to be filled by one of its fixtures or named in its `NOT_IN_STORE` table): positions, `end_pos`
  (from `variant_length`, so a symbolic allele keeps its span; the store has no INFO END), REF in
  `source_ref`, ALTs, ids, QUAL, GT with its phase, GQ, HQ, DP, AD, GL, GP, DS, PS with its set, FT, CN,
  SVTYPE, CIPOS, CIEND, per-ALT CN and SVLEN, and the split flag (as a `marker` signal, as a `write_vcf`
  round trip reads it). Of the facet: the sample, `header_contigs`, `contig_map` and the name-length
  digest as the store names its contigs (the source's own names only under `contig_names=source`;
  canonical under the default), and a build the lengths give. `callset_type`, `absence_means` and the
  content filter are inferred again from the rows, as a `write_vcf` round trip infers them: a type the
  source's header stated (array, imputed) is not carried, so an array export with no read-evidence key
  comes back of unknown type, its absence unknown. `gl_source` is what the store holds: `gl`, where the
  source's was `gl_over_pl`.
- **What it loses, said so.** Not in a store at all: `ref` (written as the store's REF and read back into
  `source_ref`, so `ref` is null and `ref_check` is `not_run` until `resolve_ref`), `vrs_allele_ids` and
  `vrs_errors`, PSO and PSQ (`phase_set_ordinals`, `phase_set_qualities`), the imputation qualities and
  `sv_claim`: null. `source_gt` is null, as for a BCF: the store holds integer genotypes, and the text is
  polars-bio's rendering. A row the source had no GT for was written as missing alleles and comes back
  `./.` at the store's ploidy. A first haplotype's phase a VCF 4.4+ source withheld comes back as the
  store's VCF 4.3 says it (a VCF 4.5 store withholds it again). **A false negative**: a row phased by a
  CGI hapLink or with a slot in a VCF 4.5 PSL set was written unphased, which the writer warns about but
  the store does not record, so it comes back unphased with no phase set. FILTER: polars-bio renders a
  row with no filter flag set as `PASS`, as it renders the PASS flag; the loader counts the flags (where
  the codec is one it reads), and when no row lacks a flag `PASS` is PASS, when no row has the PASS flag
  it is FILTER `.`, and when both occur, or the flags cannot be read, every `PASS` is withheld (`filters`
  null) with a warning, never read as either. A CIPOS or CIEND holding -1 or -2 was written missing.
  Blocks are not in a store: where the root's `blocks_not_written` counts any, `absence_means` is
  `unknown`, with a warning, whatever the rows would say. Rows `write_vcf_zarr` left out under
  `resolved_only=True` are recorded nowhere in the store, so their absence cannot be told.
- **Values the spec writes as sentinels** are read as nulls: an integer -1 or -2, a float NaN (its
  missing `0x7F800001` and padding `0x7F800002` keep their payloads through polars-bio, but the loader
  reads every NaN as null and drops float padding only by cutting a list to its row's count by its
  Number: alleles, ALTs, or genotypes at the row's own ploidy, C(alleles + ploidy - 1, ploidy), the
  ploidy read from the separators of the GT polars-bio renders for the row, 1 to 4 (RM362)), a string
  `.` or `""`. A list of nothing but missing values is null, as the writer writes a null list. Where no
  count is known (a G list in a store without `call_genotype`, or on a ploidy above 4), the list is not
  cut: one the writer padded is then withheld by the VCF rule (`to_rows`, not one per genotype, counted),
  or, above ploidy 4, keeps its trailing padding as nulls.
- **Registration.** polars-bio's `scan_vcf_zarr` registers a store under its directory's stem, so two
  stores named alike, scanned from several threads, race on that one name and fail ("table already
  exists", "No table named", P6(a)), though each reads its own rows; the loader registers each under a
  name of its own, keyed on the store's files (path, size, modification time, inode) so a store rewritten
  in place is read anew (`loaders.vcf_zarr._register`), as the VCF loader keys a VCF.

## What an imputation server checks (RM287)

A chip export's way to an imputation server is `load` → `resolve_ref` → `liftover` → `write_vcf`.
`tests/test_imputation_server.py` takes a synthetic 23andMe export down that path and reads the
written file with `tests/imputation_rules.py` (a test helper, not API), which reports each rule as
met, not met, or not checked, with counts. Not checked is never passed. A rule the output does not
meet is a strict xfail with its reason; each fix is the lead's call. An opt-in test runs the same
helper over a real export under `JUST_VCF_SAMPLES_DIR` against `JUST_VCF_TEST_REFERENCE_DIR`.

Sources, read 2026-11-05 (the code as text, never run):

- MIS2 docs: [data preparation](https://genepi.github.io/michigan-imputationserver/prepare-your-data),
  [getting started](https://genepi.github.io/michigan-imputationserver/getting-started),
  [pipeline](https://genepi.github.io/michigan-imputationserver/pipeline),
  [allele swaps](https://genepi.github.io/michigan-imputationserver/qc-allele-swaps).
- TOPMed (TIS v2) docs: [data preparation](https://statgen.github.io/tis-v2-docs/imputation/data-preparation),
  [pipeline overview](https://statgen.github.io/tis-v2-docs/imputation/pipeline-overview).
- The servers' code: [genepi/imputationserver-utils](https://github.com/genepi/imputationserver-utils)
  at `621293a1` (`VcfFileUtil`, `InputValidationCommand`, `QualityControlCommand`,
  `fastqc/StatisticsTask`, `util/GenomicTools`, `vcf/VCFLineParser`) and
  [genepi/imputationserver2](https://github.com/genepi/imputationserver2) at `5506abe3`
  (`nextflow.config`).
- [checkVCF](https://github.com/zhanxw/checkVCF) at `f26d497c`, which the MIS2 data preparation page
  recommends running "to ensure that the VCF files are valid".

"Docs" is what a page states, "code" what the code read does; two rules differ between them.

| Rule | Where | just-vcf's output |
|---|---|---|
| bgzip-compressed | docs (MIS2, TOPMed) | met: BGZF by default |
| VCF 4.2 or lower | docs (TOPMed only); no check in the code read | **not met**: VCF 4.3 (4.5 with PSL). xfail |
| one chromosome per file | docs; code (`VcfFileUtil.load`: "contains more than one chromosome", after removing `chr`) | **not met** by a facet's write. xfail. Met by writing the calls frame filtered to one contig |
| chromosome in the server's list: 1–23, X, MT, each also with `chr` | code (`validChromosomes`; "Invalid chromosome found") | **not met**: array code 25 is written as contig `XY`, which the list lacks (as X it would be split into PAR1 or PAR2). xfail. Y is not in it either; under `contig_names="chr"` MT is written `chrM`, which the list lacks (`chrMT` is in it); not exercised, since `GRCh37` cannot vouch for an array's MT |
| `20` on GRCh37, `chr20` on GRCh38 | docs (TOPMed); code (`InputValidationCommand`, by the job's build) | met on GRCh37 by default and on GRCh38 with `contig_names="chr"`; **not met** by the default on a GRCh38 facet. xfail |
| sorted by position | docs; no check in the code read | met |
| GT in FORMAT | docs (TOPMed); checkVCF | met |
| REF differs from ALT | code (`VcfFileUtil.load`) | met |
| at least 20 samples | docs (TOPMed); code (`min_samples = 20`, "At least … samples must be uploaded.") | **not met**: one person is one sample. xfail. Not a writer fix: the file goes up beside others' |
| unique sample ids | code; checkVCF | met |
| only A, C, G and T alleles | docs; code (`GenomicTools.isValid`; `VCFLineParser` keeps ALT as written) | **not met**: every hom-ref array call is written ALT `.`, which the QC drops (765 of the fixture's 1,424 records). xfail. checkVCF accepts `.`; the server's QC does not |
| no multi-allelic site | code (`StatisticsTask`) | **not met** where an array calls two non-reference bases. xfail |
| FILTER `PASS` or `.` | code (`VCFLineParser`, `StatisticsTask`) | met: arrays are written `.` |
| no indel | docs; code | met by an SNV chip (an `I`/`D` row without a manifest is never written) |
| no monomorphic site | docs; code applies it only to more than one sample | met (not applied to one sample) |
| no duplicate position | docs ("DUP filter or (pos - 1 == pos)"); the code read checks only FILTER `DUP`; checkVCF flags a `chrom:pos` seen before | **not met** where two probes share a position (both written, charter 8). xfail |
| site call rate 90% | docs; code (no-call share above 0.10) | met: a `--` row is never written (`ref_unresolved`, so a chip needs `resolved_only=True`) |
| REF is the reference's base | checkVCF | met, against the test's own sequences |
| chrX nonPAR: no sample haploid and then diploid | docs; code (`checkPloidy`, nonPAR 2,699,520–154,931,044 on hg19, 2,781,479–155,701,383 on hg38) | met by a haploid male export. The export's ploidy is written as held, so one diploid call after haploid ones fails the job (tested) |
| chrX nonPAR: under 10% mixed genotypes (`1/.`) | docs; code | met on the fixtures |
| panel rules: 50% of a chunk in the panel, at least 3 variants a chunk, allele switches and strand flips past the panel's limit (100 in the docs) fail the job, allele mismatches excluded, each sample called at 50% of a chunk, allele frequencies | docs; code (limits read from the panel) | not checkable: they need the panel's legend |
| A/T and C/G sites | code (`complicatedGenotypes`: counted and kept, neither excluded nor flipped) | counted, not checkable. A het A/T or C/G call reads the same on either strand; a homozygous one does not. A `forward` facet writes both kinds; a `mixed` one writes the hets and withholds the rest (`alts_unresolved`, F13). Whether to settle them is desk #212 |

The servers keep A/T and C/G sites (the code read counts them and goes on; the allele-swap page says
the handling before MIS2's change filtered "ambiguous SNPs" out). So an A/T or C/G probe's
homozygous call read on the wrong strand reaches the imputation unflipped, and nothing on the server
says so. Chip phasing is not a file rule: an unphased chip passes validation when the job keeps a
phasing engine (eagle by default) and is refused only under "no phasing".

## Concordance between two facets (RM277)

`concordance(a, b, *, region=None, reference=None)` (`just_vcf.concordance`) compares two facets of
one person and returns a `Concordance`: a `sites` frame, a `summary`, the alleles it left out
(`excluded`, per facet and reason) and its warnings. It is a measurement over two facets, not a facet:
nothing is written into either facet's frames, no winner is picked where they disagree (charter 8),
and no derived facet comes out. RM280's consensus is the place that would be. Its frames are
just-vcf's own shape (charter 2: GA4GH has no concordance model). It adds no column to `facets`,
`calls` or `blocks`, so `SCHEMA_VERSION` is unchanged.

**One assembly.** Both facets need their REF read (`resolve_ref`). Equal `ref_seqcol_digest`s compare
every contig. Two collections compare the contigs whose refget sequence is the same in both (Ensembl
`1` and UCSC `chr1` of GRCh38 are one sequence; a VCF's alt contigs that `resolve_ref` could not
match stay unread either way), and the rest are counted as `contig_not_shared`. A primary contig
(1-22, X, Y) whose sequence differs, or no primary contig shared, refuses the pair
(`ReferenceMismatchError`): lift one facet first. Where every primary contig that differs has one
length in both collections, the coordinates are one assembly's and the bases another edition's (the
no-alt analysis set's masks and IUPAC codes written as `N` against Ensembl's primary assembly); the pair
is refused all the same, and the way out is to read both facets' REF against one collection
(`resolve_ref` on each facet as loaded, with `collection=`). Neither facet read and one equal
`assembly_label` on both is compared with a warning, since a label is not the assembly (charter 3);
anything else is refused. Rejected: comparing by label alone. GRCh37 and hg19 share it and differ in MT.

**The unit is one ALT allele**, Decision 1's per-allele view. Sequence alleles meet as below;
symbolic structural-variant alleles meet by type and extent ("Structural variants", below, RM282),
breakends by their adjacency ("Breakends", below). `<*>`, `*`, single breakends (`single_breakend`),
breakend ALTs that do not parse (`breakend_unparsed`), ALTs that are no VCF allele, rows whose REF
was never read, and array rows whose `alts` are still null are counted in `excluded`, and so is a
sequence ALT of a row whose source REF states no base (`ref_unstated`, `ref_check = unstated`,
Decision 2): spelled against the `N`, it reads as neither a match nor a mismatch. A sequence allele meets the other
facet's in this order, each row saying which in `key`:

1. `vrs`: both rows minted an id for it (the ALT's slot of `vrs_allele_ids`, never the REF slot: a
   reference allele's id depends on how long the row's REF is). A VRS id is the fully justified
   allele, so an indel written left-aligned in one file and at the right end of its repeat in the
   other meets here without `normalize` (charter 4).
2. `position`: the rest, by `(chrom, pos, REF, ALT)` as written, `REF` being `ref` or else
   `source_ref`. Unnormalized indels that were not minted can miss each other here; mint both first.
3. `site`: an allele the other facet does not state, where it wrote exactly one row at the
   position over the same REF span: the other genotype is read for copies of this allele (an array's
   hom-ref row, a DeepVariant `RefCall`, a monomorphic record, the other ALT of a multi-allelic
   site). A row over another span is not read: a haplotype caller's complex allele (`AC>GT` beside
   another facet's `A>G`) holds no allele of this span, so its genotype would read as zero copies, a
   mismatch that is only representation. Several rows there and none with the allele (a split file)
   are not read against, counted in a warning. Nor is a row whose source REF states no base and
   which spells a sequence ALT (Decision 2): its haplotypes were spelled against the `N`. Either way
   the allele stays one-sided, `absence = other_alleles`. Nor, finally, the one row of a facet that
   carries no allele of this allele's class (RM299): the class is not among its `variant_classes`, or
   its `content_filter` cut it away, even where a residue of the class is left
   (`callset.class_gate`'s `class_not_called` and `class_cut_by_filter`, the gates `absence_support`
   reads its silence by). An array export with no indel row, or a genome cut to its SNVs, wrote an SNV
   row at the base an insertion is anchored on; that row holds REF there whatever the insertion, so
   its genotype would read as zero copies, a mismatch from a class the facet never looked at (an array
   against a CGI genome read 15,869 such indels, all of them discordant). Its row says no more of the
   allele than its silence would: the allele stays one-sided, `absence = class_not_carried`,
   counted in a warning per class. The same holds both ways and for any class: an SNV against a
   facet cut to its indels. A facet whose classes were not counted (`variant_classes` null: a genotype
   table whose REF was not read, or read on no row) is unknown, not a facet that lacks the class, and
   its row is read as before. A table whose REF `resolve_ref` read has its classes counted (RM301), so
   the rule reaches a 23andMe-style export as it reaches the same calls written as a VCF. A facet that
   wrote no allele of any class (`[]`: a table of hom-ref rows, a VCF of `ALT .` rows; `class_gate`'s
   `no_variant_allele`) names no class it lacks either, and its row is read: a hom-ref row where the
   other facet calls a het SNV is a mismatch, not one-sided (audit 18).
   An array (`callset_type = array`, `callset.reads_per_probe`) is read per probe instead (RM303), and
   `class_gate` is not asked of its rows: each row probes its own allele, so a row is there for an
   allele only where the row's own class (`callset.row_class_expr`) is the allele's. The class is
   `indel` where `source_gt` keeps an `I`/`D` code (a hom-ref insertion probe, `DD`, is spelled as a
   one-base REF with no ALT, an SNV row's shape) or an ALT's length differs from REF's; a hom-ref row
   over a REF longer than a base is a deletion probe read `II`; any other row over a one-base REF is
   an SNV probe. A row whose class cannot be told (REF not read, no code) is there for every allele,
   as a facet's rows whose classes were not counted are read. Where the chip wrote rows at the
   position and none of the allele's class, the allele stays one-sided, `absence =
   class_not_carried`. A chip that carries one resolved non-REF indel no longer has its SNV probe row
   at an insertion's anchor read as zero copies of the insertion, and a chip whose `I`/`D` rows are
   all hom-ref has its deletion probe row read for the deletion it probes (zero copies), where the
   facet-level gate withheld it because the chip counted no indel.

An allele stated by several rows of one facet (`normalize` keeps rows that differ, charter 8) pairs
with each, counted in a warning.

**Genotypes are compared as copies of the allele** in `gt_alleles`, unordered: phase sets are per
facet and cannot be compared across facets, so `0|1` against `1|0` is a `match`. Copies count only
this allele, so a split file's `0` for another ALT (bcftools' default) and a `.` (vt, `normalize`)
read correctly: neither is this allele, and `.` is unknown.

Each side's genotype is read against its own row's REF and ALT, so a pair met by VRS id is read in the
row the id came from. A haplotype caller writes a haplotype as one multi-allelic row (REF `CGCCC`, ALT
`TGCCT,TGCCC`, GT `TGCCT/TGCCT`): its `TGCCC` trims to `C>T` and meets another facet's `C>T`, and each
`TGCCT` holds that change too, so counting only the spelling `TGCCC` would read zero copies, a
mismatch that is only representation (F21). A haplotype that is neither REF nor the ALT is therefore
read for the allele's change, both trimmed against REF (common prefix, then suffix):

- a change whose span does not meet the allele's span holds REF there: not a copy;
- of one length with REF and the ALT: a copy when its bases over the allele's span are the ALT's
  (`TGCCT` holds `C>T` at the first base; `CGCCT` does not);
- a length change against another length change or a substitution is another allele of the site
  (a deletion and an insertion of one repeat unit in one row, GT `1/2`): not a copy;
- anything else, a change of another length that also replaces bases over the allele's span, or a
  base other than ACGT there, cannot be read. Such a haplotype is never read as zero copies: it is
  open like a null one, and a pair left undecided by it is `unreadable`, counted in a warning.

The `site` pairing reads the other row the same way, against this allele's REF (the row has the same
REF span). The graded comparison counts copies by the same reading of each of the row's alleles, and
a row with an allele that cannot be read gives no distribution. `agreement`:

| Value | When |
|---|---|
| `match` | both fully called with the same copies; where the ploidies differ, each holds the allele on every haplotype or each on none (a haploid `1` against `1/1`) |
| `mismatch` | both fully called and the copies differ (of two ploidies: not both homozygous alike, so `1` against `0/1`); or with a null haplotype, the called ones already contradict (`1/.` against `0/0`, `1` against `0/.`) |
| `uncalled` | a haplotype is null on either side and the rest do not contradict; a whole no-call (`./.`) is the source saying it could not tell, never a mismatch |
| `unreadable` | a haplotype holds another allele of its row that cannot be read for this one (above) and the rest do not contradict: not decided, and not the source's no-call |
| `only_a`, `only_b` | only one facet states the allele and the other gave no single row to read against |

**Ploidy is a flag beside the agreement.** `ploidy_differs` is True where both genotypes were written
with different numbers of haplotypes, False where with the same, null where either side has no
genotype (a one-sided allele). Outside the PARs one caller writes a male's X call haploid (`1`) and
another diploid (`1/1`): both say every copy of X the person has holds the allele, so they agree, and
the difference is the writer's convention, which the flag keeps (F22). A haploid call against a
heterozygote disagrees: the haploid side says no copy lacks the allele. Rejected: an agreement value
of its own, which a rate over called alleles has to count as either agreeing or not, and which hid
the 1-against-`0/1` disagreements among the convention's matches.

**Graded where possible** (charter 7). Each row's vector, in VCF genotype order over its own
`source_alleles` (Decision 3), becomes a distribution over the copies of the allele: haploid when it
has one entry per allele, diploid when it has n(n+1)/2, summed over the genotypes with each number of
copies, so a multi-allelic row compares with a biallelic one. `p_same = Σ_k p_a(k) · p_b(k)` is the
probability the two facets hold the same number of copies, the facets' errors taken as independent.
Copies are compared as a share of the ploidy, so a haploid `k` meets a diploid `2k`, as the hard
comparison reads them: `p_same = p_a(0) p_b(0) + p_a(1) p_b(2)` for a haploid against a diploid row.
`basis` says what it rests on:

- `gl_flat_prior`: both rows carry likelihoods. Decision 3 forbids turning a likelihood into a
  posterior without a prior, so the prior is named: flat over the genotypes the vector lists
  (`p = 10^gl / Σ 10^gl`, in Float64). Preferred over `gp`: the likelihoods are the assay's evidence,
  and two facets' posteriors can share a population prior that makes them agree for reasons other
  than the reads.
- `gp`: both rows carry posteriors, renormalized to sum to 1 (they are rounded, F10).
- `hard`: anything else, `p_same` null. A likelihood is never compared with a posterior: they are
  different quantities. A vector with a null entry, a length that fits neither ploidy, or an allele
  list that does not hold the ALT exactly once is not used. A `site` pairing is `hard`: the other
  row's vector indexes other alleles.

Rejected: a distance in log space (no probability to read), and comparing the most likely genotypes
only, which is the hard comparison again.

**One-sided alleles** carry `absence`, what the silent facet says, checked in this order: one row there
over the allele's REF that was not read because the facet carries no allele of the class
(`class_not_carried`, above), a row there without the allele (`other_alleles`, also on `site`
pairings), a `ref` or `no_call` block over the
position (`ref_block`, `no_call_block`), else the facet's rule: `reference` when
`absence_is_reference(facet, variant_class)` is True, `unknown` otherwise and on a contig the facet
neither declared in its header nor wrote a row on. Never a negative (Decision 4). `absence` is null
where both facets state the allele. A one-sided allele stays one-sided whatever the absence says:
reading `reference` or a block as `0/0` would turn graded absence into a call.

**A block speaks for an allele over its whole REF span** (RM329). The span is `pos` to
`pos + len(REF) - 1`, the span `query`'s `carries` reads. A deletion or an MNV replaces every base of
its REF, so a `ref` block over its first bases says nothing of the bases after them: `ref_block` holds
only where every base of the span reads `ref`, each base read as the position is (the block
`nearest_block` picks over it), whether one block covers the span or several tile it (a gVCF cuts its
blocks where the GQ band changes). A `no_call` block over any base of the span reads `no_call_block`;
otherwise a base with no block over it reads `unknown`, whatever the facet's absence rule, since a
facet that wrote blocks there and stopped did not say the rest is reference. Counted in a warning.
`intervals.span_blocks` is the one rule, shared by `concordance` and `consensus`. A left-aligned
insertion's REF is its anchor base alone, so an insertion reads as before: a caller that called the
anchor base reference looked for an insertion there. An insertion written with a longer REF (not
trimmed) has its whole REF read like any other span. Measured by the pm on made-up gVCFs (facet `a`
`ACGTA>A`, facet `b` a `ref` block over the first two bases and `./.` or nothing over the rest):
before, `b`'s silence read `ref_block`, which the atlas counts as a one-sided reference, while `query`
already answered unknown. `query`'s `carries` reads the span by the same rule (RM339), and its
answers are what they were: it labels a span that blocks reach only in part `ref_block` with carried
unknown, and answers carried unknown for every allele but an SNV anyway. Two of its readings are its
own, facts over every block reaching the span mapped onto answers in `query._presence`: a `no_call`
block reaching any base of the span answers `no_call_block` even where the position rule picks a `ref`
block over that base (blocks that overlap, a lifted facet's), where `concordance` and `consensus` read
that base `ref`; and its `gq` is a block's only where one `ref` block covers the whole span by itself,
null over a span several blocks tile, where `consensus` grades by the weakest of them. `carries` reads
all three off the few blocks it already holds, with no polars pipeline (RM344): since a reaching
`no_call` block answers first, the span is read only where every block left is `ref`, and there the
block `span_blocks` picks over a base is a `ref` block wherever any block covers the base, so the
span's reading is the union of the blocks' intervals: `ref` over every base, `none` with no block
left, else `gap`. `tests/test_query.py` checks it against `span_blocks` on 400 seeded layouts. Asking
`span_blocks` of a span blocks reach in part or tile (RM339) made such a call about five times dearer:
on 298 synthetic deletions straddling two blocks of a gVCF, 189 and 208 ms a call (22 and 23 CPU ms)
against 37 and 40 ms (5.5 and 5.7 CPU ms) read off the list, the same as for deletions inside one block
(28 to 42 ms, 5.5 CPU ms), back to back on a machine at a load average near 180 (2026-12-25).

What the span reading costs (RM339, measured 2026-12-24): `concordance` of two public HG002 whole-genome
DeepVariant gVCFs on GRCh38 (pangenome-aware DeepVariant 1.11 with HPRC v2.1, 8.0M calls and 37.7M blocks,
against Complete Genomics DNBSEQ-T7, 6.5M calls and 39.1M blocks; their rows as RM322's load spilled them, under a facet
row read from each file's head) asked `span_blocks` of 232,774 alleles, 2.61M bases in all, in two calls
taking 64 s and 81 s in two runs, against 1,016 s and 1,067 s for the whole `concordance`: about 7%. The
same run with `span_blocks` stubbed to read every span `ref` took 798 s, but the 16-core machine ran at a
load average of 230 to 340 throughout (the runs at `nice 18`, polars getting 3 to 5 CPU-minutes per
14 to 21 wall minutes), so the wall-clock difference between runs is mostly noise, and the call's own time
is the figure. Peak memory showed no cost: 13.2 and 13.4 GB with the span reading, 15.3 GB without; the
peak is set elsewhere in `concordance`. The call in the shape `consensus` makes, carrying each block's likelihoods and
GQ to pick the weakest, took 175 s over the same alleles and blocks in the first run, and 119 and 106 s in a later one
whose plain call took 91 s: the grade adds about a quarter, not the doubling the first run suggested. Joining the
likelihoods onto the found blocks after `covering` instead of carrying them through its sort was built and measured in
that later run (133 and 109 s, the same answer) and dropped: the sort of every block was not where the time went.
Where it went (RM344, measured 2026-12-25 on a synthetic contig of 20 million blocks, 599,947 spans over 6.59 million
bases, CPU seconds since the machine ran at a load average near 200): the plain call 43 s, carrying GQ alone and
grading by it 47 s, carrying the likelihoods too 55 s, and grading by them 81 to 84 s, the likelihoods' phred being a
list evaluation read once for every base's block. The grade is now read once per block over a span, at its earliest
base (each picked block carries its row id through `covering`, and the picks are cut to one per span and block first):
67 and 65 s against 84 and 85 s for the same call, back to back in two rounds, the same answer, so the grade's share
fell from about 41 s to 23 s; peak memory 4.4 to 4.6 GB either way. What is left is carrying the likelihoods through `covering`, about 8 to 12 s; joining them after the pick by the
row id would read the column of every block again, as the join by coordinates above did.
On the HG002 pair (RM371, measured 2026-12-26 on `main` at 9786916, four threads, each call a process of its own and
alone among the builder's runs, the three shapes interleaved over three rounds): every hprc21 allele whose REF is
longer than a base, 657,188 spans over 5.05 million bases, read over cgt7_pdv's 39.1 million blocks on contigs 1 to
22, X and Y, as RM322's store holds them (read there at schema 0.0.28, migrated in memory), took 26.7 to 27.5 CPU
seconds plain, 39.4 to 40.3 graded in `consensus`'s shape and 40.0 to 40.4 with the N-way reading's least GQ beside
it: the grade adds about half, as on the synthetic contig, not the quarter RM339 measured before RM344 on
`concordance`'s 232,774 silent alleles. Most of those spans meet no block (492,370 read `none`); cut to the 135,411
spans `consensus` asks (2.15 million bases, a `ref` block over the first base), 24.1 to 24.9 s plain, 35.3 to 35.9
graded, 36.1 to 36.5 with the least GQ, again about half on top. The other way, cgt7_pdv's 637,114 spans (3.17
million bases) over hprc21's 37.7 million blocks: 23.4 to 23.9 s plain, 32.6 to 33.5 graded, 33.1 to 33.6 with the
least GQ, about 40%. The grade adds 1.4 to 2.1 GB to the call's peak (3.9 to 4.3 GB plain, 5.5 to 6.2 GB graded,
above 0.3 GB held), and the least GQ nothing measurable.

**The weakest block over the span grades it** (RM339). Where several `ref` blocks tile a span, the one
that states the least confidence in hom-ref grades the whole span, where the block over the first base
did: a span is as sure as its least sure base, and a gVCF cuts a block exactly where the GQ band drops.
"Least confidence" is read by the block rule (`block_grade`, "The block rule"): the GQ where the rule
grades by GQ, `-10·log10(1 − p_0)` of the likelihoods where it grades by them (the reading
`lower_of_gq_and_likelihoods` compares), so under the default the block whose likelihoods give hom-ref
the lowest phred is taken, its vector whole (never an elementwise least of several blocks' vectors,
which no block stated). A block lacking what the rule reads withholds the number over its bases, so the
span withholds it too and reads as a block lacking it does (reference asserted, unquantified), never
graded by the other blocks' numbers; ties go to the block over the earliest base. Only `consensus`
grades a block for an allele; `concordance`'s `ref_block` carries no grade, so it reads as before.
One block over the whole span, and an SNV's or an insertion's one base, grade as before.

**A probe-shaped block speaks for an SNV at its base only** (RM303). A GET-Evidence genome GFF lists
the hom-ref sites it reports one base each (`REF` rows, loaded as one-base `ref` blocks beside its
`SNP` rows): each is a reading of that base, as an array's SNV probe is, and says nothing of an
insertion anchored there, a deletion starting there or an MNV. A one-base `ref` block of a facet whose
blocks are probe-shaped (`callset.blocks_per_probe`: an array, or a format in
`callset.PROBE_BLOCK_FORMATS`, `get_evidence_gff` today) is read for an SNV allele as `ref_block` and
for any other allele as `class_not_carried`, counted in a warning per class; `consensus` reads it so
(silent), and `query`'s `carries` too (`PresenceBasis.CLASS_NOT_CARRIED`, carried unknown, since audit
19), which reads it over the asked span: an insertion, deletion or MNV that only such blocks reach. The GFF's callset type is
null (the format declares no read evidence), so the rule is the format's, not the type's. A caller's
blocks (a gVCF's, CGI's reference regions) are read for every class as before, whatever their
length and whatever the facet's classes or filter: a caller that called a base reference looked for
an insertion there too, and a gVCF cut to one class keeps blocks that are its true reference calls
for the class cut (a facet-wide block gate was built and rejected for that, and for withholding
every block of a gVCF with no variant row). A longer block of a probe-shaped facet is read as before.
Either kind speaks for an allele whose REF is longer than a base only over its whole REF span (RM329,
above): a caller's one-base block at a deletion's first base leaves the bases it deletes after it
unread, `unknown`.

**`sites`**, one row per allele either facet states, in canonical order (contig rank, `pos`, `ref`,
`alt`, then each facet's row order):

| Column | Dtype | Meaning |
|---|---|---|
| `chrom`, `pos`, `ref`, `alt` | `str`, `u32`, `str`, `str` | the allele as the facet stating it wrote it, `a` first |
| `variant_class` | `Enum` | `snv`, `mnv`, `indel` or `sv` (Decision 5's rule) |
| `vrs_allele_id` | `str` | either facet's id for the allele; null where neither minted one |
| `key` | `Enum` | `vrs`, `position`, `site`, `extent` (an SV pair), `breakend` (a pair of breakend adjacencies), `decomposed` (a symbolic `<DEL>`, `<DUP>` or `<INV>` met by another facet's breakends, below); null on a one-sided allele |
| `agreement` | `Enum` | above |
| `absence` | `Enum` | above; null where both facets state the allele |
| `basis` | `Enum` | `gl_flat_prior`, `gp`, `hard`; null on a one-sided allele |
| `p_same` | `f64` | null unless `basis` is graded |
| `a_pos`, `b_pos` | `u32` | where each facet wrote the allele (they differ for an indel met by VRS id); on a `site` pairing the other row's position; null on a silent side |
| `a_gt_alleles`, `b_gt_alleles` | `list[str]` | each facet's genotype (on a `site` pairing, the other row's) |
| `a_copies`, `b_copies` | `u8` | copies of the allele; null where a haplotype is uncalled or unreadable |
| `ploidy_differs` | `bool` | the two genotypes were written with different numbers of haplotypes; null on a one-sided allele |
| `a_filters`, `b_filters`, `a_gq`, `b_gq` | `list[str]`, `u16` | each row's FILTER and GQ, so a consumer can restrict to PASS |
| `sv_kind` | `str` | an SV allele's type as matched (below), `BND` for a breakend; on a `decomposed` pair the symbolic allele's type (`DEL`, `DUP`, `INV`), whichever side states it; null on a sequence allele |
| `b_alt` | `str` | on an `extent`, `breakend` or `decomposed` pair, `b`'s ALT as written (`<DUP>` beside `a`'s `<DUP:TANDEM>`); null otherwise |
| `a_end_pos`, `b_end_pos` | `u32` | an SV allele's `end_pos` on each side stating it (a breakend's own position); null on a sequence allele |
| `size_similarity`, `reciprocal_overlap` | `f64` | truvari's measures of an `extent` pair (below); `size_similarity` null where either size is unknown; null on a `breakend` or `decomposed` pair |
| `ci_needed` | `bool` | on an `extent`, `breakend` or `decomposed` pair, True where the two met only once CIPOS/CIEND widened them; null otherwise |
| `a_derived`, `b_derived` | `bool` | True where the row that side was read from is one `liftover` derived from a reference call (`evidence_basis = ref_block` on a `calls` row, RM355): the source caller's reference block or `0/0` record re-spelled against the target, not a variant call, so a match there is that reference call agreeing; False for the side's own record; null where the side has no row there. Counted in the warnings. The agreement is computed as for any row |

The last seven columns came with RM282 (2026-10-26), after the rest: added, nothing redefined. The
key `decomposed` came with it on 2026-11-05: a value added to `key`'s Enum, nothing redefined. The
frame is a measurement, not stored (`SCHEMA_VERSION` is unchanged); a consumer that matched on `key`'s
categories meets a new one.

**`summary`** (`summarize(sites)`) counts alleles per `(agreement, ploidy_differs, key, absence,
variant_class, sv_kind, basis)` with the mean `p_same`; its counts sum to the height of `sites`. Run it on a filtered `sites`
(PASS only, alleles either facet carries) to summarize that subset.

**`region`** keeps the alleles whose `pos` lies in one of its intervals: a frame with `chrom`, `pos`
and `end_pos`, 1-based and closed as `blocks` writes them (a BED's 0-based start is `pos - 1`), any
contig spelling. Both facets are cut before they meet, so an indel met by VRS id whose two spellings
straddle an edge counts on each side alone. RM279's atlas does not cut per stratum: it compares once
and places each allele in its strata ("A method-error atlas"). Rejected: carrying the region's own
columns (a stratum name) into `sites`, which overlapping strata would duplicate.

**Structural variants (RM282)** meet by type and extent, as truvari bench matches them (truvari 5.5,
MIT; its wiki page "bench", "Matching Parameters", and the code those defaults run:
`VariantParams.DEFAULTS` and `VariantRecord.var_match`, read 2026-10-26). A symbolic allele
(`<DEL>`, `<DUP:TANDEM>`, `<INV>`, `<INS>`, `<CNV>`, `<CN0>`) is not paired by VRS id or spelling,
since the frame withholds its id (`sv_no_vrs_model`) and two callers rarely write one END. The
thresholds are `SvMatching`'s, named and defaulted as truvari's:

| Parameter | Default | Rule |
|---|---|---|
| `refdist` | 500 | the two extents lie within this many bases: truvari's `overlaps(start - refdist, end + refdist, other start, other end)`, strict, so a call 500 bases past the other's end still meets it, 501 does not. Looser than the wiki's "within from the base call's start/end": the code is followed |
| `pctsize` | 0.7 | `min(size) / max(size)`; a zero size counts as one base, two zeros are equal (truvari's `sizesim`) |
| `pctovl` | 0.0 | shared bases over the longer extent (truvari's `reciprocal_overlap`), so 0.0 takes any pair within `refdist` |
| `typeignore` | False | True pairs across types (truvari's `--typeignore`) |

Coordinates: a call's extent is truvari's half-open `[pos - 1, end_pos)`, the anchor base and the
event, converted from the frame's 1-based closed positions in one place (`concordance._sv_side`).
Size is each side's own, as truvari's `var_size` takes it (truvari 5.5 `variant_record.py`, read
2026-12-05): the allele's stated length first (`svlen` at its ALT, 0.0.25), as truvari reads
`abs(SVLEN)`; else `end_pos - pos` for the types whose `end_pos` is the event's end (`<DEL>`, `<DUP>`,
`<INV>`, `<CNV>`, `<CNn>`), as `write_vcf` writes SVLEN; truvari's fallback where SVLEN is missing,
`end - start` on its half-open extent, is one base more. So a pair where one side states a length and
the other does not compares the stated length with the other's extent, as truvari does, and a
`<DEL>` whose SVLEN disagrees with its END is sized by the SVLEN. An `<INS>` has a size only where it
states one. Where the record has several ALTs, its `end_pos` is the site's, the largest of its
alleles' ends, while `svlen` is each ALT's own: truvari reads `SVLEN[0]` whatever the ALT, since it
expects one ALT per record. So `end_pos - pos` sizes an allele that states no SVLEN only where that
extent is the allele's own, by the rule `write_vcf` writes SVLEN from END by
(`writing.extent_is_each_alts_own`): the record has one length-type ALT, or its length-type ALTs are
copy-number alleles alone, or `<DEL>`, `<DUP>` and `<CNV>` beside FORMAT CN, which VCF 4.5 says share
one length. Elsewhere it has no size, met unsized and counted as an `<INS>` without SVLEN is (audit 19:
`POS=6000`, `<DEL>,<DUP>`, `END=6200`, `SVLEN=.,200` sized the `<DEL>` 200, its `<DUP>`'s length).
The rule reads the record whole, in `concordance._alleles` before its ALTs are taken one by one;
`normalize` leaves a symbolic multi-ALT record as written, so no row it writes holds one ALT of such a
record. Rejected: a column carrying the multi-ALT origin onto a split row, which no step that splits a
symbolic record needs. A row a source split itself (`split_signal` set, END copied to each row as
`bcftools norm -m-` does) is one ALT with its own END as far as the row says, and is read so, as
`write_vcf` reads it. The extent itself (`[pos - 1, end_pos)`, the reciprocal overlap) is still the
record's for each of its alleles.

What differs from truvari, each with its reason:

- **Type from the ALT, not SVTYPE.** truvari reads INFO `SVTYPE` first. The frame's `sv_type` is the
  record's claim, and DRAGEN's copy-number caller writes `SVTYPE=CNV` on both its `<DEL>` and its
  `<DUP>`, Canvas `LOH` on `<CN0>,<CN2>`: read first, it would pair a loss with a gain and never meet
  another caller's `<DEL>`. The type is the symbolic ALT's name before any `:`, so `<DUP:TANDEM>` is
  `DUP` (truvari also drops subtypes); a copy-number allele keeps its number (`CN0`), so a loss of
  both copies does not meet a loss of one.
- **No size where none is stated.** truvari takes SVLEN, else `end - start`. An `<INS>` that states
  no SVLEN (Manta's imprecise insertions: every one in both PGP-HMS Manta files), and any type whose
  `end_pos` is its anchor (Delly's `<TRA>`), has no size: where either side of a pair has none,
  `size_similarity` is null, the size threshold is not checked, and the pair is counted in a warning.
  truvari without SVLEN sizes an insertion by its `end - start`, one base, so any two insertions are
  equal in size (similarity 1) on no evidence. Such pairs meet by type and distance only, which is
  weaker than truvari's match with SVLEN. Two `<INS>` that both state SVLEN are sized by it under
  `pctsize` and scored by it in the pick, as truvari does (since 0.0.25; before, the frame kept no
  SVLEN and every `<INS>` pair met unsized).
- **No insertion inflated for the overlap.** truvari widens each insertion by half its size on either
  side before `reciprocal_overlap` (`boundaries(ins_inflate=True)`); here an insertion's extent stays
  its anchor, so under a `pctovl` above 0 two insertions meet only at one anchor. Under the default
  `pctovl` 0.0 the overlap gates nothing, but it enters the pick's score, so where several insertions
  lie near one, the pick can differ from truvari's. With a stated size the inflation could now be
  built; it is left for when a caller needs a `pctovl` above 0 or truvari's pick among insertions.
- **CIPOS and CIEND widen the distance test.** truvari reads them only for breakends (`bnd_match`,
  below). Here each call's extent is widened to the earliest its start and the latest its end can be: the
  start by `|CIPOS[0]|`, the end by `|CIEND[1]|`, or by `|CIPOS[1]|` where CIEND is missing (VCF 4.5:
  assume CIPOS; the frame leaves that to its consumer, which this is). Only the `refdist` test uses
  the widened extents; size and overlap use the stated ones. A `.` widens nothing,
  except that a `.` for the end's upper bound falls back to CIPOS's, as a missing CIEND does.
  `ci_needed` says when a pair met only by the widening.
- **No sequence similarity.** truvari's `pctseq` (0.7) runs only when both calls carry sequence; no
  symbolic allele carries one in the frame, so it is never run, as with `--pctseq 0`. A deletion
  written out base by base is an `indel`, compared allele by allele above, never against a symbolic
  call: matching across the two representations is not built.
- **A symbolic allele meets a breakend only once nothing of its own kind took it.** truvari's
  default `decompose` meets a `<DEL>`, `<DUP>` or `<INV>` with another caller's breakends, and here
  too ("Symbolic alleles against breakends", below), but after the pairs of one representation, not
  in one pick with them.
- **No size filter.** truvari leaves out calls under `sizemin` (50). A symbolic allele is an SV by
  its writer's statement whatever its length, and every one is compared.

**One pair per allele.** Each allele is taken at most once (truvari's `--pick single`): the passing
pairs are taken best first, by score (size similarity plus reciprocal overlap, truvari's TruScore
without its sequence term; a withheld size counts 0), then the nearer start, then the nearer end, then
each side's row order, which truvari leaves to its sort and is the tie-break that makes the pick
deterministic. A sequence allele stated twice keeps every pairing, since its pairing is identity; an
extent match is a judgement of nearness, and taking a call twice would count one event as two.

**Genotypes of a pair** compare as copies of each side's own ALT, with the agreement, ploidy flag and
graded `p_same` above. A haplotype holding another allele of its record (`<CN2>` beside `<CN0>`, GT
`1/2`) is not a copy: a symbolic allele has no bases for the sequence reading above to trim.

**A one-sided SV** reads the silent facet's SVs first: an SV of its own whose extent lies within
`refdist` of this one's (widened as above), of any type or size, makes `other_alleles`, and so does a
breakend of its own whose position window meets one this allele implies ("Symbolic alleles against
breakends", below). Otherwise the
facet's rule for the `sv` class (`absence_is_reference`): `reference` only for a whole-genome
callset without blocks that counted `sv` alleles and was not filtered to one class, `unknown`
otherwise. So an array, an exome, a small-variant WGS callset, a `.sv.` or `.cnv.` file (filtered to
SVs, so it says nothing even about its own class without `force`) leave an SV the other facet called
`unknown`, never `mismatch` and never `reference`. Blocks are not read: a block states the bases a
small-variant caller saw, and an SV's anchor base lies outside the event. The `site` reading of a
sequence allele is not done either: a row at the anchor says nothing about the event after it.

Measured 2026-10-26 on hu416394's Manta, Canvas and bcftools gVCF facets (one sequencing run;
aggregates only): Manta against Canvas meets no pair at the defaults, every Canvas allele being a
`<CNn>`; with `typeignore` 35 meet, 10 of them `<INS>` beside copy-number alleles, unsized. Against the
gVCF every SV is one-sided and `unknown`. Whether a copy-number allele should meet a `<DEL>` or `<DUP>`
as a loss or a gain is open (RM282).

**Breakends (RM282)** meet as truvari bench's `bnd_match` meets them (truvari 5.5, MIT;
`truvari/variant_record.py`, `VariantRecord.bnd_match`, `bnd_position` and `bnd_direction_strand`;
`truvari/comparisons.py`, `overlaps`; read from the 5.5.0 sdist 2026-10-26). An ALT is one of VCF
4.2-4.5's four forms, `t[p[`, `t]p]`, `]p]t` or `[p[t` (`t` the bases at POS, `p` the mate's
`contig:position`). Two breakend records meet when all of these hold:

1. **One contig**, and their positions' windows overlap strictly: each window is `pos - bnddist - c`
   to `pos + bnddist + c` (`SvMatching.bnddist`, truvari's default 100; `c` the record's
   `|CIPOS[1]|`), and truvari's `overlaps` is `max(starts) < min(ends)`. So two positions meet when
   they lie less than `2 * bnddist + ca + cb` apart: 199 bases apart at the default, not 200. As
   with `refdist` above, the code is followed, not the parameter's description ("Maximum allowed
   distance for breakend (BND) comparisons").
2. **The mates parsed from ALT lie on one contig**, their windows overlapping the same way, widened
   by `|CIEND[1]|`. With no CIEND the mate is widened by nothing: truvari does not fall back to CIPOS
   here, unlike the symbolic rule above.
3. **The same one of the four forms**: truvari's `(direction, strand)`, `[` or `]` and whether the
   bases come first, which is exactly the form.

Index 1 of CIPOS and CIEND, the upper offset, is truvari's as it runs: `bounds()` sets `key = 'CI' +
key` before `idx = 0 if key == 'POS' else 1`, so index 0 is never read. The code is followed, so a
lower offset alone (`CIPOS=-30,5`) widens by 5. `ci_needed` is True where a pair met only by the
widening. `bnddist` 0 meets only by an interval, as in truvari.

**The unit is the adjacency, not the record.** A junction is usually written twice, once from each
side (Manta's `MantaBND:…:0` and `:1`). Each record states two ends, a `(contig, position, side)`
each, the side being where the sequence that takes part in the join lies: left of POS for `t[p[`
and `t]p]`, right for `]p]t` and `[p[t`; right of `p` for `t[p[` and `[p[t`, left for the other two.
VCF's mate pairs (`t[p[` beside `]p]t`, `t]p]` beside `t]p]`, `[p[t` beside `[p[t`) state one pair
of ends. Records stating one pair of ends are one adjacency and one row. Records whose ends differ by
no more than their intervals are one adjacency too: each one's mate contig and side are the other's
own, and its mate position lies in the other's `[POS + CIPOS[0], POS + CIPOS[1]]`. Manta writes a
mate's POS at one end of the junction's microhomology, which CIPOS spans, and the ALT pointing at it
from the other record at the other end; on the PGP-HMS Manta files 448 of 3,350 and 342 of 1,228
records pair only that way, every one inside the interval and none ambiguous (F28). Only a
one-to-one pairing folds; a record that could be the mate of several stays alone, counted in a
warning. MATEID and EVENT are not read: the frame does not carry them (`dropped_fields`), and the
ends are what VCF requires mates to agree on. A record whose mate is missing (not written, cut by
`region`, on a contig the comparison leaves out) is its adjacency alone. An EVENT of several
adjacencies (an inversion's two) is several rows. An adjacency that joins an end to itself (a
foldback, `t]p]` pointing at its own POS) has both mates at one end; more records than its ends
hold are counted in a warning, as are mates whose genotypes differ.

Two adjacencies meet when any record of one meets any record of the other (truvari compares records,
and a pair of mates is two). The row shows the pair of records that met best, by truvari's score
`max(0, 1 - mean(|start distance|, |mate distance|) / (2 * bnddist))` times 100 (0 at `bnddist` 0),
then the nearer start and mate (its `MatchResult` order), then the record at the adjacency's first
end, so `a_pos` and `b_pos` lie on `chrom`. Each adjacency is taken once, best first (`--pick
single`), ties to each side's record order. Key `breakend`, `sv_kind` `BND`; `size_similarity` and
`reciprocal_overlap` are null, and `a_end_pos`/`b_end_pos` are the positions (a breakend's `end_pos`).
Genotypes compare as for symbolic alleles. A one-sided adjacency reads the silent facet's breakends
whose position window meets one of its records' (truvari's first test, any mate or form;
`other_alleles`; a breakend the other facet's symbolic `<DEL>`, `<DUP>` or `<INV>` implies counts,
below), else the facet's absence rule for `sv` on a contig it declared, at both ends. Another symbolic
SV of the other facet near a breakend (an `<INS>`, a `<CNV>`, which imply none) does not make
`other_alleles`.

What differs from truvari, each with its reason:

- **Mate contigs by canonical name.** truvari compares the ALT's contig text; here it is read with
  `canonical_chrom`, as `chrom` is, so Ensembl `2` and UCSC `chr2` are one contig, and a mate on a
  contig the two collections do not share is `contig_not_shared`. A mate in angle brackets
  (`C[<ctg1>:7[`, VCF 4.3 §5.4.2) is the exception: it names a contig of the `##assembly` file, not of
  the reference (§1.6.1), so it has no canonical name and is on neither collection. It is compared as
  truvari compares it, by its text as written (5.5's `bnd_position` reads `<ctg1>`, brackets and all,
  with `[^\[\]:]+`) and its position, on facets of one collection or of two, never `contig_not_shared`.
  Whether two facets' `<ctg1>` hold one sequence is not checked: their assembly files are not read.
  Left alone, such an adjacency reads `unknown`, never `reference`: a facet could state a join into
  another file's assembly contig only with that file, so its silence there says nothing (2026-10-26).
- **A contig name may hold `:`.** truvari's `[^\[\]:]+` refuses `HLA-A*01:01:01:01`; here the name
  runs to the last `:` before the digits.
- **Brackets must pair.** truvari reads `A[2:100]` as a right-direct join (it tests the first and last
  characters only); VCF has no such form, and it is `breakend_unparsed`.
- **Single breakends are counted, not dropped silently.** truvari's default `no_single_bnd` leaves
  `.A` and `A.` out of the comparison; here too, as `single_breakend` in `excluded`. A single
  breakend has no mate to compare, and truvari's `bnd_position` cannot read one either.
- **Adjacencies, not records.** truvari bench counts each record, so a mate pair met by a mate pair
  is two true positives; here it is one row.

Measured 2026-10-26 (aggregates only): hu416394's Manta file (GRCh38, 3,350 breakend records) holds
1,675 adjacencies and hu1C1368's (GRCh37, 1,228) 614; each against itself meets every adjacency
(`match`, none `ci_needed`). Against itself with the records at odd positions dropped, hu1C1368's
meets the 467 adjacencies that kept a record and leaves the 147 that kept none `only_a`, none
`only_b`. Manta against Canvas leaves all 1,675 `only_a`, `unknown`: Canvas writes no breakends. No
person here has two breakend facets, so no two callers' breakends were compared.

**Symbolic alleles against breakends (RM282, 2026-11-05)** meet as truvari bench's default
`decompose` meets them (truvari 5.5, MIT; `truvari/variant_record.py`, `VariantRecord.decompose`,
`cpx_match` and `match`; `truvari/bench.py`, `--no-decompose`; read from the v5.5.0 tag 2026-11-05).
One caller writes a deletion as `<DEL>`, another as the pair of breakends that joins its two ends: the
two describe one adjacency, and left apart they would count one event as an `only_a` and an `only_b`
row. A symbolic allele is turned into the breakend records it implies, each a copy of its record, and
those meet the other facet's breakend records by the rule above ("Breakends"). POS and END are the
frame's `pos` and `end_pos`, 1-based, as truvari's `pos` and `end` are:

| Type | Junctions | Records implied |
|---|---|---|
| `<DEL>` | POS joined to END + 1 | `t[END+1[` at POS, `]POS]t` at END + 1 |
| `<DUP>` (tandem) | END joined back to POS + 1 (the duplicated bases are POS + 1 to END) | `]END]t` at POS + 1, `t[POS+1[` at END |
| `<INV>` | POS to END and POS + 1 to END + 1, each reverse-complemented: two adjacencies | `t]END]` at POS, `[END+1[t` at POS + 1, `t]POS]` at END, `[POS+1[t` at END + 1 |

The inversion's four are VCF 4.3 section 5.4.3's own (`bnd_W`, `bnd_V`, `bnd_U`, `bnd_X` for `<INV>`
at 2:321681, END 421681); the deletion's are VCF 4.5's `DEL_split_bp_cn` (`delbp1`, and `delbp2` at
the POS its mate states, 5, where the spec prints 2); no spec writes a duplication as breakends, so
its records follow VCF 4.5's "the end of the duplicated region be adjacent to the start". The tests
pin each record to these coordinates (tests/test_concordance_decompose.py).

A symbolic allele and an adjacency meet when any record the allele implies meets any record of the
adjacency (truvari's `cpx_match` keeps the best of the implied records' matches). The row is the
symbolic allele's and the adjacency's, key `decomposed`: `sv_kind` is the symbolic allele's type
(`DEL`, `DUP`, `INV`) whichever facet states it, `alt` and `b_alt` are each side's ALT as written (a
breakend record's on its side), `a_pos`/`b_pos` the symbolic allele's POS and the breakend record that
met best (by truvari's score, then the nearer start and mate, then the implied record earlier in the
table, then the breakend record at its adjacency's first end), `size_similarity` and
`reciprocal_overlap` null, `ci_needed` as for breakends. Genotypes compare as for symbolic alleles,
each side's copies of its own ALT. Each symbolic allele and each adjacency is taken at most once, best
first (`--pick single`), ties to each side's record order.

A one-sided adjacency whose record's position window meets a record the other facet's symbolic
allele implies reads `other_alleles` (any mate or form, as with a real breakend), and a one-sided
symbolic allele one of whose implied records' window meets a breakend record of the other facet does
too. A symbolic allele that implies no breakend (an `<INS>`, a `<CNV>`, a `<CNn>`, or one of those
below that is not decomposed) is not near a breakend.

What differs from truvari, each with its reason:

- **One representation first, then decomposition.** truvari builds one match matrix over every call
  of a chunk and picks the best pairs from it, so a `<DEL>` that meets both another `<DEL>` and a
  breakend pair goes to whichever scores higher. Its scores are not comparable across the two: a
  symbolic pair's TruScore, `(seqsim + sizesim + ovlpct) / 3 * 100` with no sequence to compare, is at
  most 66.7, and a breakend match scores up to 100, so a `<DEL>` agreeing with another `<DEL>` in type,
  size and extent would go to a breakend near it instead. Here symbolic alleles meet symbolic ones and
  adjacencies meet adjacencies first, each as above; decomposition meets only what is left.
- **A record's own SVTYPE gates it, the ALT types it.** truvari decomposes what it reads as DEL, DUP or
  INV, reading INFO SVTYPE first. Here the type is the ALT's (above), and an allele is decomposed only
  where SVTYPE is absent or names the same type: DRAGEN's copy-number caller writes `<DEL>` and `<DUP>`
  with `SVTYPE=CNV`, an abundance claim with no junction (VCF 4.5's `SVCLAIM=D`), which truvari does not
  decompose either.
- **An abundance claim is not decomposed** (2026-11-07). VCF 4.5's `SVCLAIM` says what each allele
  claims (`sv_claim`): an allele claiming `D` only (copy number changed, no junction) implies no
  breakend and is not decomposed; `J` and `DJ` are. Each ALT goes by its own claim, so a record's
  `D` `<DEL>` beside its `J` `<DUP>` decomposes only the duplication. truvari 5.5 reads no SVCLAIM and
  would decompose a 4.5 `<DEL>` with `SVCLAIM=D` and no SVTYPE; here it is not, for the reason
  DRAGEN's `SVTYPE=CNV` is not.
- **A null claim is decomposed only where the facet predates SVCLAIM** (2026-11-07, audit 16). VCF
  4.4 added SVCLAIM ("Changes between VCFv4.4 and VCFv4.3") and 4.5 keeps it: a `<DEL>` or `<DUP>`
  (any subtype) must state one. Before 4.4 there was none, and a `<DEL>` or `<DUP>` implies both, as
  truvari decomposes it. So a null claim on a `<DEL>` or `<DUP>` decomposes when the facet's
  `vcf_version` is before 4.4 (or none) and its `dropped_fields` do not list INFO `SVCLAIM`. On a 4.4
  or later file (`.` or no SVCLAIM) it is unknown: not decomposed, counted as "claim unknown"; on a
  facet whose load left SVCLAIM out (a store migrated from 0.0.23) the claims were in the file and
  unread: not decomposed, counted as "claim not read", until the source is loaded again. An `<INV>`
  keeps its implicit J (the spec makes its claim optional, `.` equal to J), so a null claim on one
  decomposes on any facet. Rejected: decomposing every null claim as before (it turns a 4.5 `<DEL>`
  whose claim is missing into a junction nobody claimed), and reading a null claim on a 4.4 or later
  file as `DJ` (a value the file did not state).
- **An allele with no END is not decomposed**: no loader leaves a symbolic allele's `end_pos` null
  (without END or SVLEN it falls back to the REF span), but a frame built or edited elsewhere can, and
  such an allele has no junction to join POS to.
- **One warning, a count per reason.** When the other facet has breakends, the `<DEL>`, `<DUP>` and
  `<INV>` alleles not decomposed (an SVTYPE naming another type, an abundance claim, no END, a
  duplication subtype other than TANDEM, below, or a claim left unknown, above) are counted in one
  warning, each allele under the first reason that holds, in this order: the abundance claim, no END,
  the type or subtype, then the unknown claim (so it counts only alleles nothing else kept out). Before
  2026-11-07 the warning named only the type or subtype, and counted an allele without END under it.
- **Only a tandem duplication.** truvari assumes every DUP is tandem, subtypes dropped. Here `<DUP>`
  and `<DUP:TANDEM>` are decomposed and another subtype is not: VCF 4.5's `<DUP:DISPERSED>` puts its
  copy elsewhere, so its end is not joined to its start. `<DEL>` and `<INV>` of any subtype are.
- **An inversion is taken once.** truvari's `--pick single` matches a `<INV>` with one breakend record
  of the four another caller writes for it; here, with adjacencies as the unit, with one of the two
  adjacencies. The other is left one-sided, `other_alleles` (the inversion implies it). Rejected:
  taking an `<INV>` once per adjacency it implies, which would make one allele two rows and count its
  genotype twice.

Followed as truvari runs it:

- **Each implied record carries the symbolic record's intervals.** truvari's records are `copy()`s,
  so each widens its own position by the symbolic record's `|CIPOS[1]|` and its mate's by
  `|CIEND[1]|`, the records standing at END or END + 1 included, whose own position is the one CIEND
  speaks for and whose mate is the one CIPOS speaks for. A missing CIEND
  widens the mate by nothing, as for breakends (VCF 4.5's "assume CIPOS" is not applied, unlike the
  symbolic rule above).
- **No `bnddist` of its own.** The implied records meet under `SvMatching.bnddist`, as truvari's do.

Built on synthetic records only (tests/test_concordance_decompose.py), not measured on a real pair:
the one person here with two SV facets (hu416394) has Manta's, whose symbolic alleles and breakends
sit in one file, beside Canvas's copy-number alleles, which imply no breakend.

## A method-error atlas (RM279)

`method_atlas(pairs, regions)` (`just_vcf.atlas`) turns `concordance` over pairs of one person's
facets into rates per method and region (charter 8: a facet's reliability is stated by method and by
region). It returns one frame of counts and rates and never a per-site row: a consumer gets how often
DeepVariant and GATK disagree in homopolymers of 7 to 11 bases, not where. It is just-vcf's own shape
(charter 2; GA4GH has no model for it) and adds no column to `facets`, `calls` or `blocks`, so
`SCHEMA_VERSION` is unchanged.

**Regions** are a `RegionSet`: named classes of 1-based closed intervals on one assembly (`chrom`,
`pos`, `end_pos`, any contig spelling), each merged once when the set is built and reused for every
pair. `giab_stratifications(directory, assembly_label)` reads the GIAB v3.6 BEDs for GRCh37 or
GRCh38 found by file name under `directory`, and refuses a missing one by name rather than leaving
its class out:

| Class | GIAB v3.6 file (`GRCh38_…`) |
|---|---|
| `easy`, `difficult` | `notinalldifficultregions`, `alldifficultregions` |
| `low_mappability`, `segdups` | `lowmappabilityall`, `segdups` |
| `homopolymer_4to6`, `homopolymer_7to11`, `homopolymer_ge12` | `SimpleRepeat_homopolymer_<n>_slop5` |
| `tandem_repeat_le50bp`, `…_51to200bp`, `…_201to10000bp`, `…_ge10001bp` | `AllTandemRepeats_<n>_slop5` |
| `gc_lt25_or_gt65` | `gclt25orgt65_slop50` |
| `x_par`, `x_nonpar`, `y_nonpar` | `chrX_PAR`, `chrX_nonPAR`, `chrY_nonPAR` |

`all` is the class with no region: every allele the pair compared. Classes overlap (a homopolymer is
also `difficult`), so rows of one pair never sum across classes. A pair whose facets' `assembly_label`
is not the set's is refused: lift one first. A set's `digest` is the SHA-256 of its content (each
class's name and merged intervals, in name order), so two sets of one name and other intervals have
two digests, and the same intervals spelled `chr1` or `1` have one (RM334).

**One comparison per pair.** `concordance(a, b)` runs once and each allele is placed in every class
whose intervals hold its `pos` (the spelling of the facet that states it, `a` first). Cutting each
facet per class with `region=` would give the same counts except for an indel the two facets spelled
at different positions across an edge, which the cut splits into two one-sided alleles; placing keeps
it one paired allele. `by_contig=True` runs `concordance` per contig and sums the counts, the same
counts with one contig's sites in memory at a time. Rejected: `region=` per class, which repeats the
whole comparison for each of sixteen classes.

**The unit is a carried allele.** A row counts an allele when at least one side's genotype holds a
copy of it (its `gt_alleles` contain the ALT, an uncalled haplotype beside it included, or its
`copies` are above zero, where another ALT of a complex row holds the allele). An allele a
row states and no genotype carries (a DeepVariant `RefCall` `0/0`, a split row's `0` for its ALT,
`./.` on both sides) says nothing about either method's error and is left out of every count. Scope
`carried` counts all of them; `carried_pass` keeps those whose every stating row passed its filters
(FILTER `PASS`, or none written; a silent side has no row and passes). A sample-level filter
(`sample_filters`, FORMAT `FT`, where CGI writes `VQLOW`) is not read here: a confidence band's rate already
weighs such calls, and leaving them out would hide a method's weakest calls from its measurement (desk #102,
ended on this default 2026-11-22).

**An allele of a class one side carries none of is one-sided, never called by both** (RM299): against
an array export or a genome cut to its SNVs, an indel only the other side states is `only_a` or
`only_b` (`absence = class_not_carried` where the SNV side wrote a row at the indel's anchor), even
where that row's genotype would have read zero copies. In such a pair the class's
one-sided rate measures what the facet holds, not a method's error, and its discordance has no
alleles to rest on.

**The two sides are put in method order** (caller, then caller version, unknown first) and `only_a`
and `only_b` follow them, so a pair counts the same whichever facet comes first and pairs of the same
two methods pool.

**`atlas`**, one row per (`region_set`, `region_set_digest`, `assembly_label`, `counting_rules`,
`a_caller`, `a_caller_version`, `b_caller`, `b_caller_version`, `region_class`, `variant_class`,
`scope`, `contigs`, `a_band`, `b_band`), sorted by them (region classes in the table's order, contig
groups as `CONTIG_GROUPS` lists them below, bands in `CONFIDENCE_BANDS`' order after `all`). The
pooled rows have `a_band = b_band = all`, and every variant class but `sv` has one in every class and
every contig group the pair has a carried allele in, zero counts included.

**Keys that keep unlike counts apart** (RM334). `region_set_digest` is the set's `digest`, so two
region sets that share a name never pool into one row; `pool_counts` warns when one name carries two
digests. `counting_rules` is `atlas.COUNTING_RULES`, the version of the rules a count follows, raised
with any change to `concordance` or the atlas that changes what an allele counts as (2, RM355: an allele read from a
derived row is left out, `derived_left_out`). Counts written
before these columns pool with them null, as rows of their own. The version is guarded (RM347): a test pair holds a site
for every rule a count follows (match and mismatch, ploidy apart, uncalled, unreadable, one-sided and its reference
reading, a filtered `0/0`'s miss, a derived row left out, graded by likelihoods and by posteriors, banded, SNV, indel and
MNV, two contigs), and the digest of its counts through `concordance` and `pair_counts` is pinned per version
(`tests/test_atlas.py`, `RULE_DIGESTS`). A change to what an allele counts as fails there until `COUNTING_RULES` is
raised and the new digest added beside the old ones; a version's pin is never edited.

**Contig groups** (RM327). Each allele is counted on its contig (`COUNTS` has a `chrom` column, one
row per contig), and the atlas reports `contigs`: `autosomes` (1 to 22), `X`, `Y`, `MT` and `other`
(unplaced contigs, decoys), each its own row. X and Y are kept off the autosomes because a male's
haploid calls make their rates a difference of kind (docs/METHOD_ATLAS.md: on one pair X's SNV
discordance is 3.7% against 0.96% on the autosomes). Counts written before the column pool as a row
with `contigs` null. Beside them, one row per cell of the two sides' **confidence bands** where alleles
fall: each side's band is that of `genotype_evidence`'s `confidence` of its row at the allele (the
lowest where it wrote several rows at the position), `0-10`, `10-20`, `20-30`, `30-40`, `40-60`,
`60-100` or `100+` phred, `none` where the row states no confidence or the side wrote no row. A
side's bands, summed over the other's, give the pooled row. Counts written before the bands (no band
columns) pool as pooled rows. The cells say how often two methods disagree where each was sure and
where it was not, which a method's average spreads over all its rows (docs/CONSENSUS.md: fitted on
one PGP pair, a CGI row at 100 phred or more errs on 0.05% of SNVs, against CGI's 0.51% average):

| Column | Dtype | Meaning |
|---|---|---|
| `pairs` | `u32` | pairs pooled into the row |
| `alleles` | `u64` | carried alleles compared |
| `match`, `mismatch`, `uncalled`, `unreadable`, `only_a`, `only_b` | `u64` | `concordance`'s `agreement` per allele |
| `ploidy_differs` | `u64` | of `called_both`, the alleles whose two genotypes were written with different ploidies (`concordance`'s flag): counted apart, inside `match` or `mismatch` as they agree |
| `called_both` | `u64` | `match + mismatch`: both sides called a genotype |
| `discordant` | `u64` | `mismatch` |
| `discordance_rate`, `discordance_ci_low`, `discordance_ci_high` | `f64` | `discordant / called_both` and its 95% Wilson score interval |
| `discordance_block_n`, `discordance_block_ci_low`, `discordance_block_ci_high` | `f64` | the effective number of alleles behind the rate (the block jackknife, below) and the Wilson interval at it; null where withheld |
| `discordance_block_withheld` | `str` | why there is no block interval (`BLOCK_WITHHELD`): `not_autosomal`, `too_few_events`, `too_few_blocks`, `no_contigs`; null where it is given |
| `one_sided_rate`, `one_sided_ci_low`, `one_sided_ci_high` | `f64` | `(only_a + only_b) / alleles` and its interval |
| `one_sided_block_n`, `one_sided_block_ci_low`, `one_sided_block_ci_high`, `one_sided_block_withheld` | `f64`, `str` | the same for the one-sided rate |
| `one_sided_reference` | `u64` | one-sided alleles the silent side reads as reference (`absence` `reference` or `ref_block`): a stated disagreement, where the rest are silence |
| `derived_left_out` | `u64` | alleles either side read from a row `liftover` derived from a reference call (`concordance`'s `a_derived` or `b_derived`, RM355), left out of every other count of the row in both scopes: such a row restates its facet's reference block or `0/0` record, so no error of its method is measured there. Null where pooled counts include some made before the column (`counting_rules` 2) |
| `filtered_reference_miss` | `u64` | alleles one side carries on rows that pass, where the other side wrote a row that failed its filters and whose called genotype holds no copy (a filtered `0/0`). The same count in both scopes: inside `carried`'s counts, outside `carried_pass`'s, whose rule is unchanged. Null where pooled counts include some made before the column |
| `graded_gl`, `p_same_gl_mean` | `u64`, `f64` | alleles with `basis = gl_flat_prior` and their mean `p_same` |
| `graded_gp`, `p_same_gp_mean` | `u64`, `f64` | the same for `basis = gp` |

A rate whose denominator is zero is null, never zero (charter 9). `p_same` is pooled per basis: a mean
over likelihoods and posteriors together would compare the two (Decision 3). The interval is the
Wilson score interval without continuity correction (Newcombe 1998, method 3), which stays inside
[0, 1] and is not degenerate at zero discordant alleles; it measures sampling error over the alleles
compared, not the error of treating a few pairs as a method's whole behaviour, so `pairs` says how
far a row generalizes.

**The block interval** (RM327). The plain interval treats every allele as independent, and errors
cluster: on two public pairs the chromosomes' discordance rates spread 4 to 43 times as far as a
binomial at the same counts (docs/METHOD_ATLAS.md, "Do errors cluster by chromosome?"). The block
interval takes each autosome as a block weighted by its trials, pooled over the row's pairs, and runs
the delete-one-block jackknife (`weighted_block_jackknife`, Busing et al. 1999) on the rate. The
effective number of alleles is `p (1 - p)` over the jackknife's squared standard error, capped at the
trials so the interval is never narrower than the plain one, and the block interval is the Wilson
interval at it. Blocks the size of a chromosome hold any cluster shorter than a chromosome. It is
withheld, with its reason: on a row of X, Y, MT or other contigs (`not_autosomal`, they are no blocks);
at `MIN_BLOCK_EVENTS` (30) events or fewer, or 30 non-events or fewer (`too_few_events`: a simulation
found no interval reaching 95% coverage at about 30 clustered errors); on fewer than `MIN_BLOCKS` (10)
autosomes holding trials (`too_few_blocks`); on counts written before the contigs (`no_contigs`). It
is a 95% interval in name: simulated at 0.1% over 110,000 alleles a block (600 runs each), it held the
true rate 91 to 95% of the time on ten blocks and 93 to 97% on 22, with errors in clusters of 20, of 5
or independent, where the plain interval held 31 to 63% under clusters. The blocks pool the row's
pairs, each autosome summed over them, so one block holds that chromosome of several people. The
plain interval stays beside it, unchanged, so a reader sees what the clustering costs. Like the plain
one it is sampling error within the row's pairs: the spread between people is far larger (a
between-pair φ near 11,700 for one CGI key) and is not in it (desk #101). Rejected: one factor φ for
the whole atlas, since φ differs fourfold between two pairs on one cell and falls from SNVs to indels.

`pair_counts(a, b, regions)` returns one pair's counts (the `COUNTS` columns: the keys, `chrom`,
`pairs`, and the summed counts with `p_same_gl_sum`, `p_same_gp_sum`), one row per contig, and
`pool_counts(frames)` sums them per key and contig, computes the rates from the sums and the block
intervals from the per-contig sums; `method_atlas` is the two together. A pair with no carried allele
has no rows. Counts written per pair can be pooled later and in any grouping; `pairs` counts a frame
once per key however many contigs it has rows on. `scripts/method_atlas.py` builds an atlas from a
plan of pairs, skipping a pair `same_person` does not answer True for, and reuses a pair's saved counts
only where both facet ids, the region set's digest, the counting rules, the contigs and minting match
the sidecar beside them; otherwise it counts the pair again (RM334). docs/METHOD_ATLAS.md holds the
first one's headline rates.

## A consensus posterior (RM280)

`consensus(person, *, atlas, regions=None, prior="flat", …)` (`just_vcf.consensus`) reads every facet
of one person at the alleles they state and gives each allele a posterior over the copies of it the
person carries, weighing each facet by its method's error rate from a method-error atlas. The result is
one more facet (charter 5), derived from all of them: `relation = consensus` (Decision 12), one
`consensus` link from each parent, `derived_from` null. The parents' calls stay as they are, and each
row says how many facets supported its most probable genotype, contradicted it or were silent
(charter 8: the consensus resolves nothing away; it is a reading beside the others). The person chose
it after the atlas (Part 2 interview, E7). Its shape is just-vcf's own (charter 2): GA4GH has no
model for a cross-callset posterior. It adds no column to any frame, so `SCHEMA_VERSION` is unchanged.

**Parents.** A `Person` (refused when its check read two people, warned when not every pair read as
one) or `Loaded`s of one subject: two facets or more, none given twice, no consensus facet among
them, and no two whose lineages meet (each facet itself and every ancestor, through `links`' lineage
relations, `imputed_from` among them, and `derived_from`): a facet and its `normalize`d child are the
same reads twice, and so are two facets made from one ancestor not given itself (a chip's `normalize`d
facet beside an imputation stated from the chip, a normalize and a liftover of one file, two
imputations stated from one chip). The refusal names the nearest shared ancestor (merge audit 15:
only a parent made from another given one was refused). No `CONSENSUS_VERSION` change: a refusal
alters no consensus facet that is still made. Kin facets (a PGP merge's freeBayes and VarScan2)
are allowed. All on one assembly, by concordance's rule ("Concordance between two facets", "One
assembly"), the one check both run (`one_assembly.shared_contigs`, RM330): equal `ref_seqcol_digest`s
read every contig; parents read against several collections read only the contigs whose refget sequence
is one in every collection, with a warning counting them and one naming the contigs with calls left
out, and a primary contig whose sequence differs, or none shared, is `ReferenceMismatchError` with
concordance's message and its way out (lift first; for editions of one assembly at equal lengths, read
their REF against one collection). `reference=` names the store holding the collections, opened only
where they differ. Where any facet's REF was not read, one equal `assembly_label` stands for it with a
warning (charter 3), and the parents read are compared as above. Anything else is
`ReferenceMismatchError`: lift first. The consensus facet's `ref_seqcol_digest` is the parents' where
they share one and null where they differ ("The facet"): no one collection is the one its REF came from.
`CONSENSUS_VERSION` 10, where such parents were refused for their digests alone (all 78 pairs of GRCh38
editions in the pm's survey, 30 of them equal on every primary contig).

Parents whose callers state one library (`stated_library`, Decision 5) are two readings of the same
reads, not independent evidence, yet the posterior weighs them as independent: until a model for that
exists, a warning names them, one line per shared library with the count of its facets, `N facet(s)
share one stated library (k of M shared), …: <facet ids>` (RM324). Labels are compared exactly, as
recorded, so the warning agrees with the consensus row's `stated_library`. A label is the caller's own
and may name a person, so the line gives the library's ordinal among the shared ones, never the label,
the groups ordered by their first facet id. A parent stating no library is unknown, never independent:
where at least one parent states a library, one more line counts them, `U of N facet(s) state no
library`. Where none states one, every parent is unknown alike, as in any store of unstated facets, and
no line is given. Nothing is refused and no row changes, so `CONSENSUS_VERSION` stays.

**The unit is one ALT allele**, as in concordance and the atlas. A row is `(chrom, pos, REF, ALT)`
with REF as written, upper-cased, and its vector is over the copies of that ALT: 0, 1, 2 diploid, 0, 1
haploid. The rows are every sequence ALT a parent states in a row the consensus reads (it passed its
filters under `pass_only`, and it is graded or carries a genotype), on every contig. A multi-allelic
site gives one row per ALT, each a marginal: copies of this ALT against anything else. Alleles meet by
VRS id, by the N-way reading's rule ("An N-way reading", "The alleles"; `consensus._allele_sites`, the code
both run): a row's id is the one in its ALT's slot of `vrs_allele_ids`, a row with no id joins the allele whose
id a stated row of the same minimal spelling carries, else it is an allele of that spelling alone. Two parents that spell
one indel differently give one row, where each stating parent's row is read for it, and the row's `(pos, REF,
ALT)` is the least of the stating rows' minimal spellings (a padded `GA`→`GTA` is `G`→`GT`), over every row a
parent states, read or not, so a silent parent is read at the spelling the N-way reading reads it at; the rows
`consensus` reads decide which alleles are rows. `CONSENSUS_VERSION` 14 (RM361): indels met by spelling as written
until then, so an indel two parents spelled otherwise gave two rows, each with the other parent silent or reading
`other_span` (RM323 measured 0.7% and 1.2% of HG002 chr22's per-facet readings differing from the N-way reading's,
mostly `covered` and spelling). Where no parent carries ids (`mint_vrs_ids` not run), alleles meet by their
minimal spelling: a padded indel meets its trimmed spelling, two placements of one indel in a repeat do not; parents some of which carry ids are refused where one carrying none states an indel or an MNV, as the
N-way reading refuses them (RM361).

**What a facet says** about an allele, the first that applies:

| Reading | When | Its distribution over copies `q` |
|---|---|---|
| `stated` | a row states the allele | its vector (`genotype_evidence`'s `gl`, under a flat prior, or `gq`) summed by copies; else its genotype, a point mass. A `gp` row is read as its genotype unless `gp_as = likelihood`; an `hq` row (CGI's allele scores, a VCF's FORMAT HQ) has no vector and is read as its genotype, its confidence placing it in a band (`CONSENSUS_VERSION` 3; 4 for a VCF's HQ) |
| `site` | one row at the position over the same REF span, without the allele (a hom-ref record, another ALT), in a facet that carries the allele's class | zero copies, a point mass: its vector indexes other alleles |
| `ref_block` | a `ref` block covers the position, unless it is a one-base block of a facet whose blocks are probe-shaped and the allele is not an SNV (`class_not_carried`, silent, `CONSENSUS_VERSION` 9, RM303; concordance's rule above); of an allele whose REF is longer than a base, every base of the REF span reads `ref`, else the facet is silent, `no_call_block` where a `no_call` block is over a base of it, `unknown` where a base has no block (`CONSENSUS_VERSION` 11, RM329; concordance's rule above, "A block speaks for an allele over its whole REF span") | by `block_grade` (above, "The block rule"), of the block over the position, or of the weakest block over the REF span where several tile it (`CONSENSUS_VERSION` 12, RM339; "The weakest block over the span grades it", above): under the default, the block's likelihoods over `[REF, <*>]`, `<*>` read as this ALT; graded by its GQ, zero copies at `1 − 10^(−GQ/10)` and the rest spread evenly over the other copies, at the ploidy its likelihoods give, else the site's; lacking what the rule reads, zero copies |
| `absence` | nothing covers it and `absence_is_reference(facet, class, force=force)` is True on a contig the facet declared or wrote | zero copies |

`gq_on_reference` reaches a row stating the allele, as `genotype_evidence` grades it; it does not
reach a block, which `block_grade` alone grades (so the default reads a block with a GQ and no
likelihoods as zero copies, unquantified, whatever `gq_on_reference` says).

Silent otherwise, each kind counted in the warnings per facet: `filtered` (`pass_only` and the row
failed a filter), `no_call` (no haplotype called and no vector), `covered` (inside another record's
span, a deletion), `several_rows` and `other_span` (concordance's rule: such a row holds no allele of
this span), `ref_unstated` (the one row there has a source REF that states no base and spells a
sequence ALT, Decision 2: its genotype was spelled against the `N`), `class_not_carried` (below),
`no_call_block`, `unknown` (silence that says nothing: an array, a content filter, a class the facet
did not call), `ploidy_differs` (below).

**A row of a facet that carries no allele of the allele's class says nothing of it**
(`class_not_carried`, `CONSENSUS_VERSION` 6, RM300; concordance's rule since RM299): the class is not
among its `variant_classes`, or its `content_filter` cut it away, even where a residue of the class is
left (`callset.class_gate`'s `class_not_called` and `class_cut_by_filter`, the gates `absence_support`
reads its silence by). An array export with no indel row, or a genome cut to its SNVs, wrote an SNV
row at the base an insertion is anchored on; that row holds REF there whatever the insertion, so its
genotype would be a `site` vote of zero copies against the caller that saw it, from a class the facet
never looked at. The facet is silent on the allele instead, as its silence already was, and the same
holds for any class (an SNV at the anchor of an indel-only facet's row). A facet whose classes were
not counted (`variant_classes` null: a genotype table whose REF was not read, or read on no row) is
unknown, not a facet that lacks the class, and its row is read as `site` as before. A table whose REF
`resolve_ref` read has its classes counted (RM301), and the rule reaches it. A facet that wrote no
allele of any class (`[]`, `class_gate`'s `no_variant_allele`: a table of hom-ref rows) names no class
it lacks, and its row is read as `site`, a vote of zero copies (`CONSENSUS_VERSION` 7, audit 18). An
array is read per probe instead (`CONSENSUS_VERSION` 8, RM303; concordance's rule above): only its
rows of the allele's own class (`callset.row_class_expr`), or of a class that cannot be told, are
there for the allele, whatever classes the chip carries, and rows of other classes alone leave it
silent, `class_not_carried`. Its SNV probe row at an insertion's anchor no longer votes zero copies
of the insertion where the chip carries an indel elsewhere, and its hom-ref deletion probe row votes
zero copies of the deletion it probes where the chip counts no indel.

A row whose source REF states no base (`ref_check = unstated`) and which spells a sequence ALT
states no allele of the consensus (`CONSENSUS_VERSION` 5): `N` → `G` read beside the reference's `T`
would be `T` → `G`, an allele the source never wrote. It still counts as a row at its position, so
the facet there is `ref_unstated`, never `ref_block` or `absence`: a whole-genome facet's rule would
read zero copies at a position where it wrote a call it could not spell.

**Error rates** (`method_error_rates(atlas)`). The atlas states how often two methods disagree, not
which erred. With independent rare errors a pair's genotype disagreement `d = mismatch / (match +
mismatch)` is about the sum of its two methods' rates. A haploid call against the same allele's
diploid homozygote (a male X written two ways) is a `match` in the atlas since F22, so two conventions
are no genotype error; a haploid call against a het stays a mismatch, a real disagreement. A method's
`genotype_error` is `(d_xy + d_xz − d_yz) / 2` where it forms a triangle with two
partners also compared with each other (the same-reads set), averaged over its triangles and kept at
or below its lowest pair discordance (`triangle`); otherwise half of each pair's discordance, averaged
over its partners (`half_pair`). Its `silence_error` is the share of the alleles a partner carries
that it left one-sided, the lowest over its partners: an upper bound, since a partner's false calls
count against it too. No rate goes below the 95% Wilson upper bound of zero events in the alleles it
rests on. Rows of `scope` (`carried_pass`, or `carried` when `pass_only=False`) only, assemblies pooled.
These are the `confidence_band = all` rows of `METHOD_RATES`, from the pooled atlas rows only.

**Rates by confidence band** (`confidence_band` a band, `genotype_attribution = band`), from the
atlas's cells: per pair and class, each cell's discordance `d_ij` is fitted, weighted by its alleles,
as `e_x(i) + e_y(j)`, one rate per band of each side (least squares, by alternating means). One pair
fixes these rates only up to a constant moved from one side to the other, as it fixes the averages
only up to their split; the split taken is even in the cell where both sides are at their most
confident band holding `MIN_BAND_ALLELES` (1,000) alleles both called, the `half_pair` rule applied
where neither row's own confidence explains a disagreement. A band is given where it holds
`MIN_BAND_ALLELES` and both sides have two such bands (a side that states no confidence cannot be told
apart from its partner band by band); floored at the Wilson bound of its alleles; averaged over
partners. A band row carries the method's average silence rate. The `all` rate stays the pooled rule,
so a method's bands weighted by their alleles need not average to it. Rejected: one side's band less
its partner's average, which credits the partner with its unsure rows' errors at alleles where it
was sure (it put freeBayes's confident bands at the Wilson floor, about 4e-6); and the row's own
`1 - p` plus a method residual, which the PGP cells refute: CGI's rows at 20 to 30 phred state at
most 1% error and disagree with freeBayes on 5.4 and 6.8% of SNVs in the two pairs.

A facet takes, per region class and variant class, its caller's rates at its version (`method`),
else its caller's pooled over versions without self pairs (`caller`), else the stated default
(`default`): `default_rate=` when given, otherwise the worst rate any measured method has in that
class. An unmeasured method is taken as no better than the worst one measured, not as average. Every
row counts the facets that spoke with a default (`defaulted`), and `Consensus.rates` lists each
parent's rates and their basis. With `regions` (a `RegionSet`) an allele is weighted by the highest
rate among the classes holding its position, `all` where none does; without it, by `all`, with a
warning where the atlas carries rates in other region classes (the atlas holds class names, not their
intervals). A facet's band rates are its method's, else its caller's (`rate_basis`), never a
default: a band no atlas row measured is absent from `Consensus.rates`, and a row in it takes the
average. Among the classes holding an allele, a class without the row's band gives its average. A
facet weighted by band rates its caller was measured at in other versions is named in a warning: a
band's measured error belongs to the confidence scale of the facets it was measured on, and two
facets of one caller can write that scale differently (docs/CONSENSUS.md, freeBayes 0.9.15 against
0.9.20).

**The posterior.** A stated reading whose row's own confidence falls in a band its method has a rate
for gets that rate `e_b`, the measured share of such rows whose genotype was wrong: `L(top) = 1 − e_b`
for the copies its distribution `q` puts first (the fewer on a tie), and `e_b` shared among the other
copies in proportion to `(1 − e_b)·q(k) + e_b·(1 − q(k))/P`, which ranks them as `q` does and is never
zero. The band rate is the whole error of such a row, so the row's own `1 − p` is not added to it.
Any other reading (a site reading, a stated one without a measured band) gets the genotype error, a
block or an absence the silence error, and becomes the likelihood `L(k) = (1 − e)·q(k) + e·(1 −
q(k))/P` over `k = 0..P` copies: a genotype gets `1 − e` and spreads `e` evenly over the rest, and a
graded vector is tempered so that no facet says more than its method's measured error allows (a PL
of 3,000 against two facets that disagree is still one facet). The posterior is `prior(k) · ∏ L_f(k)`, normalized, in log
space in Float64; the prior is flat over the copies (`prior = "flat"`, the default) unless the caller
supplies a population prior (below). `P` is the ploidy most speaking readings state (diploid on a tie or where none states one); a reading of
another ploidy is silent (`ploidy_differs`). The facets are taken as independent: two callers on
the same reads are not, so where they agree the posterior is overconfident, and the atlas cannot
correct that.

**Sums, and a tie between copies** (RM387, `CONSENSUS_VERSION` 15). Every sum the posterior takes is the correctly
rounded sum of one site's own values (`math.fsum`: the float nearest their exact sum): a vector's entries into its
copies and its total, and an allele's readings' terms into each entry of its log posterior. Such a sum depends on the
values alone, never on their order, so it is the same whichever window, frame order or thread count reads the site.
Two numbers of copies tie where their log posteriors are the same float: their terms add to the same exact number
(one facet says none and another one, at one rate), or to exact numbers closer than the sum can carry (on RM322's HG002
chr22, a graded reference block whose likelihoods put a share on a het too small to show, its term one unit in the
last place off a hard call's, beside readings that split two against two). Until 15
they were `group_by` sums, which add in the order of the frame's rows: three facets saying none, one and two copies at
one rate tied or not by which facet came first by `facet_id`. On a tie the call is the fewer copies, and so is what a
facet says where its own distribution ties at the top (it then supports or contradicts the call by that): the
readings and the prior do not choose there, and a copy of the ALT is a claim the evidence has to make; it is also the
first genotype on a tie, as `genotype_index` takes it. Where the exact sums differ by more, the larger wins wherever
`gp` can write the difference; where it cannot, the written entries tie and the call is the fewer copies (RM388,
below). Rejected: the higher prior, which a flat prior cannot break and which a population prior has already weighed
into the tied entries; any fixed order of adding (the facets' `facet_id` order, or ascending values, RM387's first
build), the same in every window but still rounding a tie of unlike terms one way or the other (ascending called one
copy at 16 chr22 alleles that tie under the correctly rounded sum); a tolerance in log space, a threshold of its own
choosing that the evidence does not state. Measured against `CONSENSUS_VERSION` 14 on RM322's twelve HG002 facets
(docs/GRID_TRIALS.md, RM387): 72 of 117,887 calls moved on chr22 and 233 of 670,859 on chr1, every one a tie the
new sums read and the old broke, now the fewer copies; `confidence` moved beyond 1e-12 at 3 and 29 alleles, none past
1e-12 relative, none with its call.

**The call is `gp`'s own top** (RM388, `CONSENSUS_VERSION` 16). The most probable copies, which `gt`, `gt_alleles` and
the support's `copies` give, are the top of the posterior as `gp` writes it, in Float32, the fewer copies where two
entries round to one value; the votes and `confidence` are taken against that call. A reader taking `gp`'s top, the
first on a tie as `genotype_evidence` does, reads `gt` at every allele. Until 16 the call was the top of the Float64 log
posterior, and where two entries differed there by less than Float32 can write (about 3e-8 near a probability of a
half), `gp` tied them while `gt` called the more copies: at 100 of 117,887 chr22 alleles and 44 of 670,859 chr1 alleles
on RM371's minted HG002 cuts, each now the fewer copies. The rule is the tie rule above, read on the posterior the facet
states: the readings do not choose between copies its evidence cannot tell apart, and a copy of the ALT is a claim the
evidence has to make. Float32 is the resolution of the shape the facet is written in, not a threshold of the rule's own
choosing. The readings can state a finer lean (a PL of 120 states a share of 1e-12 exactly; the moved alleles' Float64
probabilities were 9e-16 to 2.5e-8 apart) and the log posterior carries it, but the facet cannot, and its call says what
the facet says. This reverses RM387's "however little, the larger wins" where the difference is below what `gp` writes.
Rejected: `gp` in Float64,
which retypes the `list[f32]` column every facet's `calls` share (Decision 3, `SCHEMA_VERSION`), a break of every
facet's shape and of the store for the consensus's last bits (it would have been total on these cuts, where the
Float64 probabilities' top was the call at every allele, though `exp` and the division can round two entries to one);
`gp` rounded so that its top is `gt` (the call's entry one Float32 step up, or the entries tied with it one step down:
each within a unit of its Float64 value at all 144 alleles), which moves no call but bends the written evidence toward
its summary, so that `gt` and `gp` agree by construction and `gp` no longer stands for the call it gives (charter 7:
the vector is the evidence); and leaving the two apart, so that two readers of one facet name two genotypes.
Measured in docs/GRID_TRIALS.md, RM388.

**A population prior** (`prior=AlleleFrequencyPrior(name=, assembly_label=, frequencies=)`, desk
#96). Which catalogue to use, and whether to use one, is the person's decision: nothing is downloaded
or packaged, and the default stays flat. The table (`ALLELE_FREQUENCIES`) is keyed as consensus rows
are, `chrom`, `pos`, `ref`, `alt` on the facets' assembly, with `alt_frequency` the population
frequency of that ALT; VRS ids are not used, since the table carries none. A row is joined at its own
spelling, the least minimal one (above, `CONSENSUS_VERSION` 14), so a table that spells an allele
otherwise (right-shifted in a repeat, or padded) does not meet it. On the way in contigs
are made canonical as the frames' are (`chr1` is `1`, `chrM` is `MT`) and REF and ALT upper-cased; a
missing column, a null, a `pos` below 1, a frequency outside [0, 1] (NaN included) or an allele named
twice is refused, never patched, and so is the name `flat` (the default's). A table on another
`assembly_label` than the facets' is refused (lift one first), as `regions` is. An allele the table
holds gets Hardy-Weinberg genotype priors over its row's ploidy from its frequency `f`: diploid
`(1 − f)², 2f(1 − f), f²`, haploid `1 − f, f`. That is the marginal of copies of this ALT against
anything else, so a multi-allelic site's rows each take their own ALT's frequency. Every other allele
keeps the flat prior, and `Consensus.support.prior` names which each row took. A frequency of 0 or 1
makes the genotypes it rules out impossible whatever the facets say (the confidence is then infinite):
a catalogue that lists an allele at 0 is a strong statement to multiply in. The warnings count the
alleles the table held, and say when it held none (most often a table on other contig names or
another assembly). With `gp_as = likelihood` a warning says the population prior then counts more than
once. The table's name and the `sha256` of its normalized CSV enter the `facet_id` and the facet's
`derivation_inputs` (`role = prior`); the flat prior adds nothing, so a default consensus keeps the id
it had.

**The facet.** `facets`: `caller = "just-vcf consensus"`, `caller_version = CONSENSUS_VERSION`, one
`merge` step in `method_steps`, `derivation_inputs` one `error_rates` entry whose `sha256` digests
`Consensus.rates` (and a `prior` entry under a population prior), `absence_means = unknown`, `variant_classes` counted from its rows, the parents'
`assembly_label`, `ref_seqcol_digest`, `resolve_version`, `callset_type` and `subject` where they share one,
and `resolve_inputs` a digest of every parent's REF state (its `facet_id`, `ref_seqcol_digest`,
`resolve_version` and `resolve_inputs`, in `facet_id` order). `facet_id`
digests the sorted parent ids, `CONSENSUS_VERSION`, the options and the rates. A parent keeps its id
when `resolve_ref` reads it, so the id does not change with the parents' REF states, and
`resolve_version` is null where they differ: `resolve_inputs` is what lets the durable store tell two
builds over parents in other states apart. Rejected: digesting the parents' states into the
`facet_id`, which would change the id of every consensus already made. `calls`, one row per
allele in canonical order: `alts = [alt]`, `source_alleles = [REF, ALT]`, `source_ref` the REF,
`ref` the same where a parent read it from the reference (charter 10), `ref_check = not_run`, `gp` the
posterior (VCF genotype order over `[REF, ALT]`), `gt` and `gt_alleles` its most probable genotype
as `gp` writes it (its top, the fewer copies on a tie, RM388), `evidence_basis = assay`, the rest null. `genotype_evidence` grades
every row `gp`. `blocks` is empty.

**`Consensus.support`**, one row per `calls` row in its order: `chrom`, `pos`, `ref`, `alt`,
`variant_class`, `ploidy`, `copies` (the most probable, `gt`'s), `confidence` (`-10·log10(1 − p)` of it from
the log-space posterior: `gp` is Float32 and rounds a remainder below about 1e-45 to zero, which
`genotype_evidence` then reads as infinite), `facets`, `supported`, `contradicted`, `silent` (they
sum to `facets`), `defaulted`, `gp_as_likelihood` and `banded` (the speaking facets read with a
default rate, with a posterior multiplied in, and with their row's band rate), `derived` (the speaking facets
read through a row `liftover` derived from a reference call, `evidence_basis = ref_block` on a `calls` row,
RM355: such a row restates the source's reference block or `0/0` record against the target, so it speaks with
its method's silence error, as that block would, never its genotype error or a band rate; `CONSENSUS_VERSION`
13), and `prior` (`flat`, or
the population prior's name where its table held the allele). A sidecar, not `calls` columns: Decision 6's columns hold what a
source states about a site, and these say how the consensus came about. Rejected: columns in `calls`,
which every other facet would carry null and which would bump `SCHEMA_VERSION`; and the
per-facet readings as rows, which copy the parents' calls into a second place. `readings` gives those
readings out on demand instead (RM323, "An N-way reading"): computed, spilled to the cache, never part of a
facet.

**A contig is read in windows** (RM386), as the N-way reading reads it ("An N-way reading"): each parent's graded rows
and blocks on the contig are written once to a working copy (a `work_copy` entry under the cache's `readings/`, its
files removed when the run ends), and the contig is read about `_WINDOW_READINGS` readings at a time, cut where no
record (below `_LONG_RECORD` positions) and no allele's stating rows cross the cut, a longer record handed to each
later window it reaches. A window's alleles, readings, posterior and tallies are the whole contig's over its
positions, so the calls, support, rates, facet row and warnings are those read whole at every window size; an allele stated by several rows in a window none of whose rows is read
is still counted on a contig with a read window, as it was. `calls` and `support` are held whole until the facet is
returned: the windows bound the reading, not the result (83 MB on chr1 over RM322's twelve HG002 facets, whose peak
fell from 14.1 GB to 1.5 GB). The posterior's divisions by a literal are products with its reciprocal (polars divides
a one-row column truly and a longer one by the reciprocal), and a vector's copies are divided by its total on the
site's own row (a total joined from a frame of one site is broadcast and divided by as a reciprocal), so a window of
one allele reads what the contig reads. Its sums are each site's own values, correctly rounded (above, "Sums, and a
tie between copies"), so the windows' facet is the whole contig's to the bit. Until `CONSENSUS_VERSION` 15 they were
`group_by` sums, whose order moved in the last bit with the frame's rows: on RM322's HG002 chr22 the windows'
`confidence` differed from the whole contig's at 25 of 117,887 alleles, within 3.7e-14 (docs/GRID_TRIALS.md, RM386).

The first check on a public genome is docs/CONSENSUS.md.

Rejected: a winner per site (charter 8); a joint posterior over a site's union of alleles, which the
parents' allele lists do not share and which no other just-vcf measurement uses; multiplying GP as a
likelihood by default (Decision 3: a posterior already holds its source's prior, which would count
once per facet); one rate for every reading, which would let a whole genome's silence (one-sided
rates of 1 to 30%, docs/METHOD_ATLAS.md) weigh like a stated genotype (0.05 to 3%).

## An N-way reading (RM323)

`readings(person, *, gq_on_reference=False, block_grade="likelihoods", force=False, reference=None)`
(`just_vcf.readings`) says what each facet of one person says at every allele any of them states, one row
per allele and facet. `concordance` compares two facets, so a grid of 39 cells is 741 runs; `consensus`
already reads every facet at every allele, per contig, and folds what it reads into a posterior. This
gives those readings out and weighs nothing: no winner is picked (charter 8), no state is folded into a
boolean (charter 7), and no atlas or rate is asked for. It is a measurement over N facets, not a facet: no
`facets` row, no link, nothing in the store; computed on demand and spilled to the cache. Its shape is
just-vcf's own (charter 2). No frame gains a column, so `SCHEMA_VERSION` is unchanged. The pm's grid
proposal (docs/proposals/PROPOSAL_FACET_GRID.md, item 3) and RM322's trials (docs/GRID_TRIALS.md) are where
it comes from.

**Parents** are taken as `consensus` takes them ("A consensus posterior", "Parents"): a `Person` or
`Loaded`s of one subject, two facets or more, on one assembly by the same rule (`reference=` where their
collections differ), no consensus facet. Facets whose lineages meet are read side by side with
`consensus`'s refusal as a warning, since nothing is weighed. Facets come in `facet_id` order.

**The alleles** are every sequence ALT any facet states in any row, filtered and `./.` rows included, as
`concordance` takes them (`consensus` takes only the alleles stated in rows it reads). They meet by VRS
id, as `concordance` meets them and, since RM361, `consensus` (one rule, `consensus._allele_sites`): a row's id is the one in its ALT's
slot of `vrs_allele_ids` (slot `k + 1`). A row with no id joins the allele whose id a row of the same
minimal spelling (below) carries, else it is an allele of that spelling alone, minted or not: trimming keeps
a spelling's VRS allele. Pairwise, `concordance` meets by id first
and spelling second, which is not transitive over N facets; this rule is what makes one grouping of
them. Where no facet carries an id, every allele meets by its minimal spelling, with a warning. **Facets some of which
carry ids are refused where one carrying none states an indel or an MNV** (RM361, before any contig is read,
naming those facets; `consensus` refuses them alike): its indel spelled otherwise than the minted facets spell
it would be two alleles, each read where the facet did not write it, and a `ref` block of it there reads
`reference` beside its own call. Until then they were read with a warning. A facet stating SNVs alone is read,
since a single base has one spelling and meets the minted rows' ids; ids withheld for some alleles of a minted
facet (charter 4) stay a warning, and a facet `mint_vrs_ids` ran on that had every id withheld (its
`vrs_errors` say so) is read as minted, since minting it again would change nothing. Rejected: minting the unminted facets inside the call, which needs their REF
read and the reference store holding their collection, writes a spill per facet and takes minutes per genome
in a call that only reads; the refusal names `mint_vrs_ids`, the step that does it once. An allele's own spelling, where a facet that does not state it is read,
is the least `(pos, REF, ALT)` of the rows stating it, each trimmed first to its minimal spelling (RM361,
`READINGS_VERSION` 3): a common suffix, then a common prefix, a base at a time while both alleles keep one, so
an indel keeps its anchor base. DRAGEN's padded `GA`→`GTA` is `G`→`GT`, a `CG`→`CGT` a base earlier is `G`→`GT`,
and a padded SNV `CA`→`TA` is the SNV `C`→`T`, its class `snv` (VRS reads them so; they carry one id). Until then
the least spelling as written decided it, so which facets were read could move another's reading: in three
synthetic cases (`tests/test_readings.py`), an insertion padded after its anchor, one padded a base before it
and a padded SNV, beside a facet `C` with a REF row at the anchor, `C` read `site` beside the plain spelling
and `other_span`, `unknown` (a base early) and `other_span` beside the padded spelling alone, so dropping the
facet that wrote the plain spelling moved `C`'s reading in all three, and adding the padded facet beside the
plain one moved it in the one where the padded spelling sorts first (`site` to `unknown`), measured on the code
before the trim; trimmed, none moves. A fourth case is the remainder: trimming shifts no
base across a repeat, which needs the contig's sequence, so an allele written only at the right end of a repeat
is read there, and a facet that adds the left-aligned spelling moves the reading to the left (pinned there:
`ref_block` to `no_call_block` where `C`'s blocks differ). Callers left-align, so the remainder needs a facet
that does not, beside one that does. Counted on RM322's HG002 facets (RM371, docs/GRID_TRIALS.md): 104 of chr1's
1,766,498 alleles are still stated at two places of a repeat after the trim, and reading each at its other spelling
moved a silent facet's reading in 72 of them (295 cells of 1,248); on chr22, 36 such alleles of 388,501, 24 of them
moved. Rejected for now: reading at the allele's VRS-justified span, which needs
the reference store open inside `readings` and each contig's sequence in memory (248 MB for chr1) to place
every indel again, as `mint_vrs_ids` already did. `concordance(A, C)` reads a silent `C` at `A`'s own
spelling, so where `A` spells an allele otherwise than the allele's own spelling, the pair `(A, C)` can read `C`
otherwise: at another position of a repeat, or over a REF of another length (`site` against `other_alleles`),
or a block covers one span and not the other. Measured on RM322's HG002 chr22 (docs/GRID_TRIALS.md) before the
trim: 20 of 198,377 sites of DeepVariant 1.0 against DeepTrio 1.10, 106 of 205,599 of DRAGEN's graph run (which
pads many SNVs and insertions with a REF base) against DeepTrio. With the trim, `concordance(DRAGEN, C)` still
reads `C` at DRAGEN's padded spelling where the N-way reading now reads the minimal one.

**Each facet is read** by `consensus`'s rule (`consensus._readings`, the code both run), reported as
`reading` (`ReadingKind`): `stated` (a row states the allele), `site` (its one row at the position over
the same REF span), `ref_block` (a `ref` block over the position and, of a REF longer than a base, over
every base of it, RM329), `absence` (no row and no block, its silence reference by
`absence_is_reference`), or why it says nothing: `covered` (inside another record of it, a deletion),
`several_rows`, `other_span`, `ref_unstated`, `class_not_carried`, `no_call_block`, `unknown`. A filtered
row is read as any other: its filter is a state, never a reason to drop its genotype. The genotype of the
row read is read for copies of the allele as `concordance` reads it (`_holds`): a haplotype holds the
allele's change, does not, is null, or cannot be read (another allele of its row, of another length, over
the allele's span, F21).

**The state** (`ReadingState`), from the reading and the genotype, its inputs kept in the row:

| State | When |
|---|---|
| `filtered` | a `stated` or `site` row that failed a filter (`PASS` or `.` pass), whatever its genotype; or `covered` by a record that failed one |
| `carries` | the genotype read holds the allele on one haplotype or more (`1/.` included) |
| `unreadable` | no haplotype holds it, one cannot be read |
| `no_call` | no haplotype holds it and one is null, or there is no genotype; or `no_call_block`; or `covered` by a passing record with a haplotype uncalled |
| `reference` | every haplotype is REF; or `ref_block`, at whatever confidence the block states; or `absence`; or `covered` by a passing call of REF over the allele's whole REF span |
| `other` | fully called, no copy, a haplotype not REF (another ALT of the site); or `several_rows`, `other_span`, `ref_unstated`; or `covered` by a passing call holding another allele (a deletion held) |
| `not_looked` | `class_not_carried`, `unknown`; or `covered` by a passing call of REF over part of the allele's REF span only |

**A `covered` allele is in the state of the record it lies inside** (RM361, `READINGS_VERSION` 2; it read
`other` whatever covered it before). RM323 met 1,323 and 2,370 `covered` readings in two pairs on HG002
chr22; the record over an allele can be a filtered candidate (DeepVariant's `RefCall`, `0/0` or `./.`) or a
no-call as well as a deletion held, so "called something else" was not always true. The record is read as a row is: one that failed a
filter gives `filtered`, whatever its genotype; a passing one holding an allele other than its REF on a
haplotype gives `other` (`1/.` included: it called another allele, whatever the other haplotype holds); a
passing one with a haplotype uncalled and none holding an allele gives `no_call`; a passing call of REF on
every haplotype gives `reference` where its span holds the allele's whole REF span, as a `ref` block over it
does, and `not_looked` where it holds part of it only (it says nothing of the rest, as a block over part of a
span says nothing, RM329). Where several records cover the allele, a passing one answers before a filtered
one, and among the passing ones an allele held, then a call of REF, then a no-call; then the first in file
order. One asymmetry stays, `other_span`'s: a passing `0/0` record at the allele's own position over another
REF span reads `other` (concordance's rule: such a row holds no allele of this span), where the same record a
base earlier, covering the allele, reads `reference`. The record's position, genotype,
filters and grade are given (`facet_pos`, `gt_alleles`, `filters`, `grade_basis`, `confidence`), and
`copies` stays null: its genotype is of its own allele. The `reading` stays `covered`, and `consensus` stays
silent there as before (its `_readings` gives the state only to the N-way reading), so no consensus row
changes. Rejected: new reading kinds per covering record (`covered_filtered`, …), which would add four names
to what `consensus`'s silence counts and `concordance`'s agreement maps, for what the state already says.

The row (`READINGS`): the allele (`chrom`, `pos`, `ref` upper-cased, `alt`, `variant_class`,
`vrs_allele_id`), `facet_id`, `state`, `reading`; where the facet wrote it (`facet_pos`, and of a stated
row its own `facet_ref`, `facet_alt`); the row read's `gt_alleles` and `filters`; `copies` (the haplotypes
holding the allele, null where one is null or unreadable, and null for a block or an absence, which hold
no genotype; as `concordance`'s `a_copies`); `ploidy`; `grade_basis` and `confidence` (a row as
`genotype_evidence` grades it; a `ref` block by the block rule, a phred of hom-ref, the weakest block's over
a REF span, RM339; an absence `absent_reference` with no number); `copy_probabilities`, the distribution
over 0..ploidy copies where the reading states one (a row's likelihoods or posterior, a block's
likelihoods or its GQ spread at a known ploidy); `block_gq`, the GQ of the `ref` block read, and over a
longer REF span the least GQ of the blocks over its bases, which need not be the block `confidence` grades by
(the weakest by the block rule; under the default, by its likelihoods); `derived`, True where the row read
(`stated` or `site`) is one `liftover` derived from a reference call (`DERIVED_EVIDENCE`, RM355), which `consensus`
reads with its method's silence error, False for the facet's own record, null for a block, an absence or no row.
Canonical order: contig, `pos`, `ref`, `alt`, then the facets in `facet_id` order.

**A `ref` block of GQ 0 reads `reference`**, with `block_gq` 0 and its grade (decided for RM323, 2026-12-24).
RM322 found DRAGEN covers the bases a deletion removes with such blocks where DeepVariant writes a no-call.
A GQ of 0 is the block's own number for no confidence, a quantified 0, never a null; the block's genotype
says reference. Remapping it to `no_call` would be a threshold over the grade that `concordance` and
`consensus` do not apply (both read `ref_block` at any GQ; RM339 grades it by the weakest block), so the
N-way rows would no longer agree with them; whether RM329's rule should withhold a reading at GQ 0 is a
rule change to both, left to the lead. Each facet's count of such readings is a warning, and `block_gq`
sets them apart in the rows; a pattern counts them as `reference`.

**The frame is spilled** to `readings/<key>/` under the cache (kind `readings_spill`, "The cache under the
lazy frames"), in parts of up to `SPILL_PART_ROWS` rows of consecutive windows (one window over the bound is a part
of its own), written as each window is read and dropped; `Readings.rows` scans the parts, in canonical order with
no sort. **A contig is read in windows of positions** (RM385, F46), never whole: each facet's rows on it are graded
once and written with its blocks there to a working copy in the spill's stage, and a window, about
`_WINDOW_READINGS` (500,000) readings, reads the rows that start in it and the blocks that overlap it. A cut falls
only where no record of any facet starts before it and reaches it (to the further of `end_pos` and the REF's last
base, so a `covered` allele and a REF span read over blocks stay in one window) and no VRS id's stating rows lie on
both sides (an allele written at two places of a repeat keeps its least spelling). Each window's rows are the whole
contig's rows over its positions, in their order, so the windows change no row: on RM322's twelve HG002 facets the
frame, summary, pairs and warnings equal those read whole, and the peak on chr1 fell from 29.0 GB to 1.7 GB
(docs/GRID_TRIALS.md, RM385). The working copy is the run's transient disk cost (1.2 GB on chr1). **A record spanning
more than `_LONG_RECORD` (1,000) positions holds back no cut inside it** (RM386): a structural deletion in `calls`,
or a long deletion spelled out, made its window as long as itself. It holds a cut back only to the last position an
allele it states can be spelled at (`pos` plus the shorter of its REF and its longest ALT, less one: trimming moves an
allele no further), for its own span and its VRS id's, so every allele stays in its stating rows' window, at a
position there, in the contig's order. Each later window it reaches gets it as a record to be read by, never to state:
a facet whose deletion covers an allele there reads `covered` from it, and no allele, support or pair is counted
twice. The window it starts in reads blocks to the end of the REF spans starting in it, so a facet silent on the
deletion reads its whole span over its blocks. A long deletion-insertion or MNV, whose allele could be spelled
anywhere along it, still holds back every cut it spans. The windows (`just_vcf.contig_windows`) are `consensus`'s too
("A consensus posterior").
Rejected: writing each facet's readings as read and joining them on the sites at the end, which leaves the graded
rows and the final join linear in the contig and moves the sort into the spill's reader. `<key>` digests
the facets' ids and the options; each run writes the frame again and names the generation by its bytes, as
`load` does, since a filtered `Loaded` keeps its facet's id. The manifest lists every parent's root source,
so `clear_cache(source=...)` given any of them removes the entry. Rejected: keying the result by the facet
ids and versions alone, which would hand a filtered parent's reading the whole facet's rows.

**Summaries.** `summarize_readings(readings, by=SUMMARY_BY)` counts alleles per agreement pattern
(`READING_PATTERNS`): per allele, one entry per group of facets (`reading_groups`: the facets grouped by the
`by` columns, in order of their values, nulls last), each the states of the group's facets as `state=count`
in `ReadingState` order (`carries=2,reference=1`). `Readings.summary` groups by `SUMMARY_BY`, the stated
library, the stated route and the caller (RM320); a null is a value of its own, so the facets that state
nothing are one group. `by=("facet_id",)` gives every facet its own entry. It reads the spill in Polars'
streaming engine, every aggregation a sum (polars 1.44 runs a sorted or list aggregation in memory).

**Facets that share reads.** `consensus`'s RM324 lines name facets of one stated library, and count those
that state none where some do; here one more line says when none states one. A library is a label the
caller may make identifying, so no line prints one. Two facets of one run (RM322: a DeepTrio gVCF and its
own VCF, neither stating a library) are told by their rows: `Readings.pairs` (`READING_PAIRS`) counts, for
every pair, the alleles both state, those only one states, and of those both state how many have the same
`copies`; a pair that states the same alleles with the same copies throughout is warned of by facet id and
named in `Readings.facets.reads_alike`. Nothing is refused or weighed differently.

**Its test is `concordance`.** On every pair of a synthetic set covering every state, each `concordance`
site is matched by VRS id with the two facets' rows: a pair both state agrees in `reading` (`stated`) and
`copies`, and the agreement follows from the copies; a pair met by `site` reads `site` with its copies; a
one-sided allele's silent facet maps to `concordance`'s `absence` (`ref_block`, `no_call_block`,
`absence` as `reference`, `unknown`, `class_not_carried`, and `several_rows`, `other_span`, `ref_unstated`
as `other_alleles`); and the alleles either facet states are exactly the pair's sites. Two rules differ
and are pinned there: `covered` is `consensus`'s own (`concordance` reads a position inside a facet's record
by its blocks and its absence rule); and the spelling a silent facet is read at (above), which the synthetic set
keeps from mattering. A third: a facet stating one allele in several rows is read by its first, where
`concordance` keeps every pairing (a warning counts them). The control meets alleles by spelling, as
`consensus` did before RM361, and fails on exactly the alleles two facets spell differently.

**`consensus` agrees with it** (RM361, `CONSENSUS_VERSION` 14): on synthetic facets whose every stated row
`consensus` reads, with an indel spelled left-aligned, at the right end of a repeat and padded, the two have the
same alleles at the same spellings, and the same facets speak (`stated`, `site`, `ref_block`, `absence`) and stay
silent at each. Meeting by spelling, in either of them, breaks exactly those indels (`tests/test_readings.py`).

On RM322's HG002 chr22, three
pairs read 598,415 `concordance` sites: the one-run pair (a DeepTrio gVCF against its own VCF) agreed on all
194,439; the other two on all but `covered` (1,323 and 2,370) and the spelling cases above, plus 6 alleles
DeepVariant 1.0 states in two rows.

Rejected: per-facet rows inside `consensus`'s result, which RM280 rejected as a second copy of the parents'
calls; here they are the answer asked for, and not kept. Building them from `concordance` pairs: a pair of
whole genomes held 11.6 to 23.4 GB (F42), and one `consensus` pass over ten facets 7.6 GB.

## The PCA path's uncertainty: a leave-one-chromosome-out jackknife (RM5)

`infer_ancestry` (`method = pca_knn`) projects a facet onto a reference PCA by OADP, votes among the k
nearest reference samples and fits centroid proportions. Since RM346 (S11) the projection reads the sites the
facet read alone (`pca.project_dosage`): the reference's SVD is recomputed on those sites from the panel's
stored factors, as a replicate's is below, and a site the facet did not read is in neither the SVD nor the
target. FRAPOSA's projection set an unread site to the panel's mean instead, which keeps the full SVD while
the target carries only the read sites' share of its signal, so a facet was pulled toward the panel's
centre in proportion to the sites it missed: on `hgdp_1kg`, with real people held out, just-dna-lite
measured exact-population accuracy 0.80, 0.53, 0.23 and 0.12 at 0, 20, 40 and 60 % of sites removed at
random, against 0.79, 0.78 and 0.77 on the read sites alone. Its vote and margin say how the neighbours
split, not how much the placement rests on the sites read. A site bootstrap as `prive_qp` runs does not
carry over: Privé's projection is a sum over sites, so a resample is a reweighted sum, while OADP
augments an SVD and fits a Procrustes transform, which a reweighting does not reach. Since 2026-11-06
the PCA path reports a **weighted delete-one-block jackknife** (the lead's call), computed, not stored.

- **Blocks: the autosomes the facet and the panel share**, each with at least one site read
  (observed or absent read as reference); a chromosome with panel sites but none read is no block.
  Whole chromosomes, so linkage inside one is never taken for independent sites. Sites off the
  autosomes (X, a panel's other contigs) stay in every replicate. The replicates run in the canonical
  contig order (`CONTIG_RANK`), never the panel's row order.
- **Each replicate** leaves one autosome out, every panel site on it, and projects the facet again on
  the sites it read on the rest (RM346; until then a replicate kept every site off its chromosome, read
  or not, an unread one at the panel's mean): a replicate is the facet placed as though it had never
  read that chromosome. Recomputed per replicate: the reference's SVD on the kept sites, from the panel's stored
  rank-`dim_online` factors (the panel holds `U diag(s) V^T`, not the genotypes: the eigendecomposition
  of `diag(s) U_kept^T U_kept diag(s)` gives the kept sites' singular values, orthonormal loadings and
  sample eigenvectors), then OADP's online augmentation with the facet and its Procrustes fit. Not
  recomputed: each site's mean and standard deviation (per-site quantities, so the facet is
  standardised once), and the Procrustes target, which stays the full panel's reference PCs, so every
  replicate lands in the full projection's frame and is voted against the same reference coordinates;
  the fit's scale takes up the kept sites' smaller singular values. Handing OADP the kept sites'
  loadings beside the full singular values was rejected: the loadings lose norm with the sites and the
  singular values do not, which shrinks every replicate toward the panel's centre.
- **Standard errors** by the weighted block jackknife of Busing, Meijer and van der Leeden (1999,
  "Delete-m jackknife for unequal m", Statistics and Computing 9, 3-8), as ADMIXTOOLS uses it, each
  block weighted by its count of sites read (`just_vcf.jackknife`): with `n` sites over `g` blocks,
  `h_j = n / m_j`, pseudo-values `h_j θ - (h_j - 1) θ_-j`, variance
  `(1/g) Σ (pseudo-value - θ_J)² / (h_j - 1)`.
- **Fields** on `AncestryEstimate`, all optional and null by default: `pc_errors` (the standard error of
  each of `pc_coords`), `vote_stability` (the share of replicates whose vote names `estimate`),
  `proportion_errors` (over the unrounded centroid proportions; the field Privé's bootstrap already
  filled), `error_method` (`ERROR_METHODS`: `chromosome_jackknife`, or `block_bootstrap` on `prive_qp`),
  `n_jackknife_blocks`, and `jackknife_reason` (`JACKKNIFE_REASONS`) on an answered estimate that
  carries none. Null where the jackknife did not run, never 0.
- **The minimum: five blocks** (`MIN_JACKKNIFE_BLOCKS`). A jackknife over g blocks estimates its
  variance with about g - 1 degrees of freedom, so its standard error is itself uncertain by about
  `1 / sqrt(2 (g - 1))`: 0.35 at five, 0.5 at three. Below five the uncertainty is withheld
  (`jackknife_reason = too_few_blocks`, the blocks found still counted). A genome or an array covers
  all 22 autosomes. A choice, not a calibration.
- **More kept sites than online loadings** (2026-11-07, audit 16). A replicate keeps the sites read
  off its chromosome (every panel site there, read or not, until RM346), and OADP augments the kept
  sites' `dim_online` loadings with the target. When a replicate keeps p sites and p is no more than `dim_online`, those loadings span all of
  R^p, the target has no residual outside them, and the augmentation divided 0 by 0 (or normalised
  rounding noise into a direction): the replicate, and the standard errors after it, meant nothing. So
  the jackknife is withheld (`jackknife_reason = too_few_sites_per_block`, the blocks still counted)
  when any replicate would keep no more sites read than `dim_online`, decided from the sites read per
  autosome before any replicate is projected; one site above the bound it runs. Only a panel of a few
  dozen sites, or a facet reading as few, meets it (`dim_online` is 40 at FRAPOSA's defaults); a real
  panel keeps thousands, and the coverage floor refuses a facet reading less than a fifth of them. The
  count was of panel sites until RM346, when a replicate kept every site off its chromosome. Beside it, `_projection.svd_online` no longer divides by zero: a residual below
  `RESIDUAL_TOLERANCE` (the square root of float64's epsilon, about 1.5e-8) of the target's norm reads
  as the target lying in the loadings' span, and the update adds no direction (just-vcf's change to the
  vendored file, docs/PROVENANCE.md). Above it the code is FRAPOSA's, unchanged. Rejected: dropping the
  degenerate replicate and jackknifing over the rest, which would change the weights of every block
  and report an error the dropped chromosome did not take part in.
- **The facet itself, the same bound** (RM348 item 2, 2026-12-26). The full projection is one on the sites
  read (RM346), so a facet reading p sites, p no more than `dim_online`, meets the same condition as such a
  replicate: the kept sites' share of the factors has rank p at most, its loadings span all of R^p, the target's
  residual is zero by construction (its coordinates hold all of `|w|^2`), and the eigendecomposition is
  rank-deficient. It runs without error (the deficient singular values come out near 1e-8 of the largest, and
  the coordinates along them carry under 1e-10 of `|w|^2`), but OADP has nothing to augment with, so `infer_ancestry` withholds such a facet as
  `too_few_sites`, its `detail` naming the bound, whatever `coverage_floor` is (`pca.spans_kept_sites`, the one
  predicate the jackknife's check uses too). It is the mechanism's bound, not a quality one: on a synthetic panel
  of three groups and 220 sites, people reading 39, 40 and 41 sites were placed in their own group alike (0.99,
  0.96 and 0.98 of 90), and the placement thins with the sites read on both sides of it. At the default floor
  only a panel of under 200 sites lets a facet reach it.
- **On by default**; `infer_ancestry(..., jackknife=False)` skips it (`not_requested`). It costs about
  one projection per autosome, 22 for a genome. A replicate never forms the kept sites' loadings
  (RM306): the panel's sums `U^T U`, `U^T w` and `|w|^2` are taken once per placement, each replicate
  subtracts its chromosome's share (a pass over that chromosome's sites, `dim_online`^2 per site), and
  the rest is small: an eigendecomposition of `dim_online` x `dim_online`, OADP's update from the
  target's coordinates and residual norm, and its Procrustes fit over the reference samples. On a
  synthetic panel of `aadr_ho`'s shape (2,567 samples, 184,882 sites, `dim_online` 80, one BLAS thread;
  2026-11-25) the 22 replicates took 1.0-1.1 s, against 29-32 s when each formed `U[keep]`.
  Before RM306, timed 2026-11-06 on a synthetic panel of `aadr_ho`'s shape (2,565 samples, 184,882
  sites): 4.8 s for 22 replicates per target against a 0.15 s projection, beside a placement whose load
  takes 41 s on `aadr_ho` (docs/ANCESTRY_PANELS.md), so it stays on. On the real `aadr_ho` (2026-11-25,
  hu6ABACE, 22 blocks) it took 43.9 s against a 0.6 s placement without it, nine times the synthetic
  figure: each replicate rebuilt the kept sites' matrix. Since RM306 (merge eb0144b) it takes 1.2 s at
  one BLAS thread (64 s before), so it stays on. At the default threads on a machine at load 31 of 16
  cores it took 9 to 14 s, mostly FRAPOSA's small Procrustes SVDs waiting on contended BLAS threads; RM307
  times it on a quiet machine.
- The replicates measure how much a placement rests on one chromosome's sites. They do not measure how
  well the panel's groups stand for the person's ancestry, nor the panel's own sampling of people.

## Whether a person lies within a panel's range: the neighbour distance (RM363, D11)

The PCA path always names a group: the neighbour vote's leader. A person whose group the panel lacks is still
given the nearest one, often with a confident vote (40 Middle Eastern people of `hgdp_1kg` placed on `1000g`, which
has no such group: every one given another group, 16 with a vote of 0.95 or more; `docs/proposals/PROPOSAL_ANCESTRY_NO_GROUP.md`).
Since RM363 `infer_ancestry` also says how far the person lies from the panel's people, against how far the
panel's own people of the group it named lie, computed, not stored (the person, D11; written from the idea in
GenoPred, GPL-3.0, with none of its code).

- **The distance** (`neighbour_distance`): the mean Euclidean distance, over the `dim_ref` projected coordinates
  (`pc_coords`' units), from the projection to the k reference samples nearest it, the neighbours that voted.
- **The comparison, like for like** (`pca.panel_fit`). The k reference samples of the leading group nearest the
  person (all of them in a smaller group) are each drawn from the panel's stored factors (`drawn_dosage`: the
  sample's expected effect-allele count per site, two alleles drawn at half of it, seeded by the sample's row),
  projected on the sites the facet read and no others, as the facet was (`project_people`), and measured the
  same way against the reference with the sample's own row left out. The stored coordinates were never projected,
  and a cut taken from them flagged people of groups the panel holds (the proposal's 75 % of South Asians drawn
  from `hgdp_1kg`); compared at the facet's own sites, the group's people are read at the facet's coverage. How
  far the ratio still moves with coverage is measured on held-out people (docs/ANCESTRY_PANELS.md). The nearest of the group, not
  a sample through it: a broad group holds tight populations and spread ones, and a person is judged beside the
  part of the group they are placed by.
- **Fields** on `AncestryEstimate`, all optional and null by default: `neighbour_distance`,
  `neighbour_distance_ratio` (the distance over the median of the comparison samples'), `neighbour_distance_rank`
  (the share of them below it), `n_distance_references`, `within_panel` and `within_panel_reason`
  (`WITHIN_PANEL_REASONS`).
- **The flag is Kleene** (`within_panel`): True at a ratio at or below `distance_cut` (`DEFAULT_DISTANCE_CUT`),
  False above it, None where the panel cannot say: a leading group of fewer reference samples than
  `MIN_DISTANCE_REFERENCES` (`too_few_group_samples`), or the check skipped (`check_range=False`,
  `not_requested`), the distance still given. `estimate` still names the group: a Sardinian on `1000g` is
  European, and far. A caller wanting no answer for a person the panel's groups do not hold withholds on
  `within_panel` being False. A person between two groups the panel holds, a recent mixture it has nobody like,
  lies far from both and is flagged too; `proportions` say the mixture. Admixture alone does not
  flag: of 13 held-out admixed people of populations `1000g` holds (ACB, ASW, CLM, MXL, PUR), one is (RM390,
  docs/ANCESTRY_PANELS.md).
- **The default cut** is read off people held out of the panel, real genotypes read through the PLINK 2 loader,
  not drawn people (docs/ANCESTRY_PANELS.md, "Held-out people"): drawn people carry only the panel's stored
  dimensions and sit at another distance than real ones. It is 1.3 since RM348 (50 people held out of `1000g`; 1.5
  before): with every site read it flags the same people 1.5 does, and with sites removed it misses fewer of the
  people whose group the panel lacks for a few more flags of people it holds, the error that withholds.
- **Cost:** k more projections on the facet's sites, each like a jackknife replicate, at one BLAS thread.
- `prive_qp` measures no distance: its fields stay null. A `consensus` carries `within_panel` as the Kleene AND of
  the estimates whose readings it used (`within_all`), and does not count a far placement as full evidence: where
  another estimate in it gives a reading and is within its own panel's range (`within_panel` True), the far
  estimate's readings are set aside (`ConsensusWitness.set_aside`, each `WitnessReading` carrying its estimate's
  flag) and enter neither mean nor spread. An estimate that cannot say (`prive_qp`'s) does not displace a far one:
  unknown is not within. A `pca_weighted_vote` answers this by its `fits_a_group`. Where no estimate is within, the far ones answer, and the consensus is far. Rejected: down-weighting a far reading by some factor, which would need a weight nobody measured.

## The weighted vote's result, and a gate's (RM396)

`vote_ancestry` (`just_vcf.ancestry.vote`, `method = pca_weighted_vote`) returns an `AncestryEstimate` like
every other reading of a panel. Nothing is written to a frame. `infer_ancestry`'s own result is untouched: the
fields below are null on a `pca_knn` estimate, and a test pins that.

- **Fields** on `AncestryEstimate`, all optional and null by default: `n_axes_read` (how many of the panel's
  axes the vote read), `centroid_distance` (the whitened distance to the nearest population centre, stated
  whether or not a cut exists to read it against), `centroid_distance_limit` (the cut, from the caller or the
  panel, null where neither states one or the vote is read at other axes, neighbours or resolution than the
  panel's was fitted at), `fits_a_group` (Kleene: True inside the cut, False beyond it with the
  group still named, None where no cut holds — `fits_reason`, from `FITS_REASONS`), `temperature`,
  `fitted_from` (`panel`, `caller` or `default`) and `fitted_basis`. `probabilities` are over the panel's
  labels after its `label_merges` are applied, summing to 1; `estimate` is the leading label and `margin` its
  lead over the runner-up. Added, so minor: a reader of an older estimate sees nulls.
- **`ANCESTRY_METHODS` gains `pca_weighted_vote`** and `FITS_REASONS` is a new validated vocabulary
  (`no_distance_limit`), both additive.
- **`FittedNumbers` moved** from `just_vcf.ancestry.panels` to `just_vcf.ancestry.fitted`, re-exported from
  both and from `just_vcf.ancestry`, so a reference-PCA panel and a counts panel read their fitted numbers by
  one rule (`fitted_setting`, `settings_together`). The shape is unchanged: `{method, parameters, basis}`,
  every parameter one finite number. A PCA panel states them in its meta's `fitted` key, beside
  `label_merges`; both are absent from every panel built before RM396 and read as empty.

`GateAnswer` (`just_vcf.ancestry.gates`) is not an estimate and carries no site counts: `gate`, `answer`
(`True`, `False` or `None`), `reason` (`GATE_REASONS`), `detail` and `measured`, a mapping of the numbers the
gate read to the limits it read them against. `bool(answer)` is True only where `answer` is True, so an unknown
gate does not open.

## The frequency path's results: computed, not stored (RM394)

`classify_frequency` and `group_mixture` (`just_vcf.ancestry.frequency`) read a panel of the RM393 layout and
return `FrequencyClassification` and `GroupMixture`, both `AncestryEstimate`s with fields of their own. Nothing is
written to a frame, as nowhere on the ancestry path is.

- **Shared with every estimate**: `method` (`frequency_likelihood`, `group_mixture`), `panel`, `panel_assembly`,
  `facet_ids`, `facet_assembly`, the site counts by origin (`n_sites_panel`, `n_sites_used`, `n_sites_observed`,
  `n_sites_absent_as_reference`, `n_sites_unusable`, `n_sites_ref_unstated`, `n_sites_panel_ref_mismatch`,
  `n_sites_class_not_carried`, `n_sites_excluded_region`, `coverage`), `filtered_absence_facets`, and `estimate` with `reason` exactly one of the two (`too_few_sites`, `frequencies_only`,
  `no_group_data`, `carriers_only`, `assembly_unknown`, `assembly_mismatch`).
- **Both add** `panel_version`, `panel_content_sha256` and `panel_method`, so a stored answer names the panel that
  produced it, and `groups_read`, the panel groups it answered over.
- **`FrequencyClassification`**: `probabilities` and `log_likelihoods` per group, `margin`, and the fitted numbers
  it ran with — `prior_alleles`, `temperature`, `temperature_fitted`, `fitted_from` (`panel`, `caller` or
  `default`, `FITTED_SOURCES`) and `fitted_basis`. Each fitted number in a panel is one finite number, as
  just-dna-compiler stores a fitted row; a panel giving one as anything else is refused with a `ValueError`.
- **`GroupMixture`**: `proportions` with `proportion_method = group_mixture`, and, where a bootstrap ran,
  `proportion_errors` (the draws' standard deviation), `proportion_low`, `proportion_high` and
  `error_method = block_bootstrap`; `broad_shares` with `broad_low`, `broad_high` and `broad_of_group`, summed over
  the broad groups the panel folds its groups onto, `UNASSIGNED_BROAD_GROUP` for those that fold onto none; and
  what the fit was (`log_likelihood`, `iterations`, `converged`, `n_bootstrap`, `bootstrap_seed`, `block_bp`,
  `n_blocks`, `af_floor`, `n_sites_group_unknown`). `error_reason` (`MIXTURE_ERROR_REASONS`: `not_requested`,
  `too_few_blocks`) says why an answered mixture carries no errors; null where it carries them.

A broad interval is taken from the draws summed within each draw, never from its members' ends added: within one
broad group a draw that gives one member more gives another less, so the sum moves far less than its parts.

## Combining ancestry estimates: computed, not stored (RM5)

`just_vcf.ancestry.consensus(estimates, prior=None, smoothing=1e-3, *, disjoint_panels=())` combines
`AncestryEstimate`s over the five 1000 Genomes groups (`CANONICAL_SUPERPOPS`) and returns one more
`AncestryEstimate`, `method = consensus`. Nothing is written to a frame. It is not RM280's genotype
consensus above: that one makes a facet, and this one makes a placement.

**Readings.** Each answered estimate gives its `probabilities` (`pca_knn`'s neighbour vote) and its
`proportions` (`pca_nnls`, `prive_qp`), each one a reading, folded onto the five groups by its own
`group_to_continental`. A reading none of whose groups folds onto one of them (an `aadr_ho` placement
in Siberia or Central Asia, a Privé reading wholly on `Middle East`) is listed under its witness's
`left_out` and read nowhere. An unknown estimate gives no reading. A consensus given as an input is
refused, since its own readings would be counted again.

**Witnesses, the lead's rule: methods that share a reference panel are one witness,
not several.** Two methods on one panel see the same reference samples at the same sites, so their
agreement is not independent evidence. Panels are one witness unless the caller names the pair in
`disjoint_panels`; the witnesses are the connected groups of panels with no such declaration between
them, so panels a, b and c with only (a, b) declared are still one witness, c perhaps sharing samples
with both. A declared pair must name two different panels some estimate is on, or the call is refused.

- **Inside a witness: the mean of its readings** (a linear opinion pool). It gives its leader no more
  than the most any one reading gave that group, so agreement never sharpens it, and the same readings
  given twice give the same answer. Rejected: the product the port carried from just-prs, which made
  a 50/50 EUR/EAS person on a synthetic panel 0.709 EAS from two resolutions whose four readings gave
  EAS 0.60 and 0.50 (`tests/test_ancestry.py`); and a normalised geometric mean, which is not bounded so:
  two readings that put 0.6 on one group and split the rest differently put almost everything there.
  "Sharper" here means the leader's value. A mean's margin can still exceed each reading's (0.6 / 0.4 on
  X, Y and 0.6 / 0.4 on X, Z have margin 0.2 each; their mean has 0.4), which is why the margin is
  not the measure.
- **Disagreement stays in view**: each `ConsensusWitness` lists its readings (`WitnessReading`: panel,
  method, `probabilities` or `proportions`, facet ids, the folded distribution), their `mean`, and per
  group their `spread`, the largest value a reading gave it minus the smallest.
- **Across witnesses: a product.** Each witness's mean, plus `smoothing`, so that no witness can veto
  a group, is one factor, and a `prior` is one more; the product is renormalised.
  `combination` says which rule answered (`CONSENSUS_COMBINATIONS`): `mean` for one witness and no
  prior, the mean itself, unsmoothed; `product_of_means` otherwise. A `prior` must give each of the five
  groups a weight above 0; the port read a group it left out as weight 1.
- `no_continental_groups` (a new `ANCESTRY_REASONS` value): estimates answered, but no reading folds
  onto a continental group. The port answered such a call with a flat 0.2 per group and AFR as leader.

The lead's calls, open for the person's veto:

- **Disjointness is declared, never inferred.** An estimate carries its panel's name and none of its
  reference samples' ids, and two panels' ids could not prove disjointness anyway: one person can be
  listed under two ids (AADR does so inside one release, which `build_aadr_panel`'s rule 9 meets). So
  the default is one witness for everything, the conservative reading. Panels known to share samples:
  `hgdp_1kg` holds `1000g`'s people (HGDP+1kGP is the two projects together), and `aadr_ho` holds
  1000 Genomes people (its `GBR` population, docs/ANCESTRY_PANELS.md).
- **Each reading weighs the same inside a witness.** A panel read at two resolutions, or a vote beside
  proportions, puts two readings in; a witness pooling two panels then leans toward the panel with more
  readings. The mean still cannot sharpen; rejected: a mean per panel first, then over panels, which
  would let a witness's panel count decide its weights before the rule needs it.
- **A vote and proportions are both readings.** They are different quantities (which group the
  neighbours are, against what fractions the genome is), as they were in the port's product; the
  consensus is relative support, not a calibrated probability, and `spread` shows where the two part.

## Ancestry panel files: a layout beside the frames (RM393)

A panel is reference data the caller passes, never a facet, so no frame changes. Its files, columns, metadata and hashes are
in docs/ANCESTRY_PANELS.md, "A panel's files, layout version 1"; the metadata model is
`just_vcf.ancestry.PanelMetadata`. It follows the frames' conventions: canonical `chrom`, 1-based `pos`, `ref` the assembly's
base, `alt` the counted allele, one of `ASSEMBLY_LENGTHS`' labels, and null for unknown (a group nothing was read of at a
site is unknown there, never a frequency of 0). `AncestryPanel.sites` is the table `site_genotypes.read_site_genotypes`
reads. Frozen as version 1 on 2026-12-29, agreed with just-dna-compiler.

The ancient mixture and the f4 ratio (RM395) read such a panel and answer with a value, not a frame: `just_vcf.ancestry.AncientMixture` and
`F4Ratio`, whose fields and reasons (`ANCIENT_MIXTURE_REASONS`, `F4_RATIO_REASONS`, both growing additively) are documented on the
models. No frame, column or `schema_version` changes.

## Open questions

Q1 (CGI `GC?`), Q2 (array code 25), Q3 (withheld VRS ids), Q4 (sample names), Q5 (`end_pos`) and Q6
(PSL keys) were settled on 2026-09-30 and are folded in above.


## Changes since sign-off

- **No version change** (2026-12-29, RM404: a list of variants with an unknown silence gets no ancestry answer): no column
  changes. `ANCESTRY_REASONS` gains `carriers_only` (first used by RM394's estimators). **Values change**: `infer_ancestry` and
  `prive_proportions` answer unknown with it on a facet read almost only where the person carries `alt`, where they named
  a group; a `consensus` whose every estimate is unknown for it gives it instead of `no_estimates`
  (docs/ANCESTRY_PANELS.md, "Files that list only variants").
- **No version change** (2026-12-28, RM400: a caveat for a filtered genome's silence): no column of the stored frames and no
  value changes. `AncestryEstimate` and `SiteDosages` gain `filtered_absence_facets` (empty by default); `RELATEDNESS_FRAME`,
  `Relatedness` and `PEDIGREE_CHECKS` gain it as their last column (`List(String)`, null where the pair was not compared
  and for somalier): the facets with `content_filter = snv_only` whose silence at a panel's sites was read as reference
  under `force=True` (`AbsenceReason.CONTENT_FILTER_FORCED`; Decision 4).
- **No version change** (2026-12-28, RM398: a region file on every estimate at a panel's sites): no column of the stored
  frames changes. `AncestryEstimate` gains `n_sites_excluded_region` (0 by default); `RELATEDNESS_FRAME`, `Relatedness`
  and `PEDIGREE_CHECKS` gain it as their last column (`UInt32`, null where the pair was not compared and for somalier).
  `infer_ancestry`, `prive_proportions`, `relatedness`, `pairwise_relatedness`, `same_person` and `check_pedigree` take
  `exclude_regions` as `site_dosages` does (RM392, below). Without a file no existing value changes.
- **No version change** (2026-12-27, RM392: regions left out of a panel read): no column changes. `read_site_genotypes`
  and `ancestry.sites.site_dosages` take `exclude_regions`, a BED file of regions, keyword-only and `None` by default; a
  site inside one is `basis = excluded_region` (a new `SiteBasis` member in that computed frame, none stored), unknown
  whatever the facet shows there, counted as `SiteDosages.n_excluded_region` (a new field, 0 by default) and outside
  `n_used`. Without the file nothing changes. The rules, the file's layout and the comparison with just-dna-lite's are in
  docs/ANCESTRY_PANELS.md ("Absent sites").

- **No version change** (2026-12-27, RM348 item 1: `DEFAULT_DISTANCE_CUT` 1.3, was 1.5): no column changes. **Values
  change**: `within_panel` is False for an answered `pca_knn` estimate whose `neighbour_distance_ratio` lies above 1.3
  and at or below 1.5, where it was True, when the caller passes no `distance_cut` ("Whether a person lies within a
  panel's range").
- **No version change** (2026-12-26, RM348 item 2: a facet reading no more sites than `dim_online`): no column
  changes. **Values change**: `infer_ancestry` answers such a facet `too_few_sites` (an existing reason; the
  `detail` names the panel's `dim_online`), whatever `coverage_floor`, where it placed it from a projection whose
  residual is zero by construction ("The PCA path's uncertainty", the bound beside the jackknife's). Only a panel of
  under 200 sites at the default floor, or a lowered floor, reaches it.
- **No version change** (2026-12-25, RM378, D17: a single `0/0` record no longer derives a variant): no column changes.
  `liftover` leaves a single-base `0/0` record with no ALT over a base the target writes otherwise behind as
  `ref_call_mismatch_after_lift` ("Lifting", step 3a; `LIFT_VERSION` 27), added to `UNLIFTED_REASONS`, where RM355
  wrote the variant it implies, marked `ref_block`. `ref` blocks' bases still derive, and a `0/0` naming an ALT still
  gains the target's REF marked `ref_block`. **Values change**: every lifted facet's `facet_id` (the version); such
  rows leave the lifted facet, their report rows say not lifted (`lift_derived` null), and the derived-row warning
  counts block bases alone. RM355's rows never shipped in a release, so no released output changes.

- **No version change** (2026-12-25, RM372): no column changes. `facets.derivation_inputs`, null on every facet read
  from a file until now, holds the site list (`role = site_list`) on a PLINK 2 fileset's facet loaded with `sites`
  ("A site list" under PLINK 2 filesets). A load without `sites` is unchanged, so no stored facet changes.

- **0.0.30** (2026-12-25, RM367, D13: a variant inferred from a whole-genome VCF's silence): `EvidenceBasis` gains
  `inferred_from_silence`, appended last, so `calls.evidence_basis` widens (a store migrates by a cast, no caveat), and
  it joins `DERIVED_EVIDENCE`. `liftover` takes `from_silence` (off by default): where a whole-genome VCF's silence
  reads as reference and the target writes another base, it writes the variant a block would give, marked so, but
  never on a target base the chain reaches from two source regions ("Lifting", step 3b; `LIFT_VERSION` 26); off, it counts those bases in the new `Lifted.silence` (`SilenceRead`) and
  one warning; asked of a facet whose silence does not read as reference, it raises `SilenceNotReferenceError`.
  `genotype_evidence` grades such a row `inferred_from_silence` (a new `GradeBasis` member, asserted, below a block);
  `write_vcf` and `write_vcf_zarr` write its mark, `load` reads it back, `concordance` flags it and `consensus` weighs it
  with the silence error, as a row derived from a reference call. **Values change**: every lifted facet's `facet_id`
  (the version), a plain whole-genome VCF's lift gains a warning and `Lifted.silence`; no row changes unless asked
  for. Minor: an enum value, an option and a result field added.

- **Formats added at 0.0.29** (2026-12-25, RM325: the layouts the `snps` package reads): no column changes, so
  `SCHEMA_VERSION` stayed. Thirteen format ids load into the frames as they are (docs/FORMATS.md): `wegene`, `23mofang`,
  `dna_land`, `adntro`, `tellmegen`, `myheritage`, `named_genotype_table`, `mapmygenome`, `diagnomics`,
  `23andme_alleles`, `ftdna_famfinder`, `circledna`, `genomestudio_table`. `vendor` is filled where line 1 names the
  vendor and null for `named_genotype_table`; `callset_type` is null for `dna_land`, `named_genotype_table`,
  `diagnomics` and `circledna` (CircleDNA's table is sequencing output, never `array`, never `wgs`), so `absence_means`
  stays `unknown`. `chip` is inferred by marker overlap for `myheritage`, `ftdna_famfinder` and `genomestudio_table`.
  **Values change** on WeGene, 23Mofang and DNA.Land files (were `rsid_table`) and MyHeritage files (were
  `rsid_result_csv`): `format_id`, `vendor`, WeGene's `assembly_label`, DNA.Land's `callset_type`, and so `facet_id`.

- **No version change** (2026-12-25, RM352 with RM355, at their merge): no column changes. A `0/0` naming an ALT
  whose lift adds the target's REF (step 3) is marked `evidence_basis = ref_block`, a reference call re-spelled
  ("Lifting", step 3a; `LIFT_VERSION` 25), and the report says `lift_derived` beside `lift_ref_added`. **Values
  change** on such rows, which RM352 alone left `assay`. Minor.

- **No version change** (2026-12-24, RM352: the target's REF added where it matches no allele): no column changes;
  `Lifted.report` gains `lift_ref_added`. `liftover` adds the target's REF before a row's alleles where it is none of
  them ("Lifting", step 3; `LIFT_VERSION` 25), every allele kept as an ALT and the genotype re-indexed, where the row
  stayed behind as `ref_mismatch_after_lift` (or `gap_in_change`, for an indel in a repeat the assemblies differ in,
  2c). `gl`, `gp` and `ad` stay over `source_alleles`; `write_vcf` writes the added allele's slots missing (AD's first
  value, GL's and GP's genotypes holding it), where it would have left the vectors out. **Values change**: such rows
  lift; a written lifted file carries their vectors. Minor: rows lifted that were not, a report column added.

- **No version change** (2026-12-24, RM354: a `*` beside a sequence ALT): no column changes. `liftover` carries such
  a `*` in its slot, never compared with the target ("Lifting", step 3; `LIFT_VERSION` 25), where the row stayed
  behind as `allele_not_sequence`. **Values change**: such rows lift. A `*` alone still stays behind. Minor.

- **No version change** (2026-12-24, RM353: a swapped row's dosage): no column changes. `liftover` carries a
  swapped row's `dosage` as its ploidy less the source's, where the row has one ALT and its genotype shows the
  ploidy (`gt`'s length), and withholds it otherwise, counted ("Lifting", step 4; `LIFT_VERSION` 25), where it
  withheld it on every swapped row. **Values change**: such rows have a dosage where they had none. Minor.

- **Rule change, still 0.0.28** (2026-12-24, RM357, S13: PLINK's codes kept to the formats that use them): no column
  changes, so `SCHEMA_VERSION` stays. A VCF's, a BAM's, a coverage file's, a site table's (CASAVA, SOAPsnp, Color,
  GET-Evidence), a CGI, key=value or Nirvana file's, and `load_rows`' contig `23`, `24`, `25` or `26` keeps its name in
  `chrom` and `contig_map`, where it read `X`, `Y`, `XY` and `MT` (Decision 7). PLINK's `--recode 23` table, the array
  exports and a panel's sites read the codes as before. A load whose contigs are numbered past 22 (`23`, `chr23`) warns once, and a VCF's inferred `callset_type` is
  withheld for it (`absence_means` `unknown`). **Values change** on such files only. `COVERAGE_VERSION` 3, since `alignment_coverage`'s spill is keyed by the header and held
  the old names: every coverage facet's `facet_id` changes, and a cached alignment's windows are computed again.

- **No version change** (2026-12-24, RM323: the N-way reading): no column changes. `readings` gives out what each
  facet says at every allele any of them states, one row per allele and facet, with a state, the genotype and its
  grade ("An N-way reading"), spilled to the cache under `readings/` (kind `readings_spill`). Indels meet by VRS id.
  `consensus` is unchanged and still meets them by spelling. Minor: an added function.

- **A loader, still 0.0.28** (2026-12-24, RM358: PLINK 2 filesets): no column changes, so `SCHEMA_VERSION` stays. A
  `.pgen` loads as a facet of the frames as they are ("PLINK 2 filesets"); its REF is the `.pvar`'s only where the
  `.pgen` header states it is the reference's, and every other row is a row of observed letters for `resolve_ref`.

- **Rule change, still 0.0.28** (2026-12-24, RM339: the grade of a tiled span): no column changes, so `SCHEMA_VERSION`
  stays. Where several `ref` blocks tile the REF span of an allele longer than a base, `consensus` grades the facet's
  vote of zero copies by the weakest of them under the block rule, where it took the block over the first base ("The
  weakest block over the span grades it"); a block lacking what the rule reads withholds the number for the span. Values
  change in `consensus`'s posteriors; `CONSENSUS_VERSION` 12, so a consensus cached under 11 is not reused.
  `concordance` carries no grade and is unchanged.

- **Rule change, still 0.0.28** (2026-12-23, RM329: a block over part of a deletion): no column changes, so
  `SCHEMA_VERSION` stays. A `ref` block over the position of an allele whose REF is longer than a base (a deletion,
  an MNV) speaks for it only where every base of the REF span reads `ref` ("Concordance between two facets", "A block
  speaks for an allele over its whole REF span"). Otherwise `concordance`'s `absence` is `no_call_block` (a `no_call`
  block over a base of the span) or `unknown` (a base with no block), where it was `ref_block`, and `consensus` reads
  that facet as silent, where it voted zero copies. Values change in both results; `CONSENSUS_VERSION` 11 (10 with RM330), so a
  consensus cached under 9 is not reused. `concordance` keeps no cache of its own. Insertions and SNVs are unchanged.

- **No version change** (2026-12-23, RM324: parents of one stated library): no column changes. `consensus` warns on
  parents that share a `stated_library`, one line per library naming its facets with their count, and, where some
  parent states a library, counts those that state none as unknown ("A consensus posterior", "Parents"). Labels are
  compared exactly and never printed. Nothing is refused and no
  row changes, so `CONSENSUS_VERSION` stays 9.

- **Three facet columns, 0.0.28** (2026-12-23, RM320: provenance the caller states): `facets.stated_library`,
  `stated_aligner` and `stated_route` (`str`, after `aligner_version`), taken by `load` and `load_rows` as the caller
  states them, written to every facet a load returns and inherited by every derived facet (Decision 5). `stated_route`
  is a constrained vocabulary, `STATED_ROUTES` (`linear`, `lifted_reads`, `graph_projected`); anything else is refused.
  None enters `facet_id`, so a store refuses a held facet re-added with other statements, as any other row that differs.
  Nothing is read from the file and nothing fills the header's `aligner`: a header aligner that is not the stated one
  is a load warning, both kept. A consensus carries each where its parents all state the same. A store of 0.0.27
  migrates with the three null, which is what a load stating nothing gives ("Store migration"). Minor: added columns.

- **A block column, 0.0.29** (2026-12-25, RM355): `blocks.ploidy` (`u8`, after `gl`), the haplotypes the block's GT
  was written with, which the VCF loader read only for `kind` before. `liftover` takes a `ref` block's ploidy from it
  first, its likelihoods second, and derives nothing third ("Lifting blocks"); `write_vcf(..., blocks=True)` writes GT
  at it. Every other loader's blocks hold null (CGI's and the masked spans' have no GT). A store of 0.0.28 migrates
  with it null, named on its VCF facets holding `ref` blocks ("Store migration"). Minor: an added column.

- **No version change** (2026-12-24, RM355, D9: a reference call over a base the target writes otherwise): no column
  changes. `liftover` writes the variant a `ref` block's base, or a single-base `0/0` record with no ALT, implies on
  the target ("Lifting", step 3a; `LIFT_VERSION` 24): REF the target's base, ALT the source's, every haplotype that
  ALT, `evidence_basis = ref_block` on a `calls` row, which no loader wrote before. `EvidenceBasis.REF_BLOCK` reads
  "materialised from a reference call". `Lifted.report` gains `lift_derived`, `Concordance.sites` `a_derived` and
  `b_derived`, `Consensus.support` `derived` (results beside the frames, not stored columns); `write_vcf` writes INFO
  `JUST_VCF_EVIDENCE` and `load` reads it. **Values change**: such bases lift as rows where they were left behind as
  `ref_mismatch_after_lift`. Minor: rows lifted that were not, columns added to results.

- **No version change** (2026-12-23, RM335: a lifted `ref` block over a base the assemblies differ at):
  no column changes. `liftover` cuts a lifted `ref` block at each base where the target's base is not
  the source's ("Lifting blocks"; `LIFT_VERSION` 22), that base left behind as `ref_mismatch_after_lift`,
  where the block lifted whole and said reference there. **Values change**: such a block is two or more
  blocks, and `Lifted.block_reasons` counts the bases. Patch: a wrong value corrected.

- **No version change** (2026-12-23, RM335: an indel in a repeat the assemblies differ in): no column
  changes. `liftover` judges an indel whose room in a repeat meets a gap of one chain by its haplotypes
  against the target's sequence ("Lifting", step 2c; `LIFT_VERSION` 21), where it carried the change
  across and stated the person's difference on top of the assemblies' own. **Values change**: such a
  row is swapped (source `TTTT`, target `TTTTT`, `G>GT` 1/1 lifts as `GT>G` 0/0, where it lifted as
  `G>GT` 1/1 over five Ts) or left behind as `gap_in_change` (a reason that exists; its text is
  widened), and an insertion on a block's last base beside a gap's target bases is one of them. A
  lifted facet's `facet_id` changes with the version. Patch: a wrong value corrected.

- **One calls column, 0.0.27** (2026-12-12, RM314: a per-row marker of a REF the source stated):
  `calls.source_ref_read` (`bool`, after `source_ref`), set by every loader (True where it read a
  `source_ref`, False elsewhere) and carried by every step (`rejoin_split` and `consensus` write True on
  the rows they state), so `normalize` and `liftover` clearing `source_ref` no longer turns a stated row
  into an array row (Decision 2). A store of 0.0.26 migrates with the column filled where its rows prove
  it, null and named elsewhere ("Store migration"). **Behaviour changes**: `liftover` routes a row by
  the marker (`LIFT_VERSION` 20): a Color, CGI, site-table, Nirvana or key=value row `normalize` moved
  swaps as stated, keeping its ALTs, where it was read as an array row (a homozygous call lost its
  ALT); `resolve_ref` infers no build from the rows of a facet whose source states their REF (a VCF
  loader's, or one whose every row states it), so a VCF with no meta lines is refused for stating
  neither contig lengths nor an assembly, where it was refused for scoring none of its rows (the same
  `ReferenceMismatchError`, the reason now the right one); `mint_vrs_ids` reads an `I`/`D` allele as an
  array code by the marker, with the same ids, since no stated row holding one is ever moved. Minor: an
  added column.

- **No version change** (2026-12-12, audit 20: `extra` through the steps and the writers, Decision 9 B;
  the VCF Zarr export): no frame changes. **Behaviour changes**: `normalize` drops duplicates on the
  schema's columns alone and withholds a kept value they disagree on (its spill key carries
  `_EXTRA_RULE`; no `NORMALIZE_VERSION` bump, the rows without `extra` are the same); `rejoin_split`
  reads a split row's null per-allele list as missing values; a merge part's kept values keep their
  declaration past a later part's retry; both writers leave out a kept key they write themselves and
  count an unknown Flag written not set; `write_vcf_zarr` gives each dimension one size and writes a
  list's sentinel element missing alone. Patch.

- **No version change** (2026-12-11, RM312: `keep_fields`' declarations, Decision 9 B): no frame
  changes. `Loaded` gains `extra_declarations`, each kept key's Number, Type and Description, empty
  without `keep_fields`. **Behaviour change**: `write_vcf` and `write_vcf_zarr` write `extra` back out
  under them, where they left it out with a warning; `normalize`, `rejoin_split` and `liftover` carry a
  Number A or R list per allele and let a fixed count stand, where they withheld every list. Minor.

- **One opt-in calls column, landed in 0.0.26** (2026-12-11, RM310: `keep_fields`, Decision 9 B):
  `load(..., keep_fields=[...])` reads the INFO and FORMAT keys it names into `calls.extra`, a struct
  after the shared columns, one field per key (`info.DP`, `format.JDP`), and lists them no more in
  `dropped_fields`. Without `keep_fields` nothing changes: no `extra` column, the same rows. `extra`'s
  shape differs per facet, so it is not in `CALLS`; a store never holds it. A store of 0.0.25 migrates
  with no frame changed (an identity step). Minor: a new optional parameter and an optional column.

- **No version change** (2026-12-07, RM4: every GSA and OmniExpress version in the marker overlap): no
  column changes, and `chip` keeps its values. The overlap compares an export with ten manifests (GSA
  v1.0 to v3.0, OmniExpress-12 v1.0 and v1.1, OmniExpress-24 v1.0 to v1.4) instead of two, each family
  represented by its best, and names the family as before. **Behaviour change**: the `chip inferred` and
  `chip unknown` warnings name each family's best manifest in parentheses, and an export within the coverage floor
  of any version is named, where only GSA v3.0's and OmniExpress-24 v1.2's counted. On the 108 PGP-HMS
  exports in the formats the overlap reads, no `chip` moved.

- **No version change** (2026-12-06, RM309: a store read during a migration): no column changes. The
  store's manifest gains `facets_dir` and a second `store_layout` ("The durable store"): a store is
  created at layout 1, `facets/`, as before, and a migration's commit writes layout 2, its facets
  under `facets-<schema version>/`. **Behaviour changes**: a reader during a migration gets one
  version's manifest beside that version's files, where an older just-vcf's reader could find no
  facets or the new version's under the old manifest; a lazy frame read before a migration fails when
  collected after it, where it read the new files. A just-vcf before this one refuses a migrated store
  (layout 2), which it would have misread: breaking for that pairing only. No stored frame or computed
  result is keyed by a version here.

- **No version change** (2026-12-05, audit 19: `concordance` sizes no allele by a sibling's extent):
  no column changes. Rule changed ("Structural variants", concordance): `end_pos - pos` sizes an SV
  allele that states no SVLEN only where the record's extent is its own
  (`writing.extent_is_each_alts_own`, the rule `write_vcf` writes SVLEN from END by). **Values
  change**: such an allele of a multi-ALT record whose ALTs do not share one length was sized by the
  record's largest end; it now meets unsized, `size_similarity` null, counted in the unsized warning.
  `write_vcf` is unchanged (the rule is shared, not altered). No computed result is keyed by a
  version here.

- **No version change** (2026-12-05, audit 19: `query` reads RM303's probe-shaped blocks): no column
  changes. Rule changed (Decision 4's blocks, as `query` reads them): `Query.carries` applies RM303's
  rule, which `concordance` and `consensus` already did. **Values change**: an insertion, deletion or
  MNV asked where only one-base `ref` blocks of a probe-shaped facet (`get_evidence_gff`, an array)
  reach answered `basis = ref_block`, `evidence_basis = ref_block`, carried unknown; it now answers
  `class_not_carried`, carried unknown, no evidence basis. An SNV, a longer block and a caller's blocks
  are unchanged. No stored frame or computed result is keyed by a version here.

- **No version change** (2026-12-05, audit 19: `svlen` capped at a VCF Integer): no column changes.
  Rule changed (Decision 6, `svlen`): a stated length past 2^31 - 1 is left out, counted, where 0.0.25
  kept up to 2^32 - 1, which `write_vcf` wrote as a file that does not reload; `end_pos` reads no such
  length either (without END the allele ends at its anchor, step 2 of `end_pos`). **Values change** for
  such a length only. `STATS_VERSION` 5.

- **One calls column, landed in 0.0.25** (2026-12-05, RM282: each SV allele's stated length):
  `calls.svlen` (`list[u32]`, one per ALT, null where the source stated none), after `sv_claim`:
  INFO `SVLEN` per ALT as stated, `abs()` taken (Decision 6, "Structural variants"). Additive, but a
  new column changes the `calls` schema, so pre-1.0 it breaks a consumer that checks the frame's exact
  columns. Rules: `normalize` splits it with its ALT (`NORMALIZE_VERSION` 12), `rejoin_split` joins it
  in `alts` order (`REJOIN_VERSION` 8), `liftover` carries it on an `<INS>` and where the extent kept
  its length, withholds it on a length-type allele whose extent changed and on a swapped row
  (`LIFT_VERSION` 18), `write_vcf` writes SVLEN from it before falling back to END restated,
  `write_vcf_zarr` writes it as `variant_SVLEN`. `STATS_VERSION` 4: an SVLEN not one per ALT, which
  `end_pos` already left unread, is now counted in a warning, as is a length past `u32`. **Values
  change**: `concordance` sizes an allele by its stated length first, so two `<INS>` stating SVLEN
  meet only within `pctsize` and the pick prefers the nearer in size, and a `<DEL>` whose SVLEN
  disagrees with END is sized by the SVLEN; `write_vcf` now writes an `<INS>`'s SVLEN and each ALT's
  own on a multi-ALT record, where it wrote `.` or left SVLEN out. A store of 0.0.24 migrates with
  `svlen` null, named as not kept on the facets holding a symbolic SV row.

- **No version change** (2026-11-25, RM305: the store notices every changed reading of a held facet):
  no column changes. Rule changed ("The durable store"): `Store.add` compares a held facet's four
  frames, as it would write them, with the held files (row counts and an order-free row digest per
  frame, computed in one process, never stored; `facets.source_path` left out), after the REF-state
  check. **Behaviour changes**: a re-add under a held `facet_id` with other rows (a loader fixed, VRS
  ids minted, a lineage stated, a source loaded again after a migration filled values unknown) was
  reported `present` and dropped; it is now refused with `StoreConflictError`, naming the facets and
  the frames that differ, and goes into a new store. An identical re-add is still a no-op.

- **No version change** (2026-11-23, RM304: `query` reads no row for a class it never looked at): no
  column changes. Rule changed (Decision 4, as `query` reads it): `Query.carries` asks
  `callset.class_gate` of a facet's row at the asked position, and reads an array's rows per probe
  (`callset.reads_per_probe`, `callset.row_class_expr`), before answering `site_genotyped`. A new
  `PresenceBasis` member, `class_not_carried`, carried unknown. **Values change**: an indel-only
  facet's hom-ref insertion row, or a chip's `DD` insertion probe row, at an SNV's position answered
  `site_genotyped`, `carried=False`; it now answers `class_not_carried`, unknown. No stored frame or
  computed result is keyed by a version here.

- **No version change in the frames** (2026-11-23, RM303 part 3: a GET-Evidence GFF's blocks read
  per probe): no column changes. Rule changed (Decision 4's blocks, as `concordance` and `consensus`
  read them): a one-base `ref` block of a facet whose blocks are probe-shaped
  (`callset.blocks_per_probe`: an array, `get_evidence_gff`) speaks for an SNV at its base only.
  **Values change**: such a block at an insertion's anchor or a deletion's first base was `ref_block`,
  zero copies, a vote against; it is now `class_not_carried`, silent. A caller's blocks, and
  `read_site_genotypes` (a panel's sites are SNVs), are unchanged. `CONSENSUS_VERSION` 9.

- **No version change** (2026-11-23, RM303 part 2: no `content_filter` for an array): no column
  changes. Rule changed (Decision 5's `content_filter`): the VCF loader infers no filter, from the
  rows, the header or the name, for a facet whose header states array content (`callset_type =
  array`); its `variant_classes` are still counted. **Values change**: a chip exported as VCF read
  `snv_only` from its rows (`basis = rows`) and now has null, with no content-filter warning. A store
  holding such a facet keeps the old value, and the facet read again goes into a new store (RM305 refuses
  it in the old one); no reader asks an array's filter any
  more (part 1 reads its rows per probe, and `absence_support` answers an array's silence by its
  callset type before it reaches the filter).

- **No version change in the frames** (2026-11-23, RM303: an array's row speaks only for its own
  probe's class): no column changes. Rule changed (Decisions 1 and 4): `concordance`, `consensus` and
  `read_site_genotypes` read a facet whose `callset_type` is `array` per probe, not by
  `callset.class_gate`: a row is there for an allele only where its own class
  (`callset.row_class_expr`, from REF, the ALTs and an `I`/`D` code in `source_gt`) is the allele's.
  **Values change**: a chip's SNV probe row at an insertion's anchor is `class_not_carried` even where
  the chip carries a resolved indel; a chip's hom-ref deletion probe row is read for its deletion
  where the chip counts no indel; a hom-ref insertion probe row at a panel SNV is
  `class_not_carried`. `CONSENSUS_VERSION` 8.

- **No version change** (2026-11-23, RM302: the panel-site reading reads no row of a facet that
  carries no SNV): no column changes. Rule changed (Decision 4): `read_site_genotypes`, behind
  `relatedness` and `ancestry`, reads no row of a facet `callset.class_gate` says carries no SNV, at
  any panel site, `basis = class_not_carried` (a new `SiteBasis` member in that computed frame, none
  stored), counted by ancestry as `n_sites_class_not_carried` (a new optional field of
  `AncestryEstimate`, null on an estimate made before). **Values change**: an indel-only facet's
  hom-ref insertion row at a panel SNV no longer reads as zero copies, and a facet cut to its indels
  reads no SNV of its residue; such a facet now reads no panel site at all.

- **No version change** (2026-11-23, RM301: a genotype table's classes counted once its REF is read):
  no column changes. Rule changed (Decision 4): `resolve_ref` fills `facets.variant_classes` for a facet
  load left it null (a genotype table), from the rows it read, as the VCF loader counts a VCF's; null
  stays where REF was read on no row, and `content_filter` stays null. **Values change** in `facets`
  on a resolved genotype table, and with them what `concordance` and `consensus` read of its rows: an
  SNV-only table's row at another facet's insertion anchor is `class_not_carried` (RM299, RM300).
  `RESOLVE_VERSION` 15: the rows are as 14 wrote them, but a store tells the facet from one 14 resolved.

- **No version change** (2026-11-18, audit 17: `COVERAGE_VERSION` 2): no column changes. RM289 (rows
  of another width), RM291 (an empty quantized label counted as naming no depth range), RM293 (a double
  quote read as text) and audit 17 (a BOM before a comment, a block of blank lines) each changed what
  `read_coverage` gives for some inputs without a bump. **Values change**: every coverage facet's
  `facet_id`, `read_coverage`'s and `alignment_coverage`'s alike, and `alignment_coverage`'s spill, keyed
  by the version, is computed again on its next call, though its windows are the same.

- **No version change** (2026-11-07, RM281: I/D codes per probe on 23andMe v3 and v4): no column
  changes. Rule changed (Decision 2): `23andme_v3` and `23andme_v4` read their `I`/`D` codes per probe
  by the orientation table learned from whole genomes (`probes.id_orientation`), a `flipped` probe's
  codes swapped before the manifest probe reads them; a row the table does not list stays as loaded,
  counted `id_orientation_unverified`. **Values change** on v3 and v4 facets when the manifests are
  configured and the table lists probes: the listed rows get `ref`, `alts`, `gt`, `end_pos` and
  spelled `gt_alleles`, and `resolve_inputs` names the table with the manifests. The table is learned 2026-11-07 on 36 PGP-HMS pairs (23 v3 and 13 v4 people, listed in docs/PROVENANCE.md): v3 128 probes `same` and 45 `flipped`, v4 142 and 40. Over those exports 3,912 of v3's 23,057 I/D rows resolve (1,005 swapped) and 2,194 of v4's 144,375 (503 swapped); the rest are unlisted, on v4 mostly internal ids no probe carries; an empty table reads as the withheld gate did. `RESOLVE_VERSION` 14.

- **No version change** (2026-11-07, audit 16: the WGS band asks every autosome): no column changes.
  **Values change** in `facets`: a VCF facet with a genome's site count and breadth but calls on fewer
  than 22 autosomes (a dense extract of one chromosome) reads `callset_type` null and `absence_means`
  `unknown`, where it read `wgs` and `weak_reference` (Decision 5, "`callset_type` and `absence_means`
  for a VCF"). The type is computed from the calls at every load, never cached, so a load run again
  gets it; a store keeps the old row until its source is loaded again.

- **No version change** (2026-11-07, audit 16: a jackknife replicate with too few sites): no column
  changes. `JACKKNIFE_REASONS` gains `too_few_sites_per_block` (additive): an answered `pca_knn`
  estimate on a panel where leaving some autosome out keeps no more sites than `dim_online` carries no
  jackknife, where it carried standard errors computed from a 0 / 0 ("The PCA path's uncertainty").
  `svd_online` reads a residual below `RESIDUAL_TOLERANCE` of the target's norm as none.

- **No version change** (2026-11-07, audit 16: a null SV claim): no column changes. **Values change**
  in `concordance`: a `<DEL>` or `<DUP>` with a null `sv_claim` on a VCF 4.4 or later facet, or on a
  facet whose `dropped_fields` list INFO `SVCLAIM`, is no longer decomposed into breakends, so against
  another caller's breakends it reads `only_a` and `only_b` where it read `decomposed`, counted in the
  not-decomposed warning as a claim unknown or not read ("Symbolic alleles against breakends"). Files
  before 4.4 decompose as before; an `<INV>` keeps its implicit J.

- **One calls column, landed in 0.0.24** (2026-11-07, RM282: VCF 4.5's SVCLAIM): `calls.sv_claim`
  (`list[Enum]` of `D`, `J`, `DJ`, one per ALT, null where the source wrote none), after
  `alt_copy_numbers`: each ALT's abundance or adjacency claim (Decision 6, "Structural variants").
  Additive, but a new column changes the `calls` schema, so pre-1.0 it breaks a consumer that checks
  the frame's exact columns. INFO `SVCLAIM` leaves `dropped_fields`. Rules: `normalize` splits it with
  its ALT (`NORMALIZE_VERSION` 11), `rejoin_split` joins it in `alts` order (`REJOIN_VERSION` 7),
  `liftover` carries it and withholds it on a swapped row (`LIFT_VERSION` 16), `write_vcf` writes it
  only as VCF 4.5 and counts what a 4.3 export leaves out; `write_vcf_zarr` does not write it.
  `REWRITE_VERSION` 19 and `STATS_VERSION` 3. **Values change** in `concordance`: a `<DEL>` or `<DUP>`
  claiming abundance only (`D`) is no longer decomposed into breakends, so against another caller's
  breakends it reads `only_a` and `only_b` where it read `decomposed`; and the not-decomposed warning
  counts each reason apart, an allele without `end_pos` under its own ("Symbolic alleles against
  breakends"). A store of 0.0.23 migrates with `sv_claim` null, named as not read on the facets whose
  `dropped_fields` list INFO `SVCLAIM`.

- **No version change** (2026-11-06, RM5: the PCA path's uncertainty): no column of `facets`, `calls`
  or `blocks` changes. `infer_ancestry` runs a leave-one-chromosome-out jackknife by default ("The PCA
  path's uncertainty"); `AncestryEstimate` gains `pc_errors`, `vote_stability`, `error_method`,
  `n_jackknife_blocks` and `jackknife_reason` (all null by default), `proportion_errors` is filled on
  `pca_knn` too, and `prive_qp` states `error_method = block_bootstrap` where it bootstrapped. New
  vocabularies `ERROR_METHODS` and `JACKKNIFE_REASONS`. Additive: every field an estimate had keeps its
  value.

- **No version change** (2026-11-06, RM4 follow-up: the karyotype of a genome cut to its indels): no
  column changes. `sex_chromosome_evidence` withholds the estimate of a facet whose `content_filter`
  keeps a class other than SNVs (`indel_only`, `sv_only`) with a new reason, `filtered_content`, in
  `just_vcf.karyotype.UNKNOWN_REASONS` (an open vocabulary), its measurements still reported
  ("Sex-chromosome evidence"); `SexChromosomeEvidence` gains `content_filter` (null by default).
  **Values change**: an indel-only genome half that reads `wgs` since RM4 (above) answers
  `UNKNOWN_KARYOTYPE` with `filtered_content`, where it would have been estimated on the unsplit
  genomes' thresholds; at the person level its callset is withheld as any withheld callset is, neither
  support nor contradiction. An `snv_only` half answers as before. Computed, not stored: no version
  moves.

- **No version change** (2026-11-06, RM4: an indel-only genome half reads `wgs`): no column changes.
  Rule changed (Decision 5): a facet whose `content_filter` is `indel_only` reads `wgs` at
  `MIN_WGS_INDEL_SITES` (116,000) sites and the same 75% breadth; the filter is now decided before
  the type in every loader (the VCF and key=value loaders decided it after). Rule stated (Decision 4):
  `site_genotypes` and somalier's `--unknown` read a `weak_reference` or `reference` silence at a panel
  site only where `absence_is_reference(facet, "snv", force=True)` is True. **Values change** on files
  that already load: a genome cut to its indels with 116,000 sites or more and a genome's breadth reads
  `callset_type = wgs` and `absence_means = weak_reference` where it read null and `unknown` (measured
  2026-11-06 on the six PGP-HMS files named as indel halves, counts only: four of the five that load read
  `wgs`, `indel_only`, `weak_reference`, the two DRAGEN halves among them, at 380,099–960,454 rows; one of
  312,286 rows stays null; the sixth is not a loadable format); `absence_is_reference` stays
  `None` for every class without `force`, and for `snv` and `sv` with it. A panel read of a
  `weak_reference` or `reference` facet that wrote no SNV, or whose classes were not counted, now reads
  its absent sites unknown. No version moves: `callset_type` is computed at each load and no cache entry holds a facet row, and a
  store keeps the values its load gave until the source is loaded again (above).

- **No version change** (2026-11-05, merge audit 15: a stated lineage checked): no column changes.
  `Person.of` checks each `imputed_from` statement once, the chip against the imputed facet, beside
  the checks between callsets, which are unchanged ("Facets of one person", "Checked"). **Values
  change**: `Person.checks` gains that row, so a person holding a chip and the imputation stated from
  it reads `one_person` from it too, `False` where the chip is another person's.

- **No version change** (2026-11-05, merge audit 15: two parents of one ancestor): no column changes.
  `consensus` refuses two parents whose lineages meet, one made from the other or both made from one
  facet not given ("A consensus posterior", "Parents"), where it refused only the first. Nothing it
  still makes changes, so `CONSENSUS_VERSION` stays 5.

- **No version change** (2026-11-07, merge audit 16: abutting blocks of one chain): no column
  changes. `liftover` lets a chain hold a span's piece across a gap ("Lifting", step 2b) when its
  abutting or overlapping blocks of one mapping cover it together, where it asked one block to;
  `LIFT_VERSION` 17. **Values change** only on a chain with a `size 0 0` gap line (or overlapping
  blocks of one mapping): a row whose span crosses that edge and a real gap lifts where it was
  `split_across_chains`. A lifted facet's `facet_id` changes with the version.

- **No version change** (2026-11-05, merge audit 15: a chain repeating part of another): no column
  changes. `liftover` judges a row across a gap of one chain ("Lifting", step 2b) by the chains that
  hold each piece of its span, where it read the chain of the one block per mapping the axis kept;
  `LIFT_VERSION` 15. **Values change** only on a chain in which one chain repeats some of another's
  blocks: a row its gap-spanning chain holds whole lifts, in either order of the chains, where it was
  `split_across_chains` (or, in one order, a `TypeError`). A lifted facet's `facet_id` changes with
  the version.

- **No version change** (2026-11-05, RM282: symbolic alleles against breakends): no stored column
  changes. `concordance`'s `sites` frame, a measurement that is not stored, gains a value of `key`,
  `decomposed`: a `<DEL>`, `<DUP>` or `<INV>` of one facet met by the breakends the other wrote for it,
  as truvari's default `decompose` meets them ("Symbolic alleles against breakends"). **Values
  change**: such a pair was an `only_a` and an `only_b` row and is one row; a lone breakend near a
  breakend the other facet's symbolic allele implies, and a lone symbolic allele whose implied
  breakend lies near the other facet's breakend, read `other_alleles` where they read `reference` or
  `unknown`.

- **No version change** (2026-11-05, RM287: `imputed_from`, a lineage the caller states): no column
  changes. `relation` (a `str`) gains a documented value, `imputed_from`, in
  `links.LINEAGE_RELATIONS` and so in `SINGLE_PARENT_RELATIONS`, written only by
  `state_imputed_from` (Decision 12, "A stated lineage"). **Behaviour changes** where it is stated:
  `person_karyotype` answers once for an imputed facet and its chip, `Person.of` and `check_pedigree`
  check them as one callset, and `consensus` refuses the pair. Nothing changes for facets no caller
  stated it on.

- **Two calls columns, landed in 0.0.23** (2026-11-05, RM287: imputed facets read back):
  `calls.imputation_r2` and `calls.imputation_empirical_r2` (`f32`, null where the source wrote
  none), after `dosage`: minimac's INFO `R2` or Beagle's `DR2`, and minimac's `ER2` (Decision 6,
  "Imputation quality"). Additive, but a new column changes the `calls` schema, so pre-1.0 it breaks a
  consumer that checks the frame's exact columns. INFO `R2`, `ER2` and `DR2` leave `dropped_fields`.
  Rules: `normalize` withholds both on the rows it splits, `rejoin_split` leaves them null on a joined
  row, `liftover` carries them; no step's version moves, since no row any step wrote before changes.
  `REWRITE_VERSION` 18: a rewritten copy declares and keeps the three keys. **No grade changes**:
  `genotype_evidence` does not read them (the lead's decision, for the person's veto). A store of
  0.0.22 migrates with both null, named as not read on the facets whose `dropped_fields` list one of
  the three keys.

- **No version change** (2026-11-03, RM6: across a gap of one chain): `liftover` lifts a sequence row
  whose REF span crosses a gap of one chain outside the bases it changes ("Lifting", step 2b;
  `LIFT_VERSION` 14), where it left every such row behind as `split_across_blocks`. Three reasons are
  added to `UNLIFTED_REASONS` (an open vocabulary, a `str` column), `split_across_chains`,
  `gap_in_change` and `gap_too_large`, and `split_across_blocks` narrows to a span whose first or last
  base is in no block. **Values change**: a lifted facet holds these rows, with a REF longer or
  shorter than the source's by the gap, and its `facet_id` changes with the version.

- **No version change** (2026-11-03, RM5: one panel's methods as one witness): no column of `facets`,
  `calls` or `blocks` changes. `ancestry.consensus` averages the readings of panels not declared
  disjoint and multiplies only across declared-disjoint witnesses ("Combining ancestry estimates");
  `AncestryEstimate` gains `combination` and `witnesses` (null and empty outside a consensus), and
  `ANCESTRY_REASONS` gains `no_continental_groups`. A behaviour change for every consensus.

- **No version change** (2026-11-03, RM269 at the person level): `person_karyotype` weighs a
  `Person`'s facets against each other ("Sex-chromosome evidence", "Weighed against each other"):
  liftovers of one callset answer once, a merge or a consensus is set aside, and independent callsets
  that answer differently withhold the answer as `facets_disagree`. Computed, not stored; no frame
  changes, and what the facet-level functions return is unchanged.

- **No version change** (2026-11-03, RM278: quantized runs from `alignment_coverage`'s depth pass): no
  column of `facets`, `calls` or `blocks` changes. Additive, outside the frames: `alignment_coverage`'s
  `quantize=` (default None, nothing changes without it), `Coverage.quantized` and
  `CoverageFacet.quantize` (both null by default), and the spill's `quantized` group, keyed by the
  edges only when they are given ("Coverage facets" above). `COVERAGE_VERSION` stays 1: no stored
  window changes, and a spill written before is still served.

- **No version change** (2026-11-03, RM278: mosdepth's thresholds file): no column of `facets`,
  `calls` or `blocks` changes. Additive, outside the frames: `CoverageFormat.THRESHOLDS_BED`,
  `Resolution.THRESHOLDS`, `CoverageFacet.thresholds` (null by default), `Coverage.thresholds` (a
  `COVERAGE_THRESHOLDS` frame, null by default) and the karyotype reason `coverage_no_mean`
  ("Coverage facets" above). **Values change**: a quantized coverage facet given to
  `sex_chromosome_evidence` now reads `coverage.reason = coverage_no_mean` where it read null with
  nothing measured, and beside a windows facet on one build it no longer makes the pairing
  `several_on_build`. A headerless five-column BED whose last column is a whole number, read as a
  regions file before, is refused unless `kind=` states it. `COVERAGE_VERSION` stays 1: no input read
  before gives other intervals.

- **An enum member, landed in 0.0.22** (2026-10-27, F23: a source REF that states no base):
  `RefCheck.UNSTATED` (`unstated`), a source REF made only of `N` where the reference reads a base,
  the REF DRAGEN's and Canvas's copy-number VCFs write on every record. Adding a member changes the
  `pl.Enum` dtype of `calls.ref_check`, a schema change; pre-1.0, it breaks a consumer that matches on
  the three values. Rule changes (Decision 2): `resolve_ref` writes `unstated` where it wrote
  `mismatch` (`RESOLVE_VERSION` 13); `liftover`, `write_vcf` and `write_vcf_zarr` take such a row as
  they take a `match` when no ALT is a sequence allele, and leave it behind (`source_ref_unstated`,
  `LIFT_VERSION` 13) or refuse it (`ref_unstated`) when one is (merge audit 13, 2026-10-28);
  `mint_vrs_ids` mints its REF slot and withholds a sequence ALT as `ref_unstated` (`MINT_VERSION` 4);
  `normalize` leaves it as written, counted; `query` answers from it neither `stated` for a sequence
  ALT nor `site_genotyped`; `concordance` leaves a sequence ALT out (`excluded`, `ref_unstated`) and
  reads no such row for another facet's allele at its position, and `consensus` states no allele from
  it and is silent there as `ref_unstated` (`CONSENSUS_VERSION` 5; 2026-10-31); `genotype_evidence`,
  `genotype_evidence_at` and `reference_support` grade no genotype on it, `grade_basis = ref_unstated`
  (a new `GradeBasis` member in those computed frames, none stored; 2026-10-31), and
  `sex_chromosome_evidence` counts no ALT on it (2026-10-31), and `read_site_genotypes`, behind
  relatedness and ancestry, reads no genotype from it at a panel site, `basis = ref_unstated` (a new
  `SiteBasis` member in that computed frame, counted by ancestry as `n_sites_ref_unstated`, none
  stored; 2026-10-31); `cis_phased_blocks` takes no slot of it into a block, REF included, and
  withholds a block it would join as `ref_unstated`, which moves only `reference_alleles=True`
  (2026-10-31); `facets.variant_classes`, counted at
  load before any REF is read, cannot apply the rule and counts such an ALT by its lengths. **Values change**: the 1,324 rows of the three PGP-HMS copy-number files
  F23 measured were all `mismatch` and none lifted; all are `unstated`, and 1,224 lift. A store of
  0.0.21 migrates with the enum widened and its values kept, its facets holding such rows named.

- **No version change** (2026-10-26, F32: a breakend's mate in the Zarr export): no column changes.
  `write_vcf_zarr` names a breakend mate inside `variant_allele` as `write_vcf` names it and lists
  every mate contig in `contig_id` ("VCF Zarr export" above). **Values change** in the store only:
  under `stored` a mate the source spelled `chr2` is stored `2`, under `chr` a `2` is stored `chr2`,
  and `contig_id` gains an entry per mate contig no row stands on.
- **No version change** (2026-10-26, assembly mates lifted and compared): no column changes.
  `liftover` lifts a breakend whose mate is in angle brackets (`C[<ctg1>:7[`, a contig of the
  `##assembly` file) by its own position, keeping the mate as written and turning the form by POS's
  strand alone ("Lifting breakends", step 7), where it left the row behind as
  `breakend_mate_not_lifted`. Lifted facets get a new `facet_id` (`LIFT_VERSION` 12). `concordance`
  compares such a mate by its text as written and no longer leaves it out as `contig_not_shared` when
  the two collections differ ("Breakends"). **Values change**: such rows are lifted, and compared.
- **No version change** (2026-10-26, F30's `source` mates): no column changes. Under
  `contig_names="source"`, `write_vcf` writes a breakend mate on a contig the facet does not know as
  the ALT spelled it, where it wrote the canonical name, and refuses one ALTs spelled two ways; a
  contig the facet knows keeps the facet's spelling ("Lifting breakends" above). **Values change** in
  the written file only, under `source`: a chr-named source's mate on a contig with no row and no
  header line comes back `chr2`, where it was written `2`.
- **No version change** (2026-10-26, F30's assembly mates): no column changes. `write_vcf` declares
  no `##contig` line for a breakend mate in angle brackets (`]<ctg1>:7]T`, a contig of the
  `##assembly` file) and writes that ALT as held under every style, and declares only the mates of
  the rows it writes ("Lifting breakends" above). **Values change** in the written header only: the
  `##contig=<ID=<ctg1>>` line, and a line for a mate only a left-out row named, are gone.
- **No version change** (2026-10-26, F30: a breakend's mate written as CHROM is): no column
  changes. `write_vcf` writes the mate contig inside a breakend ALT under the `contig_names` style
  CHROM is written under, and declares every contig a written ALT names ("Lifting breakends" above).
  **Values change** in the written file only: under `stored` a mate the source spelled `chr2` is
  written `2`, and the header gains a `##contig` line per mate contig no row stands on.
- **No version change** (2026-10-26, RM6: breakends lifted): no column changes. `liftover` lifts
  breakends by their own position and each mate's ("Lifting breakends" above), where it left every
  one behind as `breakend_not_lifted`. `UNLIFTED_REASONS` gains `breakend_mate_not_lifted`,
  `breakend_ends_apart`, `breakend_ends_reversed` and `breakend_distance_changed` (an open
  vocabulary); `breakend_not_lifted` stays, narrowed to the breakends the lift cannot read (an ALT
  with brackets that is none of the four forms, a breakend beside another kind of allele, a REF of
  more than one base). Lifted facets get a new `facet_id` (`LIFT_VERSION` 11), and a lifted facet's
  `contig_map` also lists the contigs only a breakend ALT names. **Values change**: lifted breakend
  rows appear, and the reason of those left behind. A narrowed meaning is a break of an open
  vocabulary, pre-1.0.

- **No version change** (2026-10-26, RM282 breakends in concordance): no column of `facets`, `calls`
  or `blocks` changes, and `sites` keeps its columns. `concordance` compares breakends ("Breakends",
  above): `key` adds `breakend`, `sv_kind` takes `BND`, `SvMatching` adds `bnddist` (100).
  **Values change**: a breakend, counted in `excluded` as `breakend` before, is now a row of
  `sites`, one per adjacency, so `sites`, `summary` and RM279's atlas (class `sv`) count it.
  `EXCLUDED_REASONS` drops `breakend`, which nothing emits any more, and adds `single_breakend` and
  `breakend_unparsed`; `contig_not_shared` also covers a breakend whose mate lies on such a contig.
  The removal is a break of an open vocabulary, pre-1.0.

- **No version change** (2026-10-26, RM3's reference-supported positions): no column of `facets`,
  `calls` or `blocks` changes. `reference_support` and `absence_support` are computed on demand, as
  `genotype_evidence_at` is ("Graded genotype evidence"; Decision 4), and `REFERENCE_SUPPORT` is
  their answer's shape, outside the three frames. `absence_is_reference` answers as before. Additive:
  minor.

- **No version change** (2026-10-26, F9's row sample): no column changes. The rows `resolve_ref`
  scores to infer an array's build and check its strand leave out rows not over one base, so a Genos
  insertion site (`G/G` inserted after a `G`) is no longer scored as an SNV at its anchor
  (`RESOLVE_VERSION` 12). A facet's inferred `assembly_label`, its `strand_check`, and the rows a
  mixed strand withholds can change where such rows tipped the scores. Values only.

- **No version change** (2026-10-26, RM4's GRCh36 lengths): no column changes. `infer_assembly`
  knows NCBI36's primary-chromosome lengths, so a VCF, or a coverage facet, whose `##contig` or BAM
  header lengths are build 36's gets `assembly_label = GRCh36`, basis `inferred`, where it was null.
  A value that was unknown becomes known; no known value changes. Additive: minor.

- **No version change** (2026-10-26, RM4's NCBI36 accessions): no column changes. NCBI36's
  assembled molecules' RefSeq accessions (`NC_000001.9` … `NC_000024.8`) map to canonical `chrom`
  (Decision 7), from NCBI's NCBI36 assembly report, as GRCh37's and GRCh38's do. **Values change**
  on files that already load: a contig named by one reads as `1`…`Y` in `calls.chrom` and
  `contig_map`, where it kept its accession, and a header naming its chromosomes so gets
  `assembly_label = GRCh36` from their lengths, where it was null. The `chrom` change is a known
  value replaced, not an unknown filled, so it is a rule change on existing files, not an additive
  one; the load spill is keyed by its rows' bytes, so a cached load of such a file is written again,
  never read back with the accession.

- **No version change** (2026-10-26, RM6: symbolic SVs lifted): no column changes. `liftover` lifts
  symbolic SVs and copy-number segments by both ends ("Lifting symbolic SVs" above), where it left
  the SVs behind as `allele_not_sequence` and lifted a segment with its `end_pos` cut to its REF span.
  `UNLIFTED_REASONS` gains `breakend_not_lifted`, `sv_end_unlifted`, `sv_ends_apart`,
  `sv_ends_reversed` and `sv_length_changed` (an open vocabulary). Lifted facets get a new `facet_id`
  (`LIFT_VERSION` 9). **Values change**: a lifted segment's `end_pos`, and breakends' reason.

- **No version change** (2026-10-26, RM6: blocks lifted): no column changes. `liftover` lifts the
  `blocks` frame ("Lifting blocks" above), where the lifted facet had none; `Lifted` gains
  `block_reasons`. Lifted facets get a new `facet_id` (`LIFT_VERSION` 8). Additive: minor.

- **No version change** (2026-10-26, RM276's store migration): no column of `facets`, `calls`,
  `blocks` or `links` changes. `migrate_store` rewrites a store of an older version to this one by a
  step per bump since 0.0.14 ("Store migration" above); the manifest gains `migrations` (empty by
  default, so `store_layout` stays 1 and every existing manifest reads as before), and `loaded()`'s
  warnings gain a line per value a migration filled unknown. A store of another version is still
  refused on read, now with a message naming the call that migrates it, or saying it is from a later
  just-vcf. Additive: minor. From now on a version bump that changes a stored frame comes with its
  step in `just_vcf.store_migration`, or the suite fails.

- **No version change** (2026-10-26, RM3's insertion points and Genos spans): no column's shape
  changes. `resolve_ref` reads an insertion point's anchor base (CGI's native files, a CASAVA indel
  table, Genos) and REF over a Genos row's stated span ("How RM3 fills these slots" above;
  `RESOLVE_VERSION` 10); `normalize` aligns the anchored rows and anchors a deletion at a contig's
  first base on the base after (`NORMALIZE_VERSION` 9). Rows that stayed unread now get `ref`,
  `alts`, `gt` and `end_pos`, except a point whose every called haplotype is the empty allele, which
  stays unread (`RESOLVE_VERSION` 11, "How RM3 fills these slots"). **Not additive for a reader of a resolved CGI or CASAVA facet's alleles**:
  an insertion point's `alts`, `gt_alleles` and `source_alleles` are now spelled with the anchor base
  (`["", "GG"]` read `["G", "GGG"]`), its `ref_check` goes from `not_run` to null, and one before a
  contig's first base moves from `pos` 0 to 1. The loaded frame is unchanged. Allowed before 1.0 and
  said so in the changelog; rejected: leaving the alleles unanchored beside `ref` = the anchor, which
  every reader of `[ref] + alts` (VRS, `write_vcf`, concordance) would read as an SNV.

- **Two enum members, outside the three frames** (2026-10-26, RM274's first-degree split):
  `RelationBand.PARENT_CHILD` (`parent_child`) and `RelationBand.FULL_SIBLINGS` (`full_siblings`),
  just-vcf's own terms, in the `band` `pl.Enum` of `RELATEDNESS_FRAME` and `PEDIGREE_CHECKS` and in
  `EXPECTED_KINSHIP`'s `expected_bands` ("Relatedness and pedigrees" above). No column of `facets`,
  `calls` or `blocks` changes, so by RM274's precedent no `SCHEMA_VERSION` change; the lead's call at
  merge. Legality: the vocabulary grows without a removal or a rename, but the change is **not
  additive for a reader of `band`**. A pair that read `first_degree` now reads `parent_child` or
  `full_siblings` wherever its IBS0 share is told, so `first_degree` narrows from "first degree" to
  "first degree, the kind not told", and a consumer selecting `band == "first_degree"` gets fewer rows.
  That is a redefinition of a value a consumer reads (§8 says add, not redefine), allowed before 1.0
  and said so in the changelog; no sibling repo reads `band` (just-prs and just-dna-lite checked
  2026-10-26). The pedigree check's rule changes with it: a parent link measured `full_siblings`
  (or the reverse) is `disagrees`, where it was `agrees`. Rejected: a separate nullable column (say
  `first_degree_kind`) beside an unchanged `band`, strictly additive but a second column every reader
  must join to the first to know what a pair is.

- **No version change** (2026-10-26, RM278's person-level coverage): no column of `facets`, `calls` or
  `blocks` changes. Three nullable or defaulted fields outside the frames: `CoverageFacet.subject`,
  `Person.coverage` (empty by default) and `SexChromosomeEvidence.coverage_pairing` (null from
  `sex_chromosome_evidence`, which is unchanged). Additive: minor.

- **No version change** (2026-10-26, an allele index `gt` cannot hold): the VCF, key=value and Nirvana
  loaders count a genotype whose index names an allele of the row past 255 (`0/300` over 300 ALTs)
  under its own warning; the frame is as before (`gt [0, null]`). Widening `gt` to `u16` is left to
  the person (Decision 2, "Genotype text that is not allele indices").

- **No version change** (2026-10-25, genotype text that is not allele indices): the key=value table
  and Nirvana JSON withhold such a genotype whole (`gt`, `gt_alleles`, `phased` null, `source_gt`
  kept), where they read its readable slots (`0/x` was `[0, null]`). No column's shape changes; `gt`
  gains a stated reason to be null (Decision 2, "Genotype text that is not allele indices").

- **No version change** (2026-10-24, layer 7, `hq` through a split): `normalize` writes a split row's
  `hq` null on each GT slot it writes `.` (the slot held another ALT), and the row's `hq` null when no
  slot keeps a score, so `hq` holds one score per called GT slot, as every loader writes it. Before,
  the parent's whole list stayed on every split row (`NORMALIZE_VERSION` 8). `rejoin_split` joins
  `hq` per slot, as it joins GT, so `normalize`'s rows and other tools' (bcftools copies HQ whole, vt
  keeps it on a row's own slot) give the parent's scores back (`REJOIN_VERSION` 5). Grades do not
  move: `genotype_evidence` reads `hq` only on a fully called genotype, and a split row with a `.` slot
  is not one.

- **No version change** (2026-10-24, layer 7, a VCF's haplotype qualities): the VCF loaders read
  FORMAT `HQ` into `calls.hq` ("A VCF's haplotype qualities"), a column 0.0.19 defined as VCF's HQ
  and filled from CGI's native files only. No column's shape or meaning changes, so `SCHEMA_VERSION`
  stays; a VCF facet with HQ now has `hq` where it was null, and `FORMAT/HQ` leaves its
  `dropped_fields` (an HQ declared with a Number other than `2`, `P` or `.` stays there). Rules
  changed: `genotype_evidence` grades such a row by its lowest HQ where GP, GL and GQ do not
  (basis `hq`, unchanged), so a VCF reference genotype with HQ is `quantified` where it was
  `gt_only`; `consensus` weighs it by its band (`CONSENSUS_VERSION` 4). `REWRITE_VERSION` 10: the
  rewritten copy declares and keeps HQ.
  `write_vcf` writes `hq` as FORMAT `HQ`, declared `Number=2`, so a CGI `var` facet's scores survive
  its VCF export and a VCF with HQ round-trips; a haploid row is written `51,.`, which the loader
  reads back as `[51]`, and a row of more than two GT alleles has its `hq` left out, counted.
  `write_vcf_zarr` writes `hq` as `call_HQ` on the ploidy dimension, a row of any ploidy whole.

- **A calls column, landed in 0.0.19** (2026-10-24, layer 7, CGI `var` confidence): `calls.hq`
  (`list[u16]`, parallel to `gt`), each haplotype's score, filled from CGI's native files'
  `varScoreEAF` ("CGI's allele scores", Decision 6); null from every other loader. Additive. Rules
  changed: `genotype_evidence` grades a fully called genotype whose every slot is scored by the lowest
  score (basis `hq`), so a CGI `var` or masterVarBeta row is `quantified` where it was `gt_only`, and
  the method-error atlas bands it; `consensus` weighs such a row by its band's rate where the atlas
  measured one (`CONSENSUS_VERSION` 3). `liftover` carries `hq` (`LIFT_VERSION` 7) and `rejoin_split`
  keeps it where the split rows agree (`REJOIN_VERSION` 4). `varScoreEAF` and
  `allele<n>VarScoreEAF` leave CGI's `dropped_fields`.

- **No version change** (2026-10-24, layer 7, the options for desk #94–#96): no column of `facets`,
  `calls` or `blocks` changes, and no default output does. `BlockGrade` (`block_grade=` on
  `genotype_evidence`, `genotype_evidence_at` and `consensus`) names the rule a `ref` block is graded
  by: `likelihoods` (the default, as before), `gq`, or `lower_of_gq_and_likelihoods` ("Graded
  genotype evidence", the block rule). A non-default rule enters the consensus `facet_id`; the default
  leaves it as it was. `consensus(prior=)` also takes an `AlleleFrequencyPrior`, a caller's
  allele-frequency table (`ALLELE_FREQUENCIES`, "A consensus posterior"), and `CONSENSUS_SUPPORT`
  gains `prior` (`flat`, or the table's name), its last column: a sidecar outside the three frames,
  as `banded` was, so by that precedent no version change; whether it takes one is the lead's call at
  merge. Every other support column, and every default row, is as before.

- **No version change** (2026-10-23, calibrating the consensus, layers 5 and 7): no column of
  `facets`, `calls` or `blocks` changes. The atlas gains the key columns `a_band` and `b_band` and its
  rows per cell of the two sides' confidence bands; `METHOD_RATES` and `FACET_RATES` gain
  `confidence_band`; `CONSENSUS_SUPPORT` gains `banded`. Rules changed: a consensus row stated in a
  measured band of its method's confidence is weighted by that band's rate (`CONSENSUS_VERSION` 2),
  and a consensus given an atlas with region rows and no regions warns.

- **No version change** (2026-10-23, the lead's three follow-ups to that audit): no column changes.
  Rules changed: `reference`'s two conflict checks compare base names as written, before either is
  `<file>`, and their warnings name no file; a `caller_version` written as a path is `<path>`, as a
  step's version is, compared as written first (Decision 5); `ftdna_bigy`'s `family` is
  `variant_calls`, so `chip_absence` refuses a Big Y facet as not an array. Values change on facets
  these reach.

- **A facet column, landed in 0.0.18** (2026-10-23, the lead's decision on GL and PL): `facets.gl_source` (`schema.GlSource`: `gl`, `pl`, `gl_over_pl`) names the FORMAT key `gl` is read from (Decision 5). Adding a column changes the `facets` schema; `SCHEMA_VERSION` went to 0.0.18 at merge. No rule changes: `gl` loads as before.

- **No version change** (2026-10-23, the audit of 5b6ec3b..01fca0b): no column changes. Rules
  changed: a lifted facet's `reference` is null ("Lifting", step 5; `LIFT_VERSION` 6); `reference`
  and a method step's reference and chain options keep a base name only when it is a known
  reference's, else `<file>`, and a step's `tool` or `version` written as a path is `<path>`
  (Decision 5); `chip_absence` reads only a `genotype_table` facet as an array; `write_vcf_zarr`
  writes a PSL-phased row unphased and names the `fileformat` `write_vcf` would. Values change on
  facets these reach.

- **No version change** (2026-10-23, RM274's pedigree check, layer 4): two computed frames outside the
  three, `EXPECTED_KINSHIP` and `PEDIGREE_CHECKS` ("Relatedness and pedigrees" above). No column of
  `facets`, `calls` or `blocks` changes; a pedigree individual is now matched to a `subject` by id.

- **An enum member, landed in 0.0.17** (2026-10-23, RM2's CGI hapLink): `PhaseSetKind.CGI_HAPLINK`
  (`cgi_haplink`), CGI's `hapLink` as a phase set, just-vcf's own term. Adding a member changes the
  `pl.Enum` dtype of `calls.phase_set_kinds` and of `cis_phased_blocks`' `phase_set_kind`, which is a
  schema change. Rule changes (Decision 2): CGI's native rows fill `phased`, `phase_sets` and
  `phase_set_kinds` from `hapLink`, where they were null, and `hapLink` leaves `dropped_fields`;
  `cis_phased_blocks` gives one block per hapLink and chromosome; `write_vcf` writes a haplotype
  phased by a hapLink `/`, with no PS (VCF has no field for a hapLink, and `|` without its set would
  read back as the chromosome's implicit set), and `write_vcf_zarr` its `call_genotype_phased` false.
  Values change on CGI files that already load.

- **No version change** (2026-10-23, RM2's CGI read counts): no column changes. Rule changed
  (Decision 3): a `masterVarBeta` row fills `ad` and `source_alleles` from its per-allele read counts,
  where they were null. Values change on files that already load; `var` rows are unchanged.

- **No version change** (2026-10-23, the audit of RM282's derived steps): no column changes. Rule
  changed in `liftover`: a swapped row's `alt_copy_numbers` are null, as its `dosage` is
  (`LIFT_VERSION` 3). `normalize` gets a new `facet_id` (`NORMALIZE_VERSION` 6) for RM282's rule,
  which changed its output without a bump: per-ALT SV columns split with their ALT, a moved row's
  intervals cleared. Rule changed in `rejoin_split`: a joined site keeps `sv_type` and `copy_number`
  where its rows agree and concatenates `cipos`, `ciend` and `alt_copy_numbers` in its `alts` order,
  where it wrote them null (`REJOIN_VERSION` 2).

- **Additive, landed in 0.0.15** (2026-10-23, PSL/PSO/PSQ phase sets, layer 8): two
  nullable `calls` columns, `phase_set_ordinals` and `phase_set_qualities` (Decision 2, "How the VCF
  loader reads PSL"), and three columns of the computed `cis_phased_blocks` frame, `withheld_chrom`,
  `withheld_pos` and `withheld_allele`. A new nullable column is a minor bump by the rule above,
  0.0.15; `liftover` and `rejoin_split` carry the two columns (`LIFT_VERSION` 5, `REJOIN_VERSION` 3). Values change
  on VCF 4.4+ files that declare PSL: they loaded with PSL dropped (or not at all, Number=P, P10), and
  now carry its sets, and `phased[0]` where PSL names the first slot's set.

- **No version change** (2026-10-23, RM274): no column of `facets`, `calls` or `blocks` changes.
  Added outside the three frames: `RELATEDNESS_FRAME` and the two pedigree frames ("Relatedness and
  pedigrees" above). `Person.of`'s default check is now `same_person`.

- **Four facet columns, landed in 0.0.16** (2026-10-23, layer 2, the method chain):
  `reference`, `aligner`, `aligner_version` and `method_steps` (Decision 5), all nullable and additive,
  and `phasing_method` now filled from the chain's one `phase` step. A new nullable column is a minor
  bump by the rule above, 0.0.16. `facet_id` digests none of them.

- **No version change** (2026-10-23, RM281's written no-calls): no column changes, no enum member
  added. Rule changed (Decision 4): `chip_absence` gives a site the export writes as a no-call
  (`--`, `0 0`) `no_call`, where it gave `in_export`; `in_export` now means a genotype. Computed on
  request, so nothing stored changes.

- **No version change** (2026-10-23, RM281's I/D calibration): no column changes. Rule changed
  (Decision 2): `I`/`D` codes are resolved only on a chip `probes.ID_CALIBRATION` passes
  (`23andme_v5`, `ancestrydna_v2`); every other chip's code rows stay as loaded, counted
  `id_orientation_unverified`. Values change on `23andme_v3`, `23andme_v4`, `23andme_v1_v2`, Final
  Report and unknown-chip facets when the manifests are configured. `RESOLVE_VERSION` 8.

- **One facet column, landed in 0.0.12** (2026-10-23, RM273): `facets.subject`, the caller's
  label for the person a facet belongs to, supplied at `load(..., subject=...)` and inherited by every
  derived facet. Nullable and additive. `facet_id` does not digest the subject (Decision 5).

- **No version change** (2026-10-23, RM276, the durable store): `Store` holds the four frames per
  facet as parquet with a manifest, and `write_vcf_zarr` exports one facet's calls ("The durable
  store"). No column of any frame changes; `SCHEMA_VERSION` is not bumped.

- **A fourth frame, landed in 0.0.13** (2026-10-23, RM275, the `links` frame): `Loaded.links`
  (Decision 12), and no column of `facets`, `calls` or `blocks` changes. Rules added: every derived step adds a lineage link and
  carries its parent's; a load of several facets links them (`caller_split`, `appended_export`);
  `link_disagreements` states how `links` agrees with `derived_from` and `relation`.

- **Additive, landed in 0.0.14** (2026-10-23, RM282 structural-variant facets): five
  nullable `calls` columns, `sv_type`, `cipos`, `ciend`, `copy_number` and `alt_copy_numbers`
  (Decision 6, "Structural variants"). Rules changed: `<CN0>`, `<CN2>`… end at INFO `END` (the `end_pos`
  rule); an `ALT .` record with a copy number is a call, not a block (Decision 4); `vrs_withheld` gives
  `sv_no_vrs_model` for an SV allele where it gave `symbolic` (`symbolic` now names only symbolic
  alleles that are no variant). Values change on SV and CNV files that already load.

- **No version change** (2026-10-23, RM284): no column changes. A computed frame,
  `cis_phased_blocks`, exports the phase sets as VRS CisPhasedBlocks ("CisPhasedBlock export").

- **No version change** (2026-10-23, RM281's allele pairs): no column changes. Rule changed (Decision
  2, "The strand of an array's genotypes"): in a `strand_check = mixed` facet, a withheld row whose
  rsid names a configured manifest's SNV probe, with a pair that holds the reference base and is not
  `A/T` or `C/G`, is read by that pair: forward as written, or minus with `gt_alleles` complemented.
  Values change on mixed facets when the manifests are configured. `RESOLVE_VERSION` 6.

- **No version change** (2026-10-23, RM281's chip manifests): no column changes. Rule added (Decision
  2): `resolve_ref` resolves an array's `I`/`D` rows against the indel probes of the Illumina manifests
  under `JUST_VCF_MANIFESTS_DIR`, filling `ref`, `alts`, `gt`, `end_pos` and replacing `gt_alleles`'
  codes with the site's sequences (`source_gt` keeps them). Values change on array facets with such
  rows when the manifests are configured; without them nothing changes but the warning's wording.
  `RESOLVE_VERSION` 5.

- **No version change** (2026-10-23, RM269 with coverage): `sex_chromosome_evidence` takes an
  optional coverage facet and its result a nullable `coverage` field; it may now answer `XX` and `XO`.
  Not stored, so no frame changes.

- **No version change** (2026-10-23, RM278 coverage facets): no column of `facets`, `calls` or
  `blocks` changes. `read_coverage`, `alignment_coverage` and `callable_sites` return their own
  `Coverage` shape beside the frames ("Coverage facets", above).

- **No version change** (2026-10-26, RM282 SV concordance): no column of `facets`, `calls` or
  `blocks` changes. `concordance`'s own frames gain what an SV pair needs: `sites` adds `sv_kind`,
  `b_alt`, `a_end_pos`, `b_end_pos`, `size_similarity`, `reciprocal_overlap` and `ci_needed`, `key`
  adds `extent`, `summary` groups by `sv_kind` too, and `excluded` counts breakends as `breakend`.
  **Values change**: a symbolic allele, counted in `excluded` as `symbolic` before, is now a row of
  `sites`, so `sites`, `summary` and RM279's atlas (class `sv`) count it. Additive otherwise.

- **No version change** (2026-10-23, RM277 concordance): no column changes to `facets`, `calls` or
  `blocks`. `concordance` returns its own frames ("Concordance between two facets"), a measurement
  beside the facets, not a facet.

- **No version change** (2026-10-23, CGI native `callset_type`): no column changes. Rule changed
  (Decision 5, RM4): a `var` or `masterVarBeta` whose header has no whole-genome `#TITLE` is typed from
  its rows, where it was null. `absence_means` stays `blocks`. Values change on files that already
  load.

- **No version change** (2026-10-23, classes of CGI and key=value facets): no column changes. Rule
  stated (Decision 4): CGI's native files and the PGP key=value table fill `variant_classes`,
  `content_filter` and `content_filter_basis` as a VCF does, from the rows and the file name. They
  wrote null. Values change on files that already load; `absence_is_reference` is unchanged for them
  (their absence is `blocks` and `unknown`), but a consumer gating by class now has the classes.

- **No version change** (2026-10-23, the appended export's build): no column changes. Rule changed
  (Decision 8, "Two exports in one file"): an appended export's facet gets no `assembly_label` from
  the first export's preamble; null until `resolve_ref` infers it from the rows (F9). Values change on
  files that already load, where the first export states a build.

- **No version change** (2026-10-23, the empty allele): no column changes. Rule stated: a zero-length
  allele is `""` in every allele column (Decision 2). Values change on files that already load: an
  upload's ALT `-` (F12) and Genos's `-` were `"-"` and are now `""` (`source_gt` keeps the text);
  `""` is an `indel` in `variant_classes` and a site in RM4's count; `normalize` anchors CGI's native
  deletions as it anchored F12's (`NORMALIZE_VERSION` 5); `mint_vrs_ids` mints a resolved `""` ALT,
  which it withheld as `not_sequence` (`MINT_VERSION` 2); `write_vcf` refuses an empty REF as
  `ref_unresolved`, where it wrote it.

- **No version change** (2026-10-23, `normalize` on resolved array rows): no column changes. Rule
  changed in `normalize` ("Normalizing", step 2): in a facet read from a file, a row with `ref` set and
  no `source_ref` (an array row, a split Living DNA genotype) is aligned and trimmed, where it passed
  through as unchecked. Normalized facets get a new `facet_id` (`NORMALIZE_VERSION` 4).

- **An enum member, landed in 0.0.11** (2026-10-23, RM2's CGI question): `AbsenceMeans.REFERENCE`
  (`reference`), "every position the file omits was called reference by its producer", just-vcf's own
  term. Adding a member changes the `pl.Enum` dtype of `facets.absence_means`, which is a schema
  change, which landed in 0.0.11. Rule change: a CGAPipeline VCF typed `wgs` gets `reference` where it got `blocks`, and
  `absence_is_reference` answers True for it (Decision 4). Values change on files that already load.

- **No version change** (2026-10-23, `dropped_fields`): no column changes. Rule stated: `[]` means the
  loader read the file's fields and dropped none, null that the format has no notion of fields
  (Decision 5). 23andMe-layout tables and a Genos file without `##Columns=` wrote null; they now write
  `[]`. Values change on files that already load.

- **No version change** (2026-10-22, F4): no column changes. Rule added in `resolve_ref` (Decision 2):
  a Living DNA run-together indel genotype is split against the reference, so `gt_alleles` is set on
  rows where it was null, and `ref`, `alts`, `gt`, `end_pos` where one allele alone is the reference.
  A split row with `gt_alleles` set and `ref` null is a new combination for that format (an `I`/`D` row
  already had it). `RESOLVE_VERSION` 4.

- **No version change** (2026-10-22, RM6: lifted rows normalized): no column changes. Rule changed in
  `normalize` ("Normalizing", step 2): rows of a `liftover_to` facet are left-aligned and trimmed on
  the target, where they passed through as unchecked. A lifted row that moves follows the moved-row
  rules; a swapped one keeps no `gl`, `gp` or `ad` when it moves, since its `source_alleles` are not
  its new `[ref, alt]` (counted, as for any row). Normalized facets get a new `facet_id`
  (`NORMALIZE_VERSION` 3).

- **No version change** (2026-10-22, RM4's marker overlap): no column changes. `chip` gains two values,
  `illumina_gsa` and `illumina_omniexpress` (an open vocabulary stored as `str`), and is now inferred for
  FTDNA (`ftdna`, `ftdna_space`) and MyHeritage-style (`rsid_result_csv`) exports and for Final Reports
  that name no manifest, where it was always null. Values change on such facets.

- **No version change** (2026-10-22, F3): no column changes. Rule added: a second export appended to a
  23andMe-layout file in the two-allele layout is its own facet, `relation = appended_export`, a new
  value of the open `relation` vocabulary (Decision 8, "Two exports in one file").

- **Rule change, still 0.0.10** (2026-10-22, F15): a sequence ALT is `ACGTN` bases only, in the
  variant-class rule (`variant_classes`) and in the callset's site count (RM4). An ALT of other letters
  (`CNV`, an ambiguity code) gets no class and is no site, counted in a load warning. Values change on
  files with such ALTs; no column changed, so no version bump.

- **No version change** (2026-10-22, RM6's minus-strand indels): no column changes. Rule changed in
  `liftover` ("Lifting", step 3): minus-strand indels are re-anchored and lifted, where they were left
  behind; `indel_minus_strand` now names only those that land at a target contig's first base. Lifted
  facets get a new `facet_id` (`LIFT_VERSION` 2).

- **No version change** (2026-10-22, RM6's gVCF output): no column changes. Rule added: writing
  blocks back out (Decision 4).

- **Three facet columns, landed in 0.0.10** (2026-10-22, RM4's chip detection and F13):
  `facets.chip`, `facets.chip_basis` and `facets.strand_check`, all nullable and additive, which by
  the rule above is a minor bump, 0.0.10. Rule change in `resolve_ref`:
  in a `mixed` facet, array rows that are not strand-safe keep `ref` with `alts` and `gt` null
  (Decision 2), a new null combination on rows that were filled before.

- **0.0.29** (2026-12-25, RM355): `blocks.ploidy` (`u8` or null), the haplotypes a block's own GT was written with
  (the entry at the top of this list).

- **0.0.28** (2026-12-23, RM320): `facets.stated_library`, `stated_aligner`, `stated_route` (`str` or null), the
  library, aligner and route the caller states (the entry at the top of this list).

- **0.0.27** (2026-12-12, RM314): `calls.source_ref_read` (`bool` or null), whether the loader read a REF from the
  source for the row (the entry at the top of this list).

- **0.0.26** (2026-12-11, RM310): `calls.extra` (`struct`, only on a load given `keep_fields`), the
  kept INFO and FORMAT keys (the entry at the top of this list).

- **0.0.25** (2026-12-05, RM282): `calls.svlen` (`list[u32]` or null), each ALT's stated INFO
  SVLEN (the entry at the top of this list).

- **0.0.24** (2026-11-07, RM282): `calls.sv_claim` (`list[Enum]` or null), each ALT's VCF 4.5
  SVCLAIM (the entry at the top of this list).

- **0.0.23** (2026-11-05, RM287): `calls.imputation_r2` and `calls.imputation_empirical_r2` (`f32` or
  null), each site's imputation quality (the entry at the top of this list).

- **0.0.22** (2026-10-27, F23): `RefCheck.UNSTATED`, a member of `calls.ref_check`'s enum (the entry
  at the top of this list).

- **0.0.21** (2026-10-26, the manifests that read REF): `facets.resolve_inputs` (`str` or null), a
  digest of the chip manifests `resolve_ref` read an array's rows with, inherited by derived facets;
  on a consensus, a digest of its parents' REF states. Additive. A store of 0.0.20 migrates with it
  null, named as not recorded on its resolved array facets and its consensus facets. Rule change in
  the store: `REF_STATE` gains it, so the same array resolved without and then with manifests, or a
  consensus rebuilt over parents in other REF states, is refused (`StoreConflictError`) where it was
  reported `present`.

- **0.0.20** (2026-10-26, the rule that read REF): `facets.resolve_version` (`u32` or null), the
  `RESOLVE_VERSION` that read the facet's REF, inherited by derived facets. Additive. A store of
  0.0.19 migrates with it null, named as not recorded on its resolved facets. Rule change in the
  store: re-adding a held facet in another REF state is refused (`StoreConflictError`) where it was
  reported `present`.

- **0.0.19** (2026-10-24, CGI's allele scores): `calls.hq` (`list[u16]` or null). Additive.

- **0.0.18** (2026-10-23, the PL/GL source): `facets.gl_source` (`gl`, `pl`, `gl_over_pl` or null). Additive.

- **0.0.17** (2026-10-23, the CGI leftovers): `PhaseSetKind.CGI_HAPLINK` (the `phase_set_kinds` dtype gains a
  member); CGI masterVarBeta fills `ad`; CGI `var` 1.x layouts tested.

- **0.0.16** (2026-10-23, layer 2's method chain): `facets.method_steps`, `reference`, `aligner`,
  `aligner_version`. Additive; `phasing_method` now comes from the phase step.

- **0.0.15** (2026-10-23, PSL phase sets): `calls.phase_set_ordinals` (PSO) and `phase_set_qualities` (PSQ);
  PSL read into `phase_sets` with kind `psl`. Additive.

- **0.0.14** (2026-10-23, RM282): `calls.sv_type`, `cipos`, `ciend`, `copy_number`, `alt_copy_numbers`.
  Additive. Values change: Canvas copy-neutral `ALT .` records are calls, not blocks (F18); `symbolic` in
  VRS withholding now covers only CGI no-calls, SVs read `sv_no_vrs_model`.

- **0.0.13** (2026-10-23, RM275): a fourth frame, `links` (`Loaded.links`, `schema.LINKS`). Additive.

- **0.0.12** (2026-10-23, RM273): `facets.subject`, the caller's subject label. Additive.

- **0.0.11** (2026-10-23): `AbsenceMeans.REFERENCE` (a CGI VCF's silence is its producer's reference call;
  the `absence_means` enum dtype gains a member). Values change: the empty allele is `""` in every loader,
  and `dropped_fields` is `[]` wherever a loader read the fields and dropped none.

- **0.0.10** (2026-10-22, RM4's chip detection and F13): `facets.chip`, `chip_basis` and `strand_check`.
  Additive. In a `mixed` facet an array row may have `ref` set while `alts` and `gt` are null.

- **0.0.9** (2026-10-22, RM4's filtered genomes): `facets.variant_classes`,
  `content_filter` and `content_filter_basis`, and the per-class reading of absence (Decision 4) with
  `absence_is_reference`. Additive; no value of an existing column changes.

- **0.0.8** (2026-10-22, RM6's third slice): `facets.derivation_inputs`, the files a derived facet
  was made with (a liftover's chain, by name and sha256). Additive. `liftover` emits the `liftover_to`
  relation the facets table already listed; rules under "Lifting".

- **0.0.7, continued** (2026-10-22, RM271; no version bump: no column or dtype changed):
  `mint_vrs_ids` fills `vrs_allele_ids` and `vrs_errors`, and `vrs_withheld` computes why an id is
  missing. Substitutions now wait for `resolve_ref` like every allele; `no_seqcol` left the reasons
  (a read `ref` implies its collection); `not_sequence`, `no_contig` and `refused` joined them;
  `telomere` covers POS 0 only (a span past the contig's end reads as `ref_unchecked`).

- **No version change** (2026-10-22, RM6's second slice): `normalize` emits the `normalized` relation
  the facets table already listed, and no column changes. Rules added: the normalizing rules above;
  on a row `normalize` moved or trimmed, `ref_check` and `source_ref` are null although `ref` is set
  (Decision 6's "null means no `source_ref`" covers it: the derived row has none).

- **Rule changes, still 0.0.7** (2026-10-22, F10 and the SV read side): GP values within [0, 1] that do
  not sum to 1 are probabilities under a 4.3+ header (Decision 3); a symbolic SV's `end_pos` reads INFO
  END (the `end_pos` rule). Values change on files that already load; no column changed, so no version
  bump.
- **Rule changes, still 0.0.7** (2026-10-22, RM6 follow-ups): PL becomes `gl` as `-PL/10` in Float64,
  rounded to Float32 once (F11); `JUST_VCF_SPLIT` is a split marker (`split_signal`); ALT `-` is an
  unanchored deletion that `normalize` anchors (F12); `normalize` drops `<*>` from split rows and
  judges a duplicate without the columns a move clears. Values change; no column changed, so no
  version bump (`NORMALIZE_VERSION` is 2).

- **0.0.7** (2026-10-22, RM3): `facets.ref_seqcol_digest` names the collection
  `resolve_ref` read REF from. Additive. `resolve_ref` fills `ref`, `ref_check`, and an array row's
  `alts` and `gt` (Decision 2).

- **0.0.6** (2026-10-22, RM2's VCF side): `facets.ploidy_statements` (the header's ploidy lines
  verbatim); `vendor`, `caller`, `caller_version`, `phasing_method` now filled from the header; BCF rows
  carry no `source_gt`; CGI haploid no-calls are blocks; an AD/PL/GL/GP vector that does not fit its row
  is withheld; a freeBayes+VarScan2 merge loads as two `caller_split` facets. Additive.

- **0.0.5** (2026-10-22, RM4): `facets.sorted_name_length_pairs_digest`, the header's coordinate
  system as a seqcol attribute digest. Additive. `assembly_label` (basis `inferred`), `callset_type`
  and `absence_means = weak_reference` are now filled for VCF facets where the evidence settles them.

- **0.0.4** (2026-10-19, RM270, from S2): `calls.split_signal` and `facets.split_marker` flag rows
  that look like one multi-allelic site written one row per ALT. Both additive; no value changed.

- **0.0.3** (2026-09-30, found by loading the 124 PGP-HMS VCFs): `gq` widens to `u16` (22 files had GQ
  above 255); an `ALT .` record with `INFO/END` is a block (Illumina gVCF; a Veritas file had 183 million
  such records land in `calls`), and its `end_pos` is `END`; GP's scale is read from decisive values rather
  than from the header version.
- **0.0.2** (2026-09-30, found by the first loader over 503 PGP-HMS array files): `gt_alleles` may be
  null when the genotype text cannot be split without the site's alleles, and `phased` is null as a
  whole when the source says nothing about phase. Both loosen a "never null"; no column changed.

## At a glance

- Three frames: `facets` (one row per facet), `calls` (one row per site per facet), `blocks` (reference
  and no-call intervals, for formats that have them). A fourth, `links`, holds the facet graph's edges
  (from, to, relation, provenance), so a facet can have several parents (Decision 12).
- Coordinates: `pos` and `end_pos` are 1-based and inclusive. VRS objects keep 0-based interbase coordinates
  internally, and nothing else does.
- REF: `ref` only from the assembly sequence; `source_ref` is what the file wrote; `ref_check` compares
  them. VRS ids wait for `ref` to be read, and are withheld on a mismatch.
- Genotype: literal `gt_alleles` always; `gt` indices into the file's own allele list; `source_gt` is
  the raw text.
  Vectors are indexed over `source_alleles` and never reordered.
- Evidence: `gl` (likelihoods), `gp` (posteriors) and `dosage` never mixed, and a row can have more
  than one. `evidence_basis` is the origin only (`assay`, `ref_block`, `absence`). Array calls have no
  vector until concordance can measure one. An imputed row also carries its tool's r²
  (`imputation_r2`, `imputation_empirical_r2`), which no grade reads yet.
- Identity: `vrs_allele_ids` parallel to `[ref] + alts`, minted by `mint_vrs_ids` once REF is read.
  `vrs_errors` stores only what minting reported; why an id is missing is computed by
  `vrs_withheld()`. `seqcol_digest` per facet. SV alleles have no id (`sv_no_vrs_model`); what the
  caller wrote about the event is `sv_type`, `cipos`, `ciend`, `copy_number`, `alt_copy_numbers`,
  `sv_claim`, `svlen`.
- Absence: a facet property (`absence_means`), turned into a row only on request.
- Other fields: INFO and FORMAT keys the frames do not carry are listed in `dropped_fields`; a VCF load
  given `keep_fields` reads the ones it names into `calls.extra`, a struct outside the shared schema
  (Decision 9 B).
