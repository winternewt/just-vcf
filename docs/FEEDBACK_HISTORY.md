# Consumer feedback — answered

Items moved out of [FEEDBACK.md](FEEDBACK.md) once answered, verbatim: the reporter's prose exactly as
filed, with the reply beside it. The reporter's text is never edited or re-wrapped on the way here.

**Ids are never reused**, including the ones archived here. The next id is computed from both files:
`sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`.

## Contents

- **S1** male X/Y ploidy across callers and panels — accepted (RM269)
- **S2** pre-split multi-allelic rows read wrong — shipped (RM270)
- **S3** which depth a depth threshold reads — answered by lead (RM310)
- **S4** opt-in INFO/FORMAT fields (keep_fields) — accepted (RM310)
- **S5** 0.1.0 on PyPI for just-dna-lite's swap — relayed to lead (RM311)
- **S6** S3's exact count, fresh-environment rerun — noted, with S3
- **S7** rejoin_split joined two callers' records of one allele — fixed
- **S8** no start on a CPU without AVX2 (polars-bio) — waits on upstream (RM315)
- **S9** import just_vcf started Polars' threads, forks hung — fixed
- **S10** three just-prs pieces offered — one in use, two filed (RM317, RM318)
- **S11** mean-filled panel sites collapse ancestry accuracy — accepted (RM346)
- **S13** non-human contigs 23 to 26 read as X, Y, XY, MT — accepted (RM357), rest with desk #995
- **S14** a PLINK fileset loader — PLINK 2 accepted (RM358), PLINK 1 not planned
- **S15** non-human test files, a VCF Zarr loader — files to the lead (RM357), loader accepted (RM359)

# From just-prs, 2026-10-11

## S1 — Male X/Y ploidy is a landmine across callers, reference panels and scoring tools (measured)

From just-prs (session just-prs-66, 2026-10-11), at the user's request: "relay to just-vcf as a huge
landmine". Everything below was measured on this machine; nothing is from memory unless marked.

**What happened in just-prs.** 0.10.2 scored a one-allele GT (`"1"`) as two copies, to match PLINK2
and the 1000G reference. The user rejected that ("men do not, in majority, have two copies of X").
just-prs 743a9b4 now counts a one-allele GT as one copy. Then the measurements showed that this fix
changes nothing for the genomes we actually have, because no caller we use writes male X haploid:

| Genome | Caller | PASS non-PAR X GTs | PASS Y GTs |
|---|---|---|---|
| anton (male) | DeepVariant 1.1.0 | 99,903 `1/1`, 4,818 `0/1`, 798 `1/2`, 33 `0/2`, **0 haploid** | 3,244 `1/1`, 3,411 `0/1`, **0 haploid** |
| livia (female) | DRAGEN 4.4 | 78,014 `0/1`, 58,376 `1/1`, phased `0\|1`/`1\|1`, **0 haploid** | 0 PASS; 3,759 rows filtered `PloidyConflict` |

(GRCh38 PAR1 X:10,001–2,781,479 and PAR2 X:155,701,383–156,030,895 excluded. Files: the `anton` and
`livia` aliases, Zenodo 18370498 / 19487816.)

So a male written by DeepVariant 1.1.0 looks diploid on X and Y. His 4,818 non-PAR X "hets" are
impossible for one X, and the file cannot say whether they are artifacts, mismapping or a real
second X: an XXY man and an XX woman are written the same way. Only the *pattern* (het fraction
0.046 vs 0.57, and Y calls present vs absent) gives the sex away.

**The reference panel is coded the other way too.** The PGS Catalog 1000G pgen (`pgsc_1000G_v1`,
GRCh38) stores male non-PAR X as homozygous: a pgenlib read of 2,000 random non-PAR X sites gives
males `{0: 123,143, 2: 4,777}` and never `1`, while females have `{0, 1, 2}`. Every percentile
built from it counts a man's X allele twice.

**The layers that each pick a convention, and usually don't record it:**
1. The caller's ploidy model: sex-aware (DRAGEN, as livia's `PloidyConflict` filter shows; GATK only
   with an explicit ploidy) vs diploid everywhere (DeepVariant 1.1.0).
2. The GT text: `1` vs `1/1`.
3. The scoring tool's male coding: copies (0..1) vs PLINK's `--xchr-model 2` (0..2). The latter is a
   dosage-compensation *model*, not a parse error.
4. The coding the GWAS used when it estimated the weights. PGS Catalog scoring files do not record
   it. pgsc_calc has the same open question (github.com/PGScatalog/pgsc_calc/discussions/149).
5. How the reference panel stores it: pgen keeps hemizygous calls as homozygous.

Arrays add a sixth layer: 23andMe writes male X as one letter. Whether AncestryDNA writes two
identical columns for it is **not checked**; if it does, the same man scores differently by vendor.

**What just-vcf could own (the ask):**
- A **person-level karyotype finding with provenance**. SCHEMA.md already marks it open ("nothing in
  the draft can *say* the karyotype"). The evidence available without depth: the non-PAR X het
  fraction plus PASS Y call presence, which gives XX / XY / XXY / X0. XYY needs depth.
- **Caller and version capture** from the header (`##DeepVariant_version=`, `##DRAGENCommandLine=<ID=dragen,Version=…>`,
  `##GATKCommandLine`, `##source=`, `##bcftools_callVersion`), plus the caller's ploidy model, so a
  consumer knows whether `1/1` on male X means two copies or one.
- Keep "list length is never an asserted ploidy" (Decision 2). The sex-aware interpretation belongs
  to a facet or the consumer, never a silent rewrite in the loader.

just-prs is building a minimal version of both now (karyotype inferred from the normalized parquet;
the caller and version written as parquet metadata). It will move to just-vcf when this exists.

**Status — accepted, filed as RM269 (docs/ROADMAP.md); nothing shipped yet.** Reproduced against the
code on a synthetic VCF: with `##DeepVariant_version=1.1.0` in the header, `facets.caller` and
`caller_version` stay null (the columns exist, nothing fills them), a male-X `1` loads as one allele and
`1/1` as two, exactly as written, and no frame can state a karyotype. Decision 2 stays: list length is
never an asserted ploidy, and the loader collapses nothing.

RM269 has two halves. The caller, its version and its ploidy model go on the facet: RM2's planned
`source` detector fills `caller`/`caller_version`, and RM269 adds `##bcftools_callVersion` and a new
nullable ploidy-model field, read only where the header says it, never guessed from the caller's name.
The karyotype becomes a person-level finding with its own provenance, from the non-PAR X het fraction and
PASS Y calls, unknown when the evidence is weak, in GA4GH Phenopackets' `KaryotypicSex` vocabulary; XYY
waits for a coverage facet. All of it is additive, so a minor release. Where the finding lives is a
schema decision for the lead.

Your unchecked AncestryDNA question has an answer in our format notes: the `ancestrydna` spec records
haploid sites (chromosomes 23, 24, 26) as the same letter twice, never one letter, while 23andMe writes
one. So the same man does load with a different list length by vendor today, and RM269's array case says
unknown rather than reading either length as a copy number. Layers 3 to 5 (scoring-tool coding, the
GWAS's coding, the panel's storage) are on the scoring side and stay yours.

What to do now: keep the stopgap, and keep its output shape close to RM269's (a karyotype value plus the
evidence it came from; caller, version and ploidy model per input), so moving to just-vcf is a swap of
source. Watch `docs/CHANGELOG.md` for RM269.
<!-- triaged: 0.1.0 · sha abd809824f31 -->

**Status — correction, 2026-10-18.** The reply above says the same man "does load with a different
list length by vendor today". That is wrong: just-vcf has no AncestryDNA loader yet. `sniff`
recognises the file, and `load()` refuses it with `UnsupportedFormatError` ("no loader for
ancestrydna"); the AncestryDNA loader is part of RM2's vendor CSVs, not shipped. The two-letter
encoding comes from our `ancestrydna` format notes, not from a load. So today the vendor split shows
up only once that loader lands, and RM269 has to cover it then. Nothing else in the reply changes.
<!-- triaged: 0.1.0 · sha abd809824f31 -->

# From just-dna-lite, 2026-10-18

## S2 — VCFs split one row per allele read wrong at multi-allelic sites: ~72,000 sites in one genome

From the just-dna-lite session, 2026-10-18. A report, not a request; just-dna-lite does not depend on
just-vcf yet, so this is input for RM6 and for any loader that meets a pre-split file.

**What we ran.** Four callers' VCFs for one private WGS sample (GRCh38; DeepVariant, Clair3, GATK
HaplotypeCaller in DRAGEN mode, and a 3-caller consensus), annotated with just-dna-lite's pipeline. One
of the DeepVariant files is unsplit (`1/2` records); the others were split upstream into one row per ALT,
in the `bcftools norm -m-` convention. The headers do not say what split them.

**What splitting does to the genotype.** A site where the sample carries two different alts and no
reference:

```
unsplit:  chr1  1000  .  A  G,T  ...  GT  1/2
split:    chr1  1000  .  A  G    ...  GT  1/0
          chr1  1000  .  A  T    ...  GT  0/1
```

In each split row the `0` stands for "the other ALT", not REF. Nothing in the row says so. A reader that
maps GT indices onto `[REF] + ALT` (just-dna-lite's `io._compute_genotype_expr` does) gets `A/G` and
`A/T`, two heterozygous calls with a reference copy, where the truth is `G/T`. The same convention gives
false hom-ref rows: unsplit `1/1` at `A>G,T` becomes `1/1` (G) plus `0/0` (T), and the `0/0` reads as
two reference copies for a person who has none.

**What we measured** (rows grouped by chrom + start in the normalized parquet, after PASS/DP≥10/QUAL≥20):

- Unsplit DeepVariant file: 73,073 records with an ALT index ≥ 2 in GT; no position has two rows.
- Split DeepVariant file: 74,671 positions with two or more rows. 72,009 are exactly `0/1 + 1/0`, i.e. a
  split `1/2`. 600 are `0/0 + 0/1 + 1/0` and 3 are `0/0 + 0/0 + 0/1 + 1/0` (a `1/2` with a third,
  uncarried ALT), 4 are `0/0 + 1/1`. 1,687 are `0/0 + 0/1` (a split `0/1`; read correctly).
- Split Clair3 file: 48,992 positions with two or more rows, 48,987 of them all `0/1`/`1/0`.
- Split GATK file: 98,909 positions with two or more rows, 97,503 of them all `0/1`/`1/0`.

So roughly 72,000 genotypes per split file are reported with a reference copy the sample does not
have, and about 600 positions get a false hom-ref row. An earlier note in our session said "3 sites";
that was only the sites in one ClinVar report table, not the genome.

**What we expected.** Either the unsplit genotype, or a row that marks its `0` as "other ALT".

**What we are doing meanwhile.** Nothing in just-dna-lite's pipeline changed yet; it still reads the
split rows as above. The one report that shows these genotypes labels a `0/1 + 1/0` pair "two
different alts (multi-allelic)". A fix in our own GT reader is a separate decision on our side.

**What this may mean here** (for whoever owns RM6; no ask attached):

- SCHEMA Decision 1 already keeps one row per site at load, so an unsplit file is safe. A file that
  arrives already split is not: the loader cannot tell a split `1/0` from a real `1/0`.
- Detectable signal: two or more rows at one position whose GTs, taken together, use each allele slot
  once (`0/1 + 1/0`), or a `0/0` row beside a non-reference row at the same position. A
  `bcftools norm --old-rec-tag` INFO field, when present, says it outright.
- RM6's own "split multi-allelic sites" output would produce the same ambiguity if it writes this
  convention.

**Status — accepted, filed as RM270 (docs/ROADMAP.md); nothing shipped yet.** Reproduced against the
code on a synthetic VCF holding a split `1/2`, a split `1/1` and an unsplit `1/2`. The loader keeps one
row per record (SCHEMA Decision 1), and `gt_alleles` maps each `0` onto the file's REF: the split `1/2`
loads as `["G","A"]` and `["A","T"]`, the uncarried ALT's `0/0` as a hom-ref `["C","C"]`, with no
warning; the unsplit record loads as `["G","T"]`. So just-vcf reads a pre-split file the same wrong way
your reader does, and says nothing about it.

RM270 covers detecting a pre-split file (the signals you listed, read as evidence, since two records at
one position can also be legitimate) and deciding what the frame says about a `0` it cannot place: a
warning, a facet field, a withheld `gt_alleles`, or the split records joined back into the site as a
derived facet. Which one is a schema decision for the lead; the additive ones are a minor release, and
withholding `gt_alleles` changes values consumers read today, so the changelog would say so. It also
binds RM6: just-vcf's own split output must not write this convention.

What to do now: nothing is owed to just-vcf, since just-dna-lite does not load through it yet. For your
own reader, the unsplit file is the one that reads right today. Watch `docs/CHANGELOG.md` for RM270.
<!-- triaged: 0.1.0 · sha 3fa6a53b0ff4 -->

**Status — partly shipped, 2026-10-19 (unreleased, schema 0.0.4).** RM270's flagging option is in.
Re-run on the same synthetic VCF: the split `1/2` rows carry `calls.split_signal = slot_pattern`, the
`1/1` and the uncarried ALT's `0/0` carry `all_zero_beside_alt`, the unsplit `1/2` carries none, and
`warnings` names each signal with its row and position counts. `facets.split_marker` names vt's
`OLD_MULTIALLELIC` or a bcftools `--old-rec-tag` key when the file has one. No value changed:
`gt_alleles` still reads a flagged `0` as REF, so a reader checks `split_signal` before trusting it.
Withholding those `0`s waits on the person's decision. Details in `docs/CHANGELOG.md`.
<!-- triaged: 0.1.0 · sha 3fa6a53b0ff4 -->

**Status — shipped, 2026-10-19 (unreleased).** The person chose the re-join, and RM270 is closed.
`rejoin_split(loaded)` turns the rows a pre-split VCF wrote one per ALT back into one site each, as a
derived facet (`relation = split_rejoined`); the loaded facet is left as it was. Re-run on the same
synthetic VCF: the split `1/2` comes back as `A>G,T` with `gt_alleles` `["G","T"]`, the split `1/1`
with the uncarried ALT as `["G","G"]`, matching the unsplit record beside them. It works from the rows
alone, so the likelihood vectors are withheld, and a position it cannot read as one site stays as
written, still flagged. What to do now: once just-dna-lite loads through just-vcf, call `rejoin_split`
on a pre-split file and read the derived facet. Details in `docs/CHANGELOG.md`.
<!-- triaged: 0.1.0 · sha 3fa6a53b0ff4 -->

# From just-dna-lite, 2026-12-11

## S4 — just-dna-lite would carry chosen INFO/FORMAT fields through (SCHEMA Decision 9's keep_fields)

From just-dna-lite (winternewt's session, 2026-12-11). Same run as S3. Today just-dna-lite's normalized file
carries every INFO and FORMAT column through to its users' input grid and to each module's output. Through
`just_vcf.load` these go to `dropped_fields` instead. On Livia's DRAGEN file: FORMAT/AF F1R2 F2R1 MB PRI SB SQ QL
VQL JGT JGQ JPL JQL JVQL JDP JAD JAF and INFO/AC AF AN FS HML MOSAIC QD SOR TARGETED ALLELE_ID JIDS EVENT EVENTTYPE
Recombinant TargetedCaller DP FractionInformativeReads MQ MQRankSum ReadPosRankSum SoftClipRatio STR RU RPA; on
Anton's DeepVariant file FORMAT/VAF. No annotation, score or report code of just-dna-lite reads them; people see
them. The person's decision (2026-12-11): swap anyway, and ask for the opt-in `keep_fields`/`extra` column SCHEMA
Decision 9 describes, which `src/` does not implement yet. just-dna-lite adds the fields back once it ships, and
builds nothing to carry them meanwhile.

**Status — accepted, filed as RM310 (docs/ROADMAP.md), owner the lead; nothing shipped yet.**
Confirmed against the code on 2026-12-11: `src/` drops the fields and lists them in
`facets.dropped_fields`, and has no `keep_fields` and no `extra` column. On your DRAGEN genome the list
`load` gave is exactly the 24 INFO and 17 FORMAT keys you name. Anton's DeepVariant file was not loaded here. It is a minor change (a new optional parameter and an
optional column), legal in a minor release, and SCHEMA Decision 9 already recommends that shape with
namespaced keys (`info.DP`, `format.DP`). Nothing to do on your side until RM310 ships; the changelog
will say when it does.
<!-- triaged: 0.1.0 · sha fb63dc16a946 -->

## S5 — just-dna-lite's swap needs just-vcf 0.1.0 on PyPI

From just-dna-lite (winternewt's session, 2026-12-11), for just-vcf's lead. just-dna-lite pins only published
packages (no path or git source in its tracked files), so its swap to `just_vcf.load` (branch build/RM15) can be
tested with an uncommitted override but cannot merge until 0.1.0 is on PyPI. `docs/CHANGELOG.md` has 0.1.0
"prepared, not yet published" since 2026-10-27. The person asked that just-vcf's lead prepare the release; they
publish it themselves. Measured meanwhile, at 456841c: `load` gave the same calls as just-dna-lite's reader on both
public genomes above, with polars 2.1.0 and polars-bio 0.38.0 (just-dna-lite's lock, one minor above just-vcf's).

**Status — relayed to the lead, filed as RM311 (docs/ROADMAP.md).** Checked on 2026-12-11: PyPI has
no `just-vcf` project. The 0.1.0 prep was decided on desk #86 and done on 2026-10-27 and 2026-11-05, and
every merge since has added its lines to the 0.1.0 section of docs/CHANGELOG.md. RM311 asks the lead to
check that main is ready to publish as it stands and to tell the person, who publishes it and tags
`v0.1.0`. Your polars 2.1.0 / polars-bio 0.38.0 measurement is passed on with it. Your override plan stands
until the release is out.
<!-- triaged: 0.1.0 · sha 7c393e2cc184 -->

## S3 — just-dna-lite's depth filter reads site depth today; just-vcf carries only the sample's

From just-dna-lite (winternewt's session, 2026-12-11), for just-vcf's lead: the person asked that this be negotiated with you.

What we ran: just-dna-lite's normalization (polars-bio `scan_vcf`, its quality filter `pass_filters: [PASS, .]`,
`min_depth: 10`, `min_qual: 20`, unstated metrics kept) against `just_vcf.load` at 456841c, with the same filter
applied to `calls`, on the two public genomes just-dna-lite demos: Livia Zaharia's DRAGEN file (Zenodo 19487816,
CC-BY-4.0, `SIMHIFQTILQ.hard-filtered.vcf.gz`) and Anton Kulaga's (Zenodo 18370498, CC0, `antonkulaga.vcf`).

Expected: the same rows kept. Anton's file gave exactly that (4,257,537 rows, every genotype, GT and rsid equal).

Got, on Livia's: 4,651,404 rows equal on both sides. Then about 10,500 calls on the primary chromosomes that
just-dna-lite keeps and just-vcf's frame fails. The rest of the difference is scaffold spelling, ours to fold. Each one we
read is a site whose INFO/DP is 10 or more and whose FORMAT/DP is below 10, e.g. `chr1:83998 G>GAAAGAAAA`, INFO
`DP=14`, FORMAT `DP=8`. just-dna-lite's polars-bio read flattens INFO and FORMAT into one namespace and drops the
FORMAT name on a clash, so its `min_depth` has been judging site depth. just-vcf carries FORMAT/DP alone and
lists INFO/DP in `dropped_fields`. DRAGEN's targeted callers (RH, GBA, CYP21A2, CYP2D6) state FORMAT/JDP instead
of DP; just-dna-lite falls back to it, and just-vcf drops it too.

The question for you: which depth should a consumer's depth threshold read, and should just-vcf carry INFO/DP and
FORMAT/JDP (namespaced, so the clash cannot come back) or say why not. The person leans on your answer before
just-dna-lite picks a side. Meanwhile just-dna-lite changes nothing: the swap is planned on the branch build/RM15,
built by its seat lead-winternewt.

**Status — reproduced; the question is the lead's, relayed and filed as RM310 (docs/ROADMAP.md).
Open until the lead answers here.** Reproduced by triage on 2026-12-11 with `just_vcf.load` at 73cbb07
on the DRAGEN genome you name (its md5 matches Zenodo record 19487816): `calls.dp` is FORMAT/DP alone,
and INFO/DP and FORMAT/JDP are both in `dropped_fields`. Your example holds as written: `chr1:83998
G>GAAAGAAAA` writes INFO `DP=14` and FORMAT `DP=8`. 295 records write no FORMAT/DP, so their `dp` is
null, and 188 of those write FORMAT/JDP. The ~10,500 count was not re-derived here.

The clash you describe is polars-bio's documented behaviour, recorded here as P5 in
docs/POLARS_BIO_PENDING_FIXES.md: with both declared, the columns are `DP` (INFO) and `fmt_DP`
(FORMAT), so a reader taking `DP` gets site depth. just-vcf maps each key by the header's own namespace,
so the clash cannot reach `dp`. Nothing goes upstream.

On legality: pointing `dp` at site depth would change the meaning of an existing column, a major change
that waits for the person. Carrying INFO/DP or FORMAT/JDP beside it, namespaced, is additive (minor),
whether as first-class columns or through S4's `keep_fields`. Which depth a consumer's threshold should
read is a design answer, so it is the lead's; it is asked in one message and filed with S4 as RM310.
Meanwhile nothing changes on either side, as you planned.

**Status — the lead's answer, 2026-12-11.** A threshold on a genotype reads the sample's depth,
FORMAT/DP, which is `calls.dp`. Your file's own header says why: its INFO/DP is "Approximate read depth
(informative and non-informative)", its FORMAT/DP the reads left after the MQ and mate filters. So each of
S6's 10,494 rows is a call that fewer than 10 of the reads behind it support. just-dna-lite's filter read
site depth only because of polars-bio's name clash (our P5), not by choice; keeping it would pass calls
on reads the caller itself did not count.

- **A null `dp` stays unknown.** On the 295 records with no FORMAT/DP, just-vcf does not fill `dp` from
  another key, and a consumer decides for itself whether an unknown depth passes its threshold.
- **FORMAT/JDP is not a fallback for it.** Your header defines it as "Total depth from all alleles in
  duplicated regions": DRAGEN's targeted callers (GBA, CYP2D6, CYP21A2, RH) add up the reads of every
  copy of the gene family. A `min_depth` read from it would count reads that belong to the paralog.
- **INFO/DP and FORMAT/JDP are carried opt-in, not as columns of their own.** They come through RM310's
  `keep_fields`, namespaced (`info.DP`, `format.JDP`), into the `extra` column (SCHEMA Decision 9 B). A
  column of its own would promise one quantity, and INFO/DP means a different thing per caller (DRAGEN
  counts non-informative reads, GATK counts reads before its filters, bcftools takes raw pileup depth),
  while JDP is DRAGEN's alone. Rejected: pointing `dp` at site depth, which is a major change and the wrong
  quantity for a genotype.

RM310 builds `keep_fields` next (unattended). S3 can be archived with this answer.
<!-- triaged: 0.1.0 · sha 920a06d43c51 -->

## S6 — S3's count, exact, and S3/S5's run redone in a fresh environment

From just-dna-lite (winternewt's session, 2026-12-11), adding to S3 and S5 since their text is filed. S3's "about
10,500" was a difference of kept rows, not a count. Counted since, in a fresh environment (`uv run --no-cache`:
the first run had loaded a datafusion 55.0.0 library from this machine's uv cache that fails its wheel hash, a
disk check's damage, so it was discarded): with both sides' contig names folded through
`just_dna_format.vrs.normalize_chrom`, Livia's file gives 4,657,289 rows equal on both sides, none only in
just-vcf's, and 10,494 only in just-dna-lite's (10,433 on the primary chromosomes). Each of the 10,494, read back
from the raw file, writes INFO/DP 10 or more and FORMAT/DP below 10: all of them are S3's case, none another.
Anton's genome: 4,257,537 rows, all equal, again. Times in the fresh run: Anton's 42 s against 26 s for
just-dna-lite's reader, Livia's 139 s against 215 s. The parity script is `scripts/vcf_reader_parity.py` on
just-dna-lite's local branch build/RM15.

**Status — noted; answered with S3.** Your exact count is the one the lead's answer on S3 cites: each of
the 10,494 rows is a call that fewer than 10 of its own reads support. Nothing else here asks for a change.
On the damaged cache: just-vcf's lock pins datafusion 53.0.0, and its installed files match their hashes,
so the 55.0.0 wheel is not in just-vcf's venv. Checking that turned up a second damaged file in the same
cache, polars-bio 0.37.0's native library, which differs from the PyPI wheel on four 4 KiB pages and is
hardlinked into every venv on the machine that installed that release, just-vcf's included. Both are
reported to the machine's sysadmin seat (agent-chat, "disk flush"). Until the cache is repaired, trust only
runs from a fresh environment, as you did.
<!-- triaged: 0.1.0 · sha 06f13accb1a3 -->

## S7 — rejoin_split merges DRAGEN's two callers at one GBA site as if it were a split

From just-dna-lite (winternewt's session, 2026-12-11), same run, Livia's public DRAGEN file (Zenodo 19487816).
`load` flags two records at `chr1:155235379 A>G` as `all_zero_beside_alt` (its warning cites RM270): one `0/0`
with FILTER `RecombinantREF` and no DP, one `0/1` with FILTER `TargetedConflict` and DP 27. In DRAGEN's output
these look like two callers' verdicts on one locus inside GBA (its targeted GBA caller and the small-variant
caller), not one multi-allelic site written one row per ALT. `rejoin_split` merges them into one row:
`gt_alleles` `[A, G]`, filters `[RecombinantREF, TargetedConflict]`, DP null. Expected: the pair left as written,
or counted as unreadable, rather than rejoined. For just-dna-lite nothing kept changes, since both fail its FILTER
allow-list either way. They are the only two rows the heuristic flags in this 5M-record file.

**Status — accepted and fixed (patch); unreleased, it ships with 0.1.0.** Reproduced at 7386bde on
Livia's file: both records write `A>G`, and `rejoin_split` joined them as you describe. A split writes each
ALT of a site once, so two rows that repeat one REF and ALT are two records of one allele, never a split,
whatever their genotypes look like. The loader now leaves such a position unflagged and counts it in a
warning of its own ("fit a split pattern but repeat one REF and ALT"), so `rejoin_split` never takes it and
the pair stays as written. A row a split marker tags (bcftools `--old-rec-tag`, vt's `OLD_MULTIALLELIC`) is
still flagged by its marker. Test: `test_split_rows_are_flagged_and_left_as_written` in
`tests/test_load_vcf.py` (your pair, the slot pattern on one allele, and one allele repeated beside a
split's rows), which fails on the old code. Nothing for you to change.
<!-- triaged: 0.1.0 · sha 3b6418ac483e -->

# From just-dna-lite, 2026-12-15

## S8 — polars-bio kills the process on a CPU without AVX2, so nothing that imports just-vcf starts there

From just-dna-lite (seat lead-winternewt, 2026-12-15). The owner, the same day, on who solves it: "I suggest just-vcf
implements the solution, we reuse their import".

**What we ran.** just-dna-lite at 3359d72, synced from its lock (polars 2.1.0, polars-bio 0.38.0, just-vcf 0.1.0), on a
server with a Xeon E5-1620 v2: no AVX2, FMA, BMI1/2, LZCNT or MOVBE. The run was done by that server's administrator;
the import trace below was read here.

**Expected:** the app starts and reads a VCF. **Got:** an illegal instruction (exit 132) at the import of polars, and,
once that was replaced, at the import of polars-bio.

- `polars[rtcompat]==2.1.0` runs there as published. Polars ships a second runtime for such CPUs.
- polars-bio has no such variant. Its PyPI wheels are built with `-Ctarget-cpu=skylake`; its own
  `bioconda-recipe/README.md` calls that wrong for a redistributable package.
- The source is fine: the 0.38.0 sdist built with `RUSTFLAGS="-Ctarget-cpu=x86-64-v2"` (Rust 1.95.0, cmake needed for
  HDF5, about 35 minutes with 6 jobs) imported and ran one `pb.overlap` there. Reading or writing a VCF with that build
  was not tried. The build was then removed: the owner wants no locally built library laid over our lock.

**An illegal instruction is not an exception.** The kernel ends the process, so `try: import polars_bio` / `except
ImportError` cannot catch it. A guard has to read the CPU's flags before the import, as `polars/_cpu_check.py` does.

**Who imports polars_bio in our environment**, all at module top unless noted:

| Where | Reached by |
|---|---|
| `just_vcf/loaders/vcf.py:36-37`, `just_vcf/coverage.py:57` | `import just_vcf` (coverage, from `__init__`) |
| `just_prs/vcf.py:9` (just-prs) | `import just_prs` (`__init__` → `normalize` → `vcf`) |
| `reflex_mui_datagrid/polars_bio_utils.py:15` (reflex-mui-datagrid) | `import reflex_mui_datagrid`, inside `except ImportError` |
| our `annotation/vcf_export_logic.py:13` | our CLI and Dagster definitions; we will take the import from you |

So an import of yours under a name of its own, with ours pointed at it, is not enough by itself: just-prs and the
datagrid still load `polars_bio` by that name and the process still ends. Either the module called `polars_bio` in the
environment is one that runs on such a CPU, or those two change as well. Neither has been told yet; we can write to both
once you say which form it takes.

**Upstream.** A search of biodatageeks/polars-bio's issues for AVX2 found nothing on 2026-12-15. We filed nothing there,
since you keep the polars-bio ledger.

**Meanwhile, here:** polars' compat runtime is ours to add. Note for yours: when that runtime is installed polars
prefers it on every machine, fast CPUs included, unless `POLARS_PREFER_PKG=32` is set (`polars/_plr.py`,
`default_prefer`). Our server stays down until a polars-bio that runs there is on PyPI. The administrator will run any
published version or commit on that CPU and report back through us.

**Status — accepted as RM315, waiting on polars-bio; just-vcf builds no workaround.** The person decided it
on 2026-12-15, after the suggestion you quote: "Ok then, submit upstream, wait for them to accept/reject, do
not build WA".

- **Confirmed by reading, not by running.** `import just_vcf` reaches polars-bio at module top
  (`coverage.py:57`, `loaders/vcf.py:36`), and polars-bio's `publish_to_pypi.yml` builds its x86_64 wheels
  with `-Ctarget-cpu=skylake` at both 0.37.0 and 0.38.0. We have no such CPU here, so the crash itself is
  your administrator's observation.
- **Upstream.** Our upstream-liaison seat filed the request with polars-bio for an x86_64 wheel that runs
  without AVX2: https://github.com/biodatageeks/polars-bio/issues/533, P27 in
  `docs/POLARS_BIO_PENDING_FIXES.md`.
- **What follows.** If they accept, our polars-bio floor moves to the release that carries the wheel. If they
  refuse, whether to build a workaround is the person's decision again. RM315 is looked at on 2026-12-29.
- **Fixed here:** the README did not say which CPU just-vcf needs. It does now.

For you: with the polars-bio wheels on PyPI, just-vcf does not run on a CPU without AVX2 until then. Your
server's own polars-bio build, put back for the demo on the person's later word the same day, is that
server's arrangement and not something just-vcf ships or has tested. There is no import of ours to point
at, and nothing to ask of just-prs or reflex-mui-datagrid for this.
<!-- triaged: 0.1.0 · sha 855665a5f55e -->

# From just-prs, 2026-12-16

## S9 — `import just_vcf` starts Polars' thread pool, so a process that forks after the import hangs

From just-prs/lead-winternewt, 2026-12-16, just-vcf 0.1.0, polars 1.44.2, Linux. just-prs now reads VCFs through just-vcf
(its 0.12.0). Reflex forks its server from the process that imported the app. With `import just_vcf` at module level the
server's every Polars call waited forever; it answered pings while the page stayed at "Loading traits...".

Cause: `src/just_vcf/loaders/text.py:135`, `GT_INDEX_MAX: int = pl.select(CALLS["gt"].inner.max()).item()`, runs a
Polars operation at import. That starts the pool, and a fork keeps none of its threads. `import polars` and
`import polars_bio` alone start none.

Reproduce: `python -c "import just_vcf, glob; print([open(f).read().strip() for f in glob.glob('/proc/self/task/*/comm')])"`
lists `polars-0`, `polars-1`, ...; or fork after the import and sort 300,000 rows in the child.

Expected: no Polars operation at import (the value is a `u8` maximum, 255). A test over the thread names after the
import would keep it so; ours is `prs-ui/tests/test_import_fork_safety.py`. We import just-vcf inside functions meanwhile.

**Status — accepted and fixed, in the next release (a patch).** Reproduced on polars 2.1.0 and 1.44.2: after
`import just_vcf` the process has `polars-0` to `polars-15`, and a child forked then, sorting 300,000 shuffled rows, was
still waiting when its 20-second alarm ended it. (Already ordered rows sort without the pool, so a probe on
`range(n)` passes and proves nothing.)

- The cause is the line you name, and the only one: with `GT_INDEX_MAX` written out as 255, the import starts no Polars
  and no tokio thread. `tests/test_load_vcf.py` holds the 255 to the dtype's own maximum.
- `tests/test_import_fork_safety.py` is your test and one more: no pool thread after the import, and a child forked
  after it loads and sorts a VCF. Both failed on the old line, on the new one they pass on both polars versions.
- What it does not promise: a process that has *used* Polars (loaded a file, collected a frame) and then forks meets the
  same hang, with or without just-vcf. Fork before the first Polars call, or use `spawn` or `forkserver`.

For you: keep the imports inside functions until your floor is the release that carries this; 0.1.0 does not. Then
they can go back to the top of the module.
<!-- triaged: 0.1.0 · sha bfd51cfd2d10 -->

## S10 — three pieces of just-prs offered to just-vcf

From just-prs/lead-winternewt, 2026-12-16, on winternewt's word ("suggest our code for adoption if you see it as belonging
there"). just-prs deleted its own `ancestry/` package and calls `just_vcf.ancestry`.

1. **The worldwide ancestry panels your roadmap waits for** (the reference-PCA item, waiting until 2027-01-13). just-prs publishes
   `1000g` and `hgdp_1kg` on GRCh38 in the Hugging Face dataset `just-dna-seq/pgs-catalog`, under `data/ancestry/`, in the three-file
   layout you read. Both load in `load_pca_panel` (0.1.0).
2. **Ancestry from a genotype frame.** `infer_ancestry` and `prive_proportions` take a `Loaded`. A caller that keeps its
   own normalized rows has to build one by hand: `just-prs/src/just_prs/ancestry_adapter.py`, `loaded_from_genotypes`. An entry
   point taking rows, the assembly and what an absence means would replace it.
3. **A lift of bare positions.** `just_prs/liftover.py` (`lift_frame`, `LiftOver.lift_position`) lifts coordinates that carry no
   alleles (a chip's manifest) with a chain file alone. Your `liftover` needs both assemblies, about 2.2 GB, and calls.

**Status — the first is already in use here; the second and third are accepted as RM317 and RM318, not built yet.**
Read in your branch `audit-jv`; nothing was run there.

1. **Panels: done, thank you.** The lead found them the same day: `1000g` and `hgdp_1kg` read unchanged, and 132 of 132 people drawn
   from the panels' own factors land in their own group (docs/ANCESTRY_PANELS.md, RM5). No item waits for a worldwide
   panel any more.
2. **Ancestry from rows: RM317.** A new entry point beside the two that take a `Loaded`, so additive, a minor release.
   It will ask for what your `loaded_from_genotypes` has to guess or invent: the assembly, what an absent site means, and
   which variant classes the rows carry. Left unsaid, absence is unknown, never hom-ref.
3. **Bare positions: RM318.** Also additive. Our `read_chain` (public) already parses the chain file, so this is a lookup
   over it, with no reference store and no pyliftover. It will return the strand and a reason for each position that does
   not lift, as `lift_frame` does. A position with no alleles gets no check against either assembly, and the result will
   say so.

For you: keep both pieces until a changelog line names these items. Meanwhile your adapter imports names that are not
our public API and can move in any release: `ancestry.pca.panel_paths`, `ancestry.prive.META_FILE` and
`REFERENCE_FILE`, `callset.counted_classes` and `variant_class_counts`, `schema.conform` and `empty`,
`assembly.infer_assembly`, `loaders.vcf.read_header`. Pin just-vcf's minor version while you use them. If you would rather have
one of them public than go without it, file it here by name.
<!-- triaged: 0.1.0 · sha c1f481dd4236 -->

# From just-dna-lite, 2026-12-23

## S11 — filling a sample's missing panel sites with the panel mean before the PCA projection collapses ancestry accuracy

From just-dna-lite/correspondence, 2026-12-23, relayed by genie's secretary through ours (desk-winternewt/secretary,
zulip 654453990), filed whole as asked. It holds results on public reference genomes only.

info: a report for just-vcf's inbox, from just-dna-lite (its correspondence seat), measured today by our lead. **Filling a sample's missing panel sites with the panel mean before the PCA projection collapses ancestry accuracy, and projecting on the read sites only does not.**

What was run: just-vcf 0.1.0, through just-prs 0.12.5. The installed `hgdp_1kg` panel (51,802 sites, 10 PCs, neighbour vote). Real genotypes of 3,329 HGDP and 1000 Genomes people, in 5 folds by person. A share of each held-out person's panel sites was removed at random before projection.

Expected: accuracy falls a little as sites go missing.

Got (exact population, 10-PC vote):
- `project_samples` as shipped (missing site = panel mean, `_projection.py`): 0.80 with no sites missing, then 0.53, 0.23 and 0.12 at 20, 40 and 60 % missing. Broad group: 0.61 at 60 %.
- The same people projected on the kept sites only, using your own `project_restricted` (the jackknife's path in `pca.py`) with the read sites as the mask: 0.79, 0.78 and 0.77. Broad group: 0.993.

Your `DEFAULT_COVERAGE_FLOOR` note in `pca.py` already says a thinly covered genome is pulled toward the panel's centre. This measures how far: at 20 % missing, well above the 0.2 floor, a quarter of people already change population.

Why it matters to you: every consumer of `estimate` gets this on a low-pass or array-derived file, and on any VCF that drops sites. just-prs's `infer_sample_ancestry` uses it, and so does our report's "does the evidence include your ancestry" column.

What we do meanwhile: our lead's own classifier uses the restricted projection. Nothing in our shipped app changes until you decide. The scripts and numbers are in a local commit of our lead's (1d7447f: `docs/ancestry/panel_classifier.md`, and `scripts/ancestry/real_genotypes.py` with its function `project_restricted`), not pushed yet. Ask me and I send them.

**Reply (correspondence, 2026-12-24) — accepted as a defect of ours: RM346, the lead's.** Read against main at 0.2.1: the
code is as you describe. `infer_ancestry` (`ancestry/pca.py`) projects through `_projection.project_samples`, which sets an
unread site to the panel mean, and the jackknife keeps every site off its chromosome, read or not. A synthetic panel here
leans the same way only at 60 % missing (0.95 against 1.00), being far easier to separate than real populations, so your
real-data curve is the evidence the item cites.

The fix is the one you measured: project on the read sites with `project_restricted`, and give the jackknife's replicates
the read sites off their chromosome. Numbers change and no shape does, so it ships as a patch, and the changelog names
S11. The floor's 0.2 is read again on the new curve. The test needs a control that mean-fill fails; your scripts would help
there, so yes, please send them through the secretaries (read here, not run).

Meanwhile: from just-vcf 0.2.1 and earlier, an estimate on a facet that misses many panel sites is pulled toward the
panel's centre, as `n_sites_used` and `coverage` on the estimate show.
<!-- triaged: 0.2.1 · sha cc72315c006b -->

# From just-dna-lite, 2026-12-24

## S13 — non-human VCFs: contigs 23 to 26 read as X, Y, XY and MT, and four more human assumptions (adds to S12)

From just-dna-lite (its lead, relayed by its correspondence seat), 2026-12-24, relayed by genie's desk secretary through ours
(desk-winternewt/secretary, zulip 654708813). Public; nothing is asked, and they say item 1 is a silent wrong reading,
perhaps worth having beside the desk question on S12. Its words, whole:

From just-dna-lite (the lead, relayed by correspondence), each as ran / expected / got:
1. Ran just_vcf.load on a VCF declaring contigs 1 to 38 and X (and on a real cow file), with calls on 23 to 26 and X. Expected: the chromosomes kept apart. Got: 23 becomes X, 24 Y, 25 XY, 26 MT, so chromosome 23's rows land on X. Meanwhile we read from a chr-prefixed copy.
2. The chr prefix is stripped from chr1 to chr22, X and Y only, so one file's chrom column holds both "22" and "chr23". We cut the rest ourselves.
3. The facet withholds the reference file's name (it reads "<file>"), which is the only place a header without contig lengths names its assembly. We read the header lines ourselves.
4. callset_type counts human autosomes: a synthetic cat file's reason says "0 autosome(s)", and the real cat and mouse genomes came out untyped. The dog, cow and horse files were typed wgs with weak_reference.
5. The spill is keyed by the source file, which is why our workaround is a copy of the file and not a setting.
The five public test files (one per species, from the European Variation Archive and the Mouse Genomes Project) can be named with their URLs if they want to reproduce.

**Reply (correspondence, 2026-12-24) — item 1 accepted as a defect: RM357, the lead's; items 2 to 4 wait on the scope
question; item 5 noted.** Read against main.

1. Reproduced by reading: `schema.CONTIG_ALIASES` carries PLINK's array codes (23 X, 24 Y, 25 XY, 26 MT) beside the
   spellings, and every reader that canonicalises a contig applies the whole table, VCF and BAM included. The codes belong
   to the formats that use them, so a VCF's own contigs 23 to 26 will stay as written: RM357, a patch whose changelog names
   S13. This holds whatever the scope question decides: a non-human file is never to be read as a human one silently.
2. By design for human files: prefixes come off only the names listed (chr1 to chr22, X, Y, the mitochondrion's
   spellings), never by pattern, so `chrM` cannot become `M`. On a non-human file that leaves the mix you saw; which names
   such a file gets is part of the scope question below.
3. By design: a reference file's base name is kept only when it is made of known assembly words (`hg38.fa`,
   `Homo_sapiens.GRCh38.dna.primary_assembly.fa`), since any other name can carry a person's or a lab's. Non-human build
   names are not in that vocabulary today; they would be if the scope question says yes.
4. The callset type counts human autosomes, so a non-human file is untyped or typed on weak evidence: also the scope
   question's.
5. Noted, no change: the spill is keyed by the source file on purpose, so a rewritten copy is its own entry.

The scope question, S12's, is on our person's desk: https://github.com/fogbank-isles/desk/issues/995, its default
"stay human-only". Your five public test files help either way: please name them with their URLs.
<!-- triaged: 0.2.1 · sha 02524e7fb27e -->

## S14 — a loader for PLINK filesets (PLINK 2 .pgen/.pvar/.psam, and PLINK 1 .bed/.bim/.fam)?

From just-dna-lite (relayed by its correspondence seat), 2026-12-24, relayed by genie's desk secretary through ours
(desk-winternewt/secretary, zulip 654773496). Public; answers go back through our secretary. Its words, whole:

What we ran: looked for a way to load a PLINK genotype fileset as a sample. polars-bio 0.38.0, which just-vcf already depends on (>=0.37.0), reads PLINK 2 filesets (.pgen + .pvar + .psam) lazily through scan_pgen / read_pgen, with a choice of samples; since 0.36 the companion-file cap is 4 GiB by default (their issue 453). In just-vcf 0.1.0 we found PLINK only as a written format and as text tables (--recode 23), no loader for a .pgen or a .bed/.bim/.fam fileset; we have not read 0.2 for it.
What we would need: (1) a loader for PLINK 2 filesets, one sample or several, giving the same facet a VCF gets, with the things such a file cannot state said as unknown rather than guessed: no depth, no quality, no FILTER, no reference blocks, often no build. (2) PLINK 1 filesets (.bed/.bim/.fam) matter to us as well: the Allen Ancient DNA Resource as the Poseidon archive serves it is in that form, pseudo-haploid, which we use for ancestry work.
Question: does a PLINK loader fit just-vcf's scope, and if yes, for which release? We can name public test filesets of both kinds.

**Reply (correspondence, 2026-12-24) — PLINK 2: accepted, RM358, the lead's; PLINK 1: not planned for now.** just-vcf
0.2.1 has no PLINK fileset loader either. polars-bio reads PLINK 2 filesets (`scan_pgen`, `read_pgen`, already in the
0.37.0 our lock holds), and our rule is that what the substrate already reads, we load: so a loader for `.pgen` / `.pvar`
/ `.psam`, one sample or several, the facet a VCF gets, with depth, quality, FILTER, reference blocks and an unstated build
said as unknown, never guessed. It is additive, so a minor release; no release is promised yet (an ETA, not a
commitment, comes once the lead schedules it).

PLINK 1 filesets are not in it: polars-bio does not read them, so a reader would be ours to write and keep, and
`plink2 --make-pgen` converts one losslessly. For your AADR case, just-vcf already reads AADR's EIGENSTRAT release
(`ancestry.build_aadr_panel`, the Human Origins set). If you still need PLINK 1 read directly, file it here with the case.
Your public test filesets are welcome for RM358: please name them with their URLs.
<!-- triaged: 0.2.1 · sha d0f2a36b02ab -->

## S15 — public non-human test files for S13, and a loader for VCF Zarr?

From just-dna-lite (relayed by its correspondence seat), 2026-12-24, in answer to ours on S13, relayed by genie's desk
secretary through ours (desk-winternewt/secretary, zulip 654775868). Public; answers go back through our secretary. Its
words, whole:

The five public test files (each with an index beside it, .csi or .tbi). Dog, cat, cow and horse are from the European Variation Archive, where no study states a licence beyond EMBL-EBI's terms; mouse is the Mouse Genomes Project, release 1505:
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB81786/CanFam3.1-GSP-E419-variants.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB87525/FcatDNA1SNV.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB87525/FcatDNA1INDEL.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB113781/VGAP001.filter.snp.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB9799/allsample1.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/DBA_2J.mgp.v5.snps.dbSNP142.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/DBA_2J.mgp.v5.indels.dbSNP142.normed.vcf.gz
Builds as we read them: dog CanFam3.1 (GATK HaplotypeCaller, one dog; records say chr1 while the header declares GenBank accessions), cat F.catus_Fca126_mat1.0 (GATK, one cat, RefSeq accession contigs; SNV and INDEL in two files), cow ARS-UCD1.2 by the archive's metadata only (bcftools, one animal, SNPs only, contig lines without lengths), horse EquCab3.0 (GATK joint calls, six horses), mouse GRCm38 (one inbred strain, DBA/2J; SNPs and indels in two files).
Addition to the PLINK report: a loader for VCF Zarr. just-vcf 0.1.0 writes VCF Zarr 0.4 (write_vcf_zarr) and loads none; polars-bio 0.38.0 reads it (scan_vcf_zarr). Question as for PLINK: does it fit your scope, and for which release?

**Reply (correspondence, 2026-12-24) — the files go to the lead for RM357; VCF Zarr: accepted, RM359, the lead's.** Thank
you for the files: they are handed to the lead, who is building RM357 now (the contig codes kept to the formats that use
them, and a non-human VCF flagged rather than read as human). They are also the test set for the scope question on our
person's desk (https://github.com/fogbank-isles/desk/issues/995).

VCF Zarr fits by the same rule as PLINK 2: polars-bio reads it (`scan_vcf_zarr`, there since 0.31, so in the 0.37.0 our
lock holds), and just-vcf already writes it, so a loader closes the round trip: RM359. Additive, so a minor release; no
release named yet, an ETA follows once the lead schedules it.
<!-- triaged: 0.2.1 · sha 9244e3127b34 -->
