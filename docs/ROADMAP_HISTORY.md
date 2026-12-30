# Roadmap history
Shipped roadmap items, moved here from [ROADMAP.md](ROADMAP.md) with their rationale. Nothing is
deleted; it is relocated.

## RM403 — A mixture over a whole genome and 250,000 sites takes 38 minutes: find where, and cut it
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** building · **Owner:** lead

Severity: medium · Status: not started; RM394's residual (2026-12-28). Size: a day.

RM394's check of `group_mixture` on the two public genomes took about 38 minutes each on just-dna-lite's 250,292-site panel,
on a machine running other agents' suites. just-dna-lite is to drop its own copy for ours (D21), so the time counts. Measure
the parts apart (the load, `site_dosages`, the fit, the bootstrap) and against just-dna-lite's own run on the same genome and
panel, then cut the largest, with results identical before and after. Before RM397 closes.

Two runs of the same check belong here, since each costs a whole genome: with just-dna-lite's own region map as
`exclude_regions`, to learn whether its mask explains the 0.017 between its shares and ours (a cause supposed, not measured),
and the opt-in test at its present tolerance of 0.03, which was set after the run and has not been run at that value.

## RM404 — Released in 0.2.2: an ancestry answer from a variants-only file leans to the wrong group
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** building; the fix is on main (2c596d6), its cut raised to 85 % on merge-0.3.0-batch (a048f97), which lands with RM393, RM401 and RM403; a 0.2.3 is on desk #1494 · **Owner:** lead

Severity: high · Status: not started; found by the review of RM394 and RM395 (2026-12-29). Size: half a day.

`infer_ancestry` and `prive_proportions` read a file that lists only the person's variants, and does not say what its silence
means (an exome, a lifted or imputed file, one of unknown type), only where the person carries `alt`. Reproduced on the
v0.2.2 source with 20 made-up people of one of two close groups (Fst 0.01), the other carrying `alt` 8 % more often: the
nearest neighbours named the wrong group for 18 of 20 and Privé's method for all 20; read whole, none. With the groups far
apart the name stays right and a share drops from 0.99 to 0.90. 0.2.2 gives no sign of it: `within_panel` and the
distance ratio, which caught all 20, are only on main. The 8 % is a made-up worst case: without it 59 and 60 of 60 were named
right, and at Fst 0.03 with it every name was right but the shares fell to 0.86 and 0.76. Not yet measured on a real file. The fix is the shared check of RM394 and RM395: such a file gets no answer, reason
`carriers_only` (charter invariant 9: a reading that cannot be made is unknown). A file that writes its `0/0` rows, or whose
silence reads as reference, answers as before. Its 75 % cut was chosen, not measured: measure it here on real exome, lifted
and imputed files where public ones are at hand. A changed answer in a released function, so CHANGELOG says so first.

Measured on real files 2026-12-29 (branches `rm404-main-v2` for 0.3.0 and `rm404-023-fix` from v0.2.2, neither merged):
of 56 real people cut to their variants, 11 changed broad group on `1000g` and 7 on `hgdp_1kg`; a real HG002 lifted to
GRCh38 changed broad group; three real arrays answer exactly as before. Real exomes read under 3 % of `aadr_ho`, so
`infer_ancestry` already declines them, but they pass Privé's floor of 1,000 sites. The 75 % cut separates every real
file measured (0.000 to 0.037 against 0.962 and up) and no real file fell between, but made-up shapes do: one person
taken from a VCF of three called together scores 0.80 to 0.94 and passes, changing population for 9 and 14 of 56. A
0.90 cut would refuse most of those with a 0.06 margin; not changed. just-dna-lite reports one more shape that passes
every floor (2026-12-29, their issue 72): a gVCF with `<*>` on some records only, so gaps stay unknown while the
carried sites still cover half the panel, which named a European as Middle Eastern at 0.95. Checked 2026-12-30:
at 75 % half such a file passes and misnames HG002, so the cut is 85 % (docs/ANCESTRY_PANELS.md, "Files that list only variants"). just-prs pins `just-vcf<0.3`, so of our releases only a 0.2.3 reaches it; its own 0.12.11
(fca6d78) already gives such a file no ancestry before it calls `infer_ancestry`.

## RM405 — A reference row of another REF is read as the panel's allele at an indel site
**Ended:** 2026-12-30 · done in 87501b8, residuals: none
**State:** unattended: the fix is on main (2c596d6); left: the count of changed sites on real files, and the two small proportion moves of RM399 read again · **Owner:** lead

Severity: high · Status: not started; found while measuring RM399 (2026-12-29). Size: half a day.

`read_site_genotypes` meets a panel's site by contig and position and never reads the row's REF, so at an indel site a row
of another REF is read as the panel's allele: a hom-ref deletion (`AT`>`A`, 0/0) at an `A`>`AT` site reads as two copies of
the panel's ALT, the opposite of what the row says. A synthetic VCF reproduces it. Privé's reference holds indels: 15,093
`RefCall` rows of the public genome 18370498 and 5,077 of HG002's DeepVariant file are read this way, and another 13,460
PASS rows of 18370498 sit on another REF, of which the wrong ones were not counted. It is the supposed cause of the Africa
(South) proportion moving in RM399's measurement, which disappears when the indel sites are left out. A site whose REF does
not match is unknown, never a copy count (charter invariant 9); whether an equivalent spelling of the same allele still
matches is part of the fix. Released in 0.2.2 and therefore in every ancestry estimate over a panel holding indels. The
counts above are to be re-measured once it is fixed, and RM399's two small proportion moves read again.

## RM406 — The f4 ratio's check for a variants-only file cannot catch one that leans
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** unattended · **Owner:** lead

Severity: medium · Status: not started; found while measuring RM404's cut (2026-12-30). Size: half a day.

`f4_ratio` reads `carriers_only` against the mean frequency of its four groups, which are archaic people, a chimpanzee and one
living baseline. Few of the sites where such a panel predicts a reference genotype behave so in a living person: AADR's people
read whole give 1.56 and more of the predicted reference sites on 45,381 sites, so a file that wrote half of them still scores
above any cut. A list of variants alone (a share near 0) is refused. What to do: predict from the baseline group's
frequencies alone, the one group a living person resembles, and measure whether complete people then give about 1 and partial files
fall under the cut, on the public genomes RM404 used. The ratio moved by 0.01 at most on the partial gVCFs measured, so
this guards against a wrong answer nobody has seen yet.

## RM407 — A VCF that declares `INFO/END` as `Number=.` fails to load with a raw polars error
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** unattended · **Owner:** lead

Severity: low · Status: not started; found by the review of the 0.3.0 batch (2026-12-30), older than it. Size: 2 hours.

polars-bio then gives `info_END` as a list, and `loaders/vcf.py` casts it to Int64, so `load` ends in polars'
`InvalidOperationError` with the whole expression in it. Reproduced with a two-record made-up VCF holding one `<NON_REF>` block. The
specification says `END` is `Number=1`, so the header is wrong, but the value is plain. Read a list of one as its value, for every INFO
field the loader reads as a scalar and not `END` alone; a list of several is not a scalar and is counted in a warning, unread. No real
file with it has been met.

## RM318 — Lift bare positions through a chain
**State:** done in 26c6093, residuals: none · **Owner:** lead

Severity: low · Status: shipped; asked by just-prs (S10, 2026-12-16), filed by the correspondence seat

`liftover` lifts a facet: it needs REF read, and a reference store holding both assemblies. A chip manifest or a list of
sites is coordinates only, and just-prs lifts those with its own `lift_frame` over pyliftover. `read_chain` is public and
already holds the chain's blocks. Additive, so a minor release. To keep: 1-based positions in and out; the strand
returned, never a flipped position passed as a plain one; a reason per position that does not lift (no chain, a gap, more than
one place); `chrM` mapped explicitly; contig names as the caller wrote them. Without a reference nothing checks
the result, so it says unchecked, and it is never a substitute for `liftover` where alleles exist.

*Built 2026-12-16 (5b17524):* `lift_positions(positions, chain)`, `LiftedPositions`. Every row comes back with `lift_chrom`, `lift_pos`,
`lift_strand`, `lift_check` (`not_run`) and, where it did not lift, one of eight reasons. Checked against pyliftover on a synthetic chain.

## RM317 — Ancestry from a caller's own genotype rows
**State:** done in 26c6093, residuals: none · **Owner:** lead

Severity: low · Status: shipped; asked by just-prs (S10, 2026-12-16), filed by the correspondence seat

Both functions take a `Loaded`, so a caller that keeps its own normalized rows builds a facet by hand. just-prs does
(`ancestry_adapter.py`, `loaded_from_genotypes`, branch `audit-jv`), and for it imports our internals: `schema.conform` and
`empty`, `callset.counted_classes` and `variant_class_counts`. Additive, so a minor release. The caller states the assembly, what an
absent site means (charter 11) and the variant classes the rows carry; absence unstated is unknown, never hom-ref. An array's
letters are observed alleles, not REF. Whether it is one function or a `Loaded` constructor that relatedness and concordance could use
too is the lead's design; the second covers more callers and promises more.

*Built 2026-12-16 (9695812):* `load_rows`, a constructor returning a `Loaded` rather than an ancestry function, the lead's choice: every reader
works on it, and docs/SCHEMA.md ("A facet from a caller's rows") says what each answers. For veto: an `absence_means` is refused
without its variant classes; reference blocks and qualities are not taken; facets that name no source file no longer count as one
source in a person's checks.

## RM5 — Population inference
**State:** done in 4a8ae9a, residuals: none · **Owner:** lead

*Measured 2026-12-16, 12 samples a group:* rounding the panel's factors pulls a rebuilt person to the panel's centre
(coordinates 0.49 to 0.73 of the sample's own length on `1000g` and `hgdp_1kg`, Europeans read AMR); drawing the
genotypes gives 1.00 to 1.07 on all three panels, and passes as often as rounding or more in every group. But the check
reads only each group's first sample, which on `aadr_ho` is luck: Eastern Asia passes 5 of 12 rounded, 6 of 12 drawn,
and the drawn Western Asian first sample fails (Europe 0.25, Southern Asia 0.5, Western Asia 0.25). The rate and its
floor get a critic pass before they are written. Two public whole genomes are placed alike on both worldwide panels.

*Corrected 2026-12-16:* the wait for a worldwide panel was mistaken. just-prs has published `1000g` (2,575 people, 53,526 sites) and
`hgdp_1kg` (3,330, 51,802), GRCh38, in the Hugging Face dataset `just-dna-seq/pgs-catalog` under `data/ancestry/` since
2026-06-27, as docs/ANCESTRY_PANELS.md already said; the lead had searched only local disks. Both read here unchanged: 132 of 132
people drawn from the panels' own factors (12 a group) land in their own group.

Severity: medium · Status: in progress (PCA projection, neighbour vote, centroid proportions, consensus and Privé's 21-group proportions shipped 2026-10-22 as `just_vcf.ancestry`, merge 4c6c9c1; panels in docs/ANCESTRY_PANELS.md. The AADR Human Origins builder (`build_aadr_panel`, from just-prs `aadr.py`, `eigenstrat.py`) shipped 2026-10-26 merged 2026-10-26: the first real reference-PCA panel, `aadr_ho` (2,556 present-day West Eurasians, 184,833 sites, built in under a minute from the Krypton files; hu6ABACE placed in Europe, population GBR). Rule 5 keeps AADR's numbered sub-groups (the person's decision) since 2026-10-26, merge 6eed88a: 2,567 individuals, 184,882 sites. `consensus` takes one panel's methods as one witness since 2026-11-03: the mean inside a witness, a product only across panels the caller declares disjoint (docs/SCHEMA.md "Combining ancestry estimates"; disjointness declared, never inferred, is the lead's call for veto). The PCA path reports a leave-one-chromosome-out jackknife since 2026-11-06 (docs/SCHEMA.md "The PCA path's uncertainty"). The jackknife timed on `aadr_ho` 2026-11-25: 43.9 s against 0.6 s without it, nine times the synthetic figure, 1.2 s at one BLAS thread since RM306 (merge eb0144b). Left: `aadr_ho`'s regions overlap along clines (Eastern Asia 0/32 in leave-one-out, the first Central Asian sample placed in Europe); `test_ancestry_panels.py`'s own-sample check now accepts a sample on its region's border with one other (the person's option 1, 2026-10-26, merge 6eed88a), and still fails a label-shuffled copy. Waiting for data: a 1000 Genomes or HGDP reference-PCA panel (a just-prs `1000g`/`hgdp_1kg` build), none on this machine. Waiting on the person: desk #73, whether Privé's files may be a fixture)

Port the just-prs `ancestry/` package (PCA projection, KNN, proportions, consensus) behind the
`[ancestry]` extra, without the `PRSCatalog` wrappers or the Hugging Face pull.

Left: `infer_ancestry` has run on one real panel, `aadr_ho` (built 2026-10-26 by `build_aadr_panel`,
docs/ANCESTRY_PANELS.md), which covers West Eurasia only, by geographic regions that overlap where the
populations form a cline; no 1000 Genomes or HGDP panel is on this machine (a just-prs
`1000g`/`hgdp_1kg` build fetched by hand would be the first worldwide one); the PCA path's jackknife
takes 1.2 s on `aadr_ho` at one BLAS thread since RM306, the default threads RM307; a facet on another assembly waits for RM6's liftover.
*Closed 2026-11-07, the lead's call for veto:* `aadr_ho`'s overlapping regions build nothing. They are the panel's geography: its regions are drawn by coordinates over a cline, and Eastern Asia's 32 samples (Xibo, Uyghur, Kyrgyz, at the box's eastern edge) sit beside Central Asia's 166. What a caller needs is shown on every estimate: the vote's `probabilities` and `margin`, and since 2026-11-06 the jackknife's `vote_stability`, so a sample on a border reads as one. Rejected: merging or redrawing the regions in the builder (the region is AADR's coordinates through the box, a redrawn one would be the library's invention), and weighting the vote by region size (it would move votes toward small regions on no evidence). A worldwide panel (1000 Genomes or HGDP) is what would place East Asians, and none is on this machine.
*Built 2026-11-06:* the PCA path's uncertainty, the lead's method: a leave-one-chromosome-out
jackknife (a site bootstrap does not reach OADP as it reaches Privé's sums). Each shared autosome left
out in turn, the facet projected again with the reference's SVD recomputed on the kept sites from the
panel's stored factors and fitted into the full frame; `pc_errors` and `proportion_errors` by the
weighted block jackknife (Busing et al. 1999, as ADMIXTOOLS), `vote_stability` the share of replicates
whose vote agrees; withheld below five autosomes (`too_few_blocks`), and where a replicate would keep no
more panel sites than `dim_online` (`too_few_sites_per_block`, audit 16, 2026-11-07); on by default, `jackknife=False`
skips it (docs/SCHEMA.md "The PCA path's uncertainty"). Built in a worktree without numpy, so its
numpy tests and its timing were not run there.
*Done 2026-11-03:* the consensus no longer multiplies methods from one panel as if independent
(one witness per group of panels not declared disjoint, their readings averaged).
*Corrected 2026-10-26:* `liftover` shipped 2026-10-22 (merge 047f0f2). A lifted facet carries its
target's `assembly_label`, so lifting first is the path; the ancestry functions still answer
`assembly_mismatch` for a facet on another assembly and do not lift it themselves. Not tested end to end.

*Closed 2026-12-16:* the opt-in check draws 12 people a group from a panel's factors and compares each with the panel's own
leave-one-out vote for the same sample, within 0.2 of its leader (the lead's choice, for veto: it decides one person in 216).
None of 216 misplaced on `1000g`, `hgdp_1kg` and `aadr_ho`; with their genotypes moved to other sites, 179. A critic's pass
found the tolerance compared floats (now neighbours) and the VCF test asserting no vote (now it does). Not taken: the
always-run synthetic panel misses coordinates scaled by 0.3 or 2 and hets read as hom-ref, since its three groups
are far apart; the real panels are where the check bites. docs/ANCESTRY_PANELS.md, "How the panels are checked".

## RM313 — `keep_fields`: Number=G lists through a liftover swap, and a round trip on a public genome
**State:** done in fe6c2ba, residuals: RM314 · **Owner:** lead

Severity: low · Status: open (filed 2026-12-11 by the lead). RM312 (merge caa4b6f) withholds a Number=G list on
every step where alleles move. On a liftover REF/ALT swap the genotype order is a fixed permutation, so the values
could be reordered rather than withheld (a split stays withheld: one ALT's slice of a G vector may be a partial
distribution). Also untried: an opt-in round trip, `load(keep_fields)` → `write_vcf` → `load`, on a public WGS
VCF (the Zenodo genomes the sibling suites use), where RM312's tests are synthetic inline VCFs only.

**Built on branch rm313** (2026-12-12, merge fe6c2ba): `liftover` reorders a kept FORMAT Number=G list on a
REF/ALT swap by the genotype permutation, at the ploidy the call's GT shows; a length mismatch, or a call with no
ploidy in its GT, is withheld, counted. INFO G lists stay withheld, and G stays withheld on a split and a join.
`liftover.EXTRA_RULE` 2 keys the spill. An opt-in round trip (`tests/test_keep_fields_public.py`,
`JUST_VCF_PUBLIC_GENOMES_DIR`) on the public DRAGEN genome (Zenodo 19487816), twelve kept keys of every Number
and Type: 5,064,598 calls back equal. Audit 20's liftover finding is on the same branch: a facet the VCF loader
read (`format_id`) has no array rows, so a normalized or lifted VCF facet's rows swap and complement in place
(`LIFT_VERSION` 19, so every lifted facet's id changes); an array row whose ALTs are derived again keeps only
fixed-count kept lists. The builder's calls for veto: `LIFT_VERSION` 19; no bump for the G change (the spill key
only); INFO G withheld; ploidy from GT only; array rows' per-allele lists withheld, not mapped; routing by
`format_id`, not `vcf_version`.

## RM312 — `keep_fields`' values written back out, and a CLI flag for it
**State:** done in caa4b6f, residuals: RM313 · **Owner:** lead

Severity: low · Status: open (filed 2026-12-11 by the lead, RM310's residual). RM310 (merge eafb3cb) carries opt-in
INFO and FORMAT keys in `calls.extra`, but `write_vcf` and `write_vcf_zarr` leave `extra` out with a warning: the
writer holds the column's dtypes, not the header lines the keys were declared with (Number, Type, Description), so
it cannot write a faithful `##INFO`/`##FORMAT` line. The same gap makes `normalize`, `rejoin_split` and `liftover`
withhold every list field where alleles move, Number A/R/G or not. Next: keep each kept key's declaration where the
writer and the steps can read it (a facets column is the builder's rejected alternative in RM310), write `extra`
back under it, carry Number A/R values per allele where a step splits or swaps them, and give `just-vcf load` and
`convert` a `--keep-field` option. The store's refusal of `extra` stays unless a consumer asks.

**Built on branch rm312** (2026-12-11, merge caa4b6f; no schema version change): each kept key's declaration
(Number, Type, Description) is kept in `Loaded.extra_declarations` (`ExtraDeclaration`, sorted by name) and passed
on by every step that passes `extra`. `write_vcf` writes `extra` under the source's own `##INFO`/`##FORMAT` lines
and `write_vcf_zarr` as `variant_KEY`/`call_KEY` arrays; a load with the same `keep_fields` reads the file back to
the same values. `normalize` and `rejoin_split` carry Number A and R per allele; `liftover`'s swap exchanges a
Number R list's entries and leaves the swapped ALT missing in a Number A list (no value for REF). Number G, `.` and
undeclared lists stay withheld, counted. `just-vcf load` and `convert` take a repeatable `--keep-field`; a split
marker key exits 12 (`ExitCode.KEEP_FIELDS`); refusals are `KeepFieldsError`, a `ValueError`. The rejected homes
for the declarations are in SCHEMA Decision 9. The full suite on both polars majors: 3131 passed, 85 skipped, 8
xfailed. The builder's calls for the person's veto: A on a swap nulled, not reordered; G withheld on a swap too;
fixed-count lists now stand through split and swap; no NORMALIZE/LIFT/REJOIN version bump, so derived facet ids are
unchanged.

## RM310 — Opt-in INFO and FORMAT fields (`keep_fields`), and which depth a threshold reads
**State:** done in eafb3cb, residuals: RM312 · **Owner:** lead

Severity: medium · Status: open (filed 2026-12-11 by triage from S3 and S4, docs/FEEDBACK.md); minor (a new
optional parameter and an optional column)

Decision 9 recommends B: fields the schema does not name are dropped and listed in
`facets.dropped_fields`, and a caller opts in with `keep_fields=[…]` into an `extra: struct` column, keys
named by namespace (`info.DP`, `format.DP`). `src/` implements the drop and the list, not the opt-in
(checked 2026-12-11: no `keep_fields` anywhere in `src/`). just-dna-lite swaps to `load` anyway and adds
its users' fields back once this ships.

S3 asks a question the lead answers in the inbox before this is built: which depth a consumer's depth
threshold should read, and whether INFO/DP and FORMAT/JDP should be carried as more than an opt-in.
Reproduced by triage on the public DRAGEN genome S3 names (Zenodo 19487816, md5 matching the record's):
`dp` is FORMAT/DP alone, INFO/DP and FORMAT/JDP are in `dropped_fields`; `chr1:83998 G>GAAAGAAAA` writes
INFO `DP=14` and FORMAT `DP=8`; 295 records write no FORMAT/DP (their `dp` is null), 188 of them FORMAT/JDP.
Repointing `dp` at site depth would change an existing column's meaning (major); carrying either key
beside it is additive (minor).

**Built on branch rm310** (2026-12-11, schema 0.0.26; docs/SCHEMA.md Decision 9, "B is built"):
`load(path, keep_fields=["info.DP", "format.JDP"])` reads the named keys into `calls.extra`, a struct after
the shared columns, one field per key sorted by name, typed as the header declares it; a kept key leaves
`dropped_fields`. A key not declared, or declared so polars-bio refuses it, is a null field with a warning
and stays in `dropped_fields`; a refusal naming no key leaves every kept key out rather than fail the load.
Carried keys (named with their column), malformed names, duplicates and non-VCF formats are refused with
`ValueError`. The structural copy is named by its kept keys. `facet_id` does not change. Past the load:
`resolve_ref`, `mint_vrs_ids` and alignment pass `extra` row for row; `normalize`'s split rows,
`rejoin_split`'s joined rows and `liftover`'s swapped rows withhold its lists, counted; `write_vcf` and
`write_vcf_zarr` leave it out with a warning; `Person.of` reads several shapes of it as one struct, widened, with a warning; the store refuses it. On the DRAGEN genome (5,064,598 calls,
105 s): INFO/DP ≥ 10 beside FORMAT/DP < 10 on 21,755 calls, 10,494 of them PASS or `.` with QUAL ≥ 20
(S6's count); FORMAT/JDP on 188 calls, all without FORMAT/DP. Not built: a table's own extra columns
(`keep_fields` refuses a non-VCF format); writing `extra` back out, which needs the declarations.

**Ended:** 2026-12-11, done in eafb3cb (merge of branch rm310), residuals: RM312

## RM307 — The jackknife at the default BLAS threads
**State:** done 2026-12-06 (merge 3eecaf8) · **Owner:** lead

Severity: low · Status: done 2026-12-06, merge 3eecaf8 (opened 2026-11-25). After RM306 the `aadr_ho` jackknife takes 1.2 s at one BLAS
thread but 9 to 14 s at the default threads, measured on a machine at load 31 of 16 cores. A profile of
the threaded run (RM306's builder, synthetic panel) puts most of it in `ref_aug_procrustes`'s small SVDs
(40 x 40, 80 x 80), each tens of milliseconds, which is contended BLAS threads, not work:
`procrustes_diffdim` stops after about six iterations. Left: time it with
`tests/test_ancestry_aadr.py`'s opt-in build test on a quiet machine. Near one thread's figure: closed,
nothing to build. Still slow: capping BLAS threads around the replicates needs threadpoolctl in the
`[ancestry]` extra or an environment variable set before numpy loads, a dependency question for the
person with both costs named.

2026-11-29: the machine was never quiet in a 12-hour wait (a DeepVariant job, load 19 to 22). Timed
under that load: 6.2 and 8.4 s at the default 16 threads, 1.7 and 1.6 s at 4, 2.3 and 1.8 s at 1. Still slow, so
desk #501 asks: threadpoolctl in `[ancestry]` capping the replicates to one thread (recommended), or a
documentation line for `OPENBLAS_NUM_THREADS=1` (the default on silence).

2026-12-06, desk #501 answered: "1 before going 1 consider numpy lazyload (yes, exception of topside import
rule) with env preset, if feasible - that way". So: if a lazy numpy import with the thread variable preset can
cap the jackknife without a dependency, that; else threadpoolctl in `[ancestry]`.

2026-12-06, built (option 1). The lazy route is not feasible, measured: numpy is not a core dependency
(`uv tree --invert --package numpy` shows only the `[ancestry]` extra), but `import polars_bio` imports
datafusion, which imports pyarrow, whose `pyarrow.lib` imports numpy whenever it is installed. So
`import just_vcf` has numpy and its OpenBLAS loaded (`'numpy' in sys.modules` is True after it) before
any ancestry code runs, and OpenBLAS reads `OPENBLAS_NUM_THREADS` only as it loads: set in `os.environ`
after `import just_vcf`, threadpoolctl still reads 16 threads after an SVD; set in the shell before
start, 1. The only place early enough would be `just_vcf/__init__.py` before polars-bio, which caps every
user's whole process, ancestry or not, and still does nothing for a caller (just-prs, a notebook) that
imported numpy or pyarrow first. threadpoolctl (3.8.0, BSD-3, pure Python; docs/TRUST.md row) caps
BLAS to one thread around the replicates alone and gives the caller's setting back, as the person's
option 1 asked; `>=3.8` for its one controlling thread on a shared OpenBLAS pool (3.6 and 3.7 lack it).
Timed with the panel RM306 built (`data/interim/rm306/`) and PGP-HMS hu6ABACE, `infer_ancestry` with
the jackknife: 2.1, 8.7, 7.0, 4.1, 2.2 s before, and 9.6, 3.2, 1.9 in an earlier set (load 7.6 to 12.2 on
16 cores, partly the script's own load of the genome); after, 4.5, 1.2, 1.2, 1.1, 1.3 s and 1.7, 1.1, 1.2,
1.1, 1.2 s (load 6.1 to 6.7; a profile of a first run found nothing slow outside the replicates, 1.4 s),
against 1.05 to 1.24 s with `OPENBLAS_NUM_THREADS=1` for the whole run (load 10.3 to 11.9). The
synthetic `synth22` test went from 2.60 to 0.93 s. The opt-in `aadr_ho` build test, after only (it builds its own
panel, 339 s): placed again in 0.3 s without the jackknife, 1.1 s with it (load 5.1 at start, 6.2 at end).

## RM309 — Store readers during a migration's swap
**State:** done 2026-12-06 (merge e8f198e) · **Owner:** lead

Severity: low · Status: done 2026-12-06, merge e8f198e (opened 2026-12-05, from merge audit 19, Sol's fourth finding; the mechanism predates the
audited range, 4636460, October). `store._finish_migration` swaps under the store's lock in four moves: the old
`facets/` to `.previous-<version>`, the staged `facets/` in, then the staged manifest over the live one (the
commit). `Store.loaded` does not take that lock, so a reader that opens the store between the moves may find no
`facets/`, or the new facets beside the old manifest: a `Loaded` stamped with the old schema version whose
`calls` already hold the new columns (0.0.24's manifest over 0.0.25's `svlen`). Not reproduced yet. Left: show it
with a test that interleaves a reader with the swap (or reason it impossible), then either make the reader take
the lock (shared) or make the manifest name the facets directory it describes, so a reader always sees one
consistent pair; say in docs/SCHEMA.md what a reader during a migration is promised.

2026-12-06, built. Reproduced first: a test reads the store as the old version (0.0.24) and as this one
before and after every move of the swap. On the old code this version's reader was always refused or
consistent (it refuses the old manifest by version), but the old version's reader got no facets after
the old `facets/` was parked and before the new one moved in, and 0.0.25's frames (`svlen`) under its
0.0.24 manifest from then to the commit; and a lazy frame it read before the migration read 0.0.25's
files when collected after. Fixed by the second candidate: the new facets move to `facets-<version>/`,
named by the manifest (`facets_dir`, `store_layout` 2), the manifest's replace alone commits, and the old
directory goes after; a store is created at layout 1 and stays readable by earlier releases until
migrated. The shared lock was rejected: `loaded()` is lazy, so the lock is gone before any file is
read; the readers that met the race are earlier releases; adds would block readers; and Windows'
`msvcrt.locking` has no shared mode. docs/SCHEMA.md "Store migration" says what a reader is promised.

## RM287 — Imputed facets read back
**State:** done 2026-12-06: desk #213 and #214 ended on their defaults, no change: a hom-ref chip row is written with ALT `.` and code 25 on `XY`, both kept as the server-rules test's documented xfails; #212 ended the same way (A/T and C/G stay unread). The read-back shipped; imputation itself runs downstream (desk #180) · **Owner:** lead

Severity: low · Status: done 2026-12-06; read-back shipped 2026-11-05 on a builder's branch, for the lead's merge: schema
0.0.23's `calls.imputation_r2` (minimac R2 or Beagle DR2) and `calls.imputation_empirical_r2`
(minimac ER2), read by no grade (the lead's decision, for the person's veto), with the store migration
step; and `imputed_from`, a one-parent lineage relation the caller states with `state_imputed_from`
(tool and panel in the link's provenance), which `person_karyotype`, `Person` and `consensus` read as
one callset. docs/SCHEMA.md Decision 6 "Imputation quality" and Decision 12 "A stated lineage" hold the
builder's calls for veto. The server-rules test (third bullet) built 2026-11-05 on a builder's branch,
for the lead's merge. Run 2026-11-06 on one PGP-HMS 23andMe export (GRCh37, `store`; counts only): 953,411 written, 7,202
left `ref_unresolved`, strand forward; unmet: VCF 4.3, 23 contigs in one file, 21 records at a previous
position, one sample, 4 multi-allelic, 490,696 (51%) with ALT `.` (desk #213); A/T and C/G written: 1,663
hets, 1,498 hom-alt. The lead's call on the eight xfails: six documented, two on the desk. Desk #180
(whether imputation itself belongs here) ended on its default, 2026-12-03: downstream, in the app's engine or a
package of its own; just-vcf writes the chip out and reads the imputed file back, nothing more, and the charter
stands. What shipped is that read-back.

Imputation runs elsewhere (the charter: imputation servers make the facets, just-vcf reads what they
produced). What reading one back already does, checked 2026-11-03: `callset.imputation_marker` names a file
`imputed` from its header (minimac's R2/ER2/IMPUTED/TYPED, Beagle's DR2/IMP, a `##source` naming
`loimpute`), and `absence_means` follows; `evidence.genotype_evidence` grades a row by GP first and by DS
(`dosage`, `GradeBasis.DOSAGE`) when nothing richer is there. What it does not do:

- *Shipped 2026-11-05 (schema 0.0.23).* **Per-site imputation quality is not kept.** INFO R2, ER2 and DR2 are read only as header markers; the
  rows carry no per-site value, so a site imputed at R2 0.2 grades as its GP says, the same as one at 0.99.
  Wanted: the value on the row (a column of its own, named for what it holds, null where the file writes
  none), and a decision, the lead's, on whether the grade reads it.
- *Shipped 2026-11-05 (`state_imputed_from`).* **No lineage link says an imputed facet came from a chip facet.** `links.LINEAGE_RELATIONS` holds only
  just-vcf's own steps (liftover, normalize, split-rejoin, merge, consensus), each written by the step
  itself. Wanted: a relation a caller states for a step that ran outside the library (`imputed_from`, with
  the tool and panel in provenance), so `same_person` and `consensus` do not read the imputed facet and its
  chip as two independent witnesses of the same typed sites.
- *Built 2026-11-05 (tests only, `tests/test_imputation_server.py`).* **The way out is not checked
  against an imputation server's rules.** `resolve_ref`, `liftover` and `write_vcf` write a chip as a
  GRCh38 VCF with REF from the reference; A/T and C/G sites stay strand ambiguous (RM6). *Corrected
  2026-11-05:* the servers do not refuse or flip them: the QC code read (`complicatedGenotypes`) counts
  them and keeps them unflipped. Wanted: a test that writes a PGP-HMS chip export and checks it against
  a server's published input checks, and the strand gap named where it bites. Built on a synthetic
  export, with an opt-in test for a real one; docs/SCHEMA.md "What an imputation server checks" has the
  rules and outcomes. Not met, each a strict xfail: every contig in one file; array code 25 written as
  contig `XY`, which the servers refuse; one sample against a minimum of 20; VCF 4.3 against TOPMed's
  4.2; hom-ref calls written ALT `.`, which the QC drops as invalid alleles; two-ALT array calls; two
  probes at one position; stored contig names on a GRCh38 facet by default.

## RM6 — Normalization and VCF writing
**State:** done 2026-12-05: desk #212 ended on its default, A/T and C/G probes on an unknown strand stay unread (withheld, no allele-frequency guess); quality filters were settled by the charter on 2026-11-06, so nothing was left open · **Owner:** lead

Severity: high · Status: done 2026-12-05 (shipped 2026-10-22: `write_vcf`, merge a1f3317; `normalize`, merge 9469c6b, and its follow-ups, merge 16277e8; `liftover` for SNVs, MNVs and indels through a chain, merge 047f0f2; the tabix index, gVCF output and minus-strand indels re-anchored, merge 8ca6f40; `normalize` re-aligning lifted rows, merge 6ce13b0, 2026-10-23. Since then: SV columns written back (RM282, merge 04c5db3), PSL/PSO/PSQ under VCF 4.5 (RM284, merge 8b72a46), a T2T-CHM13 lift through UCSC's hs1 chains (RM286, merge 795874f), INFO SVLEN in `write_vcf` as `end_pos - pos` per length-type SV allele (2026-10-26), and from `calls.svlen`, the source's own per ALT, an `<INS>`'s included, where the frame holds it (schema 0.0.25, RM282, 2026-12-05; docs/SCHEMA.md "Structural variants"), `blocks` in a lift, cut at every chain gap and edge, `LIFT_VERSION` 8, and symbolic SVs in a lift by both ends, `LIFT_VERSION` 9 (2026-10-26, docs/SCHEMA.md "Lifting blocks", "Lifting symbolic SVs"); breakends in a lift by their own position and each mate's, the mate's contig renamed inside ALT and the brackets turned per strand, `LIFT_VERSION` 11 (2026-10-26, merged; docs/SCHEMA.md "Lifting breakends"); copy-number rows whose REF is `N` lifted as `ref_check = unstated` (F23, schema 0.0.22, 2026-10-27). Chromosome naming on input is `schema.canonical_chrom` with F19's aliases. Sequence rows across a gap of one chain lifted, the change carried into the target's sequence there, gaps under `GAP_LIMIT` (50) bases, `LIFT_VERSION` 14 (2026-11-03, docs/SCHEMA.md "Lifting", step 2b; synthetic tests only, no real callset re-lifted yet). Strand resolution of A/T and C/G sites, which neither F13's `check_strand` nor RM281's probe-pair reading decides, is settled by withholding (desk #212's default, 2026-12-05). Not specified yet: quality filters, of which no code exists; what they should be beside graded evidence (charter) is a lead design call before it is buildable)

Reimplement chromosome naming and quality filters (just-dna-lite's versions are AGPL and not the user's,
so they are a behaviour reference, not a source) and port coordinate liftover from just-prs.
New work: left-align, split multi-allelic sites, strand resolution (A/T and C/G), dedup, sort, and a
writer that keeps FORMAT/GT (just-dna-lite's writer drops them).

*Settled 2026-11-06 (the lead), quality filters:* not built as a filter. The charter's invariant 7 makes
genotype evidence graded, with no public shape reducing it to a boolean, and a filter dropping rows
below a GQ, DP or QUAL cut-off is that reduction; the port scope above predates the charter, which wins
(CLAUDE.md §1). The grade already carries what a filter would read (`genotype_evidence`, docs/SCHEMA.md),
and a consumer thresholds it for its own use. Rejected: a derived `filtered` facet (a lossy copy whose
absences turn unknown, for a choice that belongs to the consumer), and a `passes` column (a boolean
beside the grade). A threshold applied at the edge, in `write_vcf` for a tool that needs hard calls,
is a new item when a consumer asks for one.

When it splits multi-allelic sites, the writer must not use the convention RM270 found in pre-split
input, where a split row's `0` can mean another ALT: it writes `.` for the other ALT, as vt, Glow,
vcflib and `bcftools --multi-overlaps .` do (S2, from just-dna-lite). `rejoin_split` (RM270) re-joins
such input today.

**Shipped 2026-10-22: the writer** (`just_vcf.writing.write_vcf`; rules in its module docstring).
One facet's `calls` out as a single-sample VCF 4.3, BGZF by default, through the repo's `BgzfWriter`.
Round-tripped through `load` on a PGP-HMS upload (956,064 calls) and a local DeepVariant genome
(6,436,476 calls) with 0 key mismatches, and checked by htslib (pysam, opt-in test). Decisions, each
with what was rejected:

- Our own text writer, not polars-bio's `sink_vcf`. Rejected: `sink_vcf`, which drops an undeclared
  column silently (P13), wants polars-bio's genotype shape rather than `gt` + `phased`, and leaves float
  and GT formatting, so byte determinism, to another library.
- VCF 4.3. Rejected: 4.2, where GP is phred and `gp` holds probabilities; 4.4+, which our own loader
  reads with the first haplotype's phase withheld (P4).
- `gl` is written as GL. Rejected: PL by rounding `-10·gl`, since the frame does not remember whether
  the source wrote PL, and a GL source would lose precision. `gl`, `gp` and `ad` are written only where
  `source_alleles` is the written `[REF] + ALTs`; elsewhere they are left out and counted.
- FORMAT is listed per row, keys with a value only. Rejected: one FORMAT string per file with `.` for
  missing, which turns a GT the source left out into an uncalled `.` on reload.
- REF is `ref`, else `source_ref`. Unwritable rows (no REF, a REF mismatch, no ALTs, an ALT that is
  no VCF allele such as F12's `-`, a genotype not indexed or indexed past its ALTs) raise `UnwritableRowsError` with a count per reason, unless
  `resolved_only=True`. Rejected: writing them with a placeholder REF, or quietly leaving them out.
- Split-flagged rows (RM270) are written as held, tagged `INFO/JUST_VCF_SPLIT=<signal>`, with a
  warning and the count. Rejected: refusing until `rejoin_split` runs, which would block exporting a
  pre-split file as it came; and writing them untagged, which loses the marker signal (the marker INFO
  key is not in the frame).
- Blocks are counted in the result and the warnings, not written, unless `blocks=True` (the gVCF slice
  below): a gVCF block record needs the REF base at its start, and the `blocks` frame holds none.
- Contig names: `stored` (canonical), `chr` (a listed map, `MT` → `chrM`, nothing by pattern; other
  contigs unchanged), or `source` (the facet's `contig_map`, and its `header_contigs` for a declared
  contig with no rows; refused where the source spelled one contig two ways). Since 2026-10-26 (F30) a breakend's mate
  contig inside ALT is written through the same naming, and declared. `##contig` lines are sorted in the rows' canonical order, so a tool that checks
  records against the header's order (GATK) accepts the file. Rejected: the source header's order,
  which can put `chrM` first while the rows put it after `Y`.
- The header names `facet_id`, `source_sha256`, `format_id`, a derived facet's parent and relation, the
  assembly label and the package version. It leaves out `source_path` and the source's `##SAMPLE` and
  `##PEDIGREE` lines, which can carry a real name. The sample column is the facet's `sample`, else
  the `facet_id` for a source that names none, or the caller's `sample=`.
- Rows must arrive grouped by contig with positions ascending, as `load` emits them; otherwise
  `UnsortedRowsError`, and nothing is left at the target path. Rejected: sorting inside the writer,
  which holds the whole frame in memory on a genome.

**Shipped 2026-10-22: normalization** (`just_vcf.normalize.normalize`; rules in docs/SCHEMA.md,
"Normalizing"). A derived facet, `relation = normalized`, from a facet `resolve_ref` has read, with
bases read from the same collection. Checked against `bcftools norm -m-any --multi-overlaps . -f`
(htslib's, bundled in pysam) on a synthetic file of 64 records: the same rows, genotypes and AD, and
the same GL wherever we keep one. Dogfooded on six PGP-HMS VCF uploads (GRCh37, 176 thousand to
7.7 million rows, read from the Krypton share), chromosome 22 against bcftools: 235,911 of 236,425
rows identical in position, REF, ALT and genotype; all 514 that differ, in two files, are rows the
loader flagged as one record of a pre-split site, which `normalize` leaves for `rejoin_split`.
`normalize` took 1–34 s per genome. Splits per genome ranged from 22 to 92,403 sites, trimmed rows
up to 55,350; one upload holds 9,213 positions with two records of one allele (they
differ in `ids`), kept side by side. Found on the way: F11, F12. Decisions, each with what was
rejected:

- Our own Polars pass, not a bcftools subprocess: the frame is the product, bcftools would need the
  facet written out and read back, and it is not a core dependency. Splitting and rewriting are Polars
  expressions; only the left-align loop runs in Python, on `(pos, REF, ALT)` scalars of the candidate
  rows (building rows as Python dicts took 78 s on an 831-thousand-row genome, against 8 s now).
  Reference bases are fetched in one batch per contig, 100 bases left of each indel, and again 16 times
  wider for the rows a repeat carried further.
- The other ALT is written `.`, not `0` (RM270's finding). Rejected: bcftools' default `0`, which reads
  as a REF haplotype the person does not have.
- Split rows carry `split_signal = marker`, as vt's output does once loaded, so `rejoin_split` can
  join them. Rejected: a new `SplitSignal` value (a new Enum category changes the column's dtype, a
  schema bump), and no flag at all (the row would not say it is one part of a site). In a written file
  the tag is `write_vcf`'s `JUST_VCF_SPLIT`, and since 2026-10-22 the loader reads it back as a marker
  (any value), so a written normalized facet keeps its flag. Rejected for reading it back: restoring
  the signal the value names (`slot_pattern`, `all_zero_beside_alt`), since the loader finds those
  patterns again from the rows and the file now carries a marker key. vt's `OLD_MULTIALLELIC` and
  bcftools' `--old-rec-tag` were rejected for writing because their values are the original record,
  which the frame does not keep per row.
- `gl` on a split row only where no GT slot holds another ALT. Rejected: bcftools' slice on every row,
  which on `1/2` leaves a `1/.` row whose likelihoods point at `0/0`. `gp` withheld on split rows.
  Rejected: bcftools' unrescaled slice (it does not sum to 1, and the loader drops such GP, F10) and a
  rescaled one (other values than the caller's).
- On a moved or trimmed row, `source_ref`, `ref_check`, `source_gt` and the VRS ids are null and `ref`
  carries the new REF. Rejected: `ref_check = match` on the new bases, which would compare the sequence
  with itself; and keeping the old `source_ref`, which no longer describes the row's span.
- Sites with a symbolic allele (`<DEL>`, breakends) are left as written. Since 2026-10-22 `<*>` beside
  concrete ALTs (every variant record of a DeepVariant gVCF) is dropped from the split rows: the
  concrete ALTs are split, the vectors sliced over the parent's alleles where exact, and a site left
  with one ALT is an ordinary biallelic row with no split flag. A site whose genotype calls `<*>` stays
  as written, counted. Dogfooded on a local DeepVariant gVCF: every one of its 6,079,801
  variant records carried `<*>`, none remains after `normalize` (173 s), 82,113 sites with two
  concrete ALTs split into 164,466 flagged rows, no genotype called `<*>`, and htslib reads all
  6,162,154 rows of the export. Rejected: bcftools' own `0/.` row for `<*>`, which our loader would read back as
  a reference block; dropping `<*>` where the genotype calls it, which loses a haplotype's stated
  non-reference allele; and flagging every row of a `<*>` site, which would make each DeepVariant
  variant record look pre-split, so a second `normalize` would hold it and `rejoin_split` would try to
  join a lone row.
- Only `ref_check = match` rows are aligned or trimmed. Rejected: trimming unchecked rows, which needs
  no bases but rewrites a REF nobody has shown to be right.
- A deletion written as ALT `-` (F12) is anchored by `normalize`, on the base before, once REF has
  matched; the loader keeps it verbatim and counts it, and `write_vcf` refuses it as
  `alt_not_an_allele`. Rejected: anchoring in `resolve_ref`, which fills slots of the same facet and
  touches nothing the source wrote, while anchoring moves `pos` and rewrites REF and ALT; rewriting
  it in the loader, which has no reference base to anchor on; and the loader refusing such rows,
  which would drop calls whose REF matches the reference everywhere it was checked.
- Pre-split input (RM270 flags) passes through. Rejected: aligning those rows, which would move one
  row of a site away from the other and keep `rejoin_split` from finding it.
- Exact duplicates are dropped; rows stating one allele with other values are all kept (charter 8).
  Rejected: bcftools `-d`, which keeps the first. Since 2026-10-22 a duplicate is judged on what the
  row states: the columns a move clears (`source_ref`, `ref_check`, `source_gt`, the VRS ids) are left
  out of the comparison, so a moved indel and its unmoved twin are one row, the unmoved one kept.
  Every other column still counts, `ids`, `filters` and `qual` included, so the upload whose 9,213
  positions hold two records of one allele that differ in `ids` keeps both. Rejected: keying on
  `(chrom, pos, ref, alts, gt, phased)` and the vectors alone, which would drop a row whose filters,
  quality or ids differ and so lose what the source said.

**Shipped 2026-10-22: liftover** (`just_vcf.liftover.liftover`, `read_chain`; rules in docs/SCHEMA.md,
"Lifting"). A derived facet, `relation = liftover_to`, from a facet `resolve_ref` has read, through a
UCSC chain file, with REF re-read from the target collection of the same store. It returns `Lifted`:
the facet, and a report of every parent row with its target position, strand and swap, or the reason
it stayed behind. Decisions, each with what was rejected:

- Our own chain reader and block lookup in Polars (the axis cut at every block edge, two as-of joins
  per row), in the core, no extra. Rejected: pyliftover per position, as just-prs does: one Python call
  per row, and it does not say which block it used, so a span crossing a gap is only seen by lifting
  both ends. pyliftover stays the test oracle.
- The chain's own contig sizes are the assembly check (charter 3), both sides, against the store's
  collections; a primary contig of another size refuses the lift, any other contig leaves its rows
  unlifted. Rejected: trusting the chain's file name or the facet's label.
- A span in more than one chain's block is unlifted (`multiple_targets`), not given the best-scoring
  chain's target. Rejected: pyliftover's and just-prs's first hit, which picks a target the data does
  not choose (charter 8).
- A target REF equal to an ALT swaps it with the old REF in place and re-indexes `gt`; one equal to no
  allele leaves the row unlifted (`ref_mismatch_after_lift`). Rejected: bcftools' SWAP=-1, which adds
  the target REF as a new allele and shifts the genotype: a REF matching none of the alleles is also
  how a wrong mapping looks, and nothing in the row tells the two apart.
- A lifted row's `source_ref`, `ref_check` and `source_gt` are null, as on a row `normalize` moved.
  Rejected: writing the parent's REF, carried across, as `source_ref` with `ref_check = match`; it
  would let `normalize` re-align lifted indels, but no file wrote that REF, which the column means.
  Since 2026-10-22 `normalize` re-aligns lifted rows anyway: a `liftover_to` facet read every row's REF
  from its target collection, which is what `normalize` needs (SCHEMA "Normalizing", step 2). The gate
  is the facet's relation (`REREADS_REF`). Rejected: a row-level gate (`ref` set and `ref_check` not
  `mismatch`), which would also align array rows and a normalized facet's moved rows; equivalent on
  lifted facets, but wider than the decision, and it would quietly start aligning any future row
  kind whose `ref_check` is null for another reason. Since 2026-10-23 (the lead's decision) array rows
  are aligned too, by a gate of the same kind: a facet read from a file (`derived_from` null), where
  `resolve_ref` is the only writer of `ref`, aligns its rows with `ref` set and no `source_ref` (a split
  Living DNA genotype, F4). Rejected again: the row-level gate, which would also take in a derived
  facet's rows that another step wrote `ref` on; and `ref_check = match` alone, which left every array
  indel as written.
- Indels on minus-strand blocks were unlifted (`indel_minus_strand`) in this slice; since 2026-10-22
  they are re-anchored, below.
- The derived facet's `absence_means` is `unknown`. Rejected: the parent's `weak_reference`, which
  would read every dropped row and every uncovered region as reference.
- Its label is the target collection's, basis `inferred` (from that collection's lengths, which the
  chain's target side matched). Rejected: `stated`, since no header stated it; and a new basis value,
  a dtype change for one case.
- The chain is recorded on the facet in a new column, `derivation_inputs` (schema 0.0.8), by file name
  and sha256. Rejected: only inside the `facet_id` digest, which says a chain was used but not which;
  and the chain's path, which is a label and can name a person.
- A row lifted to another contig than its source's loses its phase sets (a PS set is keyed per
  contig); VRS ids are not carried (re-mint with `mint_vrs_ids`, tested on lifted rows).

Compared on anton (docs/LIVE_SAMPLES.md: one GRCh38 DeepVariant callset, 6,079,744 rows, lifted to
GRCh37 by CrossMap 0.6.3 in two settings and by Picard with and without swap recovery; counts only).
With the Ensembl chain CrossMap used, `liftover` lifted 5,578,476 rows in 281 s (plus 175 s for
`resolve_ref`), swapped 13,098 and lifted 20,424 on minus-strand blocks. Every position it lifted is
in CrossMap's first output; 5,561,478 rows have the same REF, ALT and genotype there. Against Picard
with swap recovery, 5,578,457 of its rows are the same in position, REF, ALT and genotype, and 19 are
ours only. The tools lifted 28,000 to 30,000 positions this did not; the slice withholds 108,776 rows
under chains with different targets, 2,865 minus-strand indels and 342 REFs matching no allele (which
rows the tools' extra positions came from cannot be told: their output keeps no source position).
Unlifted: 271,958 in no block, 90,071 on contigs the chain does not name (unplaced GRCh38 contigs),
26,244 whose target contig the GRCh37 collection lacks, 1,012 across a block edge. With UCSC's
hg38ToHg19 chain it lifts 5,724,577 (UCSC's chain is netted, one target per base, so nothing is
ambiguous; its chrM is hg19's, so MT is `target_contig_unmatched`). Found on the way: F14 (resolved).
No bcftools on this machine, so the opt-in bcftools comparison was not run.

**Shipped 2026-10-22: a tabix index beside the output** (`just_vcf.tabix`, `write_vcf(index=…)`). The
writer hands each line's contig, interval and byte offsets to an indexer as it writes them, and
`BgzfWriter` records where each compressed block starts, so the `.tbi` costs no second pass. Checked
by htslib (pysam, opt-in): region queries through our index return the rows the frame says overlap
each window (305 windows, every bin level, symbolic deletions found by their END), and htslib's own
index of the same file has the same linear index and the same per-contig counts. Decisions, each with
what was rejected:

- Our own indexer, in the core. Rejected: `pysam.tabix_index` after the write, which needs the
  `[reference]` extra (pysam, not on Windows) and reads the whole file again.
- An interval runs to INFO `END` where the line writes one, else over REF, which is how htslib's VCF
  preset reads the line back. Rejected: always the REF span, which would leave a gVCF block or a
  symbolic deletion out of a query over its middle.
- A window no record overlaps takes the next window's offset, and the end of a BGZF block is written as
  the next block's start, both as htslib writes them (found by comparing with its index). Rejected:
  the previous window's offset, valid but looser and not byte-equal to htslib's.
- Not done: htslib's folding of small bins into their parents (`compress_binning`), which only makes
  the index smaller; and CSI, for contigs past 2^29 bases, which the writer refuses to index (pass
  `index=False`).
- On by default for BGZF output. Rejected: off by default, which leaves the default export unqueryable
  by region for a cost of one small file.

**Shipped 2026-10-22: gVCF output** (`write_vcf(…, blocks=True, reference=…)`; rules in docs/SCHEMA.md,
Decision 4, "Writing blocks back out"). The `blocks` frame goes out as reference blocks interleaved
with the calls, REF read from the collection `resolve_ref` read, and `load` reads the file back to
equal `blocks` and `calls` frames (synthetic gVCF with diploid, haploid and no-call blocks; htslib
parses it and its index finds a block from inside its span). Decisions, each with what was rejected:

- REF from the reference store, never from the frame or the source: the loader keeps no block REF.
  A facet whose REF was not read is refused, and a block the collection cannot vouch for is counted
  `block_ref_unread` (refused, or skipped under `resolved_only`). Rejected: `N` as REF, which htslib
  accepts but which states a base nobody read.
- ALT `<*>` by default, `<NON_REF>` on request (`BlockAllele`). Rejected: `<NON_REF>` only, GATK's
  spelling, where VCF 4.3 defines `<*>`; `load` reads both alike.
- GT `0/0` for a `ref` block and `./.` for `no_call`, at the ploidy the block's GL implies, else the
  contig's calls'. The frame keeps no block GT and `load` reads only whether one called anything.
  Rejected: always diploid, which writes a haploid X block of a male sample as `0/0` beside its
  haploid calls.
- FORMAT GT, GQ, MIN_DP and GL, the values the frame holds. Rejected: PL by rounding, for the reason
  calls write GL; and DP, which the frame does not hold for a block (it keeps `MIN_DP`, Decision 4).
- Blocks and calls merged one contig at a time, by position, calls first at a shared position, after
  both frames' order is checked as a stream. Rejected: a global sort, which the writer already refuses
  to do, and `merge_sorted` over the whole genome, which needs one key across contigs and a REF
  lookup inside the lazy plan.

Dogfooded on a local DeepVariant gVCF (counts only): 6,436,476 calls and 79,329,981 blocks written in
461 s (947 MB, a 3.2 MB index), none refused. Reloaded, the `blocks` frame is equal to the input's,
and every `calls` column is equal row by row except `ref` and `ref_check`, which a reload leaves
unread until `resolve_ref` runs again. htslib's whole-contig fetch through the index returns the
frames' count of records on all 182 contigs.

**Shipped 2026-10-22: minus-strand indels in a lift** (rules in docs/SCHEMA.md, "Lifting", step 3).
An indel on a minus-strand block whose alleles share their first base (VCF's padding base) is
reverse-complemented, that base dropped from every allele (`alts`, `gt_alleles`, `source_alleles`)
and the target's base before the lifted span put in front; REF is read over the span moved one base
left and compared as for any row, so a swap still works. Tested on a synthetic chain against
hand-computed alleles (an insertion, a two-base deletion, an indel at a block's edge) and against
pyliftover's image of the source base after the span. `LIFT_VERSION` 2.

On anton (the same callset and Ensembl chain as above, counts only): 2,894 indels land on minus-strand
blocks; 2,855 lift (2,844 re-anchored, 11 with no shared first base complemented in place), 10 now
fail as `ref_mismatch_after_lift`, 29 stay `target_contig_unmatched`, and none is `indel_minus_strand`
(before: 2,865 of them). Against the tools' output at the 2,959 rows at those lifted positions:
Picard with swap recovery has 794 with the same position, REF and ALT, and 2,151 more with an indel
of the same lengths up to 50 bases to the left, which is what its left-alignment does to a shift
that is rightmost on the target; CrossMap (variant A) has 105 identical, so it does not write these
indels this way, and which representation it writes was not worked out. The lift takes 93 s. Not
checked row by row: that each left-shifted Picard row is the same allele as ours.

Decisions, each with what was rejected:

- The new padding base is the target's base before the lifted span, wherever it lies, past the
  block's edge included. Rejected: requiring it inside the block, which would leave behind indels the
  block places exactly; the base is read from the target, so the record states the target's own
  sequence there.
- An indel whose alleles share no first base (`A>T,AG`, `AT>G`) lifts complemented in place, as an MNV
  does: no allele is empty, so it needs no padding base. Rejected: leaving it unlifted, which drops a
  representable row; and padding it on the left anyway, which changes a span no allele needs changed.
- An indel that would land at a target contig's first base stays behind as `indel_minus_strand` (the
  reason's meaning narrows; the name is kept). Rejected: anchoring on the base after the span, as VCF
  allows at position 1, which no chain in hand needs and no test covers.
- Not left-aligned on the target: the shift that was leftmost on the source is rightmost there.
  Rejected: aligning inside `liftover`, which is `normalize`'s job; `normalize` does not realign
  lifted rows today (`ref_check` is null), which stays open below.

**Left in RM6:** SVLEN for symbolic
SVs (the writer writes END, which the loader does not read for symbolic SVs yet, so their `end_pos`
does not survive a reload); PSL phase sets (dropped and counted; 4.3 has no PSL, and no loader reads PSL yet, so no frame holds a `psl` set to write: reading it comes first); strand resolution;
in a liftover, left-aligning lifted indels (`normalize` skips rows with no `ref_check`), blocks,
symbolic SVs, anchoring across a small gap of one chain, and T2T (UCSC hs1 chains).
*Corrected 2026-10-26:* three of these shipped, and the SVLEN item's reason is gone. The loader reads
END and SVLEN for symbolic SVs (merge ec95596, 2026-10-22), and SV rows round-trip through `write_vcf`
with their `end_pos` (RM282, merge 04c5db3); the writer writes SVLEN beside END since 2026-10-26, as
`end_pos - pos`, and since schema 0.0.25 (2026-12-05) from `calls.svlen` where the source stated it
(docs/SCHEMA.md, "Structural variants"). PSL sets are read and written back under
VCF 4.5 (RM284, merge 8b72a46, 2026-10-23). `normalize` re-aligns a `liftover_to` facet's rows (merge
6ce13b0, 2026-10-23; the liftover decisions above say so). The hs1 chains lift T2T-CHM13 to GRCh38
(RM286, merge 795874f, tested in `tests/test_chm13.py`). Still open: strand, blocks and symbolic SVs in
a lift, and anchoring across a small gap. *Corrected 2026-11-03:* anchoring across a small gap shipped (step 2b of SCHEMA's "Lifting", `LIFT_VERSION` 14).

**Shipped 2026-10-26: blocks in a lift** (rules in docs/SCHEMA.md, "Lifting blocks"; `LIFT_VERSION`
8). A block is cut on the same axis a row's span is judged on, each piece in one chain block with one
target lifts with its evidence unchanged, and the rest is counted in bases (`Lifted.block_reasons`).
Tested on the synthetic chain against the construction's own base-by-base mapping (a block across a
source deletion, over a doubly mapped stretch, on the minus strand, before the first chain block, on
a contig the chain lacks, to a target contig the collection lacks), by a `write_vcf(blocks=True)`
round trip whose block REFs are the target's, and opt-in against pyliftover over 132 synthetic blocks
on the GRCh37 autosomes through `hg19ToHg38` (148 lifted pieces, 247,177 bases behind). Not run on a
real gVCF yet. Decisions, each with what was rejected:

- Pieces that touch on the target stay separate blocks. Rejected: merging them, which would state a
  block over target bases whose source bases were never adjacent (a source deletion's two sides).
- Bases behind are counted per reason, not reported per block. Rejected: a per-block report beside
  `Lifted.report`, which on a WGS gVCF is tens of millions of rows to say what the counts say.
- `absence_means` stays `unknown`. Rejected: `blocks` when the parent's was `blocks`; it reads the same
  through `absence_is_reference` (`None` either way), and one value for every lifted facet keeps the
  earlier rule. Reversible: one line in `liftover`, and the facet's id would change with it.
- Overlapping lifted blocks (two source regions sent to one target) are kept and counted. Rejected:
  dropping one, which picks a winner the data does not choose (charter 8).

*Dogfooded 2026-10-26 on two PGP-HMS gVCFs* (load, `resolve_ref`, `liftover`, `write_vcf(blocks=True)`,
reload; counts only). hu80855C's Isaac gVCF, GRCh37 → 38 through `hg19ToHg38`: 138,019,217 blocks
over 3,051,109,664 bases, 137,949,085 lifted whole, 28,685 cut at a gap or edge, 41,447 left behind;
138,007,779 pieces over 2,815,814,544 bases lifted, and behind 234,693,206 bases in no chain block,
590,351 onto target contigs the store lacks, 11,563 on MT (hg19's chrM); 45,007,744 of 45,242,155
calls lifted (198,239 `split_flagged`). hu416394's bcftools gVCF (Sequencing.com, in a zip), GRCh38 →
37 through `hg38ToHg19`: 9,473,303 blocks over 2,921,239,528 bases, 8,422,871 pieces over
2,854,838,559 bases lifted, 51,718,007 bases in no chain block and 14,666,440 on contigs the chain does
not name; 8,137,269 of 9,651,143 calls lifted (1,101,719 in no chain block, 263,271 on decoys and
scaffolds, F25). On both, lifted plus left-behind bases equal the source's exactly; the written VCF
reloads to the same blocks (chrom, pos, end, kind) as the lifted facet; 200 seeded source blocks of the
Isaac file, mapped base by base through pyliftover, give 200 pieces, all found among the lifted blocks.
Overlapping lifted blocks kept: 416,776 and 280,668. The reload of each written VCF flags 2,629 and
3,568 rows as pre-split (RM270), which the lift's input did not carry into the output (its own flagged
rows stayed behind); positions two source regions send to one place are the likely cause, not checked.
Time, Isaac: `liftover` 422 s, `write_vcf` 338 s, `resolve_ref` 143 s, `load` 1,008 s. Memory,
bcftools file per phase: `load` 7.7 GB, `resolve_ref`, `liftover` and `write_vcf` add nothing above it
(F26).

*Corrected 2026-10-26 (audit 9):* "Not run on a real gVCF yet", above, no longer holds: the dogfood
paragraph just before this line ran the block lift on two real PGP-HMS gVCFs the same day.

**Shipped 2026-10-26: symbolic SVs in a lift** (rules in docs/SCHEMA.md, "Lifting symbolic SVs";
`LIFT_VERSION` 9). POS and `end_pos` lifted as two points; kept on one contig and strand, in order,
length within 5%. Copy-number segments (`ALT .` with END and CN) take the same path; they had lifted
with `end_pos` cut to their REF span. Tested on the synthetic chain (every reason, both strands, the
5% boundary, intervals mirrored, a write and reload) and opt-in against pyliftover on 550 synthetic
`<DEL>`s through `hg19ToHg38` (510 lifted, 39 POS in no chain block, 1 with its ends on two contigs or
strands). Not run on a real SV file yet (the PGP-HMS Manta, Canvas and DRAGEN files in SCHEMA's
"Structural variants" are the candidates). Decisions, each with what was rejected:

- The tolerance is liftoverSV's, 5% of the source length, a constant. Rejected: Picard's whole-interval
  lift at `LIFTOVER_MIN_MATCH` 1.0, which drops a large SV over any gap; CrossMap's, which never lifts
  END; bcftools' `--lift-end`, which keeps an SV whose END failed, with END missing; and a keyword
  argument, which the `facet_id` would then have to digest (an easy addition if a caller needs one).
- A plus-strand SV whose padding base differs on the target stays behind (`ref_mismatch_after_lift`),
  as liftoverSV and Picard drop it and as a sequence row does. Rejected: keeping it with the target's
  base, which is defensible for an SV (gate 2 already catches a wrong mapping, and the anchor base is
  not the event), but would make SVs the one row kind whose REF change passes silently. The person's
  call if SV yield matters more; one line in `_place_sv`.
- On a minus strand `cipos`/`ciend` are mirrored and swapped, a missing CIEND read as CIPOS (VCF 4.5).
  Rejected: carrying them unchanged, which would put the old END's interval on the new POS reversed;
  and withholding them, which drops what the caller said about precision.
- Breakends stay behind, counted under their own reason (lifted since, "breakends in a lift" below). Rejected for this slice: lifting them, which
  needs the mate lifted on any contig, its name rewritten inside ALT (the frame stores canonical names,
  the ALT the source's spelling) and the brackets turned per strand, with both mate records agreeing.
- `<INS>` lifts as a point at its anchor. The frame keeps no inserted length, so nothing else moves.

*Dogfooded 2026-10-26 on the PGP-HMS SV and CNV files* (load, `resolve_ref`, `liftover`, `write_vcf`,
reload; counts only). Manta files lift their symbolic SVs: hu1C1368 (GRCh37 → 38, `hg19ToHg38`)
473 of 477 `<DEL>`, 236 of 236 `<DUP>`, 1,047 of 1,049 `<INS>`; hu416394 (GRCh38 → 37, `hg38ToHg19`)
647 of 848 `<DEL>`, 387 of 558 `<DUP>`, 242 of 251 `<INS>`, most of the rest on decoys and scaffolds
(`no_chain_block`, `ref_unread`); huBEF5E2's Veritas file 1,654 of 1,668 `<DEL>` and 206 of 216
`<INV>`, its 3,730 BreakDancer `<ITX>`/`<CTX>` behind (3,721 as `allele_not_sequence`, 9 on MT as `ref_unread`). Every `sv_` reason fired
on real rows (`sv_end_unlifted` 23, `sv_length_changed` 20, `sv_ends_apart` 6, `sv_ends_reversed`
2); no real SV came near a contig end (`indel_minus_strand`), so that edge rests on the synthetic tests. Breakends (1,228, 2,040, 1,310 more unread) stay behind as designed. Checked against pyliftover's
placing of both ends: 4,892 of 4,892 lifted SVs agree, 52 on minus-strand blocks and 74 whose span
crosses a chain gap (lifted length changed within 5%). Reloaded, every lifted SV keeps its `end_pos`,
`cipos` and `ciend`, with no END/SVLEN disagreement warned. A few seconds per file under 500 MB,
except hu416394's decoy-heavy header (F24). **No CNV file lifts**: DRAGEN and Canvas write REF `N`,
which `resolve_ref` read as a mismatch (F23), so 0 of 1,324 copy-number rows, segments included,
had lifted on real data. *Resolved 2026-10-27* (F23, schema 0.0.22): such a REF is `ref_check =
unstated` and lifts as a match, so 1,224 of the 1,324 lift (568, 538 and 118), the rest behind for chain
reasons only.

*Measured 2026-10-26, `rejoin_split`'s spill written in canonical order* (F27's repair carried over
from `load`; library only, counts, timings and digests, a fresh cache per run, 40 GB cap, the 62 GB
machine shared). hu416394's bcftools gVCF (PGP-HMS, 2,179 contigs with rows): 140,230 flagged rows,
70,115 sites re-joined; the rejoined calls 9,581,028 rows on 2,057 contigs. Before → after: the calls'
plan 2,179 scans and 2,179 sorts → one scan, no sort; `select(pl.len())` 17.2 s → under 0.01 s; the
chr21 rows counted (154,916) 16.9 s → under 0.01 s; the calls collected whole 80.9 s at a 20.5 GB peak
→ 0.75 s with no rise above `rejoin_split`'s own 11.0 GB. `rejoin_split` itself 9.9 s → 20.4 s, the
one sort pass it now runs. The collected calls hash the same, row index included, with the same
schema. `load` 130 s and 118 s at 7.6 GB, unchanged.

*Measured 2026-10-26, `liftover` and `normalize` a group of contigs at a time* (F24,
docs/PREVIOUS_ISSUES.md; same library-only bench, `hg38ToHg19`). hu416394's bcftools gVCF: `liftover`
226.6 s → 65.7 s, report files 2,057 → 12, lifted call and block files 68 and 70 → 10 and 10, memory
the old lift's within the noise; `normalize` 206.2 s → 71.9–75.7 s, 2,057 files → 12. Its Manta file:
`liftover` 17–22 s → 3.0–3.3 s, `normalize` 12–33 s → 0.4 s. Every output hashes the same before and
after (lifted calls and blocks, report, reasons, warnings, `contig_map`, normalized calls).

**Built 2026-10-26: breakends in a lift** (merged 2026-10-26; rules and
the strand table in docs/SCHEMA.md, "Lifting breakends"; `LIFT_VERSION` 11). POS lifts as one base,
each ALT's mate through the same chain on whatever contig it names, the ALT rewritten with the mate
as the target collection names it, and the form turned by each end's strand per VCF 4.3 §5.4.
Decisions, each with what was rejected:

- The mate lift, the rewrite and the same-contig checks (target contig, order, 5% distance) follow
  liftoverSV, the one VCF lifter read that lifts a mate. Rejected: its strand handling, which drops
  pyliftover's strand and so never turns a bracket (§5.4 contradicts it); its strand-blind order
  check, which would drop every pair lifted correctly through one inverted block (here order is
  checked only where both ends share a strand); and its silent anchor base (here compared, as for a
  symbolic SV on a plus strand). bcftools +liftover, Picard and CrossMap lift no mate (SCHEMA cites
  where).
- The strand rule is derived from the four sentences as two sides per form, each flipped by its own
  end's strand, not written as sixteen cases; the tests check it a second way, by the novel sequence
  each ALT asserts on the source and on the target. Rejected: one flip for the record (bcftools'
  accidental reversal of the whole string), which is right only when both ends share a strand.
- No reason for "ends on two strands": every strand pair has a form that states the same join, so
  nothing is inconsistent with one rewrite. A mate on the record's own contig that lands on the other
  strand is kept when its distance holds. Rejected: `sv_ends_apart`'s "contigs or strands" for
  breakends, which would drop joins the notation states exactly; new `breakend_*` reasons instead of
  reusing the `sv_` ones, whose wording includes strands.
- `cipos` mirrors with POS's strand, `ciend` with each mate's; no swap. Rejected: the SV rule's
  swap, which exists because a minus strand turns POS into END; a breakend's POS stays its own.
- The mate is named by the target collection's `Contig.name`. Rejected: the source's spelling with
  `chr` added or dropped by pattern, which is the name-pattern rule F19 rejected. `write_vcf`'s
  `contig_names` did not reach inside an ALT (F30; *corrected 2026-10-26*, merge 0bc11c1: the mate is
  written as CHROM is, and every mate contig is declared).
- No mate pairing step: the two records of an adjacency lift the same two points by the same rule,
  so they stay mates (checked on 676 synthetic translocations through `hg19ToHg38`, every one).
  Rejected: pairing by MATEID, which the frame does not keep.
- `breakend_not_lifted` is kept, narrowed to what the lift cannot read. Rejected: dropping it, which
  would leave an unparseable bracket ALT to `allele_not_sequence`, a reason about something else.

*Dogfooded 2026-10-26 on the PGP-HMS Manta files* (counts only; SCHEMA has the breakdown). hu1C1368
1,216 of 1,228 breakend records lift to GRCh38; hu416394 1,043 of 3,350 to GRCh37, the rest mostly on
decoys or pointing at them (1,147 records on decoys and 691 mates on them, which UCSC's chain does not
cover; F25's scaffold spelling 163 and 20). Every new reason fired on real rows except
`breakend_ends_apart` (`breakend_distance_changed` 22, `breakend_ends_reversed` 4,
`breakend_mate_not_lifted` 749). 11 POS and 11 mates landed on minus-strand blocks. Lifted back
through the inverse chain, 1,213 of 1,215 and 1,030 of 1,038 return as their source record; every
other one has an end pyliftover also sends elsewhere on the way back. `concordance` of the returned
facets against the sources: 607 and 518 adjacencies `match`. Writing a lifted facet with
`contig_names="chr"` leaves every mate contig undeclared in the header (F30, true of a loaded facet
too). *Corrected 2026-10-26:* F30 is resolved, merge 0bc11c1; the same lifted hu1C1368 facet written
with `chr` declares all 1,216 mates.


## RM278 — Coverage as a facet
**State:** done 2026-12-05: desk #209 (whether a callset records the BAM it was called from) ended on its default, no change; pairing stays by build, the caller stating the pair where two measurements share one. Nothing else was open; the substrate findings are the upstream-liaison seat's P17–P20 · **Owner:** lead

Severity: medium · Status: done 2026-12-05 (shipped 2026-10-23: the readers, BAM depth and callable, with XX and XO from coverage depth for RM269, merge dd11011; per-base depth mode 583409a, the BED3 refusal d23a484; 2026-10-26, the cache spill of `alignment_coverage`'s windows, so a BAM is read once (`coverage/`, kind `coverage_spill`, keyed by the file's header, index and size, the window, the read filters, `COVERAGE_VERSION` and polars-bio's version); 2026-10-26, a `Person` carrying its coverage facets by the caller's `subject=`, and `person_sex_chromosome_evidence` pairing them with callsets by build, the choice and its reason on `coverage_pairing`, none used where two usable ones share a build unless `pairs` states one; 2026-11-03, mosdepth's thresholds file read (`thresholds_bed`, its counts on `Coverage.thresholds`, never in a depth column), and a coverage facet that states no mean (quantized bins, thresholds) set aside by the depth measures as `coverage_no_mean`, docs/SCHEMA.md "Coverage facets"; 2026-11-03, a quantized output from the same depth pass, `alignment_coverage(quantize=...)` giving `Coverage.quantized`, equal to `read_coverage` of mosdepth's quantized file on the same reads and spilled beside the windows (keyed by the edges when given), with the lead's two calls for veto in docs/SCHEMA.md (a last base in its own bin, the facet named `alignment_depth`). The substrate findings below are P17–P20 in docs/POLARS_BIO_PENDING_FIXES.md, the upstream-liaison seat's: P17–P19 not filed, P20 not reproduced on a small BAM, so nothing to file yet. Nothing buildable is left without a decision; not measured yet: the quantizing pass on a whole-genome BAM. Waiting on the person: whether a callset should record the alignment it was called from (a BAM's header digest on the facet), which would let the pairing match an alignment rather than a build)

The person chose summaries and BAM depth (E3): mosdepth/samtools summaries, and polars-bio's `depth()` over a BAM the person has (scope note of 2026-09-28). Absence with a cause. RM269's XX and XO labels wait for this (the person chose to wait, 2026-10-23).
*Corrected 2026-10-26:* they no longer wait. XX and XO from a coverage facet shipped with this item
(merge dd11011, 2026-10-23), and copy counts past two followed (RM269, merge 5ccbffc, 2026-10-25).

**Built 2026-10-23** (`just_vcf.coverage`; docs/SCHEMA.md "Coverage facets"): `read_coverage` for
mosdepth's four outputs and `samtools depth`/`coverage`, told by content; `alignment_coverage` over a
BAM or CRAM through polars-bio `depth()`, folded into 1,000-base windows with exact mean, min, max and
described bases, tiling the header's contigs with zeros; `callable_sites`/`callable_at` with
`min_depth` required. Decisions, each with what was rejected: a `Coverage` beside `Loaded`, not a
fourth frame (the load contract and the cache of every format would change for evidence about an
alignment); windows, not `depth()`'s raw runs (498 million on the 27 GB BAM below); per-base mode, not block mode (block mode's peak grows with the reads, below); a mean
bounds no base, so regions and summaries answer callable unknown (rejected: reading a mean of 30 as
"every base above 4"); `min_depth` with no default (rejected: GATK CallableLoci's 4, a convention the
caller should choose); a BAM's `facet_id` from its header, index and size (rejected: hashing the bytes,
a second full read); a headerless three-column file whose rows read as intervals is refused unless `kind=` states it (rejected: taking it as `samtools depth`, which reads a BED3 as depths). mosdepth's thresholds file was refused at first; it reads since 2026-11-03.

Substrate findings, polars-bio 0.36 (for the upstream-liaison seat to file; read in the mirror under
`data/interim/`, `bio-function-pileup` and `polars-bio/src/pileup.rs`):

- `depth()`'s output column `coverage` is Int16, written by `prev_cov as i16` from a 32-bit count, so a
  base deeper than 32,767 comes out negative and one past 65,535 as a wrong positive. Shown by a test
  (`test_a_depth_past_int16_is_left_out_and_counted`, 32,770 reads over five bases). Mitigated here:
  negative depths are left out of their window and counted in a warning.
- `DepthTableProvider::scan` drops pushed-down filters and `depth()` takes no region, and `PileupExec`
  holds a dense `Vec<i32>` per touched contig (its full length) for the whole file before emitting
  anything. Peak memory therefore grows with the genome, not with a window; it cannot be bounded from
  just-vcf.
- In block mode `merge_dense_results` builds every contig's run-length batches into `pending_batches`
  before emitting the first, so the peak adds all the runs (498 million on the 27 GB BAM below) to
  the dense arrays. Per-base mode emits contig by contig. `alignment_coverage` uses per-base mode.
- Block mode loses depth at a contig's end: on a synthetic BAM whose reads reach a contig's last
  base it emits no run for that contig at all, and on the 27 GB BAM the last window of 60 contigs
  read a zero there that per-base mode did not (the only differences across 2.94 million covered
  windows). Shown by `test_a_read_on_a_contigs_last_base_is_counted`, which fails on block mode.
- An indexed full scan reads the BAM twice: the dedicated no-coordinate partition scans "from the
  first alignment record and filter[s] to no-coor rows" (`bio-format-bam/src/physical_exec.rs`), the
  comment says, rather than seek past the placed reads. Measured as bytes read equal to twice the
  file (below).

**Measured 2026-10-23** on two private GRCh38 bwa-mem2 BAMs on the Krypton share (aggregates only;
the machine shared with about eleven other sessions, load average 17–60):

| BAM | depth mode | time | peak RSS | bytes read | windows |
|---|---|---|---|---|---|
| 27.4 GB | blocks | 18.1 min | 22.6 GB | not recorded | 3,099,848 |
| 27.4 GB | per-base | 12.7 min | 13.3 GB | 49.6 GB | 3,099,848 |
| 48.3 GB | blocks | 38.3 min | 33.6 GB | 96.7 GB | 3,099,848 |
| 42.1 GB | per-base | 20.4 min | 16.3 GB | 83.1 GB | 3,099,848 |
| 39.2 GB | per-base | 16.7 min | 13.6 GB | 78.5 GB | 3,099,848 |
| 27.4 GB | per-base, `quantize=[0, 1, 4, 100, 200, None]` (2026-11-06, load average about 44) | 12.5 min | 13.5 GB | not recorded | 3,099,848; 1,552,197 quantized runs |

The four come from three person folders (the 48.3 and 39.2 GB BAMs are two libraries in one folder,
which docs/LIVE_SAMPLES.md says are different people).

Each BAM had a few windows (18 on the first) holding bases deeper than 32,767, reported as wrapped
(the Int16 finding above).

Left: a cache spill of the windows keyed by `facet_id` (RM268's pattern), so a BAM is read once; a
quantized output from one depth pass; mosdepth's thresholds file; a person-level layer that pairs a
coverage facet with callsets.

## RM306 — The PCA jackknife's cost on a real panel
**State:** done 2026-11-25 (merge eb0144b) · **Owner:** lead

Severity: low · Status: shipped 2026-11-25 (merge eb0144b). Opened 2026-11-25. Timed by the opt-in build test in `tests/test_ancestry_aadr.py`
(RM5): on `aadr_ho`, hu6ABACE's placement takes 0.6 s without the jackknife and 43.9 s with it (22
blocks), where a synthetic panel of the same shape took 4.8 s (docs/SCHEMA.md "The PCA path's
uncertainty", 2026-11-06). The jackknife is on by default because it was cheap beside a load.

Left: find where the 43 s go (a replicate re-reading the facet's frame, the panel's factors recomputed
per block, or the real panel's shape) with a profile of one call; fix what is the library's; then read
the default again: on, if it is back near the synthetic figure; otherwise its cost is a fork for the
person (uncertainty on every estimate, against a placement several times slower).

*Profiled 2026-11-25* (cProfile, one placement, 38 s): 28 s inside `project_restricted`, 2.6 s in
`svd_online`'s builtin `sum` over the residual's 177,000 rows (FRAPOSA's line). Each replicate copies
`U[keep]` (177,000 x 80, from a Fortran-ordered array), forms its Gram matrix and rotates it, then
`svd_online` multiplies it again, though OADP needs only `U1^T b` and the residual's norm from it. One
BLAS thread: 64 s, so it is compute, not contention. The fix: `U^T U`, `U^T w` and `|w|^2` once, each
replicate subtracting its chromosome's share, O(block) instead of O(all sites).

*Built 2026-11-25* (branch `rm306`, for the lead's merge): `pca.restricted_sums` takes `U^T U`, `U^T w`
and `|w|^2` once per placement; `project_restricted` subtracts the left-out chromosome's share and hands
OADP the target's coordinates and `|b|^2` (`_projection.svd_online_from_projection`, sharing FRAPOSA's
update proper with `svd_online` through `_augment`; the builtin `sum` is `np.sum`). Each replicate equals
the old algebra to about 1e-13 on the synthetic panels. On a synthetic panel of `aadr_ho`'s shape at one
BLAS thread the jackknife went from 29-32 s to 1.0-1.1 s. Left for the lead: re-time the opt-in
`aadr_ho` build test, update the real-panel figure in docs/SCHEMA.md "On by default", and read the
default again.


*Closed 2026-11-25:* re-timed on the real `aadr_ho` (hu6ABACE): 1.2 s at one BLAS thread against 64 s before; 9 to 14 s at the default threads on a machine at load 31, which is RM307. The default stays on.

## RM305 — The store notices every changed reading of a held facet
Severity: medium · Status: shipped, 2026-11-25 (desk #149's term ended on its default, 2026-11-25: a held facet is never rewritten, a re-add that reads differently is refused and goes into a new store, and the check is extended so every kind of changed reading is noticed, not only REF's) Closed 2026-11-25: shipped as merge c082a2a, with 24c730a for the RM303 store note. A re-add of a held facet is a no-op only when its four frames' rows equal the held files' (digests computed in the one process, never stored; `source_path` left out as a label); any other difference is refused with `StoreConflictError`, REF state first for its own message. Steps that keep the facet_id: the loaders, `resolve_ref`, `mint_vrs_ids`, `state_imputed_from`; a derived facet whose parent changed under a kept id is caught the same way. The lead's call for veto: a step's recorded input names (`derivation_inputs[].name`) are compared, so a lift redone with a renamed chain file is refused, since a panel's name can be its only identifier. Suite 2948 passed, 78 skipped, 8 xfailed on both polars majors

Today `Store.add` compares a held facet only by `REF_STATE` (the collection REF was read from, `RESOLVE_VERSION`, the manifests). A facet re-read under a fixed loader, with VRS ids minted again, or by any other step that keeps the `facet_id` comes back with other rows under the same id, and the add is a silent no-op: the store keeps the old rows and says nothing. The default asks for that to be noticed and refused like the REF case. Steps that write a new `facet_id` (normalize, liftover, consensus, rejoin) already land as new facets.

## RM269 — Karyotype finding and the caller's ploidy model
Severity: high · Status: shipped 2026-11-24 (the person chose the full label, desk #61, 2026-10-22. Shipped: half 1 as the `source` detector's caller, version and `ploidy_statements` (RM2, merge bd5c02e, 2026-10-22); the evidence layer, X copies and an XY/XXY estimate per WGS facet, merge 7384428, 2026-10-22, checked on 27 PGP-HMS VCFs; XX and XO from a coverage facet, merge dd11011 (RM278), 2026-10-23; XXX, XYY, XXYY and XXXY from a coverage facet's copy counts, and arrays' X from their hets with Y behind `array_y`, merge 5ccbffc, 2026-10-25, checked on 270 PGP-HMS exports; the build's source on the result, with tables that state no build estimated on `resolve_ref`'s output, merge e73b320, 2026-10-25, checked on 109 PGP-HMS tables; GRCh36's region set, its arrays estimated and its genomes measured only, merge 3a80fc0, 2026-10-25, checked on 250 PGP-HMS 23andMe exports and 69 resolved tables; an array's Y read by default per vendor, on for AncestryDNA alone (`ARRAY_Y_VENDORS`, desk #136 answered by the person, 2026-10-26); a person's facets weighed against each other, liftovers of one callset answering once, a merge or a consensus set aside and independent callsets that differ withheld as `facets_disagree` (`person_karyotype`, 2026-11-03, synthetic facets only, no real genome run). Decided 2026-11-24, desk #135's term ended on its default: a VCF alone still names XY and XXY, though it cannot rule out an extra Y, as docs/SCHEMA.md and `karyotype` already say. Waiting on the person: the lead's calls listed for veto in docs/LAYERS.md, layer 4 (`OTHER_KARYOTYPE`, the 3/4 array two-X expectation against PLINK's shape, `x_copy_count`/`y_copy_count`, GRCh36 genomes left `uncalibrated_build`). Buildable now: an answer to the critique's somalier question. Open, no desk number: whether GRCh37's last X-degenerate interval reaches about 99 kb into NCBI's PAR2 (docs/PROVENANCE.md); whether a measured answer (a genome's calls and depth, a coverage facet's counts) should outrank an estimated one (an array's letters) at the person level, where the lead's call, open for veto in docs/SCHEMA.md, ranks none. Exomes answer unknown) Closed 2026-11-24: desk #135's term ended on its default (a VCF alone still names XY and XXY, though it cannot rule out an extra Y), and the open GRCh37 PAR question is settled on hg19's own sequence: X and Y are identical over every base of NCBI's PARs and nothing past them, so GRCh37's PARs are now Ensembl's (NCBI's), GIAB's 100,286-base PAR1 tail (SRY among it) joins the X-degenerate Y and the 99,421 bases GIAB put before PAR2 leave it (merge f97e51d; suite 2942 passed, 78 skipped, 8 xfailed on both polars majors). Left as they are: the lead's calls in docs/LAYERS.md layer 4 and the person-level ranking in docs/SCHEMA.md, standing until the person vetoes one; GRCh38's one-base PAR start offsets, noted in docs/PROVENANCE.md and unchecked, since Ensembl's GRCh38 masks Y's PARs; `person_karyotype` still checked on synthetic facets only.

Motivating report: S1 (just-prs, 2026-10-11). Callers, reference panels and scoring tools each pick a
convention for male X and Y and rarely record it: a caller with a diploid-everywhere model (DeepVariant
1.1.0) writes a man's non-PAR X as `1/1` and `0/1`, a sex-aware one (DRAGEN) writes or filters it
differently, and arrays split by vendor (23andMe one letter; AncestryDNA the same letter twice, per the
`ancestrydna` format notes; that format has no loader yet, RM2). A consumer reading `gt_alleles`
cannot tell one copy from two.
*Corrected 2026-10-26:* AncestryDNA loads since 2026-10-22 (`loaders/table.py`, RM2's array side,
merge 53600af).

Reproduced 2026-10-18 against the code, on a synthetic VCF: `##DeepVariant_version=1.1.0` in the
header still leaves `facets.caller` and `caller_version` null, and a male-X `1` loads as one allele
beside `1/1` as two, exactly as written (SCHEMA Decision 2). Nothing in the frames can say the karyotype;
SCHEMA.md's XYY stress case already lists that as open.

Two halves:

1. **Caller, version and ploidy model on the facet.** `caller` and `caller_version` exist in `facets`
   and are never filled; RM2's planned `source` detector fills them. This item adds what RM2's table
   lacks: `##bcftools_callVersion`, and the caller's ploidy model as a new nullable facet field (sex-aware,
   diploid everywhere, or an explicit ploidy), read from the header where it says so and null where it
   does not. Never guessed from the caller's name alone. Checked 2026-10-21 on the 32 local private
   VCFs (header keys and option names only): DRAGEN writes `##referenceSexKaryotype=` (a two-letter
   value, the karyotype it called with) beside `##DRAGENCommandLine`; GATK writes the ploidy in its
   recorded command lines, `sample_ploidy=2` in all 7 GATK files (the 6 GenotypeGVCFs ones also
   `--sample-ploidy 2`), which says diploid everywhere unless a per-contig ploidy is also given; the 15
   DeepVariant files carry only `##DeepVariant_version`, so their model is unknown from the header.
   The 2 CrossMap/Picard liftovers and 7 files with a bare `##source` say nothing. PGP-HMS files
   (freeBayes, VarScan2) are not on disk now and are unchecked.
   *Corrected 2026-10-26:* `caller` and `caller_version` are filled since 2026-10-22 by RM2's `source`
   detector (b3caebc, merge bd5c02e), which also reads `##bcftools_callVersion`; the ploidy model became
   `facets.ploidy_statements`, the header's lines kept verbatim with no vocabulary, as the critique below
   recommends.
2. **A person-level karyotype finding with its own provenance.** Evidence without depth: the non-PAR X
   heterozygous fraction and the presence of PASS Y calls, which separate XX, XY, XXY and X0 on a WGS
   facet. XYY needs depth, so it waits for a coverage facet. Weak or contradictory evidence gives
   unknown, never the nearest class.
   Counted 2026-10-21 on the local single-sample VCFs with PASS calls (16 files, several of them
   liftovers of one callset; aggregates only, and kept here without naming a file, since a file's
   class would name a person's sex). The non-PAR X heterozygous share of PASS ALT calls falls in two
   clusters, 0.009–0.115 (11 files) and 0.580–0.626 (5 files), with nothing between: that half of the
   evidence works. **PASS Y calls do not**: every DeepVariant and GATK file in both clusters has
   2,666–10,759 PASS Y ALT calls outside the PARs, so their presence cannot tell XX from XY or XXY.
   Y evidence needs a region rule (the male-specific X-degenerate region, without the X-transposed
   and ampliconic parts; which tools restrict it so is for the survey to check) or depth, and until it has one the
   finding cannot separate XXY from XX or X0 from XY. The build is needed for the PAR bounds, and
   `load` fills `assembly_label` only where the header states it (none of these 16 did); the count
   used the header's chrX length. A sex-aware caller (DRAGEN, per its documentation) writes one
   allele on non-PAR X and Y for an XY sample, so the X share must count a haploid call as
   hemizygous evidence, not as missing. The vocabulary is GA4GH Phenopackets' `KaryotypicSex`, used
   verbatim (charter invariant 2). PAR bounds are per assembly and are domain constants.

Critique (2026-10-22, an adversarial read of this entry; tool behaviour marked unverified is the
critic's recollection, not checked here):

- Without a working Y signal no class can be named honestly: a high X share fits XX, XXY or XXX, a low
  one XY, X0 or XYY, so "never the nearest class" leaves every answer unknown. A Y region rule (or
  depth) is a precondition for any class, not a refinement.
- A haploid GT is the caller's (or the array vendor's) sex decision, not evidence: counting it fills a
  value from the source that checks it. Keep what the caller asserted as its own line, count het/hom
  only on calls written diploid, and read a caller's conflict filter (DRAGEN `PloidyConflict`) as Y
  evidence.
- The two clusters come from a few unlabelled people; a cut-off fitted to them is a number read off a
  data dump. Calibrate on PGP-HMS (self-reported sex on the profile, unverified; a second caller
  family) or cite a published rule (plink `--check-sex` F 0.2/0.8, unverified), with a minimum site count.
- "Ploidy model" interprets tools: GATK `sample_ploidy=2` is a default that per-interval options may
  override (unverified), DRAGEN's karyotype line may be given or estimated (unverified), DeepVariant
  1.6's `--haploid_contigs` does not reach the header (unverified, consistent with the 15 local files).
  Better: the header's ploidy lines verbatim, plus observed counts of one-, two- and n-allele GTs on
  autosomes, non-PAR X, non-PAR Y and MT.
- Depth is already in the frames (`dp`, `ad`, `blocks.dp_min`): X-het allele balance is the signal for
  contamination and mosaic 45,X/46,XX, which het share alone misses.
- There is no person in the schema. Evidence belongs per facet (a struct on `facets` or a small findings
  frame) and a verdict to a function returning a result with a reason (`no_build`, `y_unusable`,
  `caller_asserted_only`, `too_few_sites`, `intermediate`, `facets_disagree`, `not_wgs`); liftovers of
  one callset are one piece of evidence, not several (`derived_from`).
- `KaryotypicSex` belongs to a Phenopackets Individual and has no place for an inference: use its values
  inside a just-vcf-named inferred field, and say the result is not cytogenetic. An XX male gives XX
  correctly (karyotype, not sex). just-prs needs the X copy count for dosage; that may be the thing to
  expose first.
- LANDSCAPE names somalier for sex checks: say why this is built here, or take its sites. Arrays may do
  better than planned (female Y probes are no-calls; AncestryDNA doubles X letters).

*Answered 2026-11-06 (the lead), the somalier point:* built here, and somalier's sites not taken.
somalier's own sex rule (`relate.nim`, `add_parents_and_check_sex`, read as text from its source)
is binary: male where the X het count over the X hom-alt count is below 0.05, female above 0.4, with
more than 10 X sites with depth, and nothing in between; it reads no Y and has no class for XXY, X0,
XYY or a mosaic, which are the cases this item exists for (desk #61's full label). It reads only its
own site list (published for hg19 and hg38; its size, recalled as about 17,000 sites, is not checked
here), where this
estimate reads every non-PAR X call of a genome, an array's letters, and a coverage facet's depth, on
GRCh36, GRCh37, GRCh38 and T2T-CHM13. Its het-over-hom ratio is the same quantity as this item's het
share, so taking its sites would only shrink the sample. somalier stays what it is here, the
relatedness tool (`just_vcf.somalier`), not the karyotype's source.

Constraints: list length stays the number of haplotypes the source wrote (Decision 2). The finding sits
beside the facets and is never a rewrite of `calls`: no GT is collapsed to haploid by the loader. An
array facet without Y probes, or a targeted panel, says unknown.

Legality: minor. Filling `caller`/`caller_version`, a new nullable facet field and a new person-level
finding are all additive. Where the finding lives (a new frame or columns on an existing one) is a
schema decision for the lead. just-prs builds a stopgap now (karyotype from its normalized parquet,
caller and version as parquet metadata) and moves to this when it exists.

**Depth measured 2026-10-22 (lead), on the same 16 local private single-sample WGS VCFs** (aggregates
only, no file named). Medians of the calls' own FORMAT DP, each over the median DP of PASS calls on
chr20:

- non-PAR X, PASS calls: 0.42–0.50 in the low-X-het cluster (11 files), 0.89–1.00 in the high one (5).
  Nothing between.
- X-degenerate Y (GIAB v3.6 chrY nonPAR minus XTR minus ampliconic), PASS calls carrying an ALT:
  0.56–0.82 in the low-X-het cluster, 0.35–0.40 in the high one. Nothing between. Every row with DP in
  that region, PASS or not, overlaps less cleanly (0.68–1.06 against 0.35–0.57), so the ALT-call
  median is the one used.
- One sex-aware caller's file writes X haploid; its X depth ratio (0.48) agrees with its haploid calls,
  the independent check the critique asked for.
- Liftovers that dropped FORMAT carry no DP and give no depth line.

So X copies have two independent lines (X depth and the diploid X het share) that agree on all 16
files, and Y presence has one (the X-degenerate Y depth). Y-region ALT calls with DP were in the
thousands per file. Rerun through `sex_chromosome_evidence` on the 17 local single-sample VCFs it can
load: 12 facets read one X (X depth 0.419–0.500, Y depth 0.560–0.824) and 5 two X (het share
0.580–0.626, X depth 0.892–1.000, Y depth 0.351–0.400); no facet fell in an unknown band.

**PGP-HMS calibration, 2026-10-22** (consented-public, CC0, so per-file values are kept). 27 uploaded
single-sample VCFs with DP, read from the Krypton copy; labels are the participants' self-reported
`Sex/Gender` in `PGP_Participant_Survey.csv` of the HU-PGP-DB-2021-06-18 Arvados snapshot (14 files
labelled male, 4 female, 9 unlabelled; unverified). The profile pages could not be read: the site's
certificate names another host. Shipped rules, file by file (`x` and `y` are the depth ratios):

| Participant / upload | Label | Build, caller | X evidence | Y ratio | Answer |
|---|---|---|---|---|---|
| huE0F0CE/4084 | female | GRCh38 DRAGEN | share 0.593, x 0.926 | 0.222 | two X, Y not shown |
| huF7A4DE/3936 | female | GRCh38 GATK HC | share 0.618, x 0.938 | 0.125 | two X, Y not shown |
| hu21731A/2058, huAA16BD/825 | female | GRCh37 exomes | share 0.588, 0.467 | - | `not_wgs` |
| hu6ABACE/3885 | male | GRCh37 DRAGEN | share 0.041, x 0.446 | 0.607 | XY |
| huE18D82/3910 | male | GRCh37 DRAGEN | share 0.043, x 0.474 | 0.842 | XY |
| hu0486D6/1048 | male | GRCh37 Isaac | haploid X, x 0.560 | 0.560 | XY |
| huA2692E/2816 | male | GRCh37 Isaac | share 0.058, x 0.552 | 0.862 | XY |
| hu3BDC4B/3479, /3481 | male | GRCh37 GATK HC (bwa, bowtie2) | share 0.016, 0.012; x 0.484, 0.500 | 0.484, 0.433 | one X, Y not shown |
| hu2B76CC/2104, huF06AD0/1506 | male | GRCh37 freeBayes (no AD) | share 0.396, 0.378; x 0.500 | 1.450, 1.188 | share intermediate |
| hu80855C/1126, /1128 | male | GRCh37 Isaac | haploid X, x 0.552 | 162 sites | one X, Y too few sites |
| hu832966/3674, hu6ABACE/3884 | male | GRCh38 Helix | haploid X, x 0.500, 0.517 | 286, 251 sites | one X, Y too few sites |
| huFD37C8/3255 | male | GRCh37 exome | share 0.088 | - | `not_wgs` |
| huE2F2FC/2771 | male | starling | - | - | load failed: polars-bio "invalid BGZF ISIZE" |
| huBEF5E2, hu24385B, hu1C1368, huC39675, huBE0518, hu416394, hu2BA77F | unlabelled | GATK, DRAGEN, Isaac, bcftools | one X each | 0.548–1.970 | XY |
| hu876E3D/4118 | unlabelled | GRCh37 DRAGEN | haploid X, x 0.471 | 0.471 | one X, Y not shown |
| huCDFB7C/3206 | unlabelled | GRCh37 GATK UG | 33 diploid X calls | 0 sites | too few sites |

What it changed:

- **No Y threshold says absent.** Self-reported women read 0.125 and 0.222, the local two-X genomes
  0.351–0.400, but one man's GATK genome read 0.433 and 0.484 (two alignments of the same reads). The
  first build of this layer had an absent band at 0.44 and below and called him `XO`. Y presence is
  now only ever `True` (ratio 0.52 or more, which every labelled or clustered two-X genome stays 0.12
  under), and `XX` and `XO`, which need a Y shown absent, are not emitted.
- **A sex-aware caller's few diploid X calls are no het share.** huBE0518's DRAGEN wrote 103,154
  haploid X ALT calls and 1,315 diploid ones, all hets; read as a share they said two X against a
  one-X depth. The share now counts only where most X ALT calls were written diploid. Its header's
  `##referenceSexKaryotype=XY` agrees with the depth-based answer, an independent check.
- **freeBayes males read an intermediate het share** (0.378, 0.396; those files have no AD). The share
  fell in the unknown band, so they answer unknown although their X depth (0.500) says one X: a share
  in the band is not overruled by the other line. Whether freeBayes needs its own band is open.
- Isaac males sit at X depth 0.548–0.560, above the local 0.42–0.50 and under the 0.60 edge.
- The X-degenerate Y het share, also measured, does not transfer: 0.40–1.00 in local one-X facets,
  0.06–0.12 in hu3BDC4B's GATK files. It is reported, not used.
- Two Helix uploads labelled exome read `callset_type = wgs` (RM4), with only 3,211 and 4,214 chr20
  ALT calls; their Y line had too few sites anyway.

**Built 2026-10-22: the evidence layer** (`just_vcf.karyotype`, exported `sex_chromosome_evidence`,
`SexChromosomeEvidence`, `KaryotypicSex`, `XCopies`; docs/SCHEMA.md "Sex-chromosome evidence"). Per
facet: GT ploidy counts per group, the X het share on diploid-written calls with the AD allele balance,
the X and X-degenerate Y depth ratios against chr20, and the facet's `ploidy_statements` carried
verbatim. The estimate gives `x_copies` and `y_present` separately, then `XY`, `XXY` or
`UNKNOWN_KARYOTYPE` with a reason (`no_build`, `unsupported_build`, `not_wgs`, `too_few_sites`,
`intermediate`, `lines_disagree`, `caller_asserted_only`, `no_depth`, `y_unusable`; `y_reason` may also
be `y_not_shown`). `XX` and `XO` are not emitted (above).

Thresholds: each unknown band is the central half of the measured gap, so every class edge keeps a
quarter of the gap as margin. X het share: one X at most 0.23, two at least 0.46 (gap 0.115–0.580).
X depth ratio: one X at most 0.60, two from 0.79 to 1.25 (gap 0.50–0.89; above 1.25 fits three copies
better than two, so it is unknown, not two). Y depth ratio: present at 0.52 or more, otherwise not
shown, never absent (PGP-HMS, above). Minimum sites: 1,000 diploid X ALT calls for the share, 1,000 X and 1,000 chr20 ALT
calls with DP for the X ratio, 300 X-degenerate Y ALT calls with DP for the Y ratio. Where the het share
and the X depth both decide, they must agree. The share counts only where most X ALT calls were written
diploid; otherwise (a sex-aware caller) depth alone decides.

Decisions, each with what was rejected:

- Computed on demand, one result per facet. Rejected: a struct column on `facets` (a calls scan at
  every load, a schema bump that orphans the cache, thresholds frozen into data) and a person-level
  verdict (no person in the schema; the critique's advice).
- A `Loaded` with several facets (a freeBayes+VarScan2 merge) gets one answer per facet, in `facets`
  order. Rejected: a `facet_id` argument, which makes the common case a lookup.
- "Not failed" is `filters` null or `["PASS"]`, and the same for FORMAT `FT`. Rejected: literal PASS
  only, which leaves a GATK file whose every FILTER is `.` with no rows.
- The depth denominator is chr20, because the thresholds were measured against it. Rejected: all
  autosomes, which would move every ratio off its calibration.
- Rows carrying a `split_signal` stay out of the het share (a `0` there can be another ALT, RM270).
- The allele balance is reported, not used: no calibration says where a mosaic begins.
- X copies stay known when the karyotype is not (`y_unusable`, `no_depth`): what just-prs needs for
  dosage (S1).
- T2T-CHM13 answered `unsupported_build`, not `no_build`: it had a label but no region set. Since RM286
  it has region sets and answers `uncalibrated_build`, measured but not estimated.
- The header's ploidy lines are carried and the caller's haploid genotypes counted, never as evidence.
- Y presence is never `False`. Rejected: an absent band under a threshold, which named a man `XO`
  (above); and dropping the Y line altogether, which would lose `XY` and `XXY` where Y depth is high
  and the women measured sit far below.

**Built 2026-10-23: coverage as an X and a Y line** (RM278). `sex_chromosome_evidence(loaded,
coverage=…)` reads a coverage facet's length-weighted median depth over non-PAR X, the X-degenerate Y
and chr20 (`CoverageRatios`, on the result's `coverage` field). X: a third line, one X at a ratio of
at most 0.625, two from 0.875 to 1.25, and all measured X lines must agree. Y: present at 0.375 or
more, absent at 0.125 or less, unknown between; absent with one X names `XO`, with two `XX`. Each band
is the central half of the copy-number gap (one copy 0.5, two 1.0; a Y 0.5, none 0), the rule the
call-based bands followed. Decisions, each with what was rejected:

Calibration, 2026-10-23, on the four private BAMs of RM278's table (aggregates only, pooled, no file
named or classed): every X and Y coverage ratio lay within 0.034 of its nearest copy-number
expectation (0, 0.5 or 1.0), so every file fell inside a class band with at least 0.09 to spare; each
file's X and Y pair was one of the usual two (one X with a Y, two X without); chr20's even share was
0.972 or more. The X-degenerate Y coverage of the files without a Y read near 0, against 0.35–0.40
from the calls' DP on the local two-X VCFs: the call-site line sees the mismapped stretches only.
Four files from three person folders confirm the bands' placement, not their width.

- Coverage shows a Y absent where call-site depth could not: the coverage median runs over every base
  of the region, the calls' DP only over the sites a caller found something at, which in a genome
  without a Y are the mismapped stretches. Rejected: an absent band on the calls' Y ratio (it named a
  man `XO`, above).
- Coverage showing no Y against calls showing one is `lines_disagree`. Rejected: letting coverage
  win, which would hide a mispaired coverage facet (another person's BAM).
- Zero-depth intervals are left out on chr20 and X (assembly gaps; each span holds a centromere) and
  kept on the X-degenerate Y, which GIAB cuts free of gaps and where zero is the signal. Rejected:
  counting them everywhere, which lowers both medians by the gaps' share.
- A coverage facet whose chr20 depth is uneven (under 75% of its bases within half to twice the
  median: an exome's or a panel's shape) is set aside as `coverage_uneven`. Rejected: trusting the
  paired facet's `callset_type`, which says what the calls are, not what the reads are.
- The coverage facet is paired by the caller and used only on its own build. Rejected: placing it on
  the facet's build, which would read GRCh37 coordinates against GRCh38 regions.

**Built 2026-10-25: copy counts past two from coverage.** The coverage line counts: each copy reads
half chr20's depth, so X reads one, two or three copies (0.5, 1.0, 1.5) and Y none, one or two (0,
0.5, 1.0), each band 0.125 either side of its value, the central half of every gap unknown, the rule
the earlier bands followed. Each line now allows a range of counts and the answer is their overlap
(`x_copy_count`, `y_copy_count`, nullable, beside `x_copies` and `y_present`, which keep their
meaning). New classes: `XXX`, `XYY`, `XXYY`, `XXXY`, and `OTHER_KARYOTYPE` for three X with two Y.
No genome of those classes was measured; the bands are copy number alone. Decisions, each with what
was rejected:

- The coverage bands narrowed to fit: two X was 0.875–1.25, now 0.875–1.125; one X gained a floor
  at 0.375; one Y was 0.375 and up, now 0.375–0.625. A ratio in the new gaps reads unknown where it
  named a class. None of the four calibration BAMs is near a new edge (each within 0.034 of its
  copy-number value). Rejected: keeping 1.25 as two's top, which leaves no unknown band before three.
- The calls' X depth above 1.25 allows three or more, where it read unknown, so a three-X genome's
  own calls do not veto a coverage three. It names no count itself: with no coverage line the answer
  is `copies_uncounted` (and `x_copies = two_or_more`, which is true). Rejected: leaving it
  `intermediate`, which makes XXX unreachable for any facet carrying DP.
- The calls alone still name `XY` and `XXY`, reading their Y "one or more" as one and a het share's
  "two or more" as two, as they did before. They cannot tell XY from XYY or XXY from XXYY (men's
  call-site Y depth spans 0.43–1.97 across callers). Rejected for now: answering unknown there, which
  turns every VCF-only answer unknown; it is the person's choice (below).
- Three X with two Y is `OTHER_KARYOTYPE`, the standard's own term for a karyotype it does not list.
  Rejected: unknown, which would say the evidence was weak when the counts are not.

**Built 2026-10-25: array facets.** A facet with `callset_type = array` gets lines from its letters
as written (`ArrayLines` on the result's `array` field; no REF or `gt` needed). X: the het share of
two-letter base calls on non-PAR X over the autosomes' het share. One X expects 0 (genotyping errors
only), two X 3/4 (Ne_X = 3/4 Ne_A, the neutral expectation), and the bands are the gap's central
half: one X at most 0.1875, two or more from 0.5625. An X written with one letter on most called rows
is the vendor's call (`caller_asserted_only`), never read, as a sex-aware caller's haploid GT is not.
Y: the called share of the X-degenerate Y probes over the autosomes' called share, absent at most
0.25, present from 0.75 (none 0, a Y 1; the gap's central half). Arrays cannot count copies.

Checked 2026-10-25 on PGP-HMS through `load` and the estimate (the 229 GRCh37 23andMe exports, the 41
AncestryDNA exports and 109 other array tables; labels as in the VCF table above, the survey's
`Sex/Gender` and `Anatomical sex at birth` and `demographics.tsv`'s `Gender`, unverified; aggregates
only):

| Vendor | X written | X het ratio | Y call ratio | Files |
|---|---|---|---|---|
| 23andMe | two letters | 0.72–1.52 (91; v5's autosomal het share is about half the others') | exactly 0 (91) | 91 |
| 23andMe | one letter | not read | 0.76–0.99 | 137 |
| AncestryDNA | two letters, women | 0.83–0.95 (8) | 0.008–0.099 | 8 |
| AncestryDNA | two letters, men | 0.0002–0.0059 (17) | 0.746–0.999 | 17 |
| AncestryDNA | two letters, unlabelled | 9 at 0.0002–0.0069, 7 at 0.76–0.94 | 0.0008–1.0 | 16 |

- **23andMe's sex chromosomes follow one switch, the vendor's.** Every one of its 228 exports with
  a usable Y line has either a two-letter X and every X-degenerate Y probe no-called, or a one-letter
  X and the Y called. No two-letter X read a low het ratio. Exactly 0 over 709–2,841 probes, where
  AncestryDNA's women call a few, reads as a mask. So for 23andMe the Y line and
  the letter count are the vendor's sex call, and only the two-letter X's hets are independent.
- **AncestryDNA calls what it measures.** Its women call a few Y probes (0.8–9.9%), its men's X carry
  a genotyping error's hets (0.01–0.2% of two-letter calls): neither is a mask.
- **The Y line is read only with `array_y=True`** (default off, `y_reason = vendor_asserted`): nothing
  in a file tells a mask from a chip that saw no Y. With it on: AncestryDNA, every labelled woman `XX`
  (8), 16 of 17 men `XY`, one man unknown (Y 0.746, in the band); 23andMe, 73 of 76 women `XX` (3
  have a one-letter X, the vendor's male call, and answer `caller_asserted_only`), 106 of 108 men
  `caller_asserted_only`, one too few Y probes, and one self-reported man `XX` (two-letter X at 0.91,
  Y masked: vendor and hets agree against the self-report). No AncestryDNA file read against its label.
  Off, every array answers unknown, `x_copies` filled wherever the X is written with two letters.
  *Corrected 2026-10-26:* the default is per vendor since desk #136: read for AncestryDNA
  (`ARRAY_Y_VENDORS`), off for every other vendor (the superseded decision below).
- 23andMe on GRCh36 (250 exports) answered `unsupported_build` (it has a region set since, below);
  FTDNA (103), FTDNA space (2), rsid tables (3) and one Final Report state no build at load and answer `no_build` as loaded. The
  estimate reads the facets frame, not what `load` alone wrote: on `resolve_ref`'s output, which
  carries the build F9 inferred from the rows, they are estimated (below, "Built 2026-10-25: the
  build's source"). One Final Report did not load (`TableLayoutError`).

Decisions, each with what was rejected:

- The two-X expectation is 3/4, not 1. Rejected: 1 (X as diverse as an autosome), whose bands 0.25
  and 0.75 match PLINK `--check-sex`'s F cut-offs 0.2 and 0.8 (F from allele-frequency expected het,
  which one export cannot supply); it puts 3 of the 106 two-X exports (23andMe v4, 0.72) in the
  unknown band. The 3/4 is population genetics, not read off these files; the person may prefer the
  PLINK-shaped edges.
- The Y line behind an argument, default off, for every vendor. Rejected: reading it by default
  (23andMe's is a mask), and a per-vendor list of trusted vendors (one measured property of
  PGP-HMS exports, which a vendor's next release can change silently).
  *Superseded 2026-10-26:* the person chose the per-vendor default on desk #136 ("yes, per-vendor
  decision"). `array_y` became `bool | None`, default None: read by default for a vendor in
  `just_vcf.karyotype.ARRAY_Y_VENDORS` (AncestryDNA alone, the one vendor checked and found to call
  what it measures), off for 23andMe, for every other vendor and for a facet whose `vendor` is null;
  `True` and `False` apply to every array facet as before, so an explicit caller keeps its meaning.
  Off, `y_reason` stays `vendor_asserted` and the detail says whether the default or the caller turned
  it off; no reason value was added, since explicit `array_y=False` callers already read
  `vendor_asserted`. The risk the rejection named stands: a vendor release can change the property
  silently, and `array_y=False` is the override. Run 2026-10-26 under the default through `load` and
  `sex_chromosome_evidence` on every PGP-HMS upload that sniffs as AncestryDNA or 23andMe (Krypton
  copy; aggregates only): the 41 AncestryDNA exports answer 15 `XX`, 23 `XY` and 3 unknown with the Y
  in the band (`intermediate`), which fits the table above (8 women and 7 unlabelled two-letter X
  exports give the 15 `XX`; 17 men and 9 unlabelled one-X exports give 23 `XY` and the 3 in the band,
  one of them the man at 0.746); the 480 23andMe exports (230 GRCh37, 250 GRCh36) read no Y: 474
  `vendor_asserted` (164 of them two-letter X, `x_copies = two_or_more`; 310 one-letter X,
  `caller_asserted_only`) and 6 too few sites. None failed to load.
- An array's absent site is unknown (charter 11); only probes the export writes count, and a probe
  it writes as a no-call counts as not called. So the Y share needs an export that writes its
  no-calls: one with no no-call row on the autosomes (a VCF made from an array, a table that drops
  them) has only called Y rows, where a woman's cross-hybridising calls would read as a Y, and answers
  `no_calls_not_written`. Rejected: the chip's probe set as the denominator (`just_vcf.probes`), which
  exists only for learned or configured chips.

**Built 2026-10-25: the build's source.** The estimate already read a build `resolve_ref` inferred:
it reads the facets frame, and `resolve_ref` writes the label F9's row scoring gave
(`assembly_label_basis = inferred`) into it. What was missing was saying so. The result now carries
`assembly_label_basis` (verbatim), `assembly_label_source` (`stated`, `contig_lengths`, `rows`,
`liftover`, read off the facet's columns by SCHEMA.md Decision 5's rule; null for a label no rule
accounts for) and `ref_seqcol_digest`, carried and deciding nothing; `no_build`'s detail points at
`resolve_ref`. Nothing in the estimate infers or defaults a build. Decisions, each with what was
rejected:

- The estimate takes `resolve_ref`'s output; it does not resolve. Rejected: a `reference` argument
  running F9 inside the estimate (a hidden REF read of about 13 s per FTDNA table, and a second path to
  a build the frames already record).
- The finer source is derived on the result. Rejected: widening `AssemblyLabelBasis` to name the three
  inferred sources, a dtype change and a schema bump for what the columns already tell apart. The
  person may prefer it stored.

Checked 2026-10-25 on the same 109 PGP-HMS tables, through `load`, `resolve_ref` against
`/data/just-dna-cache/reference/store-ncbi36` (GRCh36, GRCh37, GRCh38) and the estimate (aggregates
only): all 109 resolved, every one with `assembly_label_source = rows`. 69 read GRCh36 (FTDNA 66,
FTDNA space 2, rsid table 1) and answered `unsupported_build` (below: GRCh36), F9's split of these
files. Of the 40 on GRCh37, 32 FTDNA exports answer `too_few_sites`: 19 carry under 1,000 X rows (autosomal files) and 13
under 1,000 autosomal rows (X-only files, no autosomal het share to divide by). The other 8 give
`x_copies`: 5 FTDNA with too few X-degenerate Y probes, and 3 (2 rsid tables, the Final Report)
`vendor_asserted`, named with `array_y`. Against `store-chm13`, which has no GRCh36, the 69 were
refused (`no_fit`), as they must be. FTDNA's autosomal and X files of one person are two facets; a
person-level layer could pair them.

**Built 2026-10-25: GRCh36's region set.** GRCh36 (NCBI36, hg18) had no PAR bounds and no
X-degenerate Y, so its facets answered `unsupported_build`. Now:

- PAR bounds: NCBI36's published PARs as Ensembl 54, the last Ensembl release on NCBI36, records
  them (`assembly_exception`, type PAR): X and Y 1-2,709,520, X 154,584,238-154,913,754 against Y
  57,443,438-57,772,954. GIAB publishes no NCBI36 set and UCSC no hg18 `par` table. Checked on hg18's
  own sequence: X and Y identical at every base inside each PAR, chance agreement in the kilobase
  outside.
- X-degenerate Y: GRCh37's set lifted through UCSC's hg19ToHg18 chain, interval by interval from its
  first to its last base on chrY (the rule UCSC liftOver applies to a region; 117 bases that land on
  hg18 chrX dropped), kept between the GRCh36 PARs: 13 intervals, 9.79 Mb. Lifted back through
  hg18ToHg19, every aligned base lands inside the GRCh37 set.
- The sources are carried in `assets/` and `tests/test_karyotype.py` re-derives both constants;
  the whole derivation and its checks are in docs/PROVENANCE.md.

A GRCh36 whole genome is now grouped and measured and answers `uncalibrated_build`, as T2T-CHM13
does: no NCBI36 genome was among the calibration files. A GRCh36 array is estimated
(`ARRAY_ESTIMATE_BUILDS`): its bands are not measured thresholds, the build only places the regions,
and its exports read as the GRCh37 ones do (below). `unsupported_build` is left for labels with no region
set (NCBI35, a label a caller wrote into the frame). A coverage facet on GRCh36 or T2T-CHM13 is set
aside as `uncalibrated_build`, where it said `unsupported_build`.

Decisions, each with what was rejected:

- The clip at PAR2. GRCh37's last X-degenerate interval lifts to 57,377,045-57,542,858, across NCBI36's
  PAR2 start; its first 66 kb are kept, the 99 kb inside PAR2 dropped. Rejected: dropping the whole
  interval (66 kb of male-specific sequence lost), and keeping the lift as it lands (a coverage line
  would read PAR2, where a woman's X reads land too, as Y).
- The GRCh37 set is not changed here, although the lift corroborates its open question (below).
- Ensembl 54's PARs, not GIAB's GRCh37 PARs lifted: those put Y's PAR1 end at 2,809,806 and PAR2
  start at 57,542,859, about 100 kb past where hg18's X and Y stop being identical (GIAB's GRCh37 Y
  PARs are about 100 kb longer than NCBI's, docs/PROVENANCE.md).
- Arrays on GRCh36 estimated, genomes not. Rejected: holding the arrays back with the genomes (their
  rule has nothing measured on a build to transfer), and estimating GRCh36 genomes (the depth bands
  were measured on GRCh37/38 genomes, PGP-HMS has no GRCh36 genome to check them on, and the lifted
  region set is the same sequence but the alignments are not). The person may prefer either.

Checked 2026-10-25 on PGP-HMS through the library (`load`, for tables `resolve_ref` against
`store-ncbi36`, then the estimate; labels as above, unverified; aggregates only):

- **The 250 23andMe exports on GRCh36** (chip v1/v2 81, v3 164, unknown 5) follow the vendor's one
  switch as the GRCh37 ones do. 73 write X with two letters, every one labelled a woman: X het ratio
  0.83-1.02, every X-degenerate Y probe no-called (Y call ratio exactly 0 over 708 or more probes).
  173 write X with one letter (165 men, 1 woman, 1 conflicting label, 6 unlabelled): Y call ratio
  0.84-1.00. Answers: the 73 give `x_copies = two_or_more` and, with `array_y`, `XX`; the 173 answer
  `caller_asserted_only`; 4 have too few X calls to read (`too_few_sites`). No two-letter X read a low
  het ratio, and no export read against its label but the one woman whose X the vendor wrote with one
  letter (its call, not read).
- **The 69 tables `resolve_ref` places on GRCh36** (FTDNA 66, FTDNA space 2, rsid table 1): FTDNA
  writes no Y, so no Y line anywhere but the rsid table. 64 answer `too_few_sites`, FTDNA's split
  files (35 with under 1,000 X rows, 29 with under 1,000 autosomal rows); 3 FTDNA give `x_copies = one`
  (het ratio 0.006; one man, two unlabelled); 2 write X with one letter (`caller_asserted_only`), one
  of them the rsid table, whose Y calls 0.94 of its probes.

**Left:** whether a VCF alone may name `XY`/`XXY` when it cannot count the Y, or must answer unknown
until a coverage facet counts it, is the person's decision. The array two-X expectation (3/4 or
PLINK's shape) is the person's too (the AncestryDNA `array_y` default was answered on desk #136,
2026-10-26: per vendor, above), and so is whether GRCh36 genomes stay `uncalibrated_build`. Exomes answer unknown. Liftovers of one callset are weighed as one
piece of evidence since 2026-11-03 (below, "Built 2026-11-03"). GRCh37's last X-degenerate
interval may reach about 99 kb into NCBI's PAR2 (docs/PROVENANCE.md); the GRCh36 lift corroborates
it, since that stretch lifts inside NCBI36's PAR2, where hg18's X and Y are identical. The somalier
question in the critique is not answered.

**Built 2026-11-03: the person level** (`person_karyotype`, `PersonKaryotype`; docs/SCHEMA.md
"Weighed against each other"). The lead pinned the rules; the facet-level answers are not touched.

- A callset is the person's facets joined by one-parent lineage (`liftover_to`, `normalized`,
  `split_rejoined`, from `links` and `derived_from`) to one file as loaded; it answers once, by the
  member that says the most, the root first, else the nearest member, and its members listed. Members
  that differ withhold it (`members_disagree`).
- A merge or a consensus, and anything made from one, is set aside with a reason, never counted.
- No callset outranks another: different answers withhold the person's (`facets_disagree`), each
  callset's own answer listed; withheld answers count for neither side; only withheld callsets give
  `all_withheld`.

Decisions beyond the pin, each with what was rejected:

- A callset withheld on its karyotype still states its X and Y lines, and those can contradict:
  23andMe's two-letter X (`x_copies = two_or_more`, its Y not read) against a genome's `XY` is
  `facets_disagree`. Rejected: comparing named karyotypes alone, which would read that pair as the
  genome's `XY`.
- A callset whose members disagree withholds the person's answer too (`members_disagree`), even where
  other callsets agree. Rejected: letting it fall silent, which resolves its contradiction away.
- `x_copies` is weighed on its own by the same rule, so the person keeps an X count where the
  karyotype is withheld (just-prs's dosage, S1). Rejected: a person-level Y roll-up as a field (Y lines
  still veto the karyotype).
- Kin facets (`caller_split`, `appended_export`) are separate callsets, as the pin's lineage set
  implies.

Checked on synthetic facets only (tests/test_karyotype.py); no real genome was run through it.

## RM304 — `query` reads no row of a facet for a class it carries none of
Severity: low · Status: shipped, found 2026-11-23 by RM302's builder. Merge 357e5a1: a row of a non-array facet whose SNVs `class_gate` says it does not carry, or an array's row of another probe class, answers `class_not_carried` with `carried` None (new `PresenceBasis` member); rows that state the allele and `ref` blocks are read as before. Left, noted, not filed: an indel-only facet's leftover SNV row that states the asked SNV still answers `stated`, as concordance reads it, where RM302's panel read withholds it. Closed 2026-11-23.

`just_vcf.query` answers `carried=False` for an SNV from a row at its position (`SITE_GENOTYPED`)
without asking the class rules: an indel-only facet's hom-ref insertion row there, or a chip's `DD`
insertion probe (a one-base REF with no ALT), answers as if it had genotyped the SNV. The rule: a
non-array facet's row answers unknown where `class_gate(facet, "snv")` is in `CLASS_UNSAID`; an
array's row answers only for its own probe's class (`callset.reads_per_probe`, `row_class_expr`).
The block read needs no change, as RM303's builder found: `_presence` answers `carried=False` from a
`ref` block for an SNV only, which a one-base GFF block speaks for, and a caller's gVCF block stays
read as RM303 settled.

## RM303 — An array's row speaks only for its own probe's class
Severity: low · Status: shipped, found 2026-11-23 by RM301's builder. Merge 7ce6b7f: an array's row (`callset_type` array) is read only for alleles of its own probe's class (`row_class_expr`: an I/D code or a length change is indel, a hom-ref row over a one-base REF an SNV probe, a row whose REF was not read is read for every class), in concordance, consensus and `site_genotypes`, so a hom-ref deletion probe now counts against a deletion; no `content_filter` is inferred for an array; a GET-Evidence GFF's one-base `ref` blocks speak only for an SNV at their base (`PROBE_BLOCK_FORMATS`), a caller's gVCF blocks read as before. CONSENSUS_VERSION 9. Closed 2026-11-23.

RM299 to RM301 gate a facet's row by the classes the whole facet carries. For a whole-genome caller
that is the right unit: a caller that wrote an SNV row at a base would have written an insertion
anchored there too, had it seen one. An array is a set of probes, each for its own allele, and the
facet-level gate misses three cases. A chip with even one resolved non-REF indel counts `indel`, so
its SNV probe rows at insertion anchors read as zero copies again. A chip whose resolved `I`/`D` rows
are all hom-ref counts no indel, so a deletion probe that looked and saw none says nothing of the
deletion. And the VCF loader infers a `content_filter` from an array export's rows (a chip is mostly
SNVs, so it reads `snv_only`), a whole genome's notion that an array does not fit: `class_gate` then
silences a resolved indel probe row. The rule: an array facet's row is read only for alleles of the
row's own class (an SNV probe for SNVs at its position, an `I`/`D` probe for indels over its span),
in `concordance`, `consensus` and `site_genotypes` alike, and no `content_filter` is inferred for a
facet whose callset type is an array.

Blocks too. A GET-Evidence GFF turns each `REF` row into a one-base `ref` block beside `SNP` rows, so
its block at an insertion's anchor is read as zero copies of the insertion (`ref_block`), in
concordance, consensus and `site_genotypes`. Such a block is probe-shaped and speaks only for SNVs at
its base. A facet-wide gate was built and left unmerged (`rm302` branch, 4187b91): it also withheld a
gVCF's caller-written blocks when the file was cut to one class, which are true reference calls for
the cut class as well, and every block of a gVCF with no variant row. Read the GFF's blocks by their
probe's class, and leave a caller's blocks as they are read now.

## RM302 — Ancestry and relatedness read no row of a facet for a class it carries none of
Severity: low · Status: shipped, found 2026-11-23 by RM300's builder. Merge f14ce8e of 28e119c: `site_genotypes` reads no row of a facet whose SNVs `class_gate` says it does not carry (`SiteBasis.CLASS_NOT_CARRIED`, counted by ancestry). The block part, 4187b91 on branch rm302, was left unmerged: a facet-wide gate on blocks also withholds a cut gVCF's caller-written blocks, which are true reference calls for the cut class, and every block of a gVCF with no variant row; the GET-Evidence GFF's one-base blocks it was right for go to RM303. Closed 2026-11-23.

`site_genotypes` (step 1, which ancestry and relatedness share) reads any row at a panel SNV's
position whose two haplotypes are among the panel's two alleles. An indel-only facet's hom-ref indel
row there has haplotypes REF and REF, and would be read as zero copies of the panel's ALT; only the
absence reading (step 2) asks `class_gate` today. Narrow: it needs an indel-only file with `0/0` rows
at panel sites. The `ref` block readings in concordance and consensus are not class-gated either; a
filtered gVCF should leave a gap where the cut row was, so that is likely moot, and the test says so
either way.

## RM301 — A genotype table's variant classes are counted once its REF is read
Severity: low · Status: shipped, found 2026-11-23 by RM299's builder. Merge 8aa3a42: `resolve_ref` counts a table's classes with the VCF loader's counter, null where no row's ALT is known; RESOLVE_VERSION 15, so a store holding a table resolved by 14 refuses the re-resolved facet as another REF state. Closed 2026-11-23. Left: an array's row read by its own probe's class (RM303).

A 23andMe-style text export keeps `variant_classes` null even after `resolve_ref`, so RM299's rule
cannot tell whether it carries indels, and its SNV rows still read as zero copies of an insertion
anchored on them (the same array exported as VCF had its classes counted, and is fixed). Count the
classes for a genotype table once its alleles are known, as the VCF loader counts them; where they
cannot be known, they stay null.

## RM300 — Consensus reads no row of a facet for a class it carries none of
Severity: medium · Status: shipped, found 2026-11-23 by RM299's builder. Merge 70748f1: shown failing first (the array's row read as a contradiction moved a het insertion's posterior from 25 to 5 phred); such a row is now silent, `class_not_carried`, and CONSENSUS_VERSION is 6. Closed 2026-11-23.

`consensus` has its own reading of a facet's one row at an allele's position over the same REF
(docstring point 2: "zero copies, `site`"), parallel to the one RM299 fixed in `concordance`. It very
likely reads an array's or an SNV-only file's row at the base an insertion is anchored on as evidence
of no copy, which a consensus would then weigh against the caller that saw the insertion. Where
`class_gate` says the facet carries no allele of the class, its row says nothing of that class.

## RM299 — A facet that carries no indels reads no copies of one
Severity: medium · Status: shipped, found 2026-11-23 by RM279's last pairs. Merge ec9925b; the RM279 pairs rebuilt the same day: the array pair's 15,869 indels read as called by both are one-sided, the DRAGEN SNV file's 4,009 are 1,318 both files wrote (docs/METHOD_ATLAS.md). Closed 2026-11-23. Left: consensus's parallel reading (RM300), a genotype table's classes (RM301), site_genotypes' (RM302).

`concordance` reads the other facet's row at an allele's position when the row's REF is the allele's
(`single` in `_other_side`), and `_holds` then reads a haplotype equal to REF as holding no copy. That
is right for a whole-genome caller, which would have written the insertion in that row had it seen one.
It is wrong for a facet that carries no indels at all: an array export with no indel probes, or a
whole genome cut to its SNVs (`content_filter` `snv_only`). Its SNV row at the base an insertion is
anchored on says nothing of the insertion, yet the allele is counted as called by both and discordant.
On RM279's CGI `var` against an Omni2.5 array exported as VCF, all 15,869 indel alleles read so were
discordant, and none could have matched: the array file holds no indel row. CGI against a DRAGEN SNV
file read 4,009 such alleles, 78.7% discordant. Where the facet's absence says nothing of a class
(`absence_is_reference`: the class not in `variant_classes`, or cut by `content_filter`), its row
should say nothing of that class either: the allele stays one-sided, as it already is where that facet
has no row, and the reading is counted with its reason. Then the RM279 pairs' indel cells are rebuilt.

## RM279 — A method-error atlas
Severity: medium · Status: shipped (`method_atlas` and a first atlas over eight pairs shipped 2026-10-23, merge 4047968, docs/METHOD_ATLAS.md; the PGP CGI pairs rebuilt with REF read, minted and met by VRS id, merge 93dd5f0, with complex rows read by the allele's change (F21) and X's haploid calls matched to homozygotes (F22), merge c6da26c; counts per confidence band, merge 86daede, 2026-10-24; CGI `var` pairs banded by `calls.hq`, merge 8334138, 2026-10-24; the six private pairs rebuilt with minting through `scripts/method_atlas.py` (REF read, met by VRS id, banded), 2026-10-26, merged 2026-10-26. PGP-HMS pairs that pool more than one genome built 2026-11-08 (docs/METHOD_ATLAS.md, "More PGP pairs"): a third CGI `var` against freeBayes 0.9.15 person, the last on disk, and 16 people's two CGI sequencing runs, nine of them under one key (2.5.0.33 against 2.5.0.37) with easy-region SNV discordance from 0.13% to 1.84% between people, sent to desk #101. Single-person pairs of other methods (DRAGEN against freeBayes, CGI against DRAGEN, CGI against an Omni2.5 array as VCF) are on disk and planned in `data/interim/rm279/plan_pgp_methods.json`, not built: each adds a method with one genome, not a pooled row. Settled by default: pooling stays by caller and version, the `var` atlas a separate file (desk #101); the private folders are never paired (desk #72); CGI's sample-level VQLOW is not read by `carried_pass` (desk #102). The last single-person PGP pairs built 2026-11-23, three with rows, docs/METHOD_ATLAS.md, their indel cells left to RM299. Closed 2026-11-23: every planned pair built)

The person chose GIAB stratifications as regions (E8): error and discordance rates by caller and region from multi-facet PGP-HMS people (docs/LIVE_SAMPLES.md). Needs RM277.

Measured 2026-10-26, the six private pairs met by VRS id (docs/METHOD_ATLAS.md): every row of the six facets had its REF read and matched, every allele minted but GATK's 18,248 spanning deletions; the same-reads pairs' rates move by at most 0.02 point (F21's `unreadable`, 9 to 49 alleles per class); DeepVariant 1.1.0 spells about 14,000 indels unlike 1.3.0 and 1.8.0, which now meet, so its indel discordance rises from 7.1 to 8.0% and 8.0 to 8.7% and its one-sided indels fall from 8.8 to 6.0% and 9.2 to 6.3%; 1.3.0 against 1.8.0, 3.68 to 3.78% and 0.62 to 0.20%. SNV rates move by at most 0.01 point.

## RM280 — A consensus posterior
Severity: low · Status: shipped 2026-10-23, closed 2026-11-23 (`consensus` and `method_error_rates` shipped 2026-10-23, merge c1b0e1f, docs/SCHEMA.md "A consensus posterior", checked on PGP-HMS in docs/CONSENSUS.md; rates by the facet's own confidence band, merge 86daede, 2026-10-24, with the 60+ band traced to borrowed bands (9bf578e) and CGI `var` rows banded by `calls.hq` (8334138); desk #94–#96 built as options with every default unchanged, merge 960b6c6 (`BlockGrade`, GQ on reference, `AlleleFrequencyPrior`). Closed 2026-11-23: every question put to the person ended on its default: #94 blocks graded by their likelihoods, #95 GQ off for reference calls, #96 withdrawn 2026-11-16 (the prior an option), #99 bands borrowed across caller versions with a warning, #100 every GIAB class with the highest rate winning (the easy/difficult partition an argument), #101 pooling by caller and version, #102 FILTER only. The lead's calls listed for veto in docs/LAYERS.md stay listed there)

The person chose after the atlas (E7): a per-site posterior across one person's facets as a derived facet, with RM279's rates as priors; never before them.

## RM284 — Phasing as CisPhasedBlock
Severity: low · Status: shipped 2026-10-23, closed 2026-11-22 (`cis_phased_blocks` shipped 2026-10-23, merge 4129dc7; PSL, PSO and PSQ read and written back under VCF 4.5, with withheld blocks naming the allele that withheld them, merge 8b72a46, schema 0.0.15. Closed 2026-11-22: desk #90 ended on its default, so blocks stay whole phased stretches and one symbolic allele withholds its block; still outside the plan: a 4.4+ slot-0 block's phase on polars-bio keeping the leading phase indicator (P4 in docs/POLARS_BIO_PENDING_FIXES.md, not filed, the upstream-liaison seat's); the reading of a 4.4+ slot 0 that a PSL names as phased is listed for the person's veto in docs/LAYERS.md, layer 8)

The person chose columns with an export on demand (E5): phase sets stay columns; VRS CisPhasedBlock objects are minted only when asked.

**Built:** `cis_phased_blocks` (docs/SCHEMA.md, "CisPhasedBlock export"). The VCF loader reads PSL,
PSO and PSQ since 2026-10-23, and `write_vcf` writes them back under VCF 4.5, so PSL sets are tested on
a loaded facet against vrs-python. Left open: in a VCF 4.4+ file a slot-0 block with an ALT is
`phase_unknown` until polars-bio keeps the leading phase indicator (P4), unless PSL names that slot's set.
A withheld block names the first allele that withheld it (`withheld_chrom`, `withheld_pos`,
`withheld_allele`). On a whole imputed genome
an implicit set is a chromosome, so one symbolic ALT withholds the haplotype's block (a phased Genes
for Good upload: 45 of 46 withheld `symbolic`); whether a block per window or per contiguous run of
sequence alleles is wanted is the person's call.

## RM271 — VRS allele ids

Severity: high · Status: shipped 2026-10-22, closed 2026-11-21 (`mint_vrs_ids` and `vrs_withheld` shipped 2026-10-22 for VCF and array rows, merge b41bda5, equal to vrs-python on 19,000 real alleles. The opt-in test in `tests/test_vrs.py` that mints on the real store `JUST_VCF_TEST_REFERENCE_DIR` names and compares every slot with vrs-python (`scripts/vrs_oracle.py`) shipped 2026-10-26, merge 19a9753; measured below, 0 mismatch. Closed 2026-11-21: desk #77's term ended on its default, so the gtars gap G1 is not filed; it stays recorded in docs/GTARS_PENDING_FIXES.md and just-vcf keeps writing the VRS state itself)

Charter invariant 4: a call's identity is the VRS Allele id of its fully justified allele on a
refget-addressed sequence, and that id is the join key between facets on the same assembly. Today
`calls.vrs_allele_ids` is filled nowhere, though gtars (a core dependency) mints VRS ids and normalizes
alleles. It became possible with RM3: `resolve_ref` reads REF from a refget store and records the
collection on `facets.ref_seqcol_digest`, so each allele can be placed on a sequence with a refget
accession. An id that cannot be minted conformantly (an allele that cannot be justified, a contig with
no refget accession, an unresolved REF, an array I/D code) is withheld with a counted reason in
`vrs_errors`, never approximated. vrs-python is a test oracle only (CLAUDE.md §5).
**Shipped 2026-10-22: `mint_vrs_ids(loaded, reference)` and `vrs_withheld(calls)` (`just_vcf.vrs`).**
The rules are in docs/SCHEMA.md ("When an id is minted", "Why an id is missing"). Choices made, each
with the alternative rejected:
- **A step after `resolve_ref`, not inside it.** It refuses a facet whose REF was never read, and
  reads the collection `ref_seqcol_digest` names from the same store. Rejected: minting inside
  `resolve_ref`, which would make every REF read pay for ids, and leave no way to re-mint when the
  rule changes (`MINT_VERSION`) without reading REF again.
- **Every allele waits for `ref`, substitutions too.** Rejected: SCHEMA's earlier no-bases path for
  substitutions from a table of contig accessions per assembly. No table exists, and a contig
  `resolve_ref` could not match has no accession shown to be the facet's.
- **`[ref] + alts`, the REF slot minted** as VRS's reference allele (a `ReferenceLengthExpression`
  over REF's span), as SCHEMA and gnomAD have it. Rejected: one id per ALT only, which the brief
  named; it would retype a signed-off column.
- **The state choice and canonical JSON are ours; rolling and sha512t24u are gtars'.** gtars 0.10
  rolls an indel correctly but always returns a literal sequence, and its Python API digests only
  `LiteralSequenceExpression`; vrs-python gives a `ReferenceLengthExpression` for every deletion, every
  repeat insertion and the reference allele (VRS 2.x), so gtars' own ids differ from vrs-python's
  there. Rejected: withholding those alleles until gtars has it (most indels and every REF slot), and
  vrs-python in core (CLAUDE.md §5). Owed upstream: a VRS 2.x state in gtars' normalization and an RLE
  digest in its Python API; then `_justify` and the JSON shrink to calls. Not filed.
- **Rows walked as runs of one contig** (`rle` over the spilled input), reading only the columns
  minting needs; the ids go to their own files and sit beside the spilled rows by position. Rejected:
  a filtered scan per contig with a re-sort (resolve_ref's shape), one scan of the file per contig (170
  on the GRCh38 genome). *Amended 2026-10-26:* the runs are minted a group at a time, consecutive runs
  up to `SPILL_PART_ROWS` rows (`loading.bounded_groups`), one slice, one pass and one ids part per
  group, since a pass per run was a fixed cost per contig (F24, docs/PREVIOUS_ISSUES.md).
- **The oracle is `scripts/vrs_oracle.py`**: a vrs-python data proxy over the same gtars store, so
  both sides read the same sequence; vrs-python is a dev dependency.
**Dogfooded 2026-10-22** on three PGP-HMS VCFs, aggregates only (`scripts/vrs_conformance.py`), each
sample drawn with a fixed seed from the minted alleles and checked against vrs-python on the same
store:
- A GRCh38 genome, 4,651,432 rows: 9,256,478 of 9,345,929 alleles minted (363,409 deletions, 412,401
  insertions); 89,451 withheld as `ref_unchecked`, all on contigs `resolve_ref` left unread (UCSC
  `_random`/`chrUn_` names, RM3). 8,000 checked, 0 mismatch.
- A GRCh37 indel-only genome split, 956,064 rows, 1,039,271 ALTs: every allele minted; 9,000 checked
  (deletions, insertions, REF), 0 mismatch.
- A GRCh37 SNV-only genome split, 3,461,640 rows: all but 4 alleles minted (the 4 on rows whose source
  REF the reference contradicts); 2,000 checked, 0 mismatch.
- Time on the 4.65M-row genome: 59 s wall and 103–112 s CPU with the cache on a fast local disk; 112–208
  s wall with the cache under `data/interim/` on the NTFS disk, which `dd` measured at 2.5 MB/s during
  the runs (other sessions were writing to it; the workspace note says about 350 MB/s). Peak RSS of the
  minting process 1.5–2.0 GB; one contig's alleles and, for its indels, its sequence are in memory.
- *Measured 2026-10-26* (F24's amendment, library only, VRS spill fresh after a cached `load` and
  `resolve_ref`, every output hashing the same before and after): hu416394's bcftools gVCF, 9,651,143
  calls on 2,057 contigs, minted in 97.5–108.8 s a pass per contig, 70.5–75.0 s in 12 groups, at a
  sampled peak of 4.7 GB either way; its Manta file, 9,373 rows on 942 contigs, 18.6–18.8 s → 11.4 s. What
  remains is per allele (24.4 million gtars digest calls, the indels' justification) and 25 whole-contig
  fetches; docs/PREVIOUS_ISSUES.md, F24.
**Measured 2026-10-26**, the opt-in tests in `tests/test_vrs.py` on the store at
`/data/just-dna-cache/reference/store` (GRCh37 and GRCh38) and PGP-HMS uploads from the Krypton copy,
aggregates only; every expected id computed by vrs-python at test time:
- Synthetic alleles on real chromosome 22 (a 400 kb window, its repeats found at test time) and MT:
  SNVs, MNVs, insertions, deletions, delins, one and two units into homopolymer and di-, tri- and
  tetranucleotide repeats, part-unit deletions, a deletion anchored on the last leading N,
  multi-allelic rows, a lowercase ALT, a monomorphic row, MT written `MT` (GRCh37) and `chrM`
  (GRCh38), and a seeded random batch over the window and inside its repeats. GRCh37: 700 rows, 1,394
  alleles equal (697 REF, 120 SNV, 122 MNV, 273 insertions, 182 deletions); GRCh38: 694 rows, 1,382
  equal (691 REF, 118 SNV, 118 MNV, 278 insertions, 177 deletions). 11 alleles withheld on each, every
  one with SCHEMA's reason: `spanning_deletion`, `sv_no_vrs_model` (`<DEL>`, a breakend),
  `unspecified`, `not_sequence`, `ref_mismatch` (2), `ref_unchecked` (2 for REF past MT's end, 2 on
  a contig the collection lacks, `hs37d5` and `chrEBV`).
- A 23andMe-shaped build 37 export on real chromosome 22: hom-ref and het ids equal; `DI` is
  `array_code`, `--` is `ref_unresolved`.
- PGP-HMS, the smallest upload per build the store places, the first 3,000 chromosome 22 rows and up
  to 500 MT rows: GRCh37, 3,295 rows, 6,000 alleles equal (3,000 REF, 2,940 SNV, 27 insertions, 33
  deletions), the 590 MT alleles `ref_unchecked` (`resolve_ref` left that file's MT unread); GRCh38,
  3,032 rows, 6,113 equal (3,032 REF, 2,596 SNV, 233 insertions, 252 deletions), none withheld.
- Sensitivity: a deletion's `repeatSubunitLength` taken from the expanded REF instead of the
  deleted length fails both synthetic runs.
- Not reachable on the real store: `refused` and `no_contig`. After `resolve_ref`, REF was read from
  the very sequence minting rolls on, and neither collection holds a name twice; `_justify` is driven
  directly for `refused` in the synthetic suite.
## RM298 — The remaining readers take a leading BOM as their neighbours do
Severity: low · Status: shipped 2026-11-18 (merge 26ee0c9)

**Built:** a VCF opening with a BOM loads as the file without it, plain, gzip or BGZF, re-saved or not: the loader
reads past it and such a file always goes through the rewritten copy (`Header.bom`, `REWRITE_VERSION` 20; the copy
19 wrote put the header among the records). `rsid_table.column_line_ok` and `liftover.read_chain` decode with
`utf-8-sig`. Nirvana already read past it (`json.loads` on bytes); a test pins it. **Not upstream:** VCF 4.3 and 4.5
forbid a BOM, so polars-bio refusing one ("empty input") is conformant.

## RM297 — Coverage detection reads past a BOM
Severity: low · Status: shipped 2026-11-18 (merge ee8cb8a)
**Built:** `coverage._head_lines` drops a BOM from the first line, gzip or not, so six kinds detect as without it
(mosdepth summary, `samtools coverage`, `samtools depth` with `#CHROM`, thresholds, per-base and quantized BEDs
opening with a comment); a thresholds file with a BOM reads with `kind=` stated too.
## RM296 — An EIGENSTRAT `.ind` is read as its `.snp` is
Severity: low · Status: shipped 2026-11-18 (merge b5e1f94)

**Built:** `ancestry.eigenstrat._fields` reads both files' lines with `scan_lines`: a leading UTF-8 BOM dropped, a
line empty or whitespace alone skipped, fields split on runs of whitespace, a width error naming the line in the file.
`read_ind` and `read_snp` only pick their columns. A gzip `.ind` now reads as a `.snp` did (pinned by a test); a
bare-CR `.ind` is refused, not misread; invalid UTF-8 raises polars' `ComputeError`.
## RM295 — A blank line in an EIGENSTRAT `.snp` is no site
Severity: low · Status: shipped 2026-11-18 (merge b5e1f94)

**Built:** `read_snp` skips a blank or whitespace-only line, as `read_ind` did, so a `.snp` ending in one no longer
fails the panel build on the `.geno` header's site count; `AadrBuild.n_snps`/`n_individuals` and `read_genotypes` say
they count rows, not lines.

## RM294 — A text line holding 0x1F is read
Severity: low · Status: shipped 2026-11-18 (merge 47edcd6; full suite 2819 passed on polars 2.1.0 and 1.44.2)
**Built:** `loaders.text.lines` and `eigenstrat.read_snp` read lines with `scan_lines`; `lines()` decodes invalid UTF-8
with replacement first, the same U+FFFD per bad sequence as `utf8-lossy` gave. **Left:** `loaders/table.py` and
`consensus.py` still use 0x1F as a join key (a collision needs a field holding it).
## RM293 — Coverage's read and its row count agree on quotes
Severity: low · Status: shipped 2026-11-18 (merge 47edcd6)

**Built:** `coverage._read_fields` passes `quote_char=None`, so a double quote is text to the read as to its count of
cut and padded rows. A field written `"chr1"` keeps its quotes; a quoted number in a typed column fails the read.
## RM291 — Coverage rows cut or padded are counted
Severity: low · Status: shipped 2026-11-17 (merge 77cbd0b; full suite 2799 passed on polars 2.1.0 and on 1.44.2)

**Built:** `coverage._read_fields` counts each row's fields from the same bytes it reads (`scan_lines`,
`str.count_matches`), summed across blocks, and the facet's warnings say per reason how many rows were wider than the
format (fields past it not read), short of it (missing fields null), or blank (all-null rows); a samtools `depth` file of
several alignment files says the first depth column was read and how many there were. About 12–14% slower on a 90 MB
per-base BED. **Left:** the read honours `"` quoting while the count splits on raw tabs, so a quoted field holding a tab
would count as a wide row (no coverage tool writes quotes; `quote_char=None` would align them).
## RM292 — `read_bed` skips track lines
Severity: low · Status: shipped 2026-11-17 (merge 77cbd0b)

**Built:** `atlas.read_bed` reads three named fields with `schema=`, `truncate_ragged_lines` and `coverage._RAGGED`, no
quote character, and drops lines matching `^(track|browser)(\s|$)` wherever they stand; a BED of comments alone reads as
no intervals on both polars majors. GIAB reads are unchanged.

## RM289 — Coverage BED rows of mixed width on polars 2
Severity: low · Status: shipped 2026-11-17 (merge aac313d; full suite 2740 passed on polars 2.1.0, the touched tests on 1.44.2 too)
**Built:** coverage's two reads go through `_read_fields`: `schema=`, `truncate_ragged_lines=True`, and on polars 2.x
`extra_columns="ignore", missing_columns="insert"` (`coverage._RAGGED`), so fields past a format's columns are dropped
and missing ones null on both versions, at the parser's speed. A file of no rows (a header or comments alone) is a facet
of no intervals on both. **Left:** the cut and padded rows are not counted (RM291); `atlas.read_bed` fails on a `track`
line (RM292); `loaders.text.lines` and `eigenstrat.read_snp` refuse a line holding `\x1f`, alike on both versions.
## RM290 — An unclosed file in the VCF loader
Severity: low · Status: shipped 2026-11-17 (merge aac313d)

**Built:** the re-save undoing stream (`_Undone`) owns its text wrapper and detaches it on close, so a payload read to
its end is no longer closed under its opener when the wrapper is collected (the `ResourceWarning`, a closed handle as
well as a warning); `_vcf_text` closes the stream before the payload on every exit. The full suite shows no
`ResourceWarning`. `-W error::ResourceWarning` does not turn a collection-time warning into a test failure, so the test
asserts the handle and the warnings directly.

## RM288 — polars-bio 0.37 and polars 2.x
Severity: medium · Status: shipped 2026-11-16 (merge 0adf89c; full suite 2706 passed on polars 2.1.0, 2705 on 1.44.2)
polars-bio 0.37.0 (2026-11-07) allows polars `>=1.40,<2.2`, which removed the reason the lock stayed on polars 1.44.2.
Built with no question put to the person (CLAUDE.md §10, 2026-11-16: a choice with only pros is not a decision).

**Built:** the floor is `polars-bio>=0.37.0` with no direct polars pin, so a consumer on polars 1.4x co-installs; the
lock is polars-bio 0.37.0 and polars 2.1.0. The key=value and CGI `var` loaders split lines with
`loaders.text.tab_fields` (polars 2 refuses a headerless ragged `scan_csv`); VRS minting's horizontal `concat` passes
`strict` only to polars 1.x. CLAUDE.md §5 says, per polars 1.44 quirk, what 2.1.0 does (three fixed, two still so, one
default changed; the workarounds stay while 1.x is admitted) and names three polars 2 changes met. P16 is fixed
upstream, but the CLI keeps logging off for Python's last-resort handler, pinned by a subprocess test. **Left:** drop
the 1.x workarounds and `vrs._EQUAL_HEIGHTS` once the floor is polars 2; `coverage.py`'s `read_csv` with `new_columns`
would refuse a BED of mixed row widths on polars 2 (left as is); a `ResourceWarning` from `loaders/vcf.py` (an
unclosed file, on both versions).

## RM276 — A durable per-person store
Severity: medium · Status: shipped 2026-11-05 (the lead kept a migrated VCF facet's null `method_steps` and `gl_source`, told apart by the manifest's record and `loaded()`'s warning, docs/SCHEMA.md "Store migration"; was: in progress, decided by the person in the Part 2 interview, 2026-10-23; `Store` and `write_vcf_zarr` shipped 2026-10-23, merge 6830fb7; `call_HQ` in the Zarr export 2026-10-24, merge fbcb3a9; `variant_CIPOS`, `variant_CIEND` and `variant_CN` in the Zarr export 2026-10-26, an interval holding -1 or -2, the spec's integer sentinels, written missing and counted; 2026-10-26, `migrate_store`: a store of an older schema version rewritten to this one by a step per bump since 0.0.14 (`just_vcf.store_migration`), written beside, checked and swapped, what it cannot carry named as filled unknown, docs/SCHEMA.md "Store migration", merge 401cbf0. Nothing buildable left. For the lead: whether `method_steps` and `gl_source` null on a migrated VCF facet (not read) should get its own value instead of sharing null with "not a VCF" / "no likelihoods", which only the manifest and `loaded()`'s warnings tell apart now) · Owner: lead
The person chose both (E13): a directory per person holding parquet per facet, the links frame and a manifest, read lazily; and a VCF Zarr export (its spec has no gVCF blocks, so blocks stay parquet-only). Facets accumulate; nothing is overwritten (invariant 5).
**Built:** `Store` (docs/SCHEMA.md, "The durable store"): parquet per facet, links per facet, a
manifest, a lock, lazy reads into `Loaded` and `Person`; and `write_vcf_zarr`, one facet's calls as
VCF Zarr 0.4, blocks counted and left in the store. **Left:** a migration between schema versions (a
store of another version is refused, not migrated); `cipos`, `ciend` and `alt_copy_numbers` in the
Zarr export; whether `Person` should carry the links (`store.loaded().links` has them).
*Corrected 2026-10-26:* `cipos`, `ciend` and `alt_copy_numbers` are written (docs/SCHEMA.md, "VCF
Zarr export").
*Corrected 2026-10-26:* `Person` carries `links` (merge b8bef07, 2026-10-23, "Person and the CLI keep
links"), and `Store.person()` builds it from `loaded()`, so its links are the store's; that question is
closed.
*Corrected 2026-10-26:* the migration is built: `migrate_store(path)` rewrites an older store by the
steps in `just_vcf.store_migration` and reports what it filled unknown (docs/SCHEMA.md, "Store
migration").
## RM277 — Concordance between facets
Severity: medium · Status: shipped 2026-10-23 (merge 2446c53; F21 and F22 followed the same day, merge c6da26c; was: open, decided by the person in the Part 2 interview, 2026-10-23) · Owner: lead

The person chose graded where possible (E2): GL/GP compared where both facets carry them, hard genotypes otherwise, and every row says which. Kept as data, never resolved to a winner (invariant 8). Needs RM273 and VRS ids (RM271).

## RM273 — A person (subject) in the schema
Severity: high · Status: shipped 2026-10-23 (subject and Person, merge 93745c2; RM274's `same_person` as the default check, merge 6dd3591; was: in progress, subject and Person shipped 2026-10-23, the default check RM274's `same_person`) · Owner: lead
The person chose "Both: supplied, checked" (E1): the caller supplies a subject id when loading; nothing is inferred and facets are never regrouped by the library. The library checks the claim with relatedness (RM274) and warns on a mismatch. Most of the extended shape sits on this: RM275, RM276, RM277, RM280.
## RM285 — The format registry as a spec
Severity: low · Status: shipped 2026-10-23 (merge d0edd91; was: built 2026-10-23, docs/FORMAT_REGISTRY.md generated by scripts/format_registry.py, to move here on merge) · Owner: lead

The person chose this repo (E14): the declared formats and the broken shapes (F1–F17) documented as a readable spec in docs/ with synthetic examples; no genome data.

## RM272 — CLI
Severity: high · Status: shipped 2026-10-23 (merge 5b8700f; was: open, decided by the person in the Part 2 interview, 2026-10-23) · Owner: lead
Typer, registered in `[project.scripts]`, loading `.env` with python-dotenv (CLAUDE.md §4): `just-vcf sniff`, `load` (a summary of the facets), `convert` (to VCF/gVCF via `write_vcf`, optionally through `resolve_ref`, `normalize`, `liftover`, `mint_vrs_ids`) and `check`. Output is counts and aggregates only, never rows: the CLI is a privacy boundary like E12.
## RM275 — The facet graph as a links frame
Severity: medium · Status: shipped 2026-10-23 (merge c503f57, schema 0.0.13; was: open, decided by the person in the Part 2 interview, 2026-10-23) · Owner: lead

The person chose a small links frame (E4): (from, to, relation, provenance), so a facet can have several parents (a merge, a consensus). `derived_from` and `relation` stay on `facets` for the one-parent case. Relations verbatim from GA4GH where it has them (`liftover_to`), just-vcf's own otherwise, documented.

## RM283 — An aggregate-only query helper
Severity: medium · Status: shipped 2026-10-23 (merge 95d8b61; was: built on a builder branch 2026-10-23, `just_vcf.query`, waiting for the lead's merge; decided by the person in the Part 2 interview, 2026-10-23) · Owner: lead
The person chose a helper beside `load` (E12): an API that answers counts, shares and presence questions and never returns rows, for agents and apps; `load` stays for code that may read rows.
## RM268 — Cache eviction
Severity: medium · Status: shipped 2026-10-22: the cache index, the stale-version sweep, `clear_cache`; no size cap · Owner: lead

Nothing ever removes anything from `JUST_VCF_CACHE_DIR`. It holds two kinds of entry:

- `vcf/<key>/`: rewritten copies of inputs polars-bio cannot read as they are
  (`loaders/vcf.py` `readable_path`), plus a `structural/` copy for a file polars-bio refused. The key
  hashes the source digest, the archive member and `REWRITE_VERSION`.
- `frames/<facet_id>-<SCHEMA_VERSION>/`: the calls and blocks parquet spill from `load`, and since
  RM270 the calls spill of a `rejoin_split` facet, under the derived `facet_id`. Nothing in the cache
  ties that id to its parent, so an eviction that keys on a source file does not see it.
Because the version is part of each key, every bump of `REWRITE_VERSION` or `SCHEMA_VERSION` orphans
every earlier entry, and nothing collects them. Measured 2026-10-03: after the 2026-09-30 dogfooding
runs, the cache under `data/interim/cache` had reached 32 GB in 36 `vcf/` entries. Most of it was
orphans: the two largest were plain `input.vcf` copies of 14.5 GB and 7.4 GB, from before the rewrite
switched to BGZF `input.vcf.gz`. The user deleted it by hand.
Constraints on a fix:
- A copy has to outlive the lazy frames that read it, so evicting the entry a live `Loaded` points at
  breaks a later `collect`. Orphans by version are always safe to remove; current entries need an age
  or size policy.
- The copies are whole private genomes. Deleting a source under `/data/genomes` leaves its copy in the
  cache, so eviction is also how a removed genome actually goes away.
Options, not decided: sweep stale-version entries on each load; an explicit `clear_cache()` in the
API (and in the CLI once it exists); a size cap with least-recently-used eviction.

**Shipped 2026-10-22** (the lead's outline, 2026-10-22). Rules in docs/SCHEMA.md ("The cache under the
lazy frames"); code in `just_vcf/cache.py`.

1. **The index.** Every entry has `<name>.json` beside it: kind (`rewrite_copy`, `frames_spill`,
   `rejoin_spill`, `resolve_spill`, `vrs_spill`, `normalize_spill`), version keys, the root source's
   sha256 and resolved path, `facet_id` and `parent_facet_id`, size, `created` and `last_used`
   (ISO-8601 UTC). A derived spill takes its root source from the facet row, which every derived step
   carries down (`source_sha256`, `source_path`), so `rejoin_split`'s spill is no longer cut off from
   its file.
2. **Stale versions are swept** by the step that owns the kind, before it writes, with the bytes freed
   logged. An entry from before the index is judged by its name: a frames name carries
   `SCHEMA_VERSION` (and the resolve or mint version); a `vcf/` key hashes its version, so
   `REWRITE_VERSION` went to 7 with the index and a copy without a manifest is stale by construction.
3. **`clear_cache(source=None, older_than=None, dry_run=False)`** returns a `CacheClearReport`
   (`removed`, `being_written`, `unknown_origin`, `bytes_removed`; no source paths, so it can be shown).
   Writers hold an OS file lock (`flock`; `msvcrt` on Windows, unexercised) beside the entry, and
   `clear_cache` skips an entry whose lock is held. A waiting writer re-checks that the lock file is
   still the one at its path, since a remover unlinks it.
4. **No size cap.** Rejected: LRU under a cap. `last_used` records writes and reuses, not reads, so a
   cap could evict the files a live frame scans with nobody asking.

Decisions taken while building, each with the rejected alternative:

- The manifest sits beside the entry, not inside it: `resolve_ref`, `normalize` and `mint_vrs_ids`
  remove their spill directory before writing it, which would take a manifest or lock inside with it.
- Bump `REWRITE_VERSION` rather than keep unindexed copies until someone deletes them by hand: the
  first load of each file after the upgrade rewrites its copy once, and in exchange no whole-genome
  copy stays behind unattributed.
- `source` resolves as: an existing file is hashed and matches by sha256 or by recorded path; a
  64-character hex string that is no file is the sha256; any other path matches the recorded path (a
  deleted file). Rejected: sha256 only, since the person who deleted a genome knows its path, not its
  digest.
- `older_than` reads `last_used`, not `created`: a copy reused every day is not old.
- `clear_cache()` with neither filter clears every indexed entry, with `dry_run` as the valve.
  Rejected: refusing without a filter, which would make clearing the cache take
  `older_than=timedelta(0)`.
- The manifest is written when the lock is taken as well as when the write ends, so an entry whose
  writer died still names its source and can be cleared by it.

Measured 2026-10-22 on three PGP-HMS VCFs (one that needs a rewrite copy) in a scratch cache under the
builder's worktree: 4 entries, 48,099,333 bytes (3 load spills, 1 copy). A copy of one spill under an
older schema name, without a manifest, 34,780,557 bytes, was swept by the next `load`.
`clear_cache(source)` on the file with the copy removed its 2 entries, 10,202,328 bytes, dry run and
real run agreeing; `older_than=timedelta(days=1)` removed nothing; `clear_cache()` removed the last 2.

Open: the derived steps still remove and rewrite their spill in place, so running one twice on the
same facet breaks the frame the first run returned. That predates RM268 and is not changed here.
Closed later the same day: a derived spill is now one generation per content key (docs/SCHEMA.md,
"The cache under the lazy frames"). `liftover`'s spill and `load`'s own followed the same day, and the
Complete Genomics and key=value loaders' working copies came under the index (`work_copy`).
Amended 2026-10-23 (the lead's decision, after two sessions at two `SCHEMA_VERSION`s on one cache dir
broke the older one's live frame): "orphans by version are always safe to remove" was wrong while an
older install still runs. The sweep now keeps an older entry used within `JUST_VCF_CACHE_GRACE_DAYS`
(7 days) or whose lock is held (docs/SCHEMA.md, "The cache under the lazy frames").

## RM270 — Pre-split multi-allelic input
Severity: high · Status: shipped 2026-10-19: B, the flags (schema 0.0.4), and D, `rejoin_split`; C not built, the person chose D (desk #45) · Owner: lead
Motivating report: S2 (just-dna-lite, 2026-10-18). Many VCFs arrive already split one row per ALT, in
the `bcftools norm -m-` convention, and their headers do not say so. In a split row the `0` of a
genotype can stand for "another ALT", not REF: a `1/2` at `A>G,T` becomes `1/0` at `A>G` and `0/1` at
`A>T`, and a `1/1` becomes `1/1` plus a `0/0` row for the uncarried ALT.

Reproduced 2026-10-18 against the code, on a synthetic VCF: the loader keeps one `calls` row per record
(SCHEMA Decision 1, A), so the split rows land as written, and `gt_alleles` maps each `0` onto
`source_ref`. The split `1/2` loads as `["G","A"]` and `["A","T"]`, two calls with a reference copy the
person does not have; the uncarried ALT's `0/0` row loads as `["C","C"]`, a hom-ref call. `warnings` is
empty. The unsplit record of the same site loads as `["G","T"]`.

**Prior art** (read from source and docs, 2026-10-18). bcftools `norm -m-` writes the other ALT as `0`
by default, keeping GT slots, and `.` with `--multi-overlaps .` (1.17+); its `--old-rec-tag` INFO
(1.12+) is opt-in. Hail's `split_multi_hts` downcodes to `0` and sorts unphased calls, so its split
`1/2` is `0/1` + `0/1`, and its `a_index`/`was_split` are row fields an exported VCF lacks. GATK
`LeftAlignAndTrimVariants --split-multi-allelics` writes `0`, except that every sample becomes `./.` when
any sample is `1/2`. vt `decompose`, Glow and vcflib `vcfbreakmulti` write `.`, and vt and Glow add INFO
`OLD_MULTIALLELIC`. The VCF spec says nothing about split records. `bcftools norm -m+` re-joins slot by
slot (`1/0` + `0/1` gives `1/2`). Rows written with `.` already load as half-calls and are safe.
**Detection**, three signals per `pos` within a contig, reported separately and never folded into one
flag: a **marker** (INFO `OLD_MULTIALLELIC`, or a value of the `--old-rec-tag` shape
`CHROM|POS|REF|ALT|IDX`); the **slot pattern** (two or more non-reference rows, each GT slot non-zero in
at most one); and an **all-zero row of any ploidy beside a non-reference row**. On the facet, a marker
is Kleene: true when seen, null otherwise, never false, because a split file can show no signal at all
(Hail's sorted output, split indels that left-alignment moved to another POS). Measured 2026-10-18 on
four unsplit private WGS VCFs (DeepVariant ×2, DRAGEN, GATK HaplotypeCaller), 22.2 million calls: no
signal fired. Only the DRAGEN file had positions with two records (10), none matching. The rate on a
real split file is not measured (no bcftools here); a synthetic split VCF is caught at both its sites.
The two unsplit DeepVariant gVCFs gave no signal either: no two call rows share a position once their
reference blocks go to `blocks`, which never take part.
**What the frame says about a `0` it cannot place.** No option changes `gt`, the row grain, or
`source_gt` where it is kept (null on VCF 4.4+, P4). Not decided:

| | What the frame says | Legality | Cost |
|---|---|---|---|
| A. Warn only | a warning per signal, with a count | patch | every flagged row stays wrong for a reader that skips warnings |
| B. A + flags | `facets.split_marker` (Kleene) and a nullable row column `split_signal` naming the signal | minor | values stay wrong, but every flagged row can be found |
| C. B + slot-aware withhold | in a flagged group, a `0` becomes null in `gt_alleles` only in a slot where another row of the group is non-zero; a slot zero in every row keeps its REF | values read today change (pre-1.0, changelog says so) | a false positive loses a true REF copy, never states a false one; amends Decision 2: `gt` and `gt_alleles` agree except where withheld, and a null means uncalled or withheld |
| D. Re-join as a derived facet | each flagged group merged into one site slot by slot, as `bcftools -m+` does (`relation = normalized`, charter 5) | minor | the most work; GT only, since bcftools subsets PL/AD to REF + one ALT; phasing across slots may be lost |
`gl`, `gp` and `ad` on a flagged row stay as written: they compare REF with one ALT and inherit the
ambiguity, and the row flag is what tells a reader so. The lead recommended B and C now and D inside
RM6 (desk #45). **Decided 2026-10-19**, the person: "4 if it can be implemented w/o bam, else 3". It
can: the re-join needs only the split rows, as `bcftools norm -m+` does; reads would only rebuild the
full likelihood vectors, which is variant calling (charter). So D is built now, GT only, beside B;
C is not built.

**RM6's own split output** must not write this convention: it writes `.` for the other ALT, as vt,
Glow, vcflib and `bcftools --multi-overlaps .` do.
Legality: detection, a warning and a new nullable field are additive (minor). Nulling `gt_alleles` for
detected rows changes the meaning of values already emitted.

RM6 carries point 3: its own split output writes `.` for the other ALT.

## RM8 — Output frame schema
Severity: high · Status: signed off 2026-09-30 as schema v0.0.1 · Owner: user decides, agent drafts
Before any per-format loader is written, draft a proposal for the one frame every loader emits, and get
the user's sign-off. The charter (docs/CHARTER.md) is still an uncommitted draft, so the schema cannot
be derived from it alone.
The proposal must settle:
- **Columns and dtypes** of the minimal shape (many formats in, one frame out), and which of them the
  extended shape (facets per assembly, caller, phasing) adds.
- **Coordinate naming.** 1-based `POS` at every public boundary; name each column for the convention it
  holds so 0-based sources (CGI, Color) cannot leak through unconverted.
- **Graded genotype evidence.** The user's words: a fuzzy scale from 0 (unknown) to PHRED-like
  (confident), probably an n-vector of probabilities or log-likelihoods per position; never a binary
  called/not-called. Say how array calls, imputed dosages (Oxford `.gen`, Genes for Good imputed),
  half-calls (`1|.`) and CGI partial no-calls (`GC?`) map onto it.
- **Absence semantics.** Where an absent site means unknown (arrays, imputed content, VCFs of array
  data) versus weak evidence of reference (whole-genome callsets); likely a per-facet property.
- **Provenance per row:** source file, format id, caller or vendor (the `source` detector in RM2),
  build as stated versus inferred.
- **GA4GH fit:** VRS allele ids as the join key (withheld when non-conformant), seqcol for assembly
  identity.
- **Multi-caller files:** PGP merges carry the caller in INFO/SF, not per sample column
  (docs/PGP_HMS.md).
Inputs: the "Contract gaps" list at the end of docs/FORMATS.md, RM2, docs/POLARS_BIO_PENDING_FIXES.md
(P1: undeclared INFO/FORMAT keys are dropped), and the charter draft's invariants.

Signed off 2026-09-30 as docs/SCHEMA.md, schema v0.0.1. The user's words: "lets keep schema as it is
now and switch to building - we'll find out if some pieces are missing in progress". Gaps found while
building the loaders are fixed in SCHEMA.md as they come up, each with a version bump.

## RM7 — PGP-HMS sample leecher
Severity: medium · Status: shipped 2026-09-28 · Owner: Claude

A script in `scripts/` that downloads consented-public 23andMe exports from
<https://my.pgp-hms.org/public_genetic_data?data_type=23andMe> into `data/input/`, so tests and
dogfooding have real array files that are allowed to be used. httpx is the dev dependency for it.

Shipped as `scripts/pgp_leech.py`.
Download links answer two ways: older uploads are served directly, newer ones redirect to an Arvados
collection page. The listing's participant cell can carry the original enrolment number
(`huF06AD0, PGP113`), which the live test caught. Rows over 200 MB are skipped by default: the
23andMe listing totals about 101 GB, and 19 of its files are multi-GB uploads.

## RM314 — Non-VCF formats that state a REF are lifted as array rows after `normalize`
**Ended:** 2026-12-12 · done in 952e379, residuals: none
**State:** building: an Opus builder on branch rm314, a per-row marker of a REF the source stated · **Owner:** lead

Severity: medium · Status: open (filed 2026-12-12 by the lead, from RM313's build). `liftover` routes a row by
whether its facet came from the VCF loader (RM313, fe6c2ba); a row of a non-VCF format that states its REF (the
Color variant set, CGI, the CASAVA, SOAPsnp and FTDNA Big Y tables) still takes the array path once `normalize`
or a lift cleared its `source_ref`. Reproduced by the builder: a Color "Homozygous" row trimmed by `normalize`
and then lifted at a swap comes out with `alts []`, where the untrimmed row gives `['G']`. A fix needs a per-row
(or per-facet) marker of "REF stated by the source" that survives `normalize`: a schema change, minor if added.
Beside it: `reference.py` (~591) reads `vcf_version is not None` as "is a VCF", so `vcf_no_meta` is forced into
assembly inference; the same marker would settle both.


## RM311 — 0.1.0 on PyPI, for just-dna-lite's swap
**Ended:** 2026-12-14 · done in v0.1.0 (a01ebd2), residuals: none; 0.1.0 on PyPI 2026-12-14 20:30 UTC, tag pushed
**State:** waits until 2026-12-16: the person uploads 0.1.0 (`uv publish dist/just_vcf-0.1.0*`, built from a01ebd2; not on PyPI at 2026-12-12 23:50 UTC), then the lead cuts v0.1.0 at a01ebd2 and closes this item · **Owner:** lead

Severity: high · Status: open (filed 2026-12-11 by triage from S5, docs/FEEDBACK.md)

just-dna-lite pins only published packages, so its swap to `just_vcf.load` (its branch build/RM15) cannot
merge until just-vcf 0.1.0 is on PyPI; the person asked that the lead prepare the release, and they publish
it themselves. The prep was decided on desk #86 (2026-10-26) and done on 2026-10-27 and 2026-11-05
(docs/MVP_READINESS.md row 22); every merge since has added its lines to the 0.1.0 section. Checked
2026-12-11: PyPI has no `just-vcf` project. What this item asks of the lead is a check that main is
ready to publish as it stands (`tests/test_package.py`, the README against what shipped since
2026-11-05, both polars majors), and one line to the person saying so. S5 also reports `load` giving the
same calls as just-dna-lite's reader on its two public genomes under polars 2.1.0 and polars-bio 0.38.0,
one minor above this lock.


## RM319 — Take the repeat unit from gtars, now that it returns one
**Ended:** 2026-12-19 · done in 4b7fecc, residuals: none
**State:** waits until 2026-12-19: the lead's session after its reset of 2026-12-19 builds it (two nights passed unbuilt: a power cut, then a usage limit); the gtars floor at 0.12.1, and `_justify`'s steps 5.b and 5.c read from `normalize_allele` · **Owner:** lead

Severity: low · Status: not started; filed by the correspondence seat (`docs/GTARS_PENDING_FIXES.md`, G1)

gtars 0.12.1 (2026-12-16) fixed G1, our https://github.com/databio/gtars/issues/282: `normalize_allele` returns
`repeat_subunit_length` beside the rolled span, None where the state is a literal, and takes `vrs_version` ("2.0", the default, or
"2.1"). So `_justify` (`src/just_vcf/vrs.py`) need not choose the state itself after rolling, and `_factors_descending` goes. `vrs_id`
could write the id too; it now requires the repeat unit as a fifth argument. Our ids are right today, so this is less code of
ours, not a fix. It costs a floor of `gtars>=0.12.1`, from 0.10.0, for every consumer. To keep: the refusal tally, and the steps taken without
reading bases (a substitution, a reference allele). It also makes RM316's choice one argument.


## RM321 — Strelka2 named as a caller
**Ended:** 2026-12-23 · done in 6700003, residuals: F37 in docs/DOGFOODING.md (GQX-only blocks and a block FILTER)
**State:** building, by a lead builder on branch rm321-strelka2 · **Owner:** lead

Severity: low · Status: built on branch `rm321-strelka2`, not merged; item 2 of the facet grid (RM320). Read on a real
Strelka2 2.9.10 germline header and its rows (galaxyproject/tools-iuc `tools/strelka/test-data/genome_test1.vcf` and
`variants_test2.vcf` at 33ac2a8, Strelka's own demo BAMs; docs/PROVENANCE.md). `caller` is `Strelka2`, `caller_version`
`2.9.10`, its call step keeps `--referenceFasta`; named only with the germline `##content` line, since Strelka 1's
somatic output writes the same `##source=strelka` with a 2.0.x version; the germline line is Strelka's from v2.7.0 (read
in its source at v2.7.0, v2.9.0, v2.9.10), and to v2.6.0 it wrote `starling`, read as Isaac Variant Caller. Checked on
those files, unchanged: blocks (`ALT .`, INFO END and the INFO flag `BLOCKAVG_min30p3a`, a `.` GT block read as
`no_call`, MIN_DP as `dp_min`), the variants VCF, whose header declares the same block keys, read with no blocks, and
FT read per sample. Every FT in both files is `PASS`; that a failing one is `;`-joined, which the loader splits, was
read in Strelka's `gvcf_locus_info.cpp` and is tested on a synthetic row only. Not done: somatic Strelka2 (no real 2.x somatic header found),
Strelka2's own phasing (FORMAT PS "Phase set identifier", the generic words), and the two gaps in F37 (blocks carry
GQX, not GQ or PL, so every Strelka2 block is ungraded; a block's FILTER is dropped), each a contract choice for the lead.

A header with `##source=strelka` gives `caller` null today; DeepVariant, Clair3 and GATK HaplotypeCaller are named.
Name Strelka2 and its version, and check its gVCF blocks and per-sample filters, on a real header: the builder finds a
public one (Illumina's Strelka repository or a public run's output; a header is data, read, never code run). The
pm's trial header was made up, so it proves nothing.


## RM320 — The library, aligner and route a caller states, on the facet
**Ended:** 2026-12-23 · done in 807c05e, residuals: none
**State:** building; on branch rm320-stated-facets, merged once 0.2.0 is cut · **Owner:** lead

Severity: medium · Status: not started; first item of 0.3.0, the facet grid (`docs/proposals/PROPOSAL_FACET_GRID.md`,
the pm's, 2026-12-23, on the person's word: "see plan for library to be able to hold such set of facets at least and do
concordance/discordance on the same reference")

One person's genome as a grid of callsets: several sequencing libraries, each aligned by several routes, each called by
several callers, all under one sample name and none stating its library or route. Two DeepVariant cells differ today only
in `source_sha256` and `source_path`. `load` takes the library (the read set), the aligner and the alignment route as the
caller states them, recorded as stated and never mixed with what a header says: a header that contradicts one is warned
about, neither chosen.

The lead's calls, listed for veto: three flat nullable `facets` columns, `stated_library`, `stated_aligner`,
`stated_route`, beside the header-read `aligner` (not a struct: every `facets` column is flat, and a struct would be the
table's only one); `stated_route` a constrained vocabulary (`frozenset` + validator, CLAUDE.md §5) seeded with `linear`,
`lifted_reads`, `graph_projected`; a lift of the reads before calling is a route, never a `liftover_to` link (that link
is a lift of the calls). Schema change, additive, with its migration step and the facet guard's table. Reopens desk #209,
which ended on its default (no alignment record) while one build meant one alignment; here one build has three.


## RM324 — consensus warns on facets that share a stated library
**Ended:** 2026-12-23 · done in 807c05e, residuals: none
**State:** building; on branch rm324-shared-library-warning over rm320-stated-facets, merged once 0.2.0 is cut · **Owner:** lead

Severity: low · Status: not started; item 4 of the facet grid

Two callers on one alignment look independent to `consensus`, which refuses only facets made from one ancestor facet.
Facets of one stated library (RM320) are not independent evidence: until a model for that exists, `consensus` warns,
naming them, grouped by library with a count (CLAUDE.md §5's aggregated warnings). A facet with no stated library is
"unknown", never "independent": the warning says how many such facets took part.


## RM326 — concordance's hint for two GRCh38 editions
**Ended:** 2026-12-23 · done in 807c05e, residuals: none
**State:** building; on branch rm326-editions-hint, merged once 0.2.0 is cut · **Owner:** lead

Severity: low · Status: not started; the pm read it, 2026-12-23

Two GRCh38 facets whose REF was read from different editions (the analysis set against Ensembl's primary assembly,
RM322) are refused with "lift one onto the other's assembly first" (`src/just_vcf/concordance.py`, the collections
branch). Their coordinates are the same, so a lift is the wrong way out: the hint says to read both facets' REF against
one collection. The refusal stays; a test pins the hint on a pair of collections that differ only in masked bases.


## RM328 — Liftover in a `conversions` extra, starting from pyliftover
**Ended:** 2026-12-23 · done in 807c05e, residuals: RM336
**State:** building; on branch rm328-conversions-liftover, merged once 0.2.0 is cut · **Owner:** lead

Severity: medium · Status: not started; the person's decision D4 (`docs/DECISIONS.md`, 2026-12-23), worked out in
`docs/proposals/PROPOSAL_FACET_GRID.md`, "Liftover, and the reference it reads". Amends RM6 and desk #160's default

1. A `conversions` extra naming pyliftover, its import guarded (CLAUDE.md §5); it replaces the unused `[liftover]`
   extra, a packaging change the changelog names.
2. Positions come from pyliftover. A position with several targets, or none, stays behind with its counted reason,
   never one of them picked (charter 8).
3. REF is read on the target from the local gtars refget store (charter 10), a swap re-indexes the genotype, and a lifted
   row whose REF fits no allele stays behind. Never a seqrepo over REST: each lookup would send a position of a person's
   genome off the machine (`docs/TRUST.md`). A local seqrepo may be a second source later.
4. Its test is agreement with the shipped `liftover` and `lift_positions`, row by row and reason by reason, on public
   data and the chains the suite already uses. The shipped ones stay in the core, under their names, until it passes:
   0.2.0 and what just-prs was promised (`lift_positions`) do not change. When they leave is not decided (D4).

The lead's calls, listed for veto: the extra's entry point is a new name beside `liftover`, so both run side by side for
the comparison; the REF read, the swap and the reasons are the shipped code's, shared, not written twice. Sized at about
a day of a builder's time.


## RM335 — liftover's genotype for an indel whose repeat differs between assemblies
**Ended:** 2026-12-23 · done in v0.2.1 (39d9c00), on main in b64ccd4, residuals: RM336, RM337
**State:** urgent; building on branch rm335-liftover-repeats from v0.2.0, released as 0.2.1 · **Owner:** lead

Severity: high · Status: not started; the pm's finding (`docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` § 5), named as a known
fault in 0.2.0's change notes, in 0.1.0 as well

1. Source run `TTTT`, target `TTTTT`, a person `G>GT` 1/1 (five Ts on both copies): `liftover` lifts it unswapped as
   `G>GT` 1/1 with no reason, which spells six; it should match the target's spelling of the same haplotype, or stay
   behind with a reason where that cannot be told (charter 8). Measured by the pm's survey on public GIAB HG002, chr21 and
   chr22, GRCh37 to GRCh38: 203 such rows lifted; none of the 198 inside GIAB's confident regions is in its GRCh38
   benchmark, where 14,555 of the other 14,561 lifted indels are. The test: the pm's case, and the HG002 counts as an
   opt-in check.
2. A lifted `ref` block still says reference over a base where the two assemblies differ: that base leaves the block, or
   the block is split there, with a counted reason.

RM328's agreement test would pass with both faults in both parts: it takes these cases too.


## RM329 — A deletion read against another facet's block at its first base only
**Ended:** 2026-12-23 · done in b64ccd4, residuals: RM339
**State:** building; on branch rm329-deletion-span · **Owner:** lead

Severity: medium · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 1.1; goes before RM323, which would publish it

Facet A calls `ACGTA>A`; facet B has a `ref` block over the first two bases and `./.`, or nothing, over the rest. `consensus`
counts B as contradicting the deletion, and `concordance` labels B's silence `ref_block`, which the atlas counts as compared.
`query` reads the whole span and answers unknown (the pm checked it on made-up gVCFs). docs/SCHEMA.md "One-sided alleles"
says "over the position"; its reason (a caller that called the base looked for an insertion there) does not cover a
deletion's later bases. The lead's call, listed for veto: for a deletion or an MNV, a no-call or uncovered base anywhere in
the REF span withholds `ref_block` (unknown, charter 9); insertions stay as they are. It changes a written rule and values
in both results, so SCHEMA.md's rule, `CONSENSUS_VERSION` and the concordance cache key move with it, and
docs/METHOD_ATLAS.md says which counts predate it. How often it happens on real files is RM322's to measure.


## RM330 — consensus compares contigs, as concordance does
**Ended:** 2026-12-23 · done in b64ccd4, residuals: none
**State:** building; on branch rm330-consensus-contigs · **Owner:** lead

Severity: medium · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 1.2; goes before RM323

`consensus` refuses facets whose collection digests differ (`consensus.py`, the collections check); `concordance` compares
contig by contig. Two GRCh38 editions with the same primary chromosomes are refused by one and read by the other (the pm's
survey: all 78 edition pairs refused, 30 of them with equal primaries). The same contig check in both, shared, not written
twice; RM326's hint goes with it.


## RM331 — A header's `assembly=` tag fills `reference`
**Ended:** 2026-12-24 · done in c8fe7af, residuals: RM340
**State:** building; on branch rm331-assembly-tag · **Owner:** lead

Severity: low · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 2.3 (survey, not checked here)

GIAB's HG002 header names the no-alt analysis set in a `##contig` line's `assembly=` tag, and the facet's `reference` came
back null. Where `##reference` is absent and every contig line agrees on one `assembly=`, it fills `reference`, recorded as
read from the header; disagreeing tags leave it null with a counted warning. The facet guard's table moves with it.


## RM333 — Consumer-table faults
**Ended:** 2026-12-24 · done in c8fe7af, residuals: RM341
**State:** building; on branch rm333-consumer-tables · **Owner:** lead

Severity: low · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 3; quick, not waiting for RM325

1. The rsid-table loader keeps a call on chromosome `0` with no warning; `loaders/table.py` drops and counts it. The same
   rule in both (checked by the pm).
2. Ids joined with `;` stay one string, `["rs3;rs9"]`, so a lookup by either misses the row; SelfDecode's own format note
   says it joins them so. Split into the list (checked by the pm, on a 23andMe-shaped file).
3. A Final Report with one plus-strand allele per column is refused, and the message says the alleles would have to come
   from the manifest, though they are in the file (survey). The pm's reading: one changed condition in `_single_site`.


## RM332 — A facet called on a masked GRCh38 edition reads its masked spans as no-call
**Ended:** 2026-12-24 · done in df93e57, residuals: RM342, RM343
**State:** building; on branch rm332-masked-spans · **Owner:** lead

Severity: medium · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 2.1 and 2.2 (survey, on made-up files)

A plain whole-genome VCF called on a hard-masked reference (the no-alt analysis set, hs38DH, Ensembl 100 to 109's chrY
PARs) reads as `reference` inside the mask, where its caller saw `N`: it should read unknown. Once a facet's reference is
known to be masked (RM331, or the store's collection), its masked spans are `no_call`, from NCBI's own list of the 49
spans, shipped as a small table with its source in docs/PROVENANCE.md. Also: the store records which edition (and Ensembl
release) a collection came from, and RM322's trial notes say to read a grid against an unmasked edition (Ensembl 110 or
later, GENCODE, UCSC hg38). What real gVCFs write there is RM322's first trial.


## RM337 — liftover: an indel whose room ends at a chain's edge
**Ended:** 2026-12-24 · done in df93e57 (measured: 0 of 585,850 HG002 GRCh37 indels past a chain edge, chr1-22; an opt-in test keeps the count), residuals: none
**State:** building; measured genome-wide, none found, branch rm337-chain-edge merges with RM339 · **Owner:** lead

Severity: medium · Status: not started; RM335's residual (docs/SCHEMA.md, "Lifting", step 2c, its "Not changed" bullet)

RM335 compares each allele's haplotype with the target's sequence only where a gap of one chain shares the row's room.
An indel whose room ends at a chain's edge (unaligned bases after it, or another chain) meets no gap of one chain, so it
still lifts by step 2: a repeat whose length differs between the assemblies across that edge can give the genotype
RM335 fixed elsewhere. To do: count such rows on the pm's HG002 chr21/chr22 lift (GRCh37 to GRCh38) first; then compare
haplotypes over the room up to the edge, or leave the row behind with a reason where the target's side cannot be read.
The rejected route stays rejected: the target's REF is never written in as a further allele (step 2c).


## RM339 — span_blocks: the grade, query, the cost
**Ended:** 2026-12-24 · done in df93e57, residuals: RM344
**State:** building; on branch rm339-span-grade · **Owner:** lead

Severity: low · Status: not started; RM329's residuals

1. Where several blocks tile a deletion's REF span, `concordance` and `consensus` read every base's kind (RM329) but still
   take the grade (GQ, GL) from the block over the first base. The weakest block over the span should grade it, or the
   difference be stated in docs/SCHEMA.md.
2. `query` reads a REF span with its own code; `intervals.span_blocks` now does the same for the other two. One rule,
   one place: rewire `query` onto it, with its tests unchanged.
3. `span_blocks`'s cost on a real whole-genome gVCF is unmeasured: time and memory of a `concordance` run before and
   after RM329 on a public HG002 pair.


## RM336 — The pyliftover lift's gaps
**Ended:** 2026-12-24 · done in f7c8ccc, residuals: RM349
**State:** building; built on branch rm336-pyliftover-gaps (1, 2, 5 closed), merges with RM340 and RM341; the speed difference is desk #994 · **Owner:** lead

Severity: medium · Status: not started; RM328's residuals (D4: the shipped `liftover` and `lift_positions` leave the core
only once the extra gives the same answers on the same tests)

`liftover_pyliftover` agrees with `liftover` row by row on SNVs, indels, swaps, SVs and breakends, and `lift_positions_pyliftover`
on 20,000 random positions through four UCSC chains, but: (1) it lifts no gVCF blocks (`blocks_not_lifted`), where `liftover`
cuts them at the chain; (2) a REF span crossing a gap between chain blocks stays behind (`across_chain_gap`), where `liftover`
carries some across (6 of 14 synthetic cases; 1 of 7,040 rows on GRCh37 through hg19ToHg38); (3) pyliftover refuses a chain
file that gives one contig two sizes, where the core leaves that contig's rows behind; (4) positions are looked up base by
base in Python, the cost RM6 rejected: a real gVCF's blocks would be too slow so; (5) it has neither of RM335's
fixes, the haplotype comparison of step 2c and the cut of a `ref` block at a base where the assemblies differ (its two
agreement tests on those cases are xfail "RM336"). Each is closed or stated as a difference
the person accepts before the core's lift can leave.


## RM340 — `assembly=` tags the known-reference words miss
**Ended:** 2026-12-24 · done in f7c8ccc, residuals: RM345
**State:** building; built at 9b02ec2 on branch rm340-assembly-words, merges with RM341 · **Owner:** lead

Severity: low · Status: not started; RM331's residual

RM331 runs a `##contig` line's `assembly=` through the rule `##reference=` already uses (a path cut to its base name,
withheld as `<file>` unless every word is a known reference's). Some plain tags come out badly: `assembly=38` (written,
we believe, from the Broad hg38 dictionary; unchecked on a real header) and `Homo sapiens` become `<file>`, and
`GRCh38/hg38` becomes `hg38`, cut at the `/`. Read the tags real headers carry (PGP-HMS, GIAB, the sibling suites' public
genomes; counts of each distinct tag only) and widen `_known_reference`'s words, or the path cut, where they are plain
names. Also: `###contig` lines feed the build hints but not `method_chain`, as `###reference` does not.


## RM341 — Multi-id rows and the plus-strand allele pair: paths no test covers
**Ended:** 2026-12-24 · done in f7c8ccc, residuals: none
**State:** building; merged with RM336 and RM340 on branch merge-rm336-rm341, full suite running · **Owner:** lead

Severity: low · Status: not started; RM333's residuals

1. Rows now carry several ids where a table joined them with `;`. `chip.py`'s marker-overlap count and `resolve_ref`'s
   rsid lookups explode or deduplicate the list, checked only by reading the code: a test for each with a multi-id row.
2. The Final Report's `Allele1 - Plus` / `Allele2 - Plus` spelling follows the Forward/Design columns and the spec's text;
   no real file with it has been seen. The opt-in real-upload test (`tests/test_load_tables.py`, `upload_formats`) picks
   only `Alleles - Plus` reports: look for a PGP-HMS upload with the pair and add it there.
3. An id holding `;` inside one name (a bracketed HGVS probe name, say) would now be split; none seen in any format here.


## RM349 — The core's liftover leaves the core
**Ended:** 2026-12-24 · canceled: D8 (305e648) keeps our liftover in the core; the extra leaves the package as RM350
**State:** blocked: desk #994 · **Owner:** lead

Severity: medium · Status: not started; RM336's follow-up and residuals (D4)

RM336 made `just_vcf.conversions`' pyliftover lift give the core's answers on every liftover test; the one difference
left, speed (row placement about 270 s per million rows against 5.5 s), is desk #994: keep pyliftover's lookup, or only
its chain parser. On the answer: move the core's `liftover` and `lift_positions` out (D4), with what the answer keeps
(`read_chain`, `_place`, `_ChainPositions`, `positions._place_contig`, about 140 lines, go if the lookup stays; the gap,
repeat and block logic travels to the extra either way), a changelog line for consumers (just-prs imports the core's
lift), and the deprecation path the person's answer implies. Also, from RM336:
1. The full-autosome opt-in agreement run (RM336's 7,040-row GRCh37 figure) needs a whole GRCh37+GRCh38 reference store;
   only chr21/22 ran.
2. `tests/test_liftover_chain.py` raises `KeyError` on a partial reference store instead of skipping.
3. Ensembl's GRCh38_to_GRCh37 chain is unchecked, both for parser equality and for contigs given two sizes.
4. Optional: trim the per-base Python around `convert_coordinate` (at most about 2× on rows).


## RM327 — method_atlas intervals when errors cluster by chromosome
**Ended:** 2026-12-24 · done in 25d09b4, residuals: RM347
**State:** building; built on branch rm327-atlas-clustering (bc4662d), merges after the RM336/RM340/RM341 batch · **Owner:** lead

Severity: low · Status: not started; the pm's proposal, 2026-12-23

`method_atlas` gives plain Wilson intervals, which treat alleles as independent. genokeeper divides its counts by the
spread between chromosomes first, since errors cluster; if ours cluster too, our intervals are too narrow. First step,
measured before any change: the same rate per chromosome on a public pair from `docs/METHOD_ATLAS.md`. genokeeper is
AGPL, so the method only, never its code (`docs/PROVENANCE.md`).


## RM334 — method_atlas's keys
**Ended:** 2026-12-24 · done in 25d09b4, residuals: RM347
**State:** building; built on branch rm327-atlas-clustering (bc4662d), merges after the RM336/RM340/RM341 batch · **Owner:** lead

Severity: low · Status: not started; the pm's `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md` (33a9e8c), 2026-12-23, § 4.2 to 4.4

1. `scripts/method_atlas.py` reuses a pair's saved counts by its place in the plan, so a changed plan in the same folder
   silently gets the old pair's counts (checked by the pm). Keep both facet ids and a digest of the regions beside the
   counts, and count again when they differ.
2. Two region sets of one name pool without a word (survey): a digest of the set and a version of the counting rules in
   the key.
3. `carried_pass` leaves out a variant the caller missed at a filtered `0/0` row (survey): it follows the documented rule,
   but the rate then reads lower than the caller's full miss rate. A count of such alleles beside it, the rule unchanged.


## RM346 — Ancestry's PCA path projects a facet on its read panel sites only, not with the unread ones mean-filled
**Ended:** 2026-12-24 · done in 25d09b4, residuals: RM348
**State:** building; built on branch rm346-restricted-projection (beba4cb), merges with RM327 and RM334 after the running batch · **Owner:** lead

Severity: high for any facet that misses panel sites (arrays, low-pass, filtered VCFs) · Status: not started

Reported as S11 by just-dna-lite (2026-12-23, public panels only): on `hgdp_1kg` with real HGDP and 1000 Genomes people
held out in 5 folds, `infer_ancestry`'s projection (`_projection.project_samples`, an unread site set to the panel mean)
gives exact-population accuracy 0.80, 0.53, 0.23 and 0.12 at 0, 20, 40 and 60 % of sites removed at random; our own
`pca.project_restricted` with the read sites as `keep` gives 0.79, 0.78 and 0.77 (broad group 0.61 against 0.993 at 60 %).
At 20 %, well above `DEFAULT_COVERAGE_FLOOR` (0.2), a quarter of people change population. A synthetic panel here (6
populations, 4,000 sites, seed 7) shows the same direction only past 40 %: 0.95 against 1.00 at 60 % missing, so it is too
easily separated to stand as the test.

The change: `infer_ancestry` projects with `project_restricted(model.pca, w, used)` (`used = dosage != DEFAULT_MISSING`),
and `chromosome_jackknife` keeps `used & (chroms != chrom)` instead of every site off the chromosome. Results change, no
shape does: a patch, said in the changelog. The `DEFAULT_COVERAGE_FLOOR` docstring then stops describing a pull toward the
centre; whether the floor itself stays at 0.2 is read again on the measured curve. A test needs a control that fails: the
same people with sites removed, placed as without, on a panel (opt-in, `JUST_VCF_ANCESTRY_DIR`) and on a synthetic one hard
enough that mean-fill fails it. just-dna-lite offers its scripts (their lead's local 1d7447f, `project_restricted` in
`scripts/ancestry/real_genotypes.py`) through our secretary; read, never run (`docs/TRUST.md`).


## RM350 — The `conversions` extra leaves the package; pyliftover becomes a test oracle
**Ended:** 2026-12-24 · done in 4731f7c, residuals: none
**State:** building; merged on branch merge-rm350 (8c657c5), full suite running · **Owner:** lead

Severity: medium (before 0.3.0 ships) · Status: not started; D8, the person 2026-12-24

D8 keeps `liftover` and `lift_positions` in the core. The `conversions` extra and `just_vcf.conversions`, never released,
leave the package: their code moves beside the tests as the second opinion on our positions, pyliftover goes to the `dev`
dependency group (one group, no `bench`), and the agreement tests (RM328, RM336) stay in the ordinary suite. CLAUDE.md §4
and §5, docs/SCHEMA.md, docs/PROVENANCE.md and the CHANGELOG's Unreleased lines that announced the extra say so; `uv lock`
regenerated in the same commit.


## RM322 — Trials for the grid: about ten public whole-genome gVCFs of one person
**Ended:** 2026-12-24 · done in 964ad29 (docs/GRID_TRIALS.md), residuals: F39, F40, F41, F42, F43
**State:** building; rerun of the trials after the /data reformat, branch rm322-grid-trials · **Owner:** lead

Severity: medium · Status: not started; gates RM323's design

Before the N-way comparison is designed: time, memory and disk to load and compare about ten whole-genome gVCFs of one
person from public data only (GIAB's HG002 callsets from several callers are the first place to look), and whether each
caller's reference matches the store's collection contig by contig. The pm counted it from refbook's published catalogue
(v0.2.0) on 2026-12-23, unchecked here: against the no-alt GRCh38 analysis set, 18 of 25 primary contigs differ from
Ensembl's primary assembly, 15 by 99 IUPAC codes written as `N` and three more (chr5, 14, 19) by hard masks; the masks
cover 14,245,431 bases on chr5, 14, 19, 21, 22 and Y, and hs38DH has the same. `concordance` refuses two collections
whose primary contigs differ (its hint is RM326). Data goes on the cache disk (`/data/just-dna-cache`), sized before any
download, never under `/sources`.

The first trial, the pm's question: a gVCF called on the analysis set is silent in the masked regions because its caller
saw `N` there. Do `absence` and `reference_support` read that silence as reference? Untested.


## RM351 — liftover: a base in a one-base chain gap on both sides reads as aligned
**Ended:** 2026-12-24 · done in 3fe3edc, residuals: RM356
**State:** building; merged on branch merge-rm351 (49c9631), full suite running · **Owner:** lead

Severity: medium (for 0.3.0) · Status: not started; the pm's docs/proposals/PROPOSAL_LIFTOVER_RECOVERY.md, item 2 (D8)

A single-base row, or a gVCF block's base, in a gap of exactly one base on both sides of a chain is left behind today
(`no_chain_block`); bcftools `+liftover` lifts it (`--max-snp-gap 1`). On HG002 chr21/22 through hg19ToHg38, 69 of 69 called
sites and 58 of 58 reference sites there agree with GIAB's GRCh38 benchmark. Read such a base as aligned, looked up per
base, and compare REF as on any row (a swap where the target's base is an ALT); never by merging the chain's blocks, which
would change which indels meet a gap (SCHEMA steps 2b, 2c). Longer equal gaps stay unlifted (3 of 4 reference sites there
disagree): they are the test's control. `lift_positions` keeps `chain_gap`. The pyliftover agreement tests expect these
bases as ours alone. `LIFT_VERSION` bumps; the changelog says values change. Size: a builder's half day, plus the opt-in
HG002 count.


## RM357 — PLINK's contig codes 23 to 26 rewrite a VCF's own contigs 23 to 26 as X, Y, XY and MT
**Ended:** 2026-12-24 · done in 927f6d3, residuals: RM364
**State:** building; built on branch rm357-plink-codes-scoped (9f8f26f), merging with RM358, RM359 and RM323 · **Owner:** lead

Severity: high for any file with 23 or more autosomes (every non-human VCF), none for a human one · Status: not started

Reported as S13 item 1 by just-dna-lite (2026-12-24): a VCF declaring contigs 1 to 38 and X, and a real cow VCF, load with
contig 23's calls on X, 24's on Y, 25's on XY and 26's on MT, silently. Read against main: `schema.CONTIG_ALIASES` holds
PLINK's array codes (`"23": "X"` to `"26": "MT"`) beside the spellings, and every reader that canonicalises a contig name
applies the whole table (`canonical_chrom_expr`, `site_genotypes`, `breakends`, `coverage`), so the codes reach VCF, BAM and
coverage reads too. The codes belong to the formats that use them (PLINK's text tables, the array exports); a VCF or BAM
names its contigs in its own header. A file whose contigs then stay as written is no human file, and whatever S12's desk
question ([#995](https://github.com/fogbank-isles/desk/issues/995)) decides, it must not be read as one silently. Ships as a
patch; the changelog names S13. A test needs a VCF that declares contigs past 22 and a control that the codes still map in a
PLINK text table.


## RM358 — A loader for PLINK 2 filesets, through polars-bio's `scan_pgen`
**Ended:** 2026-12-24 · done in 927f6d3, residuals: RM360
**State:** building; built on branch rm358-pgen-loader (2b88b02), merges with RM357 and RM359 · **Owner:** lead

Severity: medium · Status: not started

Asked as S14 by just-dna-lite (2026-12-24). polars-bio reads a PLINK 2 fileset (`.pgen`, `.pvar`, `.psam`) lazily, choosing
samples, with `scan_pgen` / `read_pgen` (in the mirror at the lock's 0.37.0, `polars_bio/io.py`), so by the person's
2026-09-28 rule ("if it is here for free, let it be") a loader belongs here: one sample or several, the facet a VCF gets, and
what such a file cannot state (depth, quality, FILTER, reference blocks, often the build) said as unknown, never guessed. A
new loader is additive: a minor release. Not in this item: PLINK 1 filesets (`.bed`, `.bim`, `.fam`), which polars-bio does
not read (its `scan_bed` is the interval format); `plink2 --make-pgen` converts one losslessly, and the reporter's case for
it, AADR's present-day and ancient genotypes, is read here already from AADR's EIGENSTRAT release (`build_aadr_panel`). A
PLINK 1 reader of our own is a new item if a consumer still needs it. just-dna-lite offers public test filesets of both kinds.


## RM359 — A loader for VCF Zarr, through polars-bio's `scan_vcf_zarr`
**Ended:** 2026-12-24 · done in 927f6d3, residuals: RM362
**State:** building; built on branch rm359-vcf-zarr-loader (f133a3f), merges with RM357, RM358 and RM323 · **Owner:** lead

Severity: medium · Status: not started

Asked as S15 by just-dna-lite (2026-12-24). just-vcf writes VCF Zarr 0.4 (`write_vcf_zarr`) and reads none. polars-bio reads
it with `scan_vcf_zarr` / `read_vcf_zarr` (since 0.31, so in the lock's 0.37.0: `polars_bio/io.py` in the mirror), so by the
person's 2026-09-28 rule ("if it is here for free, let it be") the loader belongs here: the facet a VCF gets, and a round
trip through `write_vcf_zarr` as its first test, with what the store does not carry said as unknown. Additive: a minor release.


## RM323 — An N-way reading: consensus's per-facet states given out as rows
**Ended:** 2026-12-24 · done in 927f6d3, residuals: RM361
**State:** building; built on branch rm323-nway-reading (357eb4a), merges with RM357, RM358 and RM359 · **Owner:** lead

Severity: medium · Status: not started; item 3 of the facet grid

`concordance` takes two facets (39 cells are 741 runs). `consensus` already reads every facet at every stated allele
(`stated`, `site`, `ref_block`, `absence`, silent with a reason) but returns only counts. Give the reading out: one row
per allele and facet, its state (carries it, called reference, called something else, no-call, filtered, not looked at),
genotype and confidence; a summary counting agreement patterns by library, route and caller (RM320). No winner picked
(charter 8), no state folded into a boolean (charter 7). Meets indels by VRS id, as `concordance` does, not by spelling
as `consensus` does today; its test is agreement with `concordance` on every pair.

The lead's calls, listed for veto: the frame is long (allele × facet), lazy, spilled to parquet in the cache under a key
of the facets' ids and the library version, like `consensus`'s; computed on demand, never stored in the person's store.
This amends RM280's rejection of per-facet rows as a second copy of the parents' calls: here they are the answer asked
for, and not kept. Sized at about a day of a builder's time.

The pm's survey (§ 1.3 of the findings above): `consensus` already builds one row per allele and facet internally, in
seven states; RM323 publishes those rather than computing them again, each `ref_block` row with its grade (in the slice
tried, 18 % of the reference answers rated a heterozygote as likely as hom-ref).


## RM355 — liftover: a reference call over a base the assemblies differ at becomes a derived variant row
**Ended:** 2026-12-25 · done in 361d154, residuals: RM347, RM356, RM367
**State:** building; on branch rm355-derived-variant-rows · **Owner:** lead

Severity: medium (for 0.3.0) · Status: not started; D9 (the person, 2026-12-24), the pm's proposal item 1

Where a `ref` block, or a single `0/0` row with no ALT, covers a base the target assembly has otherwise, `liftover` writes a
row there: REF from the target (charter 10), ALT the source's base, the genotype the reference call implies at the block's
own ploidy, `gq` and `dp` the block's, marked as derived from it (`evidence_basis = ref_block`). A `no_call` block and
absence without a block still give nothing. On HG002 chr21/22, GRCh37 to GRCh38, 342 such sites (confident in both
benchmarks) are all variants in GIAB's GRCh38 benchmark; all are lost today. Amends RM335 (0.2.1). Three readers to fix
first: `reference_support` (`evidence.py`, about line 698) takes any row marked `ref_block` for a block;
`karyotype.measure` counts `assay` rows only; the mark must survive `write_vcf` and a reload. Uses RM351's per-base read.
Test on a public HG002 gVCF, since the proposal's count read "reference" from confident regions, not real blocks, plus a
control where the assemblies agree (no row). `LIFT_VERSION` bumps; the changelog says values change. Size: a builder's
day.


## RM352 — liftover: the target's base added as REF where it matches no allele
**Ended:** 2026-12-25 · done in 361d154, residuals: none
**State:** building; built on branch rm352-354-lift-recovery (9e6b84a), merges after RM355 · **Owner:** lead

Severity: low · Status: not started; the pm's proposal, item 3

`G>C` 0/1 on a target `A` is left behind (`ref_mismatch_after_lift`); bcftools writes `A>G,C` 1/2, the same two bases.
Rare (no SNV in the HG002 count, 27 of 378 indels in a repeat the assemblies differ in). `gl`, `gp` and `ad` stay over
`source_alleles` and `write_vcf` writes the added allele's slots as missing, so nothing is invented for it. Revisits
RM335's objection, which the proposal answers: the genotype names no allele the caller did not weigh. `LIFT_VERSION` bumps.
Size: a few hours.


## RM353 — liftover: a swapped row's dosage carried as ploidy minus dosage
**Ended:** 2026-12-25 · done in 361d154, residuals: none
**State:** building; built on branch rm352-354-lift-recovery (9e6b84a), merges after RM355 · **Owner:** lead

Severity: low · Status: not started; the pm's proposal, item 4

`DS` on a swapped row is withheld today; carry it as ploidy minus `DS` for one ALT and a known ploidy (the genotype's
length), withheld otherwise. bcftools assumes ploidy 2 where none is stated; we do not. Size: an hour.


## RM354 — liftover: a `*` allele carried beside a sequence ALT
**Ended:** 2026-12-25 · done in 361d154, residuals: none
**State:** building; built on branch rm352-354-lift-recovery (9e6b84a), merges after RM355 · **Owner:** lead

Severity: low · Status: not started; the pm's proposal, item 5

A row with `*` beside a sequence ALT is left behind (`allele_not_sequence`); carry `*` unchanged and never compare it with
the target, as bcftools does. Size: an hour.


## RM345 — `###` header keys other than `reference` and `contig` go unread
**Ended:** 2026-12-25 · done in 361d154, residuals: none
**State:** building; built on branch rm345-364-header-sources (18ce618), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM340's residual 3

RM340 reads `###reference=` and `###contig` (two Veritas files on PGP-HMS carry only those) into `facets.reference`, as
the build hints already did. `###source` and every other `###` key are still unread by the caller, vendor and step rules,
and `####` is read by nothing. Count which `###` keys the public headers carry (PGP-HMS, the Zenodo genomes, GIAB) and
read those that name a caller or a step the way their `##` form is read, or state why a `###` line is a comment there.


## RM364 — PLINK's contig codes after RM357: human VCFs PLINK wrote, an array's round trip, names given to `query`
**Ended:** 2026-12-25 · done in 361d154, residuals: RM368
**State:** building; built on branch rm345-364-header-sources (18ce618), merges in the next batch · **Owner:** lead

Severity: medium · Status: not started; RM357's residuals

1. A VCF PLINK wrote (`plink --recode vcf`, `plink2 --export vcf`) may name X, Y, XY and MT as 23 to 26 unless told
   otherwise (`--output-chr`). Since RM357 such a human VCF keeps `23` and gets the past-22 warning. Check what PLINK 1.9 and 2
   write by default (their docs; no binary is run without a TRUST.md row) and, if they write codes, apply them to a VCF whose
   `##source` names PLINK and whose header has no `##chrSet` line (the rule RM358's loader uses), with a test each way.
2. An array facet written with `contig_names=source` declares `##contig` 23 to 26 and reloads with them kept: write such a
   facet's sex contigs by name, or state the round trip's loss.
3. `query` and the other scalar callers take "23" against an array facet as contig 23, no longer X: say so in their
   docstrings, or map a coded name where the facet itself was read with the codes.
4. Site tables, CGI, key=value and Nirvana still infer a callset type with contigs past 22 (human-only formats; S13's
   other items are desk #995's scope question).


## RM325 — Consumer layouts that snps reads and sniff refuses
**Ended:** 2026-12-25 · done in 5d371ee, residuals: none
**State:** building; built on branch rm325-consumer-layouts (8fe9cb5), merges in the next batch · **Owner:** lead

Severity: medium · Status: not started; from the pm's run of `sniff` and `load` over the sample inputs of `snps` at
e5f50eb7 (its code read, not run), 2026-12-23. Table with fixture names: the private overlay's `pm/surveys` branch,
`snps-2026-12-23/REPORT.md`

Refused though the file holds everything a facet needs: 23andMe with two allele columns; FTDNA Family Finder
(`# name,chromosome,position,allele1,allele2`); tellmeGen, two forms; Mapmygenome, current and older; ADNTRO;
Diagnomics; Sano direct-to-consumer; a "PLINK" text table; CircleDNA (an exome, `A/A` genotypes). One rule may cover
several, not tried: a 4-column rsid table whose column row is not a `#` comment. Loads but loses something: WeGene's
stated build 37 is not read, and WeGene, 23Mofang, DNA.Land and MyHeritage get vendor null. Doubled tabs: `snps` repairs
them, we drop the rows with a counted warning (3 of 8 in its AncestryDNA sample).

Limit: `snps`'s samples are invented and their headers shortened, so they show layouts, not full real headers. Each
format is declared in `docs/FORMATS.md`'s grammar with a broken-shape case, and checked on a real file where PGP-HMS has
one before it ships. Whether to repair doubled tabs or keep dropping them is decided per vendor on a real file.


## RM342 — `write_vcf` writes no `##reference`: a round trip loses the edition and its masked spans
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM370
**State:** building; built on branch rm342-343-masked-editions (0825108), merges in the next batch · **Owner:** lead

Severity: medium · Status: not started; RM332's residual 1

`write_vcf` writes no `##reference` line, so a facet loaded from a masked GRCh38 edition (RM332) comes back from its own
VCF with the edition's name gone, and with it the masked spans, unless the `##contig` md5s were stated. With
`blocks=True` the spans go out as `./.` blocks and the reload reads `absence_means = blocks`, which is a different
reading of the same evidence. Write the facet's `reference` into the header (and keep `##contig` md5s where known), then
run the round trip RM332 could not: load, write, reload on a full-length GRCh38 collection in `resolve_ref`, and compare
`reference_support` and `query` answers inside the spans before and after.


## RM343 — Masked GRCh38 editions RM332 left unrecognised or unchecked
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM370
**State:** building; built on branch rm342-343-masked-editions (0825108), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM332's residuals 2–5, 7–9

1. The store records no edition: a gtars alias maps to one collection, an edition (Ensembl primary_assembly against
   toplevel) can be several. A read-only "masked contigs by md5" on `ReferenceStore` would be additive; the Ensembl
   release needs a place of its own.
2. Ensembl 100–109's chrY is caught by md5 alone, and that its md5 equals NCBI's masked chrY (`ce3e3110…`) is unchecked.
3. Editions masked further (GIAB's `maskedGRC` sets, DRAGEN-GATK's `Homo_sapiens_assembly38_masked`, DRAGEN's own hg38)
   are not recognised by name, though they hold the same 49 spans and more.
4. somalier's `--unknown` path (`somalier.py`) reads `weak_reference` silence through and never sees the spans; 0 of the
   15,289 packaged GRCh38 sites fall inside them today, so a test pins that rather than a fix.
5. The md5s derived from UCSC's 2bit copies of chr21 and chr22 differ from NCBI's `M5:`; the cause is unstated. Only
   NCBI's values ship.
6. `concordance` and `consensus` were not run on a masked facet; they read a no-call block before the absence rule, so
   they should answer unknown there. A test each.
7. `write_vcf_zarr` counts the spans among the blocks it cannot write, so its warning count grows for a masked facet:
   say so in its warning, or name the spans apart.
What real gVCFs write inside the mask (RM332's residual 6) is RM322's first trial.


## RM344 — span_blocks: tiled spans in `query.carries`, the grade's join
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM371
**State:** building; built on branch rm344-361-spans-readings (8a3182c), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM339's residuals

1. `query.carries` runs a small polars pipeline per facet for a REF span several blocks tile: about 5× the common case
   (45–49 ms), measured on a synthetic gVCF. A batch `carries`, or a shortcut where no block reaches the span, would cut it.
2. The weakest-block grade carries GL lists through the join over every block, about 25% on top of the call. Carrying a
   block row id and joining the grade after the pick should be cheaper; measure on the HG002 pair RM339 used.
3. `query` keeps its own reading where blocks overlap (a no-call block over any base answers `no_call_block`; `gq` only
   where one block covers the span alone), unlike `concordance` and `consensus`. Stated in docs/SCHEMA.md and kept:
   aligning them changes `query`'s answers. Look again if a consumer meets the difference.


## RM361 — The N-way reading after RM323
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM371
**State:** building; built on branch rm344-361-spans-readings (8a3182c), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM323's residuals

1. A facet silent at an allele is read at the least spelling any facet wrote, so adding a facet can change another's
   reading (`site` became `other_span` where DRAGEN pads REF). Read each silent facet at the allele's VRS-normalised
   span instead, or state the dependence in docs/SCHEMA.md with the HG002 count.
2. `covered` maps to state `other` whatever covers the allele, RefCall and `./.` rows included, so "called something
   else" is not always true; split it by what covers it.
3. `consensus` still meets indels by spelling where `readings` meets them by VRS id; switch it (a `CONSENSUS_VERSION`
   bump) so the two agree on real data (RM323 measured 0.7% and 1.2% differences on HG002 chr22, mostly `covered` and
   spelling).
4. Mixed minted and unminted facets meet by spelling for the unminted ones, with a warning only.
5. `readings`'s own memory on a large contig (chr1, 12 facets) is unmeasured; RM323's 6.1 GB peak on chr22 is the
   whole process's.


## RM360 — PLINK 2 filesets after RM358: real files, haploid calls, what is not read
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM369, RM372
**State:** building; built on branch rm360-362-loader-residuals (13760de), merges in the next batch · **Owner:** lead

Severity: medium · Status: not started; RM358's residuals

RM358's loader was built on filesets written byte by byte from pgenlib's headers and polars-bio's reader; no plink2-written
fileset has been read. (1) Read just-dna-lite's public PLINK 2 filesets (S14; their URLs through the correspondence seat)
and check which header control bytes plink2 writes and how it writes a haploid call. (2) If plink2 writes a haploid call
as a homozygous pair, a male's X reads diploid: `karyotype` reads `gt` length as ploidy, so a PGEN facet's ploidy must be
withheld from it, or read from the `.psam`'s SEX where stated, never inferred from pairs. (3) Not read: `.pvar` INFO (an
SV's END, per-row R2), mode 0x11 phase sets, HDS, `PAR1`/`PAR2` names, multi-allelic genotypes over a second ALT (read by
polars-bio, untested here). (4) A `.pvar` ALT of `.` makes polars-bio 0.37.0 refuse the whole fileset; the correspondence
seat files it upstream once checked against PLINK 2's spec.


## RM362 — VCF Zarr stores after RM359
**Ended:** 2026-12-25 · done in 5d371ee, residuals: RM369
**State:** building; built on branch rm360-362-loader-residuals (13760de), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM359's residuals

1. `keep_fields` is refused for a store (its extra arrays go to `dropped_fields`).
2. Zipped stores are not recognised.
3. GL/GP lists at a ploidy above 2 keep their padding as nulls, with no count to cut them to.
4. The filter-flag count loops over variants in Python, chunk by chunk; a store's stats are not cached as a VCF's are.
5. No store with samples written by another tool (bio2zarr) has been loaded; the only outside store here is sites-only.
6. The loader reads contigs and filter flags with its own reader where polars-bio returns none; it goes when polars-bio
   returns them (the correspondence seat's ledger names the upstream gaps).


## RM363 — An ancestry estimate says when the person fits none of the panel's groups
**Ended:** 2026-12-25 · done in 42c6e13, residuals: RM348, RM372
**State:** building; built on branch rm363-ancestry-no-group (c4b4fc2), default cut 1.5 provisional, merges in the next batch · **Owner:** lead

Severity: medium · Status: not started; the pm's docs/proposals/PROPOSAL_ANCESTRY_NO_GROUP.md (a reading of GenoPred, GPL-3.0:
the idea only, no code)

The PCA path always names a group: 40 Middle Eastern people of `hgdp_1kg` placed on `1000g`, which has no such group, all got
another, 16 with a vote of 0.95 or more. (1) `AncestryEstimate` gains the mean distance to the neighbours that voted and where
it falls among the panel's own people of the leading group (additive, minor). (2) A Kleene flag from it: within the panel's
range, outside it, or unknown; the group is still named. (3) `consensus` does not count a far placement as full evidence; at
least it carries the flag. The cut is made like for like, from people projected as a facet is at a like coverage, and its
default is set on held-out genotypes: the PGS Catalog's HGDP+1kGP PLINK 2 panel (`pgsc_HGDP+1kGP_v1`, about 16 GB, onto
/data/just-dna-cache), which is also RM348's first item, so the two are built together. Also the long-range LD and distance
checks on `aadr_ho`. Tests with a control that must fail (people of a held group must pass; a missing group must be flagged).
Size: a builder's day plus the download.


## RM347 — method_atlas after RM327 and RM334: indel totals, a guard on the counting rules, a real run
**Ended:** 2026-12-25 · done in 42c6e13, residuals: RM374, RM375
**State:** building; built on branch rm347-368-atlas-plink-names (f7cb6c7), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM327's and RM334's residuals

1. Rebuilt on today's lock, the atlas's indel totals come out 11 and 13 lower than the October build on its two CGI
   pairs: about 13 indels per pair that met as one pair now come out as two one-sided alleles. The likely cause is
   gtars 0.12.1's indel-state change (RM319); confirm it by rebuilding one pair on the old lock (about 1.5 hours), and
   say in docs/METHOD_ATLAS.md which counts are the right ones.
2. `COUNTING_RULES` (the counting rules' version in the atlas key, RM334) has no guard: nothing forces a bump when
   `concordance` changes what it counts. A test that pins what the rules cover, or a digest of the rule's inputs.
3. `scripts/method_atlas.py` has not been run end to end on real data since RM327 and RM334 (the GIAB region set went with
   /data's reformat): rerun the documented plan once the region files are back.


## RM368 — PLINK's contig names after RM364: `chr26` mode, a non-human file cut to 26, facets with no coded rows
**Ended:** 2026-12-25 · done in 42c6e13, residuals: RM376
**State:** building; built on branch rm347-368-atlas-plink-names (f7cb6c7), merges in the next batch · **Owner:** lead

Severity: low · Status: not started; RM364's residuals

(1) `--output-chr chr26` names (`chr23` to `chr26`) stay as written in VCFs and `.pvar` files; map them under the same rule
as the bare codes. (2) A non-human PLINK 1.9 VCF cut to contigs 1 to 26 (no `##chrSet`, which PLINK 1.9 never writes) cannot
be told from a human one; the same holds for a headerless `.pvar`/`.bim` the PLINK 2 loader reads: state it in SCHEMA, or
use contig lengths where present. (3) `query.asked_chrom` cannot tell a PLINK-read facet with no rows on a coded contig.
(4) `resolve_ref`'s header-length lookup changed for coded header contigs without a `RESOLVE_VERSION` bump: bump it or state
why not.


## RM367 — liftover: a variant recovered from a plain VCF's silence, off by default, marked as inferred
**Ended:** 2026-12-25 · done in fcca315, residuals: none (desk #1291 open, shipped under its default)
**State:** building; built on branch rm367-356-lift-silence-gaps, one follow-up running; ships under desk #1291 default (keep, off by default) · **Owner:** lead

Severity: medium · Status: not started; D13 (the person, 2026-12-24), the pm's docs/proposals/PROPOSAL_LIFTOVER_RECOVERY.md,
its last section

Where a whole-genome VCF without reference blocks is silent at a base the assemblies differ at, `liftover` writes, when the
caller asks for it, the row RM355 writes from a block: homozygous for the source's base at the contig's ploidy, with its own
evidence value beside `ref_block` (inferred from silence), no `gq` or `dp`, a grade below a block's, kept through `write_vcf`
and a reload, and never taken by `consensus` for an independent witness. Off by default: the lift then counts such sites in its
report and one warning. Only where `absence_support` reads silence as (weak) reference; arrays, exomes, panels, filtered files
and unknown silence are refused with the reason, `force` included. One base first (indels wait for RM356). Test before building:
HG002's public plain VCF from a caller, GRCh37 to GRCh38, against GIAB's GRCh38 benchmark (recovered against invented inside the
confident regions; written outside them counted apart; the same run's gVCF says which silences were no-calls), with a control
VCF missing a stretch, which must show invented rows. The figures go into the option's documentation; more than a few false in a
hundred and the question returns to the person.


## RM356 — liftover: indels, MNVs and SV ends on a one-base chain gap
**Ended:** 2026-12-25 · done in fcca315, residuals: none
**State:** building; counted on branch rm367-356-lift-silence-gaps, nothing worth building (no benchmark record reaches a case); goes out with the merge · **Owner:** lead

Severity: low · Status: not started; RM351's residuals

RM351 reads a one-base chain gap's base as aligned for single-base rows and block bases only. Still left behind: (1) an
indel anchored on the gap base (`A>AT`), which could lift with the anchor read as aligned and its other side judged as in
step 2c; (2) an MNV or deletion whose change covers a gap base (`split_across_blocks`, `gap_in_change`), where a
one-to-one substitution inside the change could be read as aligned too; (3) SV ends and breakend mates on a gap base
(`no_chain_block`, `sv_end_unlifted`). Count each on HG002 (`/data/just-dna-cache/rm351`) before building; (4) the
branch where both references write the same gap base is covered only by synthetic tests: find a confident site for it.


## RM374 — Reference store integrity: returned bases checked against their recorded md5s
**Ended:** 2026-12-25 · done in fcca315, residuals: RM375
**State:** building; built on branch rm374-store-integrity (4e5fc5a), merges in the next batch · **Owner:** lead

Severity: high (a damaged store answers REF checks wrongly and says nothing) · Status: not started; found by RM347's builder,
2026-12-25

The refget store at /data/just-dna-cache/rm327/reference returns GRCh37 chr7 with md5 9c02691b… where the store recorded
618366e9… at write time: 11,455 non-DNA letters (R, Y, U) between 111,848,154 and 143,840,544 and plain substitutions, read
back from the failing /data disk. `resolve_ref` trusts the md5 recorded at write, so the damage showed only as 47 REF
mismatches and 48 indels without a VRS id (RM347: the atlas's indel shortfall against October came from this, not gtars).
(1) A `ReferenceStore.verify()` (and a CLI command) that recomputes each sequence's md5 from the bases the store returns and
reports every mismatch by name, length and count of non-ACGTN letters; `resolve_ref` refuses, or marks unresolved, a contig
whose bases fail it (decide which, by CLAUDE.md's no-silent-fallback rule, and how often to check: every open costs a full
read). (2) Rebuild that store on /cache from a GRCh37 FASTA whose md5s match NCBI's, and point PROVENANCE and the tests that
named it there. (3) Run `verify()` over the default cache's own store (~/.cache/just-vcf → /data/just-dna-cache/just-vcf),
which the sibling apps share. (4) Recount RM327's dispersion counts (data/output/atlas_dispersion/) on the rebuilt store.


## RM373 — `load` deadlocks on polars 1.x with a small thread pool
**Ended:** 2026-12-25 · done in f216d6f, residuals: none
**State:** building; merging on merge-rm373 · **Owner:** lead

Severity: high for anyone on polars 1.x with 2 or fewer polars threads (a 2-core machine, a capped container, just-prs's
polars 1.x pin) · Status: not started; found by the merge suite under the test thread cap, 2026-12-25

`loading._spill_files` sinks calls and blocks at once through one `pl.collect_all([... sink_parquet(lazy=True), ...])`
with both staging parquets open. On polars 1.44.2 with POLARS_MAX_THREADS at 1 or 2 every process sits in a futex wait
there for good (`tests/test_callset.py::test_load_types_a_genome_vcf_...` and `::test_load_keeps_blocks_deciding_absence_
on_a_typed_gvcf` hang; 3 and 4 threads pass, polars 2.1 runs at 1). Gate it on the major as CLAUDE.md §5 does: on 1.x, sink
one after the other (or whatever ends the wait without reading the source twice where that can be avoided), and check
every other joint `collect_all` of sinks in src for the same. A test that runs a load in a subprocess with
POLARS_MAX_THREADS=1 under polars 1.44.2 and a timeout must hang on the old code and pass on the new. Ships as a patch
(0.2.x and 0.3.0); the test floor of 4 in `tests/conftest.py` then goes back to the plain share.


## RM375 — After RM374: results cached from a damaged store, the readers not checked, the dispersion recount
**Ended:** 2026-12-25 · done in a86bd4a, residuals: RM377
**State:** building; built on branch rm375-370-store-followups (509b053), merging on merge-rm375-rm370 · **Owner:** lead

Severity: medium · Status: not started; RM374's residuals

(1) A repaired store keeps its collection digest, so resolve and VRS results cached while a sequence was damaged are still
cache hits: key a cached result on the sequences' verified md5s as well, or have `verify()` name and drop the entries made
from a sequence it finds damaged (known: 6 resolve and 6 VRS entries in each of /cache/just-dna-cache/rm347/cache-new and
cache-old; the default cache's `frames/` was not counted). (2) Only `resolve_ref` checks: `liftover` reads its target
collection unchecked, `normalize`, `mint_vrs_ids` and `write_vcf` do not check again, and an array's build inference samples
bases before the check. (3) gtars 0.12.1 panics on a byte that is not UTF-8 in a raw-mode store (worked round in RM374): the
correspondence seat's for `docs/GTARS_PENDING_FIXES.md`. (4) Recount RM327's dispersion counts (`data/output/atlas_dispersion/`)
on the rebuilt store with a fresh cache, about four hours.


## RM370 — Masked editions after RM342 and RM343
**Ended:** 2026-12-25 · done in c58524d, residuals: RM377
**State:** building; built on branch rm375-370-store-followups (509b053), merging on merge-rm375-rm370 · **Owner:** lead

Severity: low · Status: not started; RM342's and RM343's residuals

(1) The opt-in round trip on a real GRCh38 collection
(`tests/test_masked_reference.py -k real_grch38`, on RM374's rebuilt store at /cache/just-dna-cache/rm374/reference; the rm327 store's GRCh37 chr7 is damaged) has not completed a run: it was stopped when /data was
saturated (2026-12-25). Run it once. (2) Ensembl releases 95–98 and 101–108 are matched to the masked chrY by Ensembl's
gzip checksums only; read their sequences. (3) Ensembl 76–78's chrY md5 (`a74384b1…`, more N than the PARs) masks nothing.
(4) GIAB's 2021 maskedGRC exclusion lists were not read. (5) The store still cannot say which edition or release a
collection is. (6) A CGA VCF with its own blocks and the spans reloads as `blocks`, since its caller line is lost on write.


## RM372 — PLINK 2 loads at scale: memory per variant, and a load restricted to a site list
**Ended:** 2026-12-25 · done in e7a1dcf, residuals: RM380
**State:** building; built on branch rm372-369-376-plink (c59d2ec), merging on merge-rm372 · **Owner:** lead

Severity: medium · Status: not started; F44 (RM363's run on the HGDP+1kGP panel, 2026-12-25)

A `pgen` load holds about 0.7 KB per variant above a 250 MB base and takes about 70 µs a variant (synthetic filesets of
100k, 400k and 1.2M variants: 320, 561 and 1,066 MB peak, 10.7, 41.3 and 84.1 s), so one person of the 84.3M-variant HGDP+1kGP
panel takes about 9.5 GB and 3.2 hours. Our plan shows no in-memory fallback, so the growth is behind the scan (polars-bio
`scan_pgen`, its DataFusion registration) or in `sink_parquet`: find which, fix what is ours, and give the correspondence
seat what is upstream's. Beside it, the capability ancestry lacks: a load restricted to a list of sites (ancestry reads
51,802 of 84M variants), through the `.pgi` index or polars-bio's own filter pushdown if it has one. Measure a person read
before and after. RM348's first item (the held-out curve) waits on this.


## RM369 — PLINK 2 filesets and VCF Zarr stores after RM360 and RM362
**Ended:** 2026-12-25 · done in e7a1dcf, residuals: RM380
**State:** building; built on branch rm372-369-376-plink (c59d2ec), merging on merge-rm372 · **Owner:** lead

Severity: low · Status: not started; RM360's and RM362's residuals

(1) No plink2-written fileset has been read (just-dna-lite was asked to host theirs; plink2 has no TRUST.md row). (2) A
`.pvar` ALT of `.` refuses the whole fileset (P29). (3) For a `pgen` facet of unknown SEX, `evidence` and `writing` still
read ploidy from `gt` length; `karyotype` withholds. (4) A male under `##chrSet` keeps pairs beside `SEX=1`. (5) MT pairs stay
pairs. (6) `.pvar` SVLEN is not read: a symbolic allele without END keeps REF's extent. (7) The multi-allelic patch fixture
covers two ALTs only. (8) A store's `keep_fields` declares a fixed Number above 1 as `.`. (9) RM362's (5) and (6): no
bio2zarr store with samples loaded; the loader's own reader of contigs and filter flags goes when polars-bio returns them.


## RM376 — PLINK residuals after RM368
**Ended:** 2026-12-25 · done in e7a1dcf, residuals: RM380
**State:** building; built on branch rm372-369-376-plink (c59d2ec), merging on merge-rm372 · **Owner:** lead

Severity: low · Status: not started; RM368's residuals and the merge's note (42c6e13)

(1) `resolve_ref` refuses a PLINK 1.9 VCF (`length_mismatch` on the autosomes) because PLINK writes a contig's length as
its last position plus one: read such a header's lengths as a lower bound where `schema.plink_numbered_vcf` holds, and check
the contigs by name and bases instead. (2) `contig_names=source` on a `--output-chr chr26` file writes `X` beside `chr1`:
write the source's own spelling for the coded contigs too. (3) Read `chrXY` (from `--output-chr chrM`) and PLINK 2's
`PAR1`/`PAR2` names in a `.pvar`. (4) A VCF PLINK wrote with no coded row still reads `23` as contig 23 in `query`, since
its facet keeps no trace of `##source`; and a `##chrSet` fileset naming no code reads `23` as X (pinned): both need a facet
field for how the codes were read (a schema bump, a store migration, a facet-guard entry): build it if the cost holds up.
(5) The merge made `HaploidRule` follow `pgen_human` (RM368) rather than `chr_set is None` (RM360), so a fileset with a
coded contig too long to be human gets no haploid X/Y rule: pin the combination with a test.


## RM378 — D17: a lifted single `0/0` record is no longer written as a derived variant
**Ended:** 2026-12-25 · done in 20928c2, residuals: none (desk #1318 open on the two rarer cases, kept under its default)
**State:** urgent; built on branch rm378-drop-single-refcall (aae8eba), merging on merge-rm378 · **Owner:** lead

Severity: high (false variants in a release) · Status: not started; D17, the person, 2026-12-25: "drop it"

RM355 turns a single `0/0` record lifted over a base the target writes differently into a derived variant; on HG002 it agrees
with GIAB at 1 of 12. Stop writing those rows: count them under their own reason in the lift's report, keep reference blocks'
derived rows (341 of 341), and decide what becomes of the RM355 merge's `ref_block` case (a `0/0` naming an ALT that gains the
target REF, 53edd08) and the older swap case (a `0/0` whose target base is its ALT becomes `1/1`) by the same evidence. Tests
fail on main first; SCHEMA "Lifting", the CHANGELOG and `tests/test_liftover_derived_hg002.py` say it. Before 0.3.0.


## RM379 — Check what just-vcf keeps on /data against stored digests (the 2026-12-24 copy from the old NTFS disk)
**Ended:** 2026-12-25 · done in ab9d4c7, residuals: RM381
**State:** building; on branch rm379-data-digests · **Owner:** lead

Severity: medium · Status: not started; october-mx/sysadmin, 2026-12-25: /data's Btrfs scrub is clean (desk #1313), so the
rm327 chr7 damage came in with the 2026-12-24 copy from the old NTFS disk, and anything else copied that day is suspect

Check, read-only, everything under /data/just-dna-cache that just-vcf or its tests read, against a digest kept apart from
the file: the GIAB downloads (rm337, rm351, rm355) against GIAB's published md5s; the refget stores by `just-vcf
verify-reference` (rm351 checked 4/4 on 2026-12-25); the chains against UCSC's md5sum.txt; RM322's 12 HG002 facets
(rm322) and the default cache's `frames/`, `pgen/` and `stats/` against their manifests' digests where the manifests keep
one (where they do not, say so: a cache entry is rebuilt by `clear_cache`, a download is fetched again). Anything damaged is
fetched again onto /cache and its paths moved in PROVENANCE and the tests. Where a manifest keeps no content digest, file
that as its own item.


## RM377 — Store and masked-edition residuals after RM375 and RM370
**Ended:** 2026-12-25 · done in 2e42d01, residuals: none (desk #1323 open on the CGA caller line, kept under its default)
**State:** building; built on branch rm377-store-residuals (4a6894f), merging on merge-rm377 · **Owner:** lead

Severity: low · Status: not started; RM375's and RM370's residuals

(1) Results cached before RM375 can no longer be found (their keys lack `read_key`) but are never swept: bump the layouts
whose keys changed so the stale-version sweep removes them, or say why `clear_cache` is enough. (2) Ensembl 76–78's chrY
(`a74384b1…`) is N over the PARs and over 78 runs (203,744 bases) inside UCSC hg38's chrY centromere entry (GJ212193.1,
10,316,945–10,544,039), nowhere else: recognise it as a second masked chrY in `masked_contigs`, with packaged spans and
provenance (measured, /cache/just-dna-cache/rm375/ensembl_78_vs_110_chrY_N_runs.txt). (3) The store records neither the
edition nor the release a FASTA came from: record a stated edition alias at `add_fasta` once something reads it. (4) A CGA
VCF written out loses its CGAPipeline caller and reloads as `blocks`: both fixes change the contract (write the caller line
beside just-vcf's own, which also turns on CGA's GL÷10 reading on reload; or a `##just_vcf_absence_means` line, which any
file could forge). Decide by which keeps a reload honest; a real fork goes to the person.


## RM382 — `write_vcf(blocks=False)` drops a whole genome's no-call spans, which reload as weak reference
**Ended:** 2026-12-25 · done in b2a5418, residuals: RM383
**State:** building; built on branch rm382-nocall-spans-on-write (3f8983a), merging on merge-rm382 · **Owner:** lead

Severity: medium (a reload says more than the caller did) · Status: not started; found by RM377's builder, 2026-12-25

A whole-genome facet written with `blocks=False` leaves out its no-call spans, so on reload their positions read as the
whole genome's weak reference where the first load read them as no call: stronger than the caller said, for any caller.
Keep the no-call spans in the written file even when reference blocks are left out (as `./.` records with `END`), or refuse
`blocks=False` on a facet that has no-call spans unless the caller asks to drop them, and say which in SCHEMA; a test writes
a whole-genome facet with one no-call span, reloads it, and must find that span unknown, failing on the current code.


## RM381 — After RM379: the chain's edition, the locations gone from /data, and content digests in manifests (F45)
**Ended:** 2026-12-25 · done in 6b4fb0a, residuals: none (vcf/ rewrites and stats/ carry no digest yet, and no CLI store verify: noted in DOGFOODING by RM381)
**State:** building; built on branch rm381-chain-digests (f6cd8fd), merging on merge-rm381 · **Owner:** lead

Severity: medium · Status: not started; RM379's residuals (docs/DATA_DIGESTS.md)

(1) UCSC replaced `hg19ToHg38.over.chain.gz` on 2026-12-15 (now 225,277 bytes, md5 `b98bdc3f…`); ours (md5 `35887f73…`,
the edition archived 2024-12-09 to 2026-02-14) is intact and every lift measurement so far (RM337, RM351, RM352, RM355,
RM367) was made on it. Record the edition in PROVENANCE beside each measurement, fetch the new edition onto /cache, diff
the two chains (blocks added, moved, removed; how many HG002 rows lift differently), and move the tests to the new one only
with the measurements rerun on it, saying which figures changed. (2) Six locations PROVENANCE and the docs name are gone
from /data (`reference/` with store, store-ncbi36, store-chm13, hg18, chm13; `liftover/`; `manifests/`; `t2t-1kgp/`;
`zenodo/`; `just-vcf/dogfood-chm13/`): refetch onto /cache what an opt-in test needs, verified against its source's digest,
and point PROVENANCE and the tests there; the rest PROVENANCE marks as not on this machine. (3) F45: neither a store's
`manifest.json` nor a cache entry's manifest keeps a digest of its own files, and a bit flip in a parquet part reads back as
changed rows with no error (176 of 200 single-bit flips in RM379's probe): add a content digest per written file, checked on
reuse at a cost that holds up (size and a fast hash, or parquet's own page CRC), with a test that flips a bit and must be
refused.


## RM380 — PLINK 2 after RM372: one parse of the `.pvar`, its zstd header, and RM369's and RM376's residuals
**Ended:** 2026-12-25 · done in 9ba490c, residuals: RM384
**State:** building; built on branch rm380-348-pgen-curve (5b05733), merging on merge-rm380 · **Owner:** lead

Severity: low · Status: not started; RM372's residuals and the correspondence seat's P34 verdict (1c0c2e8)

(1) `scan_pgen` keeps its parsed `.pvar` alive on purpose (so `pb.sql` can query the table; P34 gated, nothing to file):
read through `pb.register_pgen(path, name)` and `pb.sql` instead, which the correspondence seat measured at +134 MB against
+196 MB for `scan_pgen`'s count on 1.5M synthetic variants (polars-bio 0.38.0); measure on the HGDP+1kGP panel, one run
alone (the person, 2026-12-25: memory-heavy runs paced so they fit in RAM). (2) A site list pushed down as `chrom = c AND
start IN (...)` per contig is exact but linear per variant (P34(b), held behind desk #848): keep the join after the scan
unless a measurement says otherwise. (3) Read the `.pvar.zst` header's `##contig` lines (polars `scan_lines` reads zstd on
both majors), so HGDP facets get their assembly label. (4) RM369's (3) ploidy for a facet of unknown SEX in evidence and
writing, (4) a non-human set's PARs under `##chrSet`, (7) a three-ALT record in the test writer, (8) a VCF Zarr `keep_fields`
key with a fixed Number above 1; RM376's (1) PLINK 1.9 VCF contig lengths as lower bounds and (4) the facet field for how
codes were read, each built only where its cost holds up. (5) RM372's after-figure on one real person (HGDP00557), alone on
a quiet machine, against a whole-fileset load measured the same way.


## RM371 — Measurements RM344 and RM361 owe on real HG002 data
**Ended:** 2026-12-26 · done in 99976b1, residuals: RM385
**State:** building; on branch rm371-hg002-measurements · **Owner:** lead

Severity: low · Status: not started; RM344's and RM361's residuals (their runs stalled on /data, 2026-12-25)

On RM322's public HG002 store (/data/just-dna-cache/rm322, read-only; the script is RM361's `readings_mem.py`): (1)
`readings`'s own peak memory on chr1 over the 12 facets; (2) the block grade's cost on the HG002 pair against the plain call
(synthetic: about half on top, not the quarter RM339 measured); (3) how many alleles a repeat shift still moves under RM361's
minimal-spelling rule (left-aligning needs the contig's sequence); (4) `consensus`'s memory now that it holds VRS ids for every
row of every facet per contig.


## RM385 — Bound `readings`' memory within a contig (F46)
**Ended:** 2026-12-26 · done in 6150100, residuals: RM386
**State:** building; on branch rm385-readings-window, built, merging (full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; found by RM371 (2026-12-26)

`readings` builds each contig's frame whole before it spills it: about 1.35 KB a row, linear, so chr1 over RM322's 12 HG002
facets peaks at 28.6 GB (F46, docs/DOGFOODING.md), and a person with more facets does not fit on a 62 GB machine. Profile
first: F46's account of where the memory sits was read from the code. Then build one of its two candidates and measure both
where only running settles it: windows of positions cut where no allele's REF span or facet record crosses, or each facet's
slot written as read and joined on the sites at the end. Also judge `consensus`'s 14.1 GB on chr1 minted (11.7 GB unminted,
RM371 item 4) against the same fix. Inputs: /cache/just-dna-cache/rm371 (cut facets, scripts, figures).


## RM386 — `consensus` reads a contig in windows, and a long record no longer widens a window
**Ended:** 2026-12-26 · done in 50eeaa8, residuals: RM387
**State:** building; on branch rm386-consensus-windows, built, merging (full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; RM385's residuals (2026-12-26)

RM385 bounded `readings` by windows of positions (chr1 over RM322's 12 HG002 facets 28.97 → 1.71 GB, output identical), but
`_consensus` keeps its own whole-contig loop: 14.26 GB on chr1 minted (docs/GRID_TRIALS.md, "RM385"). (1) Move the window
helpers (`_windows`, `_blocks_in`) out of `readings.py`, which imports `consensus`, and read `_consensus` in the same windows;
its `calls` and `support` stay whole to the end, so measure what the windows bound and say it. (2) A record spanning a long
stretch (an SV with END in `calls`) makes its window as long as itself: hand such a record to each window it overlaps, for
`readings` and `consensus` alike, with a test of a long deletion across several windows. Output identical to the whole-contig
reading on RM371's cuts (/cache/just-dna-cache/rm371, RM385's scripts in /cache/just-dna-cache/rm385/scripts).


## RM387 — `consensus`'s copies from exact per-site sums, its ties broken explicitly
**Ended:** 2026-12-27 · done in 64caff6, residuals: RM388
**State:** building; on branch rm387-exact-copies, built; its merge suite waits for the person film hold (sysadmin 655330611) · **Owner:** lead

Severity: low · Status: not started; RM386's residual (2026-12-26)

`_vector_copies` sums floats with `group_by`, whose order follows the frame polars is given: RM386's windows change
`support.confidence` in the last bit (chr1: 116 of 670,859 alleles, at most 6.4e-15 relative), and threads can too. Summing
each site's own list (`list.sum`) makes the answer independent of the frame (shown on chr22: 0 cells differ across 72 slices),
but flips the copies at 29 chr22 alleles that are exact ties the group sums happened to break. Deterministic output is
load-bearing (CLAUDE.md §5): sum per site, break a tie by a stated rule (never by summation order), bump `CONSENSUS_VERSION`,
and count on RM371's chr22 and chr1 cuts how many calls the stated rule moves against main. Scripts: /cache/just-dna-cache/rm386.


## RM389 — One reference store on /cache: rm381's, rm374's copy retired after a hash match
**Ended:** 2026-12-27 · done in 21f9225, residuals: none
**State:** building; on branch rm389-one-store · **Owner:** lead

Severity: low · Status: not started; /cache at 88-97% (the pm, 2026-12-27)

RM381 copied RM374's rebuilt GRCh37/GRCh38 refget store into /cache/just-dna-cache/rm381/reference and added GRCh36 and
CHM13, so /cache holds GRCh37/38 twice (rm374/reference, 3.8 GB with its scratch). Check that every GRCh37/38 sequence
file in rm381's store matches rm374's by hash, and that the opt-in tests that name rm374's store (docs/PROVENANCE.md,
docs/DATA_DIGESTS.md, docs/METHOD_ATLAS.md) read the same on rm381's with its extra assemblies present; then repoint those
docs at rm381 and hand rm374's folder to the person as a pasteable removal line. If the extra assemblies change an opt-in
test's answer, say which and keep both. The default just-vcf cache now fills /cache too (898650b), so the room matters.


## RM388 — `consensus`'s call agrees with its own `gp`
**Ended:** 2026-12-27 · done in 97a0ce1, residuals: none
**State:** building; on branch rm388-gt-gp, built, merging (full suite on both majors) · **Owner:** lead

Severity: low · Status: not started; RM387's residual (2026-12-26)

The call `gt` is the argmax of the Float64 posterior, but `gp` is written as Float32, so a reader taking `gp`'s top (first
on a tie) disagrees with `gt` at 100 of chr22's 117,887 alleles and 44 of chr1's 670,859 on RM387's branch (172 and 277 on
main; RM371's minted HG002 cuts). Decide where the two must agree (round `gp` so its top is `gt`, or write Float64), test the
agreement over RM387's tie cases, and count against RM387 on the same cuts. Scripts: /cache/just-dna-cache/rm387.


## RM348 — Ancestry after RM346: a held-out curve, tiny panels, the opt-in test's reach
**Ended:** 2026-12-27 · done in 8982327, residuals: RM390
**State:** building; on branch rm348-heldout-rest, built, merging (full suite on both majors) · **Owner:** lead

Severity: low · Status: not started; RM346's residuals

1. RM346's curve on `hgdp_1kg` used people drawn from the panel's own factors, whose source samples the panel's SVD
   still holds (baseline 0.62 fine population, against the consumer's 0.80 on held-out people). Rerun it on held-out
   genotypes: just-dna-lite's script (their lead's 1d7447f, through the secretaries; read, never run) or the PGS
   Catalog's HGDP+1kGP release, and put the table in docs/ANCESTRY_PANELS.md.
2. A facet reading no more sites than the panel's online dimensions now goes through `project_restricted`, whose
   eigendecomposition is rank-deficient there; reachable only on a panel of about 200 sites or fewer at the 0.2 floor.
   Gate it with a stated reason, or show the answer stays meaningful.
3. The opt-in panel test's thresholds were measured on `hgdp_1kg` and `1000g` only, and the test loops over every PCA
   panel in the directory (`aadr_ho` unmeasured); it takes about 30 minutes under load. `restricted_sums`'s
   smaller-side branch has no direct test of its own.


## RM391 — What just-dna-lite imports from us stays put through 0.3.0, and gets public names
**Ended:** 2026-12-28 · done in 5437421, residuals: none
**State:** building; on branch worktree-agent-afb5e91b698fad298, built, merging (full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; D21 step 1 (2026-12-27). Size: half a day.

just-dna-lite asks for `just-vcf>=0.2.2` with no upper bound, so 0.3.0 reaches it. Its shipped source imports
`ancestry.pca` (`PcaPanel`, `load_pca_panel`, `panel_paths`, `project_restricted`), `ancestry.sites` (`facet_of`,
`site_dosages`), four names of the private `ancestry._projection` (`DEFAULT_MISSING`, `ReferencePCA`, `project_samples`,
`standardize`), and outside ancestry `formats.get_spec`, `formats.spec.Family`, `schema` (`CallsetType`, `ContentFilter`),
`karyotype` (`DEPTH_REFERENCE_CHROM`, `XCopies`, `estimate`, `measure`) and `loaders.vcf.FORMATS`; its tests and scripts
add `_projection`'s `oadp`, `svd_eigcov`, `ref_aug_procrustes`, `svd_online_from_projection`, `build_reference_pca`,
plus `ancestry.pca.build_pca_panel`, `assembly.infer_assembly`, `assembly.ASSEMBLY_LENGTHS` and `bgzf.compress_block`
(read from its imports at bdbfbfd2, never its method code). (1) A test that imports exactly that list, so a refactor
that moves one fails here first. (2) Public names in `just_vcf.ancestry` (curated `__all__`) for the private ones lite
uses, the private names kept as they are beside them. (3) The private names go only in a release after lite has moved
off them, said in CHANGELOG and told to lite's pm.


## RM392 — Absent sites in an ancestry reading: our rule against just-dna-lite's, case by case
**Ended:** 2026-12-28 · done in 94ee88b, residuals: RM398, RM399, RM400
**State:** building; on branch merge-rm392, full suite running on both majors · **Owner:** lead

Severity: medium · Status: not started; D21 step 1 (2026-12-27). Size: half a day to a day.

just-dna-lite's mixtures read an absent site as reference only where its restoration rules allow, and leave out sites in
hard-to-read regions; ours is `ancestry.sites.site_dosages`. Table the two rules over every callset type and content
filter (`wgs`, `wgs` filtered to one class, `targeted`, array, gVCF blocks, unknown), from lite's `docs/ANCESTRY.md` and its
`annotation/restoration.py` and its ancestry package as they are today (D22: ported under MIT, read and copied freely). Where they
differ, charter invariants 11 and 9 decide, and the decision is written in docs/ANCESTRY_PANELS.md. The region map (sites to
leave out) becomes an optional file argument, in a documented layout; just-vcf ships none.


## RM390 — Held-out ancestry: each person's draw keyed by IID, and admixed held-out people read
**Ended:** 2026-12-29 · done in 4b0e578, residuals: RM401
**State:** building; on branch worktree-agent-a7ee66c6fea07ea83, built, merges with RM393 (one full suite on both majors) · **Owner:** lead

Severity: low · Status: not started; RM348's residuals (2026-12-27)

(1) `range` and `curve` give each person their random sites by their place in the roster, so adding people redraws
everyone and the tables in docs/ANCESTRY_PANELS.md change with no change to the code: key each draw by the IID (and the
seed), test that a person's sites stay the same when others are added. (2) HG01881 (ACB, voted AFR by all 20 neighbours)
sits at a distance ratio of 1.68 on `1000g`, a held-in person flagged at any cut below that: read more admixed held-out
people (ACB, ASW, PUR, CLM, MXL on the release's KING-cut list) one at a time, as RM348 did, before saying whether an
admixed person of a held population is flagged as a rule. Runner and queue: /cache/just-dna-cache/rm380/scripts/runner3.sh.


## RM394 — A frequency classifier and a group mixture with a block bootstrap
**Ended:** 2026-12-29 · done in 933ed10, residuals: RM403, RM404
**State:** building; built on worktree-agent-aa4376716bc8412f5, merging with RM395 (one full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; D21 step 2 (2026-12-27). Size: a day (a port since D22; two as a rewrite).

Behind `[ancestry]`, on a panel file the caller passes (RM393): (1) the likelihood of a facet's genotypes under each
group's allele frequencies, small groups shrunk, one temperature, for any set of groups (just-dna-lite's
`european_population`); (2) maximum-likelihood shares over fixed group frequencies with a block bootstrap and shares
summed over groups (its `gnomad_mixture`). Ported from lite's ancestry package with its tests (D22), onto our panel layout
(RM393) and our site reading (RM392), with a docs/PROVENANCE.md row each (path, commit, what was cut or changed). Each answers
unknown with a reason (too few sites, a panel that does not fit). Controls that must fail: the groups' labels shuffled, a
person from outside the panel. Done when the two public genomes (Zenodo 18370498, 19487816) give lite's published
results on the same panel as a check of the port (D24: matching lite is not the goal); where our rule answers otherwise,
ours stands, and the difference and its reason go in docs/ANCESTRY_PANELS.md, listed for lite.


## RM395 — An ancient-source mixture with a fit check, and a Neanderthal share by f4 ratio
**Ended:** 2026-12-29 · done in 933ed10, residuals: RM397, RM402
**State:** building; built on worktree-agent-a837c240427adb851, merges with RM394 (one full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; D21 step 3 (2026-12-27). Size: a day (a port since D22).

Behind `[ancestry]`, from AADR-derived counts: (1) least-squares shares over ancient sources with each source's sampling
noise taken off, and a fit distance that says when no mix fits (lite's `ancient_mixture`); (2) an f4 ratio with a block
jackknife and its error (its `neanderthal_share`). First check that the AADR release we read carries the archaic genomes
and an outgroup the ratio needs; if not, say which file is needed and from where. Port, controls and done-when as
RM394.


## RM398 — The region map reaches `infer_ancestry` and `prive_proportions`, and the estimate counts what it left out
**Ended:** 2026-12-29 · done in 933ed10, residuals: none
**State:** building; built on worktree-agent-afd7e96ff4f2e0382, joins the merge of RM394 and RM395 · **Owner:** lead

Severity: low · Status: not started; RM392's residual (2026-12-28). Size: two hours.

RM392 gave `site_dosages` and `read_site_genotypes` a keyword-only `exclude_regions` and `SiteDosages.n_excluded_region`.
Pass it through `infer_ancestry`, `prive_proportions` and every other public entry that reads a facet at a panel's sites,
and carry the count onto `AncestryEstimate` (an added field, default 0), so a caller sees how many panel sites the map took
away. Tests: the count equals the sites a synthetic BED covers; a map covering every site gives "too few sites", unknown.


## RM400 — An SNV-only facet's silence read at a panel's sites: the estimate says so
**Ended:** 2026-12-29 · done in 933ed10, residuals: none
**State:** building; built on worktree-agent-afd7e96ff4f2e0382, joins the merge of RM394 and RM395 · **Owner:** lead

Severity: low · Status: not started; RM392's residual (2026-12-28). Size: two hours.

`site_genotypes` reads an SNV-only facet's silence as reference at a panel's SNV sites with
`absence_is_reference(facet, "snv", force=True)` (its module docstring): the class is one the filter kept, so the
2026-10-22 ruling's "absence reads as reference only for those" holds, but the ruling also wanted a caveat ("can't be treated
same as WGS anymore, or it can, but with a caveat that ref restoration is additionally gated (needs force)"), and a panel
read passes the gate itself with no word to the caller. Check whether an ancestry estimate already carries that caveat; if
not, add one (an added field or warning reason naming the filtered facet), the reading itself unchanged. Test on a
synthetic `snv_only` facet.


## RM402 — Counts panels built from the real sources, HGDP+1kGP and AADR
**Ended:** 2026-12-29 · done in 2c596d6, residuals: none
**State:** building; built on worktree-agent-ae0cb06427c6e4d68, merges with RM396 and RM404 (one full suite on both majors) · **Owner:** lead

Severity: medium · Status: not started; RM393's residual (2026-12-28). Size: a day and a half.

RM393 brought the layout, its writer and `build_counts_panel`, tried on synthetic people only; RM394 and RM395 need real
panels to check themselves on. (1) HGDP+1kGP (on /cache, 13.2 GB `.pgen`): a reader that takes many people's genotypes at a
panel's sites at once. One person at a time costs about 1,257 CPU-seconds, so 3,330 people would take some 48 CPU-days.
(2) AADR (v66.p1 on Krypton, read by `aadr.py`): choose the source groups and mark the pseudo-haploid people, ported from
just-dna-lite (D22, a PROVENANCE row); its published numbers rest on v62, so comparing with them needs that release.
Outputs go to /cache or the root disk, never to /data, and no panel is committed or shipped: the sources' licences are
unreviewed.


## RM396 — A distance-weighted vote with a calibrated temperature, merged twin groups, and gates
**Ended:** 2026-12-30 · done in 87501b8, residuals: none
**State:** building; the vote and the gates on rm396-vote-gates, ancestry tests green on both majors; the calibration on held-out people left · **Owner:** lead

Severity: medium · Status: not started; D21 step 4 (2026-12-27). Size: a day (a port since D22).

(1) On the PCA panels: a neighbour vote weighted by distance over up to 30 axes, one temperature calibrated on held-out
people, twin populations merged into one label, and a "not close" cut beside `within_panel` (lite's `fine_population`).
(2) Gates: a function over estimates that answers yes, no or unknown with its reason (Kleene), e.g. "read as European"
before RM394's European classifier or RM395's ancient mixture answers. Which gate a page applies stays the application's.
Port and controls as RM394.

From RM395 (2026-12-28), for the gates: the ancient mixture's fit distance does not notice a child of parents from two
populations, who still gets shares; `heterozygosity_excess` in its result shows it, so a gate reads that field too.


## RM401 — How often an admixed person of a held population is flagged, and AADR's held-out draws keyed by IID
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** building · **Owner:** lead

Severity: low · Status: not started; RM390's residuals (2026-12-28). Size: half a day, plus one read at a time.

(1) Of the 13 admixed people RM390 tables (eleven newly read), only HG01881 passed the 1.3 cut, but its rougher leave-one-out measure on the panel's own
samples puts 13 of 95 ACB and 14 of 55 ASW past it, so HG01881 may stand for a minority rather than alone. Find out how far
the leave-one-out ratio agrees with a true held-out read (the 13 people read both ways), then read a few of the ACB and ASW
people it flags; write the expected share of false flags per population in docs/ANCESTRY_PANELS.md. (2) Four queued people are
unread (HG01249 PUR, HG01552 CLM, NA19727 and NA19796 MXL; MXL rests on one person):
/cache/just-dna-cache/rm390/scripts/runner.sh skips the finished ones, and its worktree path and its 03:00 stop need editing.
(3) `scripts/ancestry_aadr_held_out.py` still keys its draws by place in the roster: key them by IID as RM390 did, and re-run
the figures with 60 % of sites removed.


## RM393 — An ancestry panel file layout with its metadata and hash, agreed with just-dna-compiler
**Ended:** 2026-12-30 · done in 291619b, residuals: none
**State:** building; layout version 1 built on rm393-layout-v1, merges after rm396-calibration with one full suite; then the panels on /cache are rewritten as version 1 · **Owner:** lead

Severity: medium · Status: not started; D21 step 1 (2026-12-27). Size: a day, plus the exchange with just-dna-compiler's pm.

One documented layout for every panel the D21 estimators read: allele frequencies or counts per group per site, or PCA
loadings, with the method name, parameters, group labels, version, licence record and a content hash; a loader that
refuses a file whose hash or shape does not hold. Agreed with just-dna-compiler's pm before it is frozen, so a compiler
module (their D42) can hand over the same file. The code that builds panels from public sources (HGDP+1kGP, AADR) is
ours, so the estimators' tests run on panels we build; just-dna-lite's own derived files only in opt-in local runs, never
committed (their gnomAD and PGS Catalog licences are unreviewed).

From just-dna-compiler's pm, 2026-12-27 (zulip 655597383): their native shape is allele counts per (variant, group), AC and
AN, the frequency derived; a frequency-only panel needs counts kept at the build (lite's gnomAD AIM builder drops AN one
line before writing) or a table of its own; PCA loadings would be a new table kind keyed (variant, axis) with per-variant
mean and std; method name, parameters and group labels may ride as data; a panel's version keys on its frequency
signature, not the content signature. The reference people's coordinates are put to the person by that pm as a fork. Our layout:
AC and AN wherever the source has them, a frequency-only panel marked as such, and the reference people's PCA
coordinates a separate file, so either answer fits.

From just-dna-compiler's probe via our pm, 2026-12-28 (zulip 655602222; their docs/probes/ANCESTRY_PANEL_LAYOUTS.md):
a module is not a copy of our bytes (their grain is a row per allele and group with integer counts, ours a row per site), so
a converter sits between, its writer open; large panels (Privé's, 122M rows in their shape) stay local files, so the
loader's contract is the file, never the module; each group carries the source's spelling, a plain token and the broad group
it folds onto, read where a panel has it, else `ancestry.consensus.continental_of`, so older panels still load.
A frequency-only panel cannot run two estimators at all (pm, 2026-12-28, ba7217c): the frequency classifier shrinks a
small group toward the average by a prior worth so many alleles and the ancient mixture takes off each source's noise
f(1-f)/(n-1); both read n. The loader marks such a panel, and those two refuse it with that reason, never an assumed n.

just-dna-compiler agreed to layout version 0 as it stands on 2026-12-28 (zulip 655813352; their docs/proposals/PROPOSAL_0_16.md,
sections 2, 3 and 7): one `alt` per position, `alt` the counted allele, an empty broad group never guessed. They added people
per group and a table of fitted numbers, one finite number a row; `ref_collection` stays ours. A panel made from a module
records the module's version and `content_signature` in `sources`. Left before version 1 is frozen: RM394 and RM395 say
whether every number they fit is a single finite one (if not, their pm hears first), and the person's answer on the people's
file, due 2026-12-30. Their tables leave their 0.16 if our 0.4.0 has not taken the module reader by its cut.

