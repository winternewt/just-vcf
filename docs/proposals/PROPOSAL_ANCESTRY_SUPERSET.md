# Proposal: 0.3.0 holds everything just-dna-lite's ancestry does

By the pm seat, 2026-12-27, on the person's decision D21. Filed by the lead as RM391 to RM397, about 7 builder-days. just-dna-lite read at bdbfbfd2: its documents, its
imports, its function names and part of its model registry, not its method code. Nothing was run.

## Answer

Four estimators and one more reading of the PCA panels are missing here. Add them behind the `[ancestry]` extra, on panel files the caller
passes. The panels and their metadata go to just-dna-compiler, whose D42 already says a module may carry one. just-dna-lite keeps its
pages, texts and stored records, and drops its estimators.

## What just-dna-lite has, and what we lack

| Its model | The method | Here today | To add |
|---|---|---|---|
| `superpopulation` | nearest neighbours on two panels; the call is just-prs's | `infer_ancestry`, `consensus` | nothing |
| `fine_population` | 30 axes, neighbours weighted by distance, one temperature, twin populations merged, a "not close" cut | the projection and `within_panel`; an unweighted vote on fewer axes | the weighted vote, its calibration, merged labels |
| `european_population` | likelihood of the genotypes under each group's allele frequencies, small groups shrunk, one temperature | none | a frequency classifier, for any set of groups |
| `gnomad_mixture` | maximum-likelihood shares over fixed group frequencies, block bootstrap | proportions from PCA centroids and from Privé's reference only | the mixture, its errors, and shares summed over groups |
| `ancient_mixture` | least-squares shares with each source's sampling noise taken off, a fit distance | none | the estimator and its fit check |
| `neanderthal_share` | f4 ratio with a block jackknife | none | the ratio and its error |

Two things sit under all of them:

- **Absent sites.** Its mixtures read an absent site as reference only where its restoration rules allow, and leave out sites in hard-to-read
  regions. Ours is `site_dosages`. The lead compares the two rules case by case before any estimator is built; charter 11 and 9 decide where
  they differ. The region map is a file the caller passes.
- **Gates.** The European and ancient models answer only for a genome another estimate reads as European. Here a gate is a function over
  estimates that answers yes, no or unknown with its reason. Which gate a page applies stays the application's.

Already ours and not in just-dna-lite: GRCh37 panels, AADR Human Origins, Privé's reference, the chromosome jackknife, the held-out curves. They stay,
which is what makes it a superset. Closest ancient individuals were tested there and not built, so they are not in scope.

## Who holds what

| Part | Where |
|---|---|
| Estimators, gates, the reading of a facet at a panel's sites, the code that builds panels | just-vcf |
| Panel files (allele frequencies or counts per group, loadings) with method name, parameters, group labels, version, licence record, hash | upstream: a just-dna-compiler module (its D42) |
| Texts for readers, map places, which model is the default, downloads, stored records, HTTP, pages | just-dna-lite |

**Why this line:** a module is data and never code, so an estimator cannot go upstream, and just-vcf downloads nothing and ships no panel.
just-dna-compiler plans it for its 0.16 and is still trying whether its tables can hold a panel. **0.3.0 does not wait for that**: it takes a
local file in a documented layout with a hash, and the module becomes a second way to hand over the same file. The layout is agreed with
just-dna-compiler's pm before it is frozen here.

**What just-dna-compiler's pm answered (2026-12-27, after a trial of theirs).** A module holding only a frequency table is refused today. Their
frequency table stores allele counts (AC and AN per group) and derives the frequency, so a panel that publishes frequencies alone does not
fit, and counts are never invented. PCA loadings would be a new table, which they would propose. Method name, parameters and group labels may
travel with a panel. The reference people's own PCA coordinates are per-person data, which their format has never carried: they put that to the
person. So our layout keeps AC and AN wherever the source has them, says when a panel has frequencies only, and keeps the coordinates in a file
of their own.

## How the code comes over

just-dna-lite is AGPL-3.0; just-vcf is MIT. The ancestry package there is almost wholly Anton Kulaga's by `git blame`, so it is not copied
(`CLAUDE.md`, section 3). Two routes, the person's to choose:

1. **Anton licenses the ancestry package to just-vcf under MIT.** A port with its tests. It waits on Anton's answer.
2. **Reimplement from the published methods and the documented behaviour.** Waits on no one. More work, and small differences in the
   numbers have to be explained, from its documents alone. The builder then does not open just-dna-lite's method code.

Its `annotation/restoration.py` was the exception, being the person's own work. At bdbfbfd2 `git blame` gives 345 of its 974 lines to Anton Kulaga, so
only the version at 18d28d3 is read for RM392, and later behaviour from the documents.

The default is 2, started with the parts that are the same on either route.

## Order

1. The absent-site comparison, the panel file layout, and public names for what just-dna-lite imports from us today (`load_pca_panel` and
   `panel_paths` aside, it uses `project_restricted`, `site_dosages`, `facet_of` and four names of the private `_projection`; the lead found more outside ancestry, and RM391 pins them all). It asks for
   `just-vcf>=0.2.2` with no upper bound, so 0.3.0 reaches it: none of these may move or change before it has moved off them.
2. The mixture and the frequency classifier, which share their inputs.
3. The ancient mixture and the f4 ratio, which share AADR-derived counts.
4. The weighted vote with calibration, and the gates.

## Done when

- On the two public genomes (Zenodo 18370498 and 19487816), each estimator reproduces the result just-dna-lite's `docs/ANCESTRY.md`
  publishes, on the same panel file (an opt-in local run; the suite uses panels we build), or the difference is explained in `docs/ANCESTRY_PANELS.md`.
- Its held-out accuracy tables are reproduced where the reference people are public.
- Each estimator has a control that must fail (`CLAUDE.md`, section 6): a panel with its groups shuffled, a person from outside it.
- Both polars majors pass, and `just_vcf` still imports without numpy.
- just-dna-lite can delete its estimators and give the same answers through ours.

## Charter check

Invariant 9: every estimator can answer unknown, with a reason. Invariant 11: an absent site is read by the facet's type. No answer is
clinical, and a share is always "like this reference group", never a statement of where someone comes from. No conflict found.

## Open

- The route above: the person's.
- Licences of the derived files: just-dna-lite's own registry says those from gnomAD and the PGS Catalog panel have not been reviewed.
  They go into the module's licence record, and nothing here ships them.
- When just-dna-lite retires its copy: theirs, after 0.3.0 is on PyPI.
