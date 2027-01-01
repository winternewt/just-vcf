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
**0.3.0 does not wait for the module**: it takes a local file in a documented layout with a hash. A module is **not** a second copy of the same
bytes, as an earlier draft of this proposal had it: just-dna-compiler stores one row per allele and group with integer counts, we store one row a
site with the groups beside it, so something converts between them, and whoever writes that is decided with the layout. Nor does every panel fit:
Privé's reference is 5.8 million sites over 21 groups, more than 122 million rows in their shape (their pm, 2026-12-28), so the local file stays the
way in for the large ones whatever the module carries.

**A panel keeps its allele counts, not only its frequencies**, wherever the source publishes them. Two of the methods read the denominator
itself: the frequency classifier shrinks a small group's counts toward the average with a prior worth so many alleles, and the ancient mixture
subtracts each source's sampling noise, f(1-f)/(n-1). On a panel of bare frequencies the first has nothing to shrink and the second has no n, so
those methods cannot run there at all; this is not a loss of precision (just-dna-compiler's pm, 2026-12-28, checked in lite's `european.py` and
`ancient.py`).

**A panel carries its own labels** (the pm's call, 2026-12-28): for each group, the source's own spelling, a plain token and the broad group it
folds onto. Today that fold is a keyword rule in our `ancestry.consensus.continental_of`, so every repository reading the same panel guesses it
again, which is the duplication D21 ends. The loader reads the panel's map where it has one and falls back to the rule, so panels built before
this still load.

**What just-dna-compiler's pm answered (2026-12-27, after a trial of theirs).** A module holding only a frequency table is refused today. Their
frequency table stores allele counts (AC and AN per group) and derives the frequency, so a panel that publishes frequencies alone does not
fit, and counts are never invented. PCA loadings would be a new table, which they would propose. Method name, parameters and group labels may
travel with a panel. The reference people's own PCA coordinates are per-person data, which their format has never carried: they put that to the
person. So our layout keeps AC and AN wherever the source has them, says when a panel has frequencies only, and keeps the coordinates in a file
of their own.

## The module shape, read 2026-12-28

just-dna-compiler's `docs/proposals/PROPOSAL_0_16.md` (sections 1 to 4) replaces what this proposal says above about their shape: a panel is now
one row per site, as in our files, with each group's counts in a list, and a second table says what each list position means. It is their
proposal, not released. For the layout of RM393:

- **Our groups table takes their column names**: `population_index`, `population` (the token), `source_label`, `ancestry` (the broad group). Then
  the converter only splits lists into columns.
- **An empty `ancestry` means the group folds onto none.** The keyword rule in `continental_of` is for a panel with no groups table at all, never for
  an empty cell in one that has it.
- **Sort the sites** by chromosome, position, `ref`, `alt` before drawing blocks: a module's signature ignores row order, so the file's order
  carries no meaning.
- **A fitted number belongs to a panel and a method together**, so it is stored with the method's name. In just-dna-lite (fab13cb3): the classifier's
  prior (60 alleles, chosen by five folds) and its temperature; the vote's temperature (0.447) and its "not close" distance (7.68, whitened units
  on 30 axes); the ancient mixture's fit cut. Our `DEFAULT_DISTANCE_CUT` (1.3, measured on `1000g`) is of the same kind. The floors on sites read are
  also tied to a panel's size, some of them chosen and not measured. Neighbours counted, block length and bootstrap draws belong to the method.

**Reading and writing a module is in 0.4.0's scope**, its first item (the pm, 2026-12-30, who sizes scopes here; proposed 2026-12-28); the rest of that
scope opens when 0.3.0 is published, and the person may still overturn this. 0.3.0 reads local files and waits for none of it.
just-dna-compiler agreed to our layout version 0 unchanged (2026-12-28), on one condition: if 0.4.0's scope has not taken the module
reader by the time they cut their 0.16, their two panel tables leave 0.16. It has, and 0.16.0 was cut with them on 2027-01-01 (701589e0 on
their `main`, `docs/INTEGRATION_0_16.md`; not on PyPI yet). So the reader waits on nothing outside this repository: it is an item of its own,
built once RM397 is on `main`.

Two rules their review added on 2026-12-30, checked against our code at 291619b:

- **`ref` and `alt` are plain bases and differ; insertions and deletions spelled in bases are legal.** Our layout version 1 is narrower: one base each
  (`allele_not_a_base`) and one row per position (`duplicate_site`). So a module may hold a panel our reader cannot store as a layout file, Privé's
  reference among them. The 0.4.0 item decides whether the layout widens or the reader refuses such a panel by name; it never drops the sites silently.
- **`correction` multiplies the placed genome's coordinate on that axis, never a centroid or a reference person's position.** That is what
  `prive._solve` does. Its further division by 2 is no part of the correction: our dosages count two alleles and the centroids' frequencies one.
Our panel builders write the two tables, from the same run as the local file. Publishing a module is not part of that, and a panel derived from
gnomAD or the PGS Catalog is published by nobody before its source's terms are read.

### The PCA half, read 2026-12-29

The person allowed published reference people in a module (just-dna-compiler's D43, on desk #1402), so section 5 of their proposal adds axes, loadings
and people. Read against layout version 0 (`ancestry/panels.py`) and the two real panels. **It fits, with two changes to our layout before it is
frozen as version 1:**

- **`source_group` on each group, optional**: the source's own broader label, verbatim, set on every group of a panel or on none, since a vote over
  a half-filled column has no meaning. `infer_ancestry` votes on the source's broad label by default; `hgdp_1kg` has six, and `MID` (157 people, 4
  populations) folds onto none of our five, so without the field a panel moved to the new layout could no longer name it. In both panels every
  population sits in one broad group, so one value a group is enough. A version 1 loader refuses unknown keys, so adding it later is a new version.
- **With reference people, each axis's loadings are of unit length over the panel's sites, and so are the people's numbers over the people**, and the
  loader refuses a panel where they are not. `project_restricted` reads them as the two factors of one decomposition; loadings on another scale, or a
  panel that lost sites or people after it was made, would be placed wrongly with nothing said, and neither text states the rule. *Measured*: the sum
  of squares is 1 within 4e-15 on all 40 axes of `1000g` and `hgdp_1kg`, loadings and people alike. A tolerance of 1e-6 is proposed (chosen, not
  measured). A panel without people (Privé's method) is not held to it.

Their rule that loadings need people or markers is stricter than ours, which also takes loadings alone; nothing we make is refused by it. A person's
row holds the singular vector and the position is that times `singular_value`, as in our `v_<axis>`. The people's order is ours to sort by id.

## How the code comes over

As a port, with its tests, under MIT (D22): the person is a co-author of just-dna-lite and has Anton Kulaga's approval. Each port gets its row in
`docs/PROVENANCE.md`. What reads texts, stores records or downloads files stays behind.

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
- The three rules of D24 hold together: the vote names the group, the distance cut says "fits none", the frequency likelihood tells close groups
  apart. Where they answer differently from just-dna-lite, ours stands and the difference is written down with its reason.
- just-dna-lite can delete its estimators and use ours, with every changed answer listed for it.

## Charter check

Invariant 9: every estimator can answer unknown, with a reason. Invariant 11: an absent site is read by the facet's type. No answer is
clinical, and a share is always "like this reference group", never a statement of where someone comes from. No conflict found.

## Open

- Licences of the derived files: just-dna-lite's own registry says those from gnomAD and the PGS Catalog panel have not been reviewed.
  They go into the module's licence record, and nothing here ships them.
- When just-dna-lite retires its copy: theirs, after 0.3.0 is on PyPI.
