# Ancestry reference panels

`just_vcf.ancestry` (RM5) places a facet against a reference panel the caller passes as a local path.
Nothing is downloaded and no panel ships with the package. This page says which panels work, where
they come from and what each one assumes. Every estimate is a placement relative to the panel's
groups, with its uncertainty; none is a statement of anyone's identity.

A facet is matched to a panel only on the facet's own `assembly_label`. A facet without one, or on
an assembly the panel does not have, gets an unknown estimate (`assembly_unknown`,
`assembly_mismatch`); nothing is lifted over here.

## Privé's worldwide reference (works here, GRCh37)

Privé 2022, "Using the UK Biobank as a global reference of worldwide populations" (Bioinformatics),
as used by the bigsnpr `ancestry` vignette. Two public files on figshare:

| File | figshare | Columns |
|---|---|---|
| `ref_freqs.csv.gz` | file 31620968 | `chr, pos, a0, a1, rsid`, then the frequency of `a1` in 21 groups: `Africa (West)`, `Africa (South)`, `Africa (East)`, `Africa (North)`, `Middle East`, `Ashkenazi`, `Italy`, `Europe (South East)`, `Europe (North East)`, `Finland`, `Scandinavia`, `United Kingdom`, `Ireland`, `Europe (South West)`, `South America`, `Sri Lanka`, `Pakistan`, `Bangladesh`, `Asia (East)`, `Japan`, `Philippines` |
| `projection.csv.gz` | file 31620953 | `chr, pos, a0, a1, rsid, PC1..PC16` (the loadings) |

A copy of both is on the Krypton array under `genomes/prive/` (checked 2026-10-22 by their header
lines; just-prs's `prive.py` reads the same two files). Build once, then point
`prive_proportions` at the output directory:

```python
from pathlib import Path
from just_vcf.ancestry import build_prive_reference, prive_proportions

build_prive_reference(Path("ref_freqs.csv.gz"), Path("projection.csv.gz"), Path("panels"))
estimate = prive_proportions(loaded, Path("panels"))
```

The build joins the two files on `chr, pos, a0, a1` into `prive_reference.parquet` (5,816,590 sites,
1.4 GB, 140 s from Krypton on 2026-10-22). The method projects the genome onto the 16 PCs with the
vignette's per-PC shrinkage correction and solves for group proportions by simplex-constrained least
squares; the standard errors come from a bootstrap over 200 contiguous blocks of sites.

`a0` is the GRCh37 reference allele, which matters because an absent site in a whole-genome facet is
read as homozygous `a0`. Checked 2026-10-22 on a PGP-HMS DRAGEN 3.2.8 SNV genome (hu6ABACE, GRCh37,
3,863,397 records): where its records met the reference's positions, its REF was `a0` at 2,389,449
of 2,389,956 and `a1` at 252.

Measured the same day on PGP-HMS data (counts only):

| Facet | `absence_means` | Sites used of 5,816,590 | observed / absent as reference / unusable | Largest standard error | Time |
|---|---|---|---|---|---|
| DRAGEN SNV genome (hu6ABACE) | `weak_reference` | 5,814,017 | 2,387,383 / 3,426,634 / 2,573 | 0.016 | 13 s after an 87 s load |
| 23andMe build 37 export (hu832966) | `unknown` | 888,688 | 888,688 / 0 / 6,761 | 0.016 | 6 s |

Caveats: GRCh37 only; South America is the only American group; Middle Eastern weight has no
continental counterpart and is dropped from a consensus. The two files are data from a GPL-licensed
project's publication; just-vcf reads them and redistributes nothing.

## Reference-PCA panels in just-prs's layout

Three files per panel and assembly (`ancestry_model_<panel>_<assembly>.parquet`,
`ancestry_refpcs_<panel>_<assembly>.parquet`, `ancestry_model_<panel>_<assembly>_meta.json`), read by
`infer_ancestry(loaded, panel_dir, panel)`; `build_pca_panel` writes them from a genotype matrix. It
checks a builder's `extra_meta` (no key of its own replaced, JSON only) before writing anything, then
writes the three under temporary names and moves them into place, the meta file last, so a rebuild
that is refused or fails leaves the panel already there whole.

just-prs builds them offline with plink2 (QC, LD pruning) and numpy:

- `1000g` and `hgdp_1kg`, GRCh38, from the PGS Catalog's processed reference panels
  (`pgsc_1000G_v1`, `pgsc_HGDP+1kGP_v1`, EBI FTP). just-prs publishes them to the Hugging Face dataset
  `just-dna-seq/pgs-catalog` under `data/ancestry/` (three files each, about 18 MB a panel). A copy
  fetched from there by hand reads here unchanged (checked 2026-12-16): `1000g` has 2,575 people and 53,526
  sites, `hgdp_1kg` 3,330 and 51,802, and people drawn from the panels' own factors, 12 a group, all
  land in their own group (132 of 132). They are the worldwide panels; `aadr_ho` covers West Eurasia.
  The two consented-public whole genomes on Zenodo (records 18370498 and 19487816) read 98.6 to 99.3% of
  each panel's sites, and each is placed in the same group by both panels, with every neighbour agreeing
  and every leave-one-chromosome-out replicate too (margin 1.0, vote stability 1.0).
- `aadr_ho`, GRCh37, from AADR Human Origins present-day West Eurasians. Built here by
  `build_aadr_panel` (next section).

A panel's `ref` column has to be the assembly's reference allele: an absent site in a whole-genome
facet is read as homozygous for it.

A facet is projected on the panel sites it read alone (RM346, S11): the reference's SVD is recomputed on those
sites from the panel's stored factors and a site the facet did not read is left out of it and of the target.
Until RM346 an unread site was set to the panel's mean (FRAPOSA's projection), which pulled a facet that missed
sites toward the panel's centre in proportion to what it missed. On `hgdp_1kg` (2026-12-24; 217 people drawn
from the panel's factors, three a population, each voted with the sample they were drawn from left out, the same
people with sites removed at random):

| Sites removed | 0 | 20 % | 40 % | 60 % | 70 % | 80 % | 90 % | 95 % |
|---|---|---|---|---|---|---|---|---|
| fine population, mean at unread sites | 0.62 | 0.52 | 0.27 | 0.08 | 0.06 | 0.03 | 0.03 | 0.02 |
| fine population, sites read alone | 0.62 | 0.62 | 0.62 | 0.62 | 0.59 | 0.60 | 0.54 | 0.52 |
| broad group, mean at unread sites | 0.98 | 0.98 | 0.85 | 0.51 | 0.44 | 0.30 | 0.17 | 0.13 |
| broad group, sites read alone | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 | 0.98 |

just-dna-lite measured the same on real HGDP and 1000 Genomes genotypes held out in five folds: 0.80, 0.53, 0.23
and 0.12 at 0 to 60 % with the mean, 0.79, 0.78 and 0.77 at 20 to 60 % on the sites read. Drawn people carry
the structure of the panel's 40 stored factors and little else, which is why the fine-population baseline is
lower here. The coverage floor (`DEFAULT_COVERAGE_FLOOR`, a fifth of the panel's sites read, 80 % removed) stays
where the fine populations start to slip. `scripts/ancestry_missing_sites.py` re-derives the table (its defaults
are the run above), and prints beside it the share placed as with every site.

### Held-out people: real genotypes, not drawn ones (RM348 item 1, RM363)

Drawn people carry the panel's stored factors and nothing else, and the panel's SVD still holds the sample each
was drawn from, so neither the curve above nor a distance measured on them settles a default. Two sources of real
held-out genotypes are read here, both consented-public:

- **The PGS Catalog's HGDP+1kGP release in PLINK 2 form** (`pgsc_HGDP+1kGP_v1`, docs/PROVENANCE.md; on
  `/cache/just-dna-cache/hgdp1kgp`). The `1000g` and `hgdp_1kg` panels are built from the same project's
  genotypes, so a person of it can be read again at the panel's sites, one sample at a time through the PLINK 2
  loader restricted to the panels' 81,090 positions (`load(pgen, sample=IID, sites=...)`, RM372), by
  `scripts/ancestry_held_out.py read`. The load still decodes all 84,325,213 variants (polars-bio cannot be handed
  the sites, P34), but keeps, writes and sorts only the 112,166 rows at them. One person (HGDP00557, 2026-12-25):
  first 1,811 s of CPU and a peak of 15.8 GB, RSS plus swap; with the working sink's small row groups
  (`pgen.RESTRICTED_ROW_GROUP`, RM372) and the fileset registered once (RM380), 1,257 s of CPU and a peak of 5.4 GB
  (1,335 s of wall time at four threads), below the 9.4 GB the scan alone used to take (now 5.1 GB). A whole-fileset
  load of the same person measured the same way, alone: 2,330 s of CPU, a peak of 6.5 GB, 5,665 s of wall time on a
  busier machine. Its dosages at both panels' sites equal those RM363's whole-fileset load wrote for the same person,
  bit for bit, before and after RM380. The next person read took 1,409 s of CPU at the same peak (5.3 GB), 70 minutes
  of wall time beside other agents' runs. Each run still pays the `.pgen` and
  `.pvar.zst` hashes. Since RM380 the release's `.pvar.zst` header is read, so the facet's `assembly_label` is
  GRCh38 (inferred from its `##contig` lengths; before, it was null and `infer_ancestry` would have answered
  `assembly_unknown`); the script reads the dosages the way `infer_ancestry` reads them (`site_dosages`) and projects
  them with the functions it calls, so the numbers are the library's placement, not a second implementation. RM363's 45 people in six shards,
  on the whole-fileset load, took 3,467 to 11,730 s each; 31 of them were read so before the shards were stopped, and
  RM380 read more with the restricted load (the curve below says how many). The AADR fold is the other source.
  Note who those 45 are held out of: they are HGDP people, so they are outside `1000g`'s reference samples, but 817
  of HGDP's 819 are inside `hgdp_1kg`'s, where only the KING-cut relatives are not. A curve on `hgdp_1kg` from them
  is a curve on the panel's own people unless each is left out of the vote, as the drawn-people runs leave theirs
  out.
- **AADR's Human Origins genotypes**, which `aadr_ho` is built from: `scripts/ancestry_aadr_held_out.py` leaves
  every tenth of the individuals `build_aadr_panel` chooses out of a rebuild (2,310 people, 184,784 sites, 20
  components, the same rules) and places the 257 held out on it, beside present-day diploid people of the same
  release from outside its West Eurasia box, whose groups the panel does not hold. That read costs minutes, not
  hours.

**Measured on the AADR fold, 2026-12-25** (the fold panel: 2,310 people, 184,784 sites, 20 components, leaving out
every tenth chosen individual; 60 of the 257 held out and 60 from outside the box, evenly through the `.ind` order,
each read at every site the fold panel keeps). The ratio is `neighbour_distance_ratio`, the share of people above
each cut:

| People | n | median ratio | 90th pct | max | > 1.2 | > 1.3 | > 1.5 | > 1.8 |
|---|---|---|---|---|---|---|---|---|
| held out of the fold, whose group it holds | 60 | 0.64 | 0.76 | 0.84 | 0 | 0 | 0 | 0 |
| present-day, from outside the box | 60 | 1.05 | 5.46 | 5.66 | 0.45 | 0.42 | 0.40 | 0.35 |

**How it moves with coverage.** The same people with 60 % of the panel's sites removed at random (about 73,600 read of
184,784), under five seeds: the held-out median goes from 0.64 to between 0.66 and 0.68, the largest of them reaches 0.91,
and still not one is flagged at any cut. Of the 60 outside people 25 or 26 are past 1.3 (25 with every site) and 23 or 24
past 1.5 (24), their median between 1.00 and 1.05. Each person's sites are drawn from the seed and their genetic id since RM401
(2026-12-30); until then the draws went by place in the roster, and gave the same picture (0.66, none flagged, 26 past 1.3).
Both sides of the
ratio are read at the same sites, so the person's distance and the comparison group's grow together; that is what
the like-for-like comparison buys. Measured at 0 and 60 % removed on a 184,784-site panel only: the coverage floor
is 80 % removed, and `1000g` has 53,526 sites, so how the ratio behaves at the floor, and on a panel a third the
size, is not measured.

Not one held-out person is flagged at any cut from 1.1 up, which is the measurement the default rests on: these are
real genotypes, read at a real coverage, of people the panel's groups do hold. The people from outside the box split
in two. Those whose region the panel has nothing like are flagged far out: every Sub-Saharan African sits at 4.5 to
5.7 (the panel's nearest group is Northern Africa), and the Latin Americans at 1.75. The other 60 % are not flagged at 1.5: the East and
South-East Asians (Han, CHB, JPT, Dai, Akha, Ami, Burmese) land in Central Asia at 0.67 to 0.92, beside the panel's
own Uyghurs and Kyrgyz, where `aadr_ho`'s own Eastern Asian samples are voted too (the leave-one-out table above).
Being outside the box is geography and the flag answers distance, so the two need not agree; whether that is the
right answer for those people is the lead's to weigh.

**Drawn people on `1000g`**, before the held-out read: 217 people drawn from `hgdp_1kg`'s stored factors and placed
at the 24,234 shared sites (2026-12-25, the proposal's trial repeated through `pca.panel_fit`, each person's own
`1000g` row left in the reference). Of 78 whose population `1000g` holds, 2.6 % are past 1.5 (5.1 % past 1.3); of 12
Middle Eastern people, whose group it lacks, 11 are (the twelfth, a Druze placed EUR, sits at 1.30). Drawn people sit
at another distance than real ones (median 0.9 against the fold's 0.64), so these shares order the cuts and do not
calibrate one. The default rests on the held-out read below.

**RM348's held-out read on `1000g`: 50 people** (2026-12-27; `scripts/ancestry_held_out.py curve` and `range`, every
person read through the PLINK 2 loader at 47,623 to 48,542 of the panel's 53,526 sites). None is a `1000g`
reference sample:

- 25 HGDP people of five populations `1000g` holds under its own labels, 5 each: Yoruba (YRI), Han (CHB or CHS),
  Japanese (JPT), Tuscan (TSI), Dai (CDX). 817 of HGDP's 819 are `hgdp_1kg` reference samples, so these are held out
  of `1000g` only.
- 5 1000 Genomes people of five more populations it holds, one each: ACB, PUR, PJL, CHS, IBS. All five are on the
  release's KING-cut list (`GRCh38_HGDP+1kGP.king.cutoff.out.id`, relatives PLINK left out of both panels), the only
  people here outside both panels' reference samples (being on the list means PLINK found a relative of theirs in
  the release; whether that relative is a panel reference sample was not checked).
- 20 Middle Easterners of four populations, 5 each: Bedouin, Druze, Mozabite, Palestinian, a broad group `1000g` lacks.

31 of the 50 were read by RM363's whole-fileset load on 2026-12-25, while the fileset sat on
`/data/just-dna-cache/hgdp1kgp` (moved to `/cache` that day, every file's sha256 checked). Their dosage files here are
copies of RM363's own (equal byte for byte, which shows the copy, not a second read), and where RM363 wrote them at
the time is not recorded. One of them, HGDP00557, was read again from `/cache` by the restricted load, bit for bit the
same. The other 19 were read by the restricted load (RM372, RM380) from `/cache` alone, written to `/cache`.

**The draws changed with RM390 (2026-12-27).** Every figure below with sites removed comes from each person's own
draw, seeded by the seed and the person's IID (`_masks` in the script). Until then `range` and `curve` handed the draws
out in the roster's IID order, so reading one more person redrew everyone whose IID sorted after theirs, and these
tables moved with no change to the code: the 35-person tables of 2026-12-25 (5b05733) and RM348's own 50-person ones
(8982327) each came from draws the script no longer makes. The same 50 dosage files were re-run with the new
draws; now a person added to the roster changes no one else's row (`tests/test_ancestry_held_out_draws.py`). The
draw-free column, every site read, is unchanged.

The curve, fine population and broad group scored on the 30 held in, "as with every site" on all 50 (seed 20261225):

| Sites removed | 0 | 20 % | 40 % | 60 % | 70 % | 80 % | 90 % | 95 % |
|---|---|---|---|---|---|---|---|---|
| fine population, sites read alone | 0.87 | 0.87 | 0.83 | 0.83 | 0.80 | 0.80 | 0.73 | 0.73 |
| fine population, mean at unread sites | 0.70 | 0.40 | 0.40 | 0.27 | 0.07 | 0.07 | 0.03 | 0.03 |
| broad group, sites read alone | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| broad group, mean at unread sites | 1.00 | 0.83 | 0.80 | 0.80 | 0.27 | 0.20 | 0.03 | 0.03 |
| same fine population as with every site (50), read alone | 1.00 | 0.96 | 0.98 | 0.94 | 0.92 | 0.92 | 0.84 | 0.76 |
| same broad group as with every site (50), read alone | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 0.98 | 0.92 |

Four more seeds (1 to 4) put the fine population at 0.70 to 0.93 from 20 to 80 % removed (0.70 once, at 80 % on seed
2) and the broad group at 1.00 at every level. A share removed here is of the panel's sites, and these people read about 90 % of them
to begin with, so the coverage floor (`DEFAULT_COVERAGE_FLOOR`, a fifth of the panel read) falls at about 78 % removed:
at 80 % they read 0.175 to 0.185 of the panel, and `infer_ancestry` would answer `too_few_sites`. So the projection on
the sites read keeps every broad group to 95 % removed and the fine population at 0.77 to 0.93 from 20 to 70 % removed
over the five draws, against its baseline of 0.87 (0.70 to 0.87 at 80 %, under the floor); the curve supports keeping
the floor where it is. The baseline agrees with just-dna-lite's five-fold held-out run (0.80 at
0 %, 0.77 to 0.79 to 60 %). The four misplaced with every site read are voted a neighbouring population (three
Yoruba as ESN, one Han as KHV).

The distance ratio (`range`; `neighbour_distance_ratio`, the cut's quantity). At every site read it does not depend
on the draw:

| With every site read | n | lowest | median | highest | above 1.3 | above 1.5 |
|---|---|---|---|---|---|---|
| held in, HGDP | 25 | 0.23 | 0.50 | 1.04 | 0 | 0 |
| held in, 1000 Genomes | 5 | 0.43 | 0.87 | 1.68 | 1 | 1 |
| Middle East | 20 | 1.67 | 2.26 | 3.04 | 20 | 20 |

The held-in person past both cuts is HG01881, an ACB person voted AFR by all 20 neighbours, at 1.68. It is no
artefact of the panel or the resolution: 1.73 on `hgdp_1kg`, which also leaves the five 1000 Genomes people out, and
1.75 against its own fine population (voted ACB, 12 of 20). The other 29 sit at 1.04 or less, the Middle Easterners
at 1.67 or more (EUR for 14, AMR for 6). With every site read no cut separates the two sides: any cut from 1.05 to
1.66 flags all 20 Middle Easterners and HG01881 alone of the 30.

With sites removed, the draw moves the ratio, so the counts below sum five draws (seeds 20261225 and 1 to 4; per
draw, 30 held-in people and 20 Middle Easterners) at the levels above the floor: 40, 60, 70 and 75 % removed (0.22
of the panel read at the fewest). Every site read is counted once, as the draw does not touch it. 80 and 90 % removed
are under the floor, where `infer_ancestry` answers `too_few_sites`, so they do not count:

| Sites removed | 0 | 40 % | 60 % | 70 % | 75 % | all |
|---|---|---|---|---|---|---|
| held-in placements | 30 | 150 | 150 | 150 | 150 | 630 |
| flagged at 1.2 | 1 | 5 | 9 | 8 | 6 | 29 |
| flagged at 1.3 | 1 | 5 | 5 | 5 | 5 | 21 |
| flagged at 1.4 | 1 | 4 | 4 | 4 | 4 | 17 |
| flagged at 1.5 | 1 | 4 | 3 | 4 | 2 | 14 |
| Middle Eastern placements | 20 | 100 | 100 | 100 | 100 | 420 |
| missed at 1.2 | 0 | 0 | 1 | 1 | 1 | 3 |
| missed at 1.3 | 0 | 0 | 1 | 1 | 3 | 5 |
| missed at 1.4 | 0 | 0 | 6 | 5 | 8 | 19 |
| missed at 1.5 | 0 | 2 | 10 | 13 | 16 | 41 |
| held in, highest ratio but HG01881 | 1.04 | 1.16 | 1.28 | 1.29 | 1.26 | |
| HG01881 | 1.68 | 1.37 to 1.85 | 1.35 to 1.79 | 1.39 to 1.72 | 1.33 to 1.59 | |
| Middle East, lowest ratio | 1.67 | 1.41 | 1.18 | 1.16 | 1.04 | |

RM348's position-keyed draws gave 25 flags and 10 misses at 1.3 and 15 and 40 at 1.5 on the same people; the
counts moved by the draw alone (above), and the cut's ordering did not.

**The default, `DEFAULT_DISTANCE_CUT` = 1.3** (1.5 until RM348). At every site read the two cuts flag the same people
here. With sites removed, over five draws above the floor, 1.3 misses 5 Middle Eastern placements where 1.5 misses
41, and flags 21 held-in ones where 1.5 flags 14: 26 errors against 55, 36 at 1.4 and 32 at 1.2. Every one of 1.3's 21
flags is HG01881's, in all 21 of its placements; no other held-in placement passes 1.29. Its 7 extra flags over 1.5
are HG01881's too, between 1.33 and 1.50. The kind of error decides it too. A false flag withholds: the group is still named, `within_panel` is
False, and a caller who withholds on it says nothing about a person the panel does hold. A miss answers:
`within_panel` is True for a person whose group the panel lacks, and the group named is wrong. Withholding is the error
the library prefers. On the AADR fold no held-out person reaches 0.85 (0 of 60 flagged at either cut), and 1.3 flags
0.42 of the people from outside its box against 0.40 at 1.5.

**Admixed people of populations the panel holds** (RM390 item 2, 2026-12-28). HG01881 left the question whether an
admixed person is flagged as a rule. Eleven more were read from the release's KING-cut list, picked evenly through
each population's IID order before any was placed, and placed on `1000g` as above. With HG01881 and HG00552 from the 50:

| Person | Population | Broad group, vote | Ratio, every site | Above 1.3 | Range, 40 to 75 % removed (20 draws) | Fine population, ratio | Ratio on `hgdp_1kg` |
|---|---|---|---|---|---|---|---|
| HG01881 | ACB | AFR, 1.00 | 1.68 | yes | 1.33 to 1.85 | ACB, 1.75 | 1.73 |
| HG01887 | ACB | AFR, 1.00 | 0.80 | no | 0.59 to 1.27 | ACB, 0.74 | 0.68 |
| HG02011 | ACB | AFR, 1.00 | 1.05 | no | 0.85 to 1.21 | ACB, 1.05 | 0.71 |
| HG02479 | ACB | AFR, 1.00 | 0.63 | no | 0.68 to 1.07 | ACB, 0.63 | 0.81 |
| NA19702 | ASW | AFR, 1.00 | 0.75 | no | 0.64 to 0.98 | ACB, 0.68 | 0.85 |
| NA19924 | ASW | AFR, 0.95 | 0.85 | no | 0.79 to 1.09 | ASW, 0.87 | 0.95 |
| NA20362 | ASW | AFR, 1.00 | 0.70 | no | 0.66 to 0.96 | ASW, 0.69 | 0.92 |
| HG01114 | CLM | AMR, 1.00 | 0.91 | no | 0.73 to 1.20 | CLM, 0.93 | 1.10 |
| HG01355 | CLM | AMR, 1.00 | 0.98 | no | 0.65 to 1.12 | CLM, 0.95 | 0.90 |
| NA19650 | MXL | AMR, 1.00 | 0.76 | no | 0.75 to 1.10 | PUR, 0.75 | 0.94 |
| HG00552 | PUR | AMR, 1.00 | 0.87 | no | 0.70 to 0.99 | PUR, 0.88 | 1.15 |
| HG00555 | PUR | AMR, 1.00 | 1.14 | no | 0.75 to 1.15 | PUR, 1.14 | 0.67 |
| HG01096 | PUR | AMR, 1.00 | 0.93 | no | 0.82 to 1.16 | PUR, 0.93 | 0.86 |

An admixed person of a held population is not flagged as a rule: none of the other 12 is, at any level above the
floor (0 of 240 placements with sites removed), and HG01881 is the outlier, on both panels. Its offset from its 20
neighbours says why. As a rough least-squares mix of group centroids in PC space it reads about 0.70 African, 0.15
South Asian and 0.10 European, where its neighbours' mean reads 0.80 and 0.20 with nothing South Asian, and the other
six ACB and ASW people read as African and European with at most 0.05 of anything else. The panel holds almost nobody
of that mixture, so the flag says what it is meant to say (docs/SCHEMA.md: a mixture the panel has nobody like is
flagged too).

Such people are a minority, and the next section counts them. RM390 had only a leave-one-out analogue of the ratio on the
panel's own stored coordinates to go by, past 1.3 for 13 of `1000g`'s 95 ACB samples and 14 of its 55 ASW ones. It
overstates the share several times over.

**How often a person of a held population is flagged** (RM401, 2026-12-30; `scripts/ancestry_flag_rate.py`). `1000g`'s own
people, held out for real: the 2,504 of its 2,575 the HGDP+1kGP release holds, in 20 folds spread over the populations, each
fold placed on the panel rebuilt without it (47,504 of the 53,526 sites, those read in at least 90 % of them), every site
read, broad groups. **20 of 2,504 are past 1.3, 0.8 %**:

| Population | People | Median ratio | Past 1.3 | Share | 95 % interval (exact) |
|---|---|---|---|---|---|
| PEL | 86 | 0.83 | 7 | 8.1 % | 3.3 to 16.1 % |
| ASW | 53 | 0.78 | 2 | 3.8 % | 0.5 to 13.0 % |
| CLM | 95 | 0.82 | 2 | 2.1 % | 0.3 to 7.4 % |
| FIN | 98 | 0.53 | 2 | 2.0 % | 0.2 to 7.2 % |
| KHV | 101 | 0.74 | 2 | 2.0 % | 0.2 to 7.0 % |
| PUR | 103 | 0.74 | 2 | 1.9 % | 0.2 to 6.8 % |
| MXL | 63 | 0.80 | 1 | 1.6 % | 0.0 to 8.5 % |
| ACB | 92 | 0.74 | 1 | 1.1 % | 0.0 to 5.9 % |
| STU | 101 | 0.62 | 1 | 1.0 % | 0.0 to 5.4 % |
| each of the other 17 | 66 to 118 | 0.24 to 0.71 | 0 | 0 % | up to 3.1 to 5.4 % |

By group: 12 of 347 in the Americas, 3 of 145 ACB and ASW together, 5 of the other 2,012. So the expected share of false
flags is a few in a hundred for an admixed person and for the Americas, highest for PEL, and well under one in a hundred
elsewhere. The intervals are wide: PEL's lower end meets the others' upper ends, and the order of the rest means nothing.
At other cuts, of the same 2,504: 30 past 1.2, 15 past 1.4, 12 past 1.5. That is the held-in side alone, so it says nothing
of what a higher cut would miss.

*What the figure rests on.* Folding stands for leaving one person out: 20 people drawn by a seeded rule (ten ACB, ten ASW)
were also placed on a panel rebuilt without that one person, and all 20 fall on the same side of 1.3 both ways (median
difference 0.04, largest 0.09). The rebuild stands for the shipped panel: the 13 people above keep their flags on it, median
difference 0.04. The dosages are the ones the library reads: equal at every site for all 61 people kept from RM363 to RM390,
by the reading rule those files were made under; RM405's rule, used here, differs from it at 6 of the 53,526 sites at most. Not covered: sites removed, the fine populations, `hgdp_1kg`, and
people of no 1000 Genomes population.

*The leave-one-out ratio does not stand for it.* The rule was written down before the read: at least 8 of the 10 drawn
people it flags, and at most 1 of the 10 it does not, had to be past 1.3 when held out. It was 1 of 10 and 0 of 10. Over
everyone, it flags 273 and only 20 of them are flagged held out (ACB 1 of 11, ASW 2 of 12); it missed none of the 20.

*The people the release's KING cut left out*, on `1000g` as it is: 4 of 619 past 1.3 (HG01881, ACB, 1.68; HG01109, PUR, 2.05;
HG01946 and HG02273, PEL, 1.51 and 1.46). They are not a second measurement of the rate: 612 of them have a
first-degree relative in the panel. That holds for all 13 in the table above too. With the 23 relatives taken out of the
panel, every one of the 13 keeps its flag or lack of one, HG01881 at 1.45. The four RM390 left unread are among the 619, none flagged: HG01249
(PUR) 0.79, HG01552 (CLM) 1.06, NA19727 and NA19796 (MXL) 0.89 and 0.77.

The cut stays at 1.3. The 11 new people add 231 held-in placements and no flag at 1.3, 1.4 or 1.5, and two at 1.2: over
all 861 and the 420 Middle Eastern ones, errors are 34 at 1.2 (31 flags, 3 misses), 26 at 1.3 (21, 5), 36 at 1.4
(17, 19) and 55 at 1.5 (14, 41). Four Middle Eastern populations are a small sample for the far side: these numbers
support 1.3 and do not calibrate it further.

On the synthetic panels the tests use (`tests/test_ancestry_range.py`), a panel built without one of three
populations puts that population's people at 1.4 to 1.9 and its own at 0.6 to 0.8, so those tests set their own cut
at 1.2: at 1.5 some of the missing group would pass, and at 1.3 some with sites removed. They check the rule, not the
default, except one (`test_the_default_cut_flags_people_the_old_one_let_through`), which places two people of the
missing group between 1.3 and 1.5 to show the default is the cut `infer_ancestry` applies.

`infer_ancestry` reports the neighbour vote and its margin, the centroid proportions and the projected
PC coordinates, and by default their uncertainty from a leave-one-chromosome-out jackknife: the facet
projected again with each shared autosome left out, giving a standard error per PC coordinate
(`pc_errors`) and per proportion (`proportion_errors`), and the share of those replicates, one per
shared autosome, whose vote agrees (`vote_stability`). A facet that reads sites on fewer than five autosomes gets none, with
`jackknife_reason = too_few_blocks`, and a facet so thin that leaving an autosome out keeps no more
of the sites it read than `dim_online` gets none either (`too_few_sites_per_block`); `jackknife=False` skips it. A facet reading no more than `dim_online` sites in all gets no estimate (`too_few_sites`, RM348), whatever the coverage floor. The method, what each replicate
recomputes and the minimum are in docs/SCHEMA.md, "The PCA path's uncertainty". Its tests use
synthetic panels (`tests/test_ancestry.py`); on `aadr_ho` it is timed by the opt-in build test (below).

## AADR Human Origins (`aadr_ho`, GRCh37): built here

AADR, the Allen Ancient DNA Resource (Reich lab, https://dataverse.harvard.edu/dataverse/reich_lab),
publishes ancient and present-day individuals in EIGENSTRAT files. Release v66.p1 is on Krypton under
`genomes/dataverse_66p1/`, with AADR's `v66.p1__files.md5sum`. The builder reads four of them, from
whatever path the caller gives:

| File | What is read |
|---|---|
| `v66.p1_compatibility_HO.aadr.patch.PUB.geno` | genotypes, packed `TGENO` (1.9 GB; only the chosen individuals' records are read) |
| `….snp` | 276,725 sites: position (hg19) and two alleles, the first one counted |
| `….ind` | 27,594 individuals: genetic id and group label |
| `v66.p1_compatibility_HO.aadr.PUB.anno` | per individual: date, data type, assessment, political entity, coordinates |

`compatibility_HO` is AADR's subset of the Human Origins sites chosen so that array and shotgun data
can be analysed together (its README), which the panel does. The plain `HO` files (584,131 sites) have
the same layout but were not built here. The `.geno` may also be the older site-major packed `GENO` or
text EIGENSTRAT; those two were tested on synthetic files only.

```python
from pathlib import Path
from just_vcf.ancestry import build_aadr_panel, infer_ancestry

aadr = Path("/mnt/krypton/Genomes/genomes/dataverse_66p1")
build_aadr_panel(aadr / "v66.p1_compatibility_HO.aadr.patch.PUB", aadr / "v66.p1_compatibility_HO.aadr.PUB.anno", Path("panels"))
estimate = infer_ancestry(loaded, Path("panels"), "aadr_ho")
```

It needs a refget store holding one GRCh37 collection (`reference=`, default the library's own store,
`JUST_VCF_REFERENCE_DIR`), and refuses without one: every site's REF is read from it.

**Who goes in.** Each rule in order; the first one an individual fails is the reason it is counted
under:

1. listed in the `.anno`. An `.anno` that lists one Genetic ID twice is refused, naming how many
   repeat, since the join would read that person's genotypes twice (v66.p1's has no repeat);
2. present-day (`Date mean in BP` 0): the ancient individuals are out, as in just-prs;
3. diploid data (`Data type` `HumanOrigins` or `Shotgun.diploid`): pseudo-haploid shotgun and capture
   data, one read per site, would look homozygous everywhere, and the reference genomes (human, chimp,
   gorilla, ancestral) are not people;
4. `ASSESSMENT` `Pass`, `PROVISIONAL_PASS` or `MERGE_PASS`;
5. a group label without `Ignore` at its start and without a QC qualifier (`group_label_flag`). A
   label is a name followed by any number of `-` qualifiers, and every one is read. AADR's README names
   two marks of individuals to filter out of primary analyses, `Ignore_` and outliers; an outlier is
   `-o` or any `-o…` (`-oPCA`, `-oRelative`, `-oAfrica`, `-olowEEF`). The other QC qualifiers,
   `QC_QUALIFIERS`, were read off v66.p1's `.ind`: `-QCremove`, `-Dup`, `-Discovery` (the Human Origins
   ascertainment samples), `-NotPermittedToPublish` and `-DontUseHighlyProblematic`. A qualifier of
   digits only is a numbered sub-group (`Kumyk-1`, `Uzbek-2`, `Hazara_1-1`) and is kept, under its label
   as written. A qualifier that is neither is counted apart (`group label qualifier not recognised`),
   with a warning naming the labels; in v66.p1 those (`-A`, `-B`, `-C`, `-lowEastEU`, `-highEastEU`,
   `-Africa`, `-3CentralEuropean`) are all on ancient individuals, so rule 2 has already left them out;
6. a latitude and longitude;
7. inside the box, by default just-prs's West Eurasia: latitude 30 to 75, longitude -25 to 90
   (`box=` takes another);
8. a region for its political entity (below);
9. once per person: where AADR lists one person under two genetic ids (`Individual ID` shared, usually
   a Human Origins genotype and a shotgun genome), the `HumanOrigins` one is kept, else the first.

`population` is the `.ind` group label as written (172 of them in the default build). A numbered
sub-group stays a population of its own: nothing in the panel code needs the suffix gone, and AADR
lists `Kumyk-1` and `Kumyk-2` apart. Kept so on purpose: desk #154 asked whether to strip a number-only
suffix, and its term ended on this default, 2026-11-25. Two things follow, measured on v66.p1. Several numbered labels
are the Human Origins genotype of a person whose shotgun genome is under the bare label (`Hazara_1-1`
and `Hazara_1`, `Italian_North-1` and `Italian_North`), and rule 9 keeps the Human Origins one, so
11 people moved from the bare label to the numbered one (`Hazara_1` emptied into `Hazara_1-1`; two of
`Italian_North`'s 40 are now `Italian_North-1`). And a numbered sub-group holds one to five people, so it cannot lead a 20-neighbour vote at
`resolution="population"`. `superpop` is a region:
the political entity's United Nations M49 region, Europe as one region and Sub-Saharan Africa as one,
with Russia split at 60°E into Europe and Siberia, which M49 does not do (`AADR_REGIONS`,
`region_of`). Where AADR's samples were collected away from their ancestry's region (the USA, Barbados:
1000 Genomes' CEU, ASW, ACB) there is no region and they are left out. A region is geography, not
genetics: Kalmyks, west of the Urals, are in Europe, Iran is in Southern Asia, and the box's slice of China is
Xinjiang. It stays Eastern Asia though its 32 people are never placed back in it when left out (they
land in Central Asia): desk #155 asked whether to refile it, and its term ended on this default, 2026-11-25. For a consensus, a region folds onto a continental group through `continental_of` on its
name: Europe to EUR, Northern and Sub-Saharan Africa to AFR, Latin America to AMR. The Asian regions,
Oceania and Siberia fold onto nothing and are dropped, as Middle Eastern groups are: their samples are
not what 1000 Genomes' EAS or SAS sampled.

**Which sites.** Each rule in order: an autosome; one base each, A, C, G or T; not A/T or C/G (Human
Origins has none by design, so this drops nothing here); one record at the position; a contig the
GRCh37 store holds; one of the two alleles the reference base there, the alleles swapped where it is
the second (REF is read from the store, never taken from the file or a genotype); minor allele
frequency at least 0.02 over the chosen individuals. No LD pruning, as in just-prs. The panel then
keeps 20 components (just-prs's choice, for fine structure within Europe); `knn_k` stays 20.

**Measured 2026-10-26** from Krypton, GRCh37 store `/data/just-dna-cache/reference/store`:

| | |
|---|---|
| Individuals | 2,567 of 27,594. Out: 19,120 ancient, 244 not diploid, 1 assessment, 370 flagged labels, 0 unrecognised qualifiers, 541 without coordinates, 4,176 outside the box, 575 second representations. 22 of the 2,567 are in a numbered sub-group (16 labels) |
| Regions | Europe 1,394, Western Asia 347, Southern Asia 307, Siberia 216, Central Asia 166, Northern Africa 105, Eastern Asia 32 |
| Sites | 184,882 of 276,725; every one of the 276,725 had the GRCh37 base as its first allele (none swapped, none dropped for it); 91,843 below the frequency floor |
| Files | sites 116 MB, reference samples 1.6 MB |
| Build | 17 to 24 s and peak RSS 6.1 GiB with the shipped code, the `.geno` read warm; 50 to 54 s on a first, cold read with an earlier cut that held a float copy of the matrix (peak 13.4 GiB) |
| Leave-one-out | 0.942 by region. Per region: Central Asia 163/166, Europe 1,351/1,394, Northern Africa 103/105, Siberia 195/216, Southern Asia 290/307, Western Asia 317/347, Eastern Asia 0/32 (its Xibo, Uyghur and Kyrgyz samples are voted Central Asian) |
| hu6ABACE (PGP-HMS, DRAGEN SNV genome, GRCh37) | 184,881 of 184,882 sites used: 85,981 observed, 98,900 absent read as reference, 1 unusable. Region Europe, all 20 neighbours; population GBR, margin 0.55. Load and placement 41 s |
| Jackknife (2026-11-25, hu6ABACE, nice 19) | 43.9 s for 22 blocks against 0.6 s for the placement without it; vote stability 1.00. Nine times the synthetic panel's 4.8 s. Since RM306: 1.2 s at one BLAS thread (64 s before), 9 to 14 s at the default threads on a machine at load 31 (RM307) |

The build before numbered sub-groups were kept (rule 5 then excluded every `-` qualifier) chose 2,556
individuals and 184,833 sites, leave-one-out 0.944; hu6ABACE was placed the same way.

The regions overlap where the populations form a cline, so a sample's nearest neighbours are often not of its own
region: on this panel the vote of a sample's neighbours, itself left out, gives its own region for 66 of 84
(12 a region), and for none of Eastern Asia's 32. Read `probabilities` and `margin` near a border.

**Long-range LD** (RM363; the proposal left `aadr_ho` unchecked, this panel being built without LD pruning and with
20 components). Measured 2026-12-25 on a build from v66.p1 with a GRCh37 store built from UCSC's `hg19.fa.gz`,
against the 20 high-LD regions of Anderson et al. 2010 as plinkQC ships them in GRCh37 coordinates
(docs/PROVENANCE.md; GenoPred's own list is in a GPL-3.0 repository and was not read):
2,903 of the 184,882 sites fall in them (1.57 %), and each of the 20 components puts 1.3 to 2.3 % of its weight
there (`scripts/ancestry_ld_regions.py`, the share of a component's squared loadings), the most on PC18. The
largest share any component puts in one 5 Mb window anywhere is 0.57 %, PC18 at chr6:30–35 Mb, the HLA. With
flashpca's four regions instead, 0.63 % of the sites and 0.4 to 1.2 % of a component's weight. So no component of
`aadr_ho` follows a long-range LD region either, and removing them would change next to nothing here, as on the two
worldwide panels.

## Absent sites: how a facet is read at a panel's sites, against just-dna-lite (RM392)

Every estimator here reads a facet at a panel's sites through `ancestry.sites.site_dosages`, whose rules are
`just_vcf.site_genotypes`' (its module docstring has them in full). just-dna-lite's ancestry models read a genome
by rules of their own, and D21 brings those models here, so the two readings are compared case by case before any
of them is built. Ours is read from the code and, where the code alone did not settle a cell, from a synthetic
VCF read through it (2026-12-27; a `FILTER` of `LowQual` or `RefCall` was the one such cell). just-dna-lite's is
read at bdbfbfd2 from its `docs/ANCESTRY.md`, its `annotation/restoration.py` and its mixtures' marker reading
(`ancestry/mixture.py`, `called_copies` and `read_sample`), its placement's (`ancestry/fine.py`,
`read_panel_dosage`) and just-prs's `ancestry_adapter.loaded_from_genotypes` behind it, which D22 allows here. No
code was taken from them.

just-dna-lite has three readings, not one:

- **Its PCA placement** (`fine_population`, `fine.read_panel_dosage`) reads through our own `site_dosages`, on a
  facet just-prs's `ancestry_adapter` builds from the normalized file: `absence_means = weak_reference` for any
  variant-only file that is not an array, `unknown` otherwise; then `unknown` again where the file lists fewer than
  40 % of the panel's sites or its record says chip. So it is our rule with two changes: a variant-only file is
  taken for a whole genome by that share, not by its type (RM4), and a whole genome listing under 40 % of the
  sites reads its silence as unknown.
- **Its gnomAD mixture** reads absence by the restoration rules (below). Where restoration is refused for the
  file, it reads only the markers the file lists, through a likelihood that allows for having seen carriers only
  (`absent_read_as = truncated`).
- **Its European, ancient and Neanderthal models** read by the restoration rules or give no answer.

**Restoration**: an absent site is the reference genotype only in a variant-only file (no `<NON_REF>` or `<*>`
ALT, no `RefCall` filter), only on a whole genome by its own count (at least 1,000,000 sites on the primary
assembly and at least 75 % of the calls' span within the flank of a call), only outside a hard-to-read region
(GIAB's low-mappability and segmental-duplication union) where that map was loaded, only with a passing call
within the flank (10 kb), and never where the quality filter dropped a record. The file's facet record, which
just-vcf writes, refuses it under `absence_means = blocks`, for a lifted file, for a chip and where no build is
named; `weak_reference`, `reference` and `unknown` all let the counts above decide. A file read before that record
existed is refused, and the models read GRCh38 files only. A position inside a hard-to-read region is left out
whatever the file shows there, wherever restoration ran (its model version 3); where it did not, the map is not
read at all.

**A listed marker** is read by the mixtures only where the file has exactly one passing record at the position,
its REF is the marker's and its two alleles are the marker's two; any other record there (another allele, an
indel starting at the position, two records) makes the marker unreadable.

| Facet, case | just-vcf (`site_dosages`) | just-dna-lite | Decision |
|---|---|---|---|
| Whole genome (`wgs`, `weak_reference`): a row with a call of the panel's alleles | `observed`, its count | read | same |
| Whole genome: a no-call or half-call row, or one that is not two of the panel's alleles | `unusable`, unknown | a record there, never restored; not read | same |
| Whole genome: the panel's SNV row beside another record at the position (an indel starting there) | the SNV row read, the other row not usable (two usable rows make the site unusable) | unreadable: any second record | **differs**; ours stands (below) |
| Whole genome: a row whose REF is not the panel's first allele | `panel_ref_mismatch`, unknown, since RM405 (before: read from its haplotype alleles, REF not asked) | unreadable | same since RM405 (below) |
| Whole genome: a row whose `FILTER` is not `PASS` (`LowQual`, `RefCall`) | read as written: a `LowQual` `0/1` is 1, a `RefCall` `0/0` is 0, a `RefCall` `./.` is unusable | dropped by its quality filter; never read and never restored | **differs**; ours stands (below) |
| Whole genome: no row, on an autosome | reference, outside every block (the no-call blocks over a masked reference's spans, RM332) | reference only with a call within 10 kb, outside the hard-to-read regions | **differs** (the flank); ours stands (below) |
| Whole genome: no row, on X, Y or MT | unknown (homozygous is two copies only on the autosomes) | restored by the same gates on any contig | **differs**; ours stands (homozygous is two copies only on the autosomes; a male's X is one) |
| Whole genome: no row, inside a no-call block (a masked reference's `N` span, RM332) | unknown | no blocks are read; restored by its gates | **differs**; ours stands (the caller saw `N` there) |
| Whole genome: no row, inside a hard-to-read region | reference until RM392; with `exclude_regions`, `excluded_region` | left out; reference where the map could not be loaded (the mixtures say so in `note`; the European model then refuses) | **differed**; fixed by `exclude_regions` (below) |
| Any facet: a row inside a hard-to-read region | read until RM392; with `exclude_regions`, `excluded_region` | left out where restoration ran; the `truncated` reading does not read the map | **differed**; fixed by `exclude_regions`, on every facet (below) |
| Whole genome cut to SNVs (`content_filter = snv_only`) | rows read; no row is reference (the filter's hold is lifted for SNVs, `force=True`), and the estimate names the facet in `filtered_absence_facets` (RM400) | no content filter is read; such a genome passes its whole-genome count | same in effect |
| Whole genome cut to indels (`indel_only`) | rows `class_not_carried`, unknown (RM302); no row unknown | no content filter is read; such a genome falls under its site count, so nothing is restored | ours stands (stricter on the rows) |
| Exome or panel (`wes`, `panel`) | rows read; no row unknown | restoration refused; the placement reads a site with no record as unknown under its 40 % share | same |
| Whole genome listing under 40 % of a panel's sites | absence read by the type, as above | the placement reads the silence as unknown | **differs**; ours stands (the type, not a count of one panel's sites, says what silence means) |
| Array (`array`) | rows that probe an SNV read (RM303); no row unknown | restoration refused (a position the chip does not list was not tested); the placement reads rows, and absence as unknown (the adapter's array, or the record's chip) | same |
| gVCF (`blocks`): a row | read | read | same |
| gVCF: no row, inside a `ref` block | reference, on the autosomes | restoration refused for a gVCF; mixture `truncated`, the other models no answer | **differs**; ours stands (below) |
| gVCF: no row, in a no-call block or outside every block | unknown | refused, as above | same |
| CGI's VCF (`reference`): no row, outside every block | reference, on the autosomes | allowed by the record; its counts and the flank decide | same where both read it; ours stands |
| Lifted facet (`absence_means = unknown`) | rows read; no row unknown (`absence_not_carried`) | refused | same |
| Imputed (`imputed`, `absence_means = unknown`) | rows read; no row unknown | `unknown` does not refuse it; its counts decide; the placement reads a variant-only file's silence as reference where it lists 40 % of the sites | **differs**; ours stands (below, with the unknown type) |
| Callset type unknown (`absence_means = unknown`) | rows read; no row unknown (`callset_type_unknown`) | `unknown` does not refuse it; restoration decides the whole genome from its own two counts, the placement from the 40 % share | **differs**; ours stands (below) |
| No assembly named | the reading does not ask; `infer_ancestry` and `prive_proportions` answer `assembly_unknown` | refused | same in effect; RM394 to RM396 keep the gate |

The decisions, by charter invariants 11 (what an absence means depends on the facet's type) and 9 (unknown is a
value):

- **The flank.** Ours reads a whole genome's silence by its type; the type is RM4's, which already asks just-dna-lite's
  two whole-genome thresholds of the whole callset (`callset.MIN_WGS_SITES`, `MIN_WGS_BREADTH`, the same numbers),
  plus a read-evidence FORMAT key and all 22 autosomes. A site far from any call is weaker evidence of reference, but
  a stricter gate is no breach of either invariant, and adding it would move every reading made so far (relatedness,
  `infer_ancestry`, `prive_proportions`, and the numbers just-dna-lite reads through `site_dosages` today). Where a
  local gate is wanted it belongs in the graded evidence of invariant 7, not as a cut in the panel read.
- **A row that failed its filters.** Ours reads it as written; just-dna-lite drops it. Neither reads a rejected call's
  position as an absence, so neither turns a rejected `0/1` into a `0/0` by restoration. The difference is only
  whether the rejected row's own genotype counts: dropping it throws away a caller's `RefCall` `0/0`, the reference
  evidence it wrote there; reading it takes a weak `0/1` at face value. Each side has a cost, so it stays as it is and
  goes to the person as a choice.
- **A second record at the position.** Ours reads a row by its haplotype alleles against the panel's two, so an
  indel starting at the panel's SNV does not hide the SNV row beside it. just-dna-lite's stricter test, any second
  record makes the marker unreadable, reads fewer markers; neither breaches an invariant, and ours is the rule
  relatedness and the current estimators share. Ours stands.
- **Another REF (RM405).** Ours read a row whose alleles matched the panel's two whatever REF it stated, and that
  was wrong: at an indel site the two spellings disagree about the reference, so the strings coincide while the
  alleles do not. An `A` > `AT` panel site met a hom-ref deletion row, `AT` > `A` `0/0`, whose haplotypes both spell
  `AT`; it read as two copies of the panel's insertion, the opposite of what the row says, and its `0/1` as one.
  Since RM405 a row that states a REF of its own which is not the panel's reference allele is not usable, and a site
  whose every row is such a row is `panel_ref_mismatch`, unknown (invariant 9), counted apart as
  `SiteDosages.n_panel_ref_mismatch` and `AncestryEstimate.n_sites_panel_ref_mismatch`. It is still a row at the
  position, so the facet's silence is not read there. A row that states no REF at all, an array export before
  `resolve_ref`, is read from its haplotype letters as before; a row whose REF states no base keeps `ref_unstated`.
  Only the spelling is compared: at one position a row's haplotype strings come from its own REF and ALT, so a row
  spelled another way — the same insertion against one more reference base, a differently trimmed or left-aligned
  allele, a symbolic ALT, a `*` — already named no panel allele and was already unknown. Normalizing two spellings
  together (`just_vcf.normalize`, the VRS ids) needs the reference sequence, which a panel site does not carry, so it
  would make the reading depend on a reference store the ancestry path does not take; nothing is lost by leaving it
  out, since no such row was readable before. This brings us to just-dna-lite's rule on REF. Where the panel's two alleles and the row's REF are each one
  base the REFs need not agree: a one-base haplotype is the base carried there, whichever allele is called REF. So an
  SNV-only panel's reading is unchanged, a site whose reference allele is not the assembly's included (Privé's
  reference has 252).
  Measured on four public genomes over Privé's 5,816,590 sites (2026-12-30), 0.2.2's reading against this one:

  | Genome | Sites no longer read | of them at indel sites |
  |---|---|---|
  | Zenodo 18370498 | 29,171 | 28,553 |
  | GIAB HG002, DeepVariant | 19,843 | 19,202 |
  | Zenodo 19487816 | 15,354 | 14,692 |
  | GIAB HG002, GATK (another 135 SNV sites are read now and were not) | 12,713 | 12,092 |

  The leading group stays the same on all four. RM399 had left rows whose FILTER is not PASS out of these readings and seen
  Africa (South) move on 18370498 by more than its own error. With the REF read, that is gone: the largest move of any proportion is
  0.0022 of an error of 0.0137 there, 0.0001 of 0.0121 on 19487816, 0.0017 of 0.0184 and 0.0118 of 0.0181 on HG002's
  two files. So the indel sites were its cause.
- **A gVCF's reference block.** A `ref` block is the caller's own reference call over the span, the case invariant 11
  names; just-dna-lite's restoration reads silence, and a block is not silence. Ours stands.
- **A callset of unknown type, or imputed.** A genome-wide file without read evidence may be imputed or derived from an array,
  and reading its silence as reference would be the guess invariant 9 forbids. Where such a file is in fact a whole
  genome, the place to show it is RM4's inference, not the panel read. The same holds for the placement's 40 % share,
  a count of what the file lists, not its type. Whether it moves a number just-dna-lite publishes is RM397's to show.
- **Hard-to-read regions.** The one place ours lacked a rule. `exclude_regions` (below) leaves out every site inside
  a region the caller passes, whatever the facet shows there, a row included: leaving out only the absent sites would
  keep the carriers a file lists inside the region and drop those it does not. It applies on every kind of facet,
  where just-dna-lite applies it only where it restored; a caller who does not want an array's probes left out
  passes no file.

Not site reading, and so not decided here: how few sites an estimator still answers on (just-dna-lite: 40 % for the
placement, 75 % for the European model, 5,000 and 50,000 markers for the mixtures; here `DEFAULT_COVERAGE_FLOOR`),
and whether a mixture answers on the listed sites alone where absence is unknown (its `truncated` reading). Those are
RM394 to RM396's.

### The region file (`exclude_regions`)

`site_dosages(loaded, facet, sites, exclude_regions=path)` and `site_genotypes.read_site_genotypes(...,
exclude_regions=path)` take a file of regions whose sites are left out, keyword-only, `None` by default (nothing left
out, as before). just-vcf ships no region file. GIAB's stratifications are one source (`GRCh38_lowmappabilityall.bed.gz`
and `GRCh38_segdups.bed.gz`, release v3.6, as `atlas.GIAB_V36_FILES` names them); just-dna-lite uses their union.
The argument takes one file, and overlapping intervals are merged as they are read, so the union is the two files
concatenated (`cat` works on gzipped files too).

The layout is BED's, read by `atlas.read_bed`:

- one interval a line, tab-separated: `chrom`, `start`, `end`; further columns are ignored;
- the intervals must be on the facet's assembly, which nothing here can check: a GRCh37 file against a GRCh38 facet
  leaves out the wrong sites;
- `start` is 0-based and `end` exclusive, so `1	99	100` is the one base at 1-based position 100. Each interval is
  turned into 1-based closed positions as it is read (`[start + 1, end]`), the only coordinates the reading uses;
- `chrom` in any spelling the loaders take: `chr1` and `1` are one contig, and `chrM`, `M` and `MT` are all `MT`
  (the schema's alias table, never a stripped `chr`; PLINK's numbers 23 to 26 are not read as X, Y, XY and MT here);
- lines starting with `#`, `track` or `browser` are skipped; intervals may overlap and come in any order;
- a gzipped file is read through, whatever its name.

A missing file is refused (`FileNotFoundError`), and so is a line that is not three tab-separated fields (a
space-separated or two-field line, one with no contig), whose start or end is not a whole number, whose start is
negative or whose end lies before its start: a broken file is never read as no region. A file of comments
alone leaves out nothing. A site left out is `basis = excluded_region` in `read_site_genotypes`' frame, unknown,
and is counted in `SiteDosages.n_excluded_region`, outside `n_used`.

`infer_ancestry` and `prive_proportions` take the same `exclude_regions` (RM398) and carry the count as
`AncestryEstimate.n_sites_excluded_region`. The coverage floor still counts the whole panel, so a file that leaves too
little of it gives `too_few_sites`. `classify_frequency` and `group_mixture` do the same, and `ancient_mixture` and `f4_ratio` carry the count
under the same name, over the panel's sites they can use. `relatedness`, `pairwise_relatedness`, `same_person` and `check_pedigree` take it too.

## Files that list only variants (`carriers_only`, RM404)

Every estimator here (`infer_ancestry`, `prive_proportions`, `classify_frequency`, `group_mixture`,
`ancient_mixture`, `f4_ratio`) compares genotypes with a panel's frequencies. A
file that lists only the person's variants, and whose facet does not say what its silence means (`absence_means =
unknown`: an exome, a lifted genome, an imputed file cut to its variants, a callset of unknown type), is read only where
the person carries `alt`, so it leans towards whichever group carries `alt` more often. Such a file gets no answer:
`carriers_only`. A `consensus` whose every estimate is unknown for that reason gives it too.

**What to do instead.** Give the file with its `0/0` rows (a gVCF, or the caller's output with every site written), or,
where you know that a site the file leaves out was looked at and found reference, say so: `load_rows` with
`absence_means="weak_reference"` and the `variant_classes` that silence speaks for. For a lifted genome, estimate from the file before the lift.

**The rule** (`ancestry.sites.carriers_only`). Where some panel sites have no row and no meaning, the homozygous-reference
sites read are counted against the number the panel's own frequencies predict at the sites read, the sum of `(1 - f)^2`.
Under 85 % of it (`MIN_REFERENCE_SHARE`) there is no answer. Where few sites are read, the count must also lie more than three
standard deviations of chance below the prediction (`CHANCE_DEVIATIONS`); from a few hundred predicted sites up that changes
nothing. Under a quarter of the prediction there is no answer however few sites are read (`LIST_SHARE`): that is a list of variants.
A file without such silent sites is never refused.

**Where the files met lie** (2026-12-29; public genomes alone). The share, found over predicted:

| Files | n | Share |
|---|---|---|
| exomes from GATK, variants alone (PGP-HMS, GRCh37), on `aadr_ho` and Privé's sites | 14 | 0.000 to 0.003 |
| exomes from Genos (PGP-HMS), the same two panels | 7 | 0.000 to 0.001 |
| lifted: two of those exomes and GIAB's HG002 to GRCh38 (`1000g`), both Zenodo genomes to GRCh37 | 5 | 0.000 to 0.037 |
| imputed, its `0/0` rows written (Gencove and one other, PGP-HMS) | 6 | 1.017 to 1.060 |
| arrays (Genes for Good VCFs, 23andMe, AncestryDNA and others; PGP-HMS) | 15 | 0.997 to 1.052 |
| Helix's gVCF (PGP-HMS), on `1000g` | 2 | 1.070 to 1.077 |
| 56 real people read whole (HGDP and 1000 Genomes), on `1000g` and `hgdp_1kg` | 56 | 0.962 to 1.056 |

So the files that must be refused end at 0.037 and those that must answer start at 0.962; the lowest are African
people on both panels (0.962 to 0.990). From the published frequencies of Privé's 21 groups a complete reading should
give 0.998 to 1.036 on his sites and 0.980 to 1.025 on `aadr_ho`'s. One Privé estimate needs only 1,000 sites, and each
GATK exome has 12,172 to 19,753 of a fifth of them, so 0.2.2 answered them all.

**What 0.2.2 answered on real files** (2026-12-29; its own source run on public files, each against the same person's whole
genome or array). `infer_ancestry` answered no exome: it reads under 3 % of `aadr_ho`'s sites, and two lifted ones
1.3 % of `1000g`'s, under the floor of 20 %. `prive_proportions` answers every one. A lifted genome, or a genome cut to its
variants, reads about half of any panel and is answered by both. "Moved" is half the summed change of the shares:

| Person and file | Estimate | Group named | Shares moved |
|---|---|---|---|
| GIAB HG002, lifted to GRCh38 | `infer_ancestry`, `hgdp_1kg` | **changed**, the broad group too | 0.51 |
| the same | `infer_ancestry`, `1000g` | same | 0.15 |
| GIAB HG002, its GRCh37 file taken as of unknown silence | `infer_ancestry`, `aadr_ho` | **changed** | 0.53 |
| the same | `prive_proportions` | same | 0.12 |
| Zenodo 19487816, lifted to GRCh37 | `infer_ancestry`, `aadr_ho` | same | 0.36 |
| the same | `prive_proportions` | **changed**, on the same continent | 0.08 |
| Zenodo 19487816, its GRCh38 file taken as of unknown silence | `infer_ancestry`, `1000g`, `hgdp_1kg` | same, same | 0.16, 0.44 |
| exome of hu2FEC01, against the person's array | `prive_proportions` | same | 0.11 |
| exome of huD7960A, against the person's CGI genome | `prive_proportions` | same | 0.08 |
| exome of huF06AD0, against the person's CGI genome | `prive_proportions` | same | 0.20 |
| imputed genome of hu832966 (Gencove), its `0/0` rows taken out, against the file whole | `infer_ancestry`, `aadr_ho` | same | 0.32 |
| the same | `prive_proportions` | same | 0.14 |
| **array** of hu832966, against that imputed genome | `prive_proportions` | changed, on the same continent | 0.11 |
| **array** of hu4DB380, against the person's genome | `infer_ancestry`, `aadr_ho`; `prive_proportions` | same, same | 0.00, 0.04 |

The Zenodo genome lifted to GRCh37 is compared with the same lift, its silence read as reference. Arrays are not
touched: three real ones (23andMe, AncestryDNA, Genes for Good) get from the fixed functions the answer 0.2.2 gave, field by field. So Privé's 21
close groups move by up to 0.11 between two sound files of one person, and an exome's 0.08 to 0.20 is not far above that.
No public imputed file at hand lists variants alone; the one above was cut to them here. Privé's reference was cut to a
fifth of its sites (positions divisible by 5) in all of this.

**What a file in between would do.** No file met lies there, so it was made: the same 56 people with a share of their
`0/0` sites left out, and people taken out of a VCF called on a few people together, which lists a site where any of
them carries `alt`. "Moved" is a name other than the one the same person gets
read whole (most are HGDP people, whose own samples are in `hgdp_1kg`):

| On `1000g` / `hgdp_1kg` | Share, median | Broad group moved | Population moved |
|---|---|---|---|
| no `0/0` written | 0 / 0 | 11 / 7 of 56 | 21 / 35 of 56 |
| a quarter written | 0.48 / 0.49 | 3 / 3 | 11 / 25 |
| half written | 0.75 / 0.74 | 1 / 0 | 4 / 13 |
| three quarters written | 0.91 / 0.91 | 0 / 0 | 2 / 4 |
| two people called together | 0.70 / 0.68 | 3 / 1 | 14 / 21 |
| three people | 0.87 / 0.86 | 2 / 0 | 9 / 14 |
| ten people | 1.01 / 0.99 | 1 / 0 | 1 / 2 |

On two made-up close groups (Fst 0.01, 20 people) the nearest neighbours name the wrong one for 19, 15, 4, 1 and 0
people at shares of 0, 0.33, 0.60, 0.82 and 0.88, and Privé's method for 20, 20, 9, 0 and 0.

So a file between the two kinds met can still move a name. People called together are the case the cut catches least: three of
them, whose silence is unknown, give 0.80 to 0.94, on both sides of it.

**A gVCF with `<*>` on some records only** (just-dna-lite's shape, reported 2026-12-29 as their issue 72). Its blocks make
`load` read it as a gVCF, so what no block covers is unknown, and its variants alone still cover about half of a panel, past
the floors. Whether it leans depends on which sites lack a record. The check counts reference sites against what the
sites *read* predict, not against the panel's size, so it tells the two apart:

- **The person's reference sites lack one**, every variant being listed: refused while under about three in five have a block.
  From three in five to two in three on, depending on the panel, the share passes 85 % and the file is answered.
- **Any site may lack one, whatever the genotype:** the share stays near 1 and the file is answered.

Three public genomes written as such gVCFs and read back by `load` (`gvcf`): Zenodo 19487816 and 18370498 (GRCh38) and GIAB's
HG002 (Illumina's 2014 file, GRCh37). Each cell is how far the shares move from the gVCF with every site, with the check taken away. With a cut at 0.75 every file
of the first two columns was refused (the ratio's at 1 % for `too_few_sites`) and HG002's half was answered under the wrong name;
at 0.85 that half, at 0.79, is refused. Privé's reference was cut to a fifth, as above.

| Genome, estimator | 1 % of reference sites | A quarter | Half | 60 % | Three quarters | Half of all sites |
|---|---|---|---|---|---|---|
| 19487816, `infer_ancestry` `1000g` | 0.16 | 0.10 | 0.06 | 0.05 | 0.03 | 0.01 |
| the same, `hgdp_1kg` | 0.43 | 0.29 | 0.15 | 0.12 | 0.08 | 0.01 |
| the same, `vote_ancestry` | 0.15 | 0.06 | 0.01 | 0.01 | 0.02 | 0.02 |
| the same, `classify_frequency` | 0.32 | 0.22 | 0.13 | 0.10 | 0.06 | 0.21 |
| the same, `group_mixture` | 0.32 | 0.23 | 0.15 | 0.12 | 0.07 | 0.01 |
| the same, `ancient_mixture` | 0.03 | 0.01 | 0.01 | 0.01 | 0.01 | 0.01 |
| the same, `f4_ratio` |  | 0.01 | 0.01 | 0.01 | 0.00 | 0.00 |
| 18370498, `infer_ancestry` `1000g` | 0.16 | 0.10 | 0.06 | 0.04 | 0.02 | 0.01 |
| the same, `hgdp_1kg` | 0.25 | 0.09 | 0.04 | 0.04 | 0.01 | 0.01 |
| HG002, `infer_ancestry` `aadr_ho` | 0.52, **renamed** | 0.31, **renamed** | 0.15, **renamed** | 0.11 | 0.06 | 0.02 |
| the same, `prive_proportions` | 0.09 | 0.08 | 0.06 | 0.05 | 0.03 | 0.02 |

**What another cut would do** (measured 2026-12-30, `cuts` and `complete`). Files with half to nine tenths of the person's
reference sites written, of 61 real people on two panels and of HG002, 20 random draws a level; "moved" is another name than
the same file read whole gets, among the files answered:

| Cut | `1000g`: answered of 366, broad group moved, population moved | `hgdp_1kg`: the same of 366 | HG002 on `aadr_ho`: the same of 120 |
|---|---|---|---|
| 0.75, the cut before | 324, 1, 7 | 326, 0, 28 | 120, 20, 90 |
| 0.80 | 291, 0, 6 | 289, 0, 21 | 100, 0, 70 |
| **0.85**, the cut | 228, 0, 4 | 234, 0, 16 | 82, 0, 52 |
| 0.90 | 160, 0, 2 | 154, 0, 10 | 76, 0, 46 |
| 0.95 | 63, 0, 0 | 56, 0, 1 | 20, 0, 0 |
| any cut to 0.95, files lacking sites whatever the genotype | 122 of 122, 2, 6 | 122 of 122, 0, 11 | 40 of 40, 0, 3 |

The twenty are HG002 with half of its reference sites written: Europe read whole, Northern Africa in every draw, at a share of
0.79. At 0.80 and above no answered file changed broad group; population names still move for some (its row), and thinning
that has nothing to do with the genotype moves some too (the last row). Read a population name off a partial file with that in mind.

The price of a higher cut is room for complete files. Sites were taken at random, 20 draws, from 3,001 people of six regions of HGDP and 1000
Genomes, and from 1,000 living people of AADR's whole world (`compatibility_HO`):

| Panel and method | Read whole, lowest | Fewest sites the method answers from | Lowest there | Lowest at 1,000 sites |
|---|---|---|---|---|
| `1000g` (15,303 of its sites) | 0.912 | 10,705 | 0.888 | 0.790 |
| `hgdp_1kg` (14,916) | 0.916 | 10,360 | 0.906 | 0.800 |
| `hgdp_1kgp_pca`, the vote | 0.963 | 9,742 | 0.937 | 0.849 |
| `hgdp_1kgp_world`, frequencies | 0.956 | 48,711 | 0.937 | 0.831 |
| `hgdp_1kgp_europe`, people of the whole world on it | 0.893 | 48,614 | 0.881 | 0.775 |
| `aadr_ho` (184,882) | 0.952 | 36,976 | 0.946 | 0.905 |
| Privé (160,557) | 0.942 | 1,000 | **0.877** | 0.877 |
| ancient sources, AADR's people (49,803) | 0.889 | 50,000 | not reached; 0.889 at 49,803 | 0.830 |
| ancient sources, HGDP's people (11,690) | 0.862 | 50,000 | not reached | 0.765 |

On these panels no complete file fell under 0.85 at a number of sites its method answers from. Two kinds of complete file do:

- **On a very small panel, at the default floor.** On a made-up panel of 198 sites, 41 of them read, 8 to 11 % of 2,000 drawn people a
  group fall under 0.85, and 3 % under 0.75. It is counting noise, about 20 sites being reference, and the reason for the rule's second
  half: three standard deviations are about half of 20, so such people are answered and a list of variants is not.
- **Where a caller lowers the floor.** Of the draws of 1,000 sites, 201 of 60,020 on the European panel fall under 0.85 and none under 0.75; of
  5,000 sites, 1.

People of Oceania are not among the 3,001. 

**The f4 ratio predicts from its baseline group alone** (RM406, 2026-12-30). Its other three groups are archaic people and a
chimpanzee, and the mean of the four predicts far fewer reference sites than a living person has. `aadr_archaic`, complete
readings:

| People | Sites | From the baseline: lowest, median | From the mean of four: lowest, median |
|---|---|---|---|
| 1,000 living people of AADR | 45,381 | 0.937, 1.127 | 1.557, 1.871 |
| 3,001 of HGDP and 1000 Genomes | 8,727 | 0.833, 0.933 (2 people under 0.85) | 0.934, 1.045 |

The method answers from 90,000 sites on, which neither set reaches; at the full 185,856 the public genomes 18370498 and
19487816 answer. Written as gVCFs with 25 % and 50 % of their reference sites they are now refused (their share had moved by
0.016 and 0.010, 0.013 and 0.007), with 60 % and 75 % answered (moved by 0.007 at most), and with half of all sites whatever the genotype answered (0.002 at
most). A person with much of the source's own ancestry has fewer reference sites than the baseline predicts and can be refused from a
complete file with silent sites (`just_vcf.ancestry.f4`, "Whom it answers for").

No real gVCF of this partial shape has been met.

`scripts/ancestry_carriers_only.py` re-derives these tables (`people`, `files`, `close`, `gvcf`, `cuts`, `complete`, `small`); it prints shares and counts alone.

## A panel's files, layout version 1 (RM393)

**Agreed with just-dna-compiler on 2026-12-29 and frozen.** A key, a column or a rule added to it is a new version. The draft
before it, version 0, was in no release, and a file of it is refused. This is the layout the methods of `docs/DECISIONS.md` D21 read: the
frequency classifier, the group mixture, the ancient mixture, the f4 ratio. The two layouts above are unchanged and are
still read by their own functions; no panel has to be rebuilt.

`just_vcf.ancestry.load_panel(panel_dir, panel, assembly)` reads one, `build_counts_panel` makes one from people's
genotypes, `write_panel` from numbers already counted. The contract is the files below, whoever wrote them.

| File | What it is |
|---|---|
| `ancestry_panel_<panel>_<assembly>.json` | the metadata, with the hash of each table and of itself |
| `ancestry_panel_<panel>_<assembly>_sites.parquet` | one row per site |
| `ancestry_panel_<panel>_<assembly>_people.parquet` | the reference people's PCA eigenvectors, only for a PCA panel |

The people are a file of their own so that a panel can travel without them. The person allowed published reference people in a
module on 2026-12-29 (just-dna-compiler's D43). Their file may be
left behind: the panel still loads, and `carries_people()` says `people_file_absent`.

**The sites.** Columns in this order, and no others:

| Column | Type | Meaning |
|---|---|---|
| `chrom` | string | `1` to `22`; no `chr`, no other contig |
| `pos` | int64 | the 1-based VCF position on the panel's assembly |
| `ref` | string | the assembly's reference base, A, C, G or T |
| `alt` | string | the other base. **Every number below counts or describes `alt`** |
| `ac_<group>`, `an_<group>` | int32 | a counts panel: copies of `alt` in the group, and alleles read there. A pair a group, in the groups' order. Both null, or `an` 0: nothing is known of the group at the site |
| `af_<group>` | float64 | a frequency panel, instead of the pair: the source's own frequency of `alt`, null where unknown |
| `mean`, `std` | float64 | a PCA panel: what a person's copies of `alt` are standardized by, `(copies - mean) / std` |
| `load_1` … | float64 | a PCA panel: the site's loading on each axis |

One row a position (two ALTs at one place are two rows and refused: an absent site would be read as reference twice). Rows
are sorted by chromosome (1 to 22 as numbers), then position. **The order carries no meaning**, and a method that draws
blocks sorts for itself; a fixed order only makes one panel one file. A panel may carry group columns and loadings together.

**Keep the counts wherever the source publishes them.** The frequency classifier shrinks a small group by a prior worth so
many alleles and the ancient mixture takes off `f(1-f)/(n-1)`; both read `an`. A panel of bare frequencies says so
(`group_data: frequencies`), and `AncestryPanel.carries_counts()` answers no, `frequencies_only`; those two methods refuse
it with that reason. Counts are never computed back from a frequency.

**The people.** `iid` and `population` (a group's token), strings, then `v_1` … float64, an eigenvector a column, sorted by
`iid`. A person's coordinate on axis j is `v_j` times the axis's `singular_value`; with every axis kept, the standardized
genotypes are `load · diag(singular_value) · vᵀ`. Eigenvectors and not coordinates, because the projection on the sites a
genome was read at (RM346) starts from them.

**With people, both factors are of unit length**: on each axis the squares of `load_j` sum to 1 over the sites, and those of
`v_j` to 1 over the people. A panel off by more than 1e-6 on any axis is refused (`not_unit_length`): one that lost rows
after its decomposition, or was scaled otherwise, would place people wrongly with nothing said. The two real panels in
just-prs's layout, `1000g` and `hgdp_1kg`, hold it within 4e-15 on all 40 axes; the tolerance is chosen, not measured, and is
just-dna-compiler's too. A lost row whose numbers are all near 0 goes unseen. The loadings are checked also where the people's file
was left behind; loadings of a panel without people are held to no scale.

**The metadata.** A key not listed here is refused.

| Key | Meaning |
|---|---|
| `layout_version` | 1 |
| `panel`, `version`, `assembly` | its name (lower case, digits, `_`), its maker's own version, one of `GRCh36`, `GRCh37`, `GRCh38`, `T2T-CHM13` |
| `ref_collection` | the refget collection every `ref` was checked against, null where nobody checked |
| `method`, `method_version`, `parameters` | how it was made, and with what settings |
| `group_data` | `counts`, `frequencies`, or null for loadings alone |
| `groups` | a list of `population_index` (1 to N), `population` (the token its columns are named by), `source_label` (the source's spelling), `ancestry`, `n_people` (null where not stated), `source_group` (the source's own broader label, verbatim; null where it has none) |
| `axes` | a list of `axis_index` (1 to N), `singular_value`, `correction` (Privé's shrinkage a PC, null where there is none) |
| `fitted` | a list of `method`, `parameters`, `basis`: numbers fitted for that method on this panel, and what they were measured on or that they were chosen |
| `sources` | a list, at least one, of `name`, `version`, `url`, `sha256`, `licence` (as the source states it, null where not known), `licence_reviewed` |
| `sites`, `people` | `rows` and `sha256` of each table; `people` null where there are none |
| `content_sha256` | the hash of all of the above, so of the panel |

- `population_index`, `population`, `source_label` and `ancestry` are just-dna-compiler's names (its
  `docs/proposals/PROPOSAL_0_16.md`, section 3).
- `ancestry` is AFR, AMR, EAS, EUR, SAS or null. **Null means the group folds onto none**, and is never guessed at from the
  name. `ancestry.consensus.continental_of`'s rule on the name is only for a panel of the older layouts, which has no such
  table (`broad_groups` answers for both).
- `source_group` is stated for every group or for none, since a vote over a half-filled label has no meaning. It keeps a label
  `ancestry` has no name for: `hgdp_1kg`'s `MID` is 157 people in 4 populations who fold onto none of the five.
- A fitted number belongs to a panel and a method together: a classifier's prior and temperature, a vote's temperature and
  its "not close" distance, a mixture's fit cut, a floor on sites read. Neighbours counted, block length and bootstrap
  draws belong to the method and are not stored here.

**The hashes** are of the content, not of the parquet file, whose bytes differ between versions of its writer.
A table's is the sha256 over its columns in order, for each: the line `name<TAB>type<TAB>rows<LF>` (`string`, `int32`,
`int64`, `float64`); one byte a row, 1 where there is a value and 0 where null; then the values, null as 0 or as an empty
string. Numbers are little-endian; strings are every length in UTF-8 bytes as uint32, then every string one after another.
`content_sha256` is the sha256 of the JSON object without that key, keys sorted, separators `,` and `:`, not
ASCII-escaped, in UTF-8. Both polars majors reach the same values (a pinned test). A hash says the panel is the one its maker
wrote, never that it is right.

**What a loader refuses** (`PanelRefused.reason`, `PANEL_REFUSALS`): a missing or unreadable file, another layout version, a
file that disagrees with its name, an assembly not in the list, a key or a value out of shape, columns or types that are
not those the metadata implies, a hash that does not hold; and, in a table wrong when it was hashed, a site twice, a
chromosome or position not on the assembly, an allele that is not a base, `ac` above `an`, a negative or half-known count,
more alleles than the group's people carry, a frequency outside 0 to 1, a loading that is no number, a `std` of 0, an axis not of unit length beside
people, a person twice or of no listed group, rows out of order.

**Swapped alleles.** Swapped after writing, they fail the hash. Swapped before it, nothing in the files shows it, and every
absent site would be read as the wrong genotype: `load_panel(..., reference=store)` compares each `ref` with the assembly's
base and refuses (`ref_not_reference`). `write_panel` and `build_counts_panel` take the same argument and record the
collection. A panel whose `ref_collection` is null was not checked by its maker.

**Building one from genotypes.** `build_counts_panel(genotypes, people, groups, ...)` takes a frame of copies of `alt`, a
column a person; `iid, population, pseudo_haploid`; and the groups' labels. `pseudo_haploid` has no default, since it
decides n: most ancient genotypes are one read written as a homozygote, so such a person counts as one allele a site.
Which people and sites go in is decided before, and recorded in `parameters`; nothing is dropped here. Measured 2026-12-28
on random genotypes, 200,000 sites by 1,000 people in 20 groups, two polars threads at nice 18 beside other runs: 28 s, a
peak of 0.76 GB (0.37 GB of it before the build began, with the genotypes loaded), the load 1.5 s.

**As a just-dna-compiler module** (proposed for our 0.4.0): `ac_*` and `an_*` in `population_index` order become its
`allele_counts` and `allele_numbers` lists, `af_*` its `allele_frequencies`, `pos` its `start`, `groups` its
`ancestry_groups.csv` without `n_people`. Nothing here writes a module. No panel derived from a source is published before
that source's terms are read.

## Shares over ancient sources, and an f4 ratio (RM395)

Two methods read a counts panel of the layout above. Both are ported from just-dna-lite (D22), and both say how much of a genome is
**like a reference group**, never where anyone comes from.

```python
from pathlib import Path
from just_vcf.ancestry import ancient_mixture, f4_ratio, load_panel

panel = load_panel(Path("panels"), "ancient_europe", "GRCh38")
mixture = ancient_mixture(loaded, panel, sources=("whg", "farmer", "steppe"))
archaic = load_panel(Path("panels"), "archaic", "GRCh38")
share = f4_ratio(loaded, archaic, source="vindija", sister="altai", outgroup="chimp", baseline="africa")
```

The panel and group names are the caller's. **No real panel of either kind is built yet** (RM402).

- **`ancient_mixture`** gives least-squares shares over two to eight groups, with each group's sampling noise `f(1-f)/(n-1)` taken
  off, the interval and standard error of each share (a bootstrap over 5 Mb stretches), and `distance`, the squared frequency
  difference between the person's own population and the nearest mixture, over heterozygosity. Above `distance_limit` there are no
  shares: `no_fit`.
- **`f4_ratio`** gives one share with its error, a jackknife over the same stretches. Four groups take part; three may be single genomes.
- **Every other unknown** is a reason too: `frequencies_only`, `no_group_data`, `group_missing`, `assembly_unknown`,
  `assembly_mismatch`, `too_few_sites`, `too_few_blocks` (under 20 stretches), `carriers_only`, and for the ratio `source_not_separated`
  (its denominator is within three standard errors of 0).
- **`frequencies_only` holds for the ratio too.** Its formula needs no n, but the floor on baseline alleles (50) cannot be checked
  without it.
- **`carriers_only`** is not a second rule for absent sites. A file that lists variants alone, and whose silence is unknown (an exome,
  a lifted or imputed file), is read only where the person carries `alt`, which biases any comparison of frequencies, and the mixture's
  distance does not show it. Where usable sites have no row and no meaning, and the homozygous-reference sites read are under 85 % of
  what the panel's frequencies predict, further than chance reaches, there is no answer. An array, or a file that writes its `0/0` rows, passes. How the 85 %
  was measured: "Files that list only variants", above.

**One person's limits.**

- The mixture's distance does not see a child of parents from two populations; it can fall below 0 for one. `heterozygosity_excess` does:
  about 0 for a person of one population, well above it for such a child. Whether to answer is a gate, and gates are RM396's.
- A sample called from one read a site has no heterozygous sites and gets `no_fit`, whoever it is.
- A person who is among a source's people is pulled towards it. Leave them out of the counts.
- An f4 share is as the ratio came out: chance puts it below 0 for a genome with none.

**The numbers that belong to a panel.** `distance_limit`, `min_sites` and `min_alleles` of `ancient_mixture`, `min_sites` and
`min_baseline_alleles` of `f4_ratio`: each one finite number, taken from the caller, else from the panel's `fitted` entry for the
method, else from the defaults, which are just-dna-lite's. The limit is 0.06, just above the largest distance among 254
present-day Europeans on its three sources; 50,000 sites of 166,087 and 90,000 of 185,779, chosen and not measured; 20 alleles in
every source, 50 in the baseline. The 5 Mb stretch belongs to the methods and is not read from a panel. The numbers were
found on its panels from AADR v62.0, so RM402's panels should state their own. `distance_limit_from` says which was used.

### Does AADR v66.p1 hold the genomes the ratio needs?

Yes, all four groups, by its individual list and annotation table (`v66.p1_1240K.aadr.patch.PUB.ind` and `.anno`, read 2026-12-28; no
genotype was read):

| Role | Individuals (group) | Autosomal 1240K sites read, as the table states |
|---|---|---|
| source | `Vindija.DG` (`VindijaCave_Neanderthal`): Vindija 33.19, Prüfer et al. 2017 | 1,061,414 |
| sister | `AltaiNeanderthal_snpAD.DG` (`Altai_Neanderthal`); `AltaiNeanderthal.DG` is the same genome called another way | 1,061,534 |
| outgroup | `Chimp.REF` (`Chimp`); also `Gorilla.REF`, `Ancestor.REF` | 1,102,442 |
| baseline | 24 `Yoruba` and 102 `YRI`, all `.DG`. Not the `-o`, `-oRelative` and `-Discovery` groups | not summed |

- **Use the 1240K files, not Human Origins.** Vindija is read at 263,138 sites of `compatibility_HO`, a quarter as many. just-dna-lite kept 185,779
  of the 1240K's; a quarter of that is under the ratio's floor.
- just-dna-lite's panel, from v62.0, used `Vindija_snpAD.DG`. v66.p1 has no individual of that name. `Vindija.DG` is the same
  genome; whether its calls are the same was not checked.
- `VindijaG1_final.SG` is another, low-coverage Vindija genome, and `Vindija_light.HO` (Human Origins only) a thinned one: neither is
  the source.
- `Chagyrskaya8.DG` and `Denisova3_snpAD.DG` are there to try the ratio on: just-dna-lite's scored 100.0 % and 24 %.

### Against just-dna-lite

**Its published results on the two public genomes were not reproduced: its panel files are not on this machine** (looked for by name on every
mounted disk, 2026-12-28). `tests/test_ancestry_lite_panels.py` makes the comparison when they are put under `JUST_VCF_LITE_PANELS_DIR`:
`ancient_panel.parquet` (sha256 `fd1c98bb…`; not published, built by its `pipelines ancestry build-ancient-panel` from AADR v62.0's Poseidon
packages) and `neanderthal_panel.parquet` (`e82418c7…`, in its public Hugging Face dataset). The packages are from the Poseidon community archive.

**What was checked instead** (2026-12-28): its own `ancient.py` and `neanderthal.py` at 2eb7ab90 and ours, run on the same made-up counts and
people. Shares, distance and heterozygosity excess differ by less than 1e-14, and the f4 share likewise.

What differs, and stays (D24):

| | just-dna-lite | Here | Why |
|---|---|---|---|
| A site read | its restoration rules | `site_dosages` | "Absent sites" above. It says its shares moved by 0.0003 at most when hard-to-read regions were left out |
| The f4 error | a jackknife with every stretch weighted alike | weighted by its sites (Busing et al. 1999) | the stretches hold unequal numbers of sites; it is ADMIXTOOLS' rule and the one our PCA uses. 1 to 3 % smaller in the check above |
| The mixture's interval | draws over stretches in the order of their names as text (`10:…` before `2:…`) | in genome order | the same bootstrap with other draws: ends moved by up to 0.005 |
| A file whose silence is unknown | refused | refused only if what was read is mostly variants | an array writes its homozygous-reference sites, so nothing is biased |
| A gVCF | refused | answered | its reference blocks are the caller's own calls |
| A denominator near 0, few stretches | not checked | `source_not_separated`, `too_few_blocks` | either would be a number that means nothing |
| The share's range | cut to 0 to 1 for the page | as it came out | what a page shows is the page's |
| "Read as European" before the mixture answers | built in | not here | a gate, RM396 |
| How many sources | three | two to eight, any groups of the panel | the method is not tied to Europe |

## Counts panels built from the real sources (RM402)

RM393 brought the layout above and `build_counts_panel`, tried on made-up people; these are the four panels built
from the sources themselves. **None is committed or shipped**, and none is in `assets/`: the sources' terms are
unreviewed, so each panel's metadata names its source with `licence_reviewed` false. They are rebuilt with
`scripts/ancestry_hgdp_panels.py` and `scripts/ancestry_aadr_counts_panels.py`, which hold the paths and the stages;
the rules are the library's, in `just_vcf.ancestry.hgdp` and `just_vcf.ancestry.aadr_sources`. That split is
deliberate: `build_counts_panel` is library API, and the choice of people, sites and groups is a rule that a test
can pin, while which disk a release sits on is not.

### Reading many people at once out of a PLINK 2 fileset

polars-bio reads a fileset one sample at a time. Measured on the 84.3M-variant HGDP+1kGP `.pgen` (2026-12-28,
`POLARS_MAX_THREADS=2`, nice 18): `register_pgen` with **one** sample took 472 s and 5.09 GB of resident memory
before a row was read, because it parses the whole `.pvar` at every registration; a `LIMIT 2000` query after it then
ran at 364 variants a second, so one pass over the fileset would be about 64 hours for that one person. A
registration naming all **3,942** samples had not finished after 35 minutes and was stopped. For 3,330 people that
road does not exist.

So `just_vcf.loaders.pgen_records` reads the `.pgen`'s own record index and seeks to the records a panel asks for,
decoding each one for everybody at once. On the same machine it read **265,272 chosen sites for 3,001 people in
368 s** (about 0.9 ms a variant, every person included), after 95 s to build the index of 84,325,213 records
(930 MB of arrays). A panel chooses its sites among the records that carry their genotypes on their own; 5,776,977 of
the fileset's records (6.9 %) are difflists against an earlier one and are left out of the choice. They can be read:
their base is always the nearest earlier record of the block that is not such a difflist itself, so each costs one more
decode (`read_alt_copies(..., follow_ld=True)`, RM401; the reader was first written, wrongly, as if the walk back were
unbounded). Reading a panel somebody else chose the sites of needs it. `tests/test_pgen_records.py` checks every representation
against what polars-bio reads from the same bytes, over 40 people of a synthetic fileset.

### HGDP + 1000 Genomes (`hgdp_1kgp_world` and `hgdp_1kgp_europe`, GRCh38)

The PGS Catalog's `pgsc_HGDP+1kGP_v1`, gnomAD v3.1.2's joint call: 3,942 people, GRCh38. 612 are left out by the
release's own `GRCh38_HGDP+1kGP.king.cutoff.out.id`, and 329 more — a tenth of each region, drawn with a fixed seed —
are **held out** and named in each panel's `parameters.held_out`, so RM394 and RM396 have people the panels have
never seen. 3,001 are counted.

The sites, each rule in order (`choose_sites`, measured 2026-12-29):

| | |
|---|---|
| variants in the fileset | 84,325,213 |
| autosomal one-base SNVs, not A/T or C/G, outside the masked stretches, `.pvar` AF 0.05 to 0.95 | 5,734,872 |
| the record stands on its own | 5,414,527 |
| one record a position | 5,409,301 |
| one site per 10 kb stretch, the commonest of it | 265,272 |
| its own people read 98 % of the alleles and the minor allele is 5 % or commoner | 243,554 (world), 243,070 (Europe) |

The masked stretches are the six long-range-linkage and structurally hard regions just-dna-lite masks. **There is no
LD pruning**: lite prunes with `plink2 --indep-pairwise`, which is not a dependency here, and the 10 kb spacing
stands in for it; the panels' `parameters.pruning` says so.

| Panel | Groups | People | Sites |
|---|---|---|---|
| `hgdp_1kgp_world` | the `.psam`'s six regions: AFR 616, AMR 369, CSA 611, EAS 662, EUR 601, MID 142 | 3,001 | 243,554 |
| `hgdp_1kgp_europe` | lite's European classes: CEU_GBR 190, TSI 102, IBS 97, FIN 89, French 23, Russian 23, Basque 21, Sardinian 20, Adygei 13, Orcadian 13, Bergamo 10 | 601 | 243,070 |

Both state the numbers `classify_frequency` is fitted with, measured on the 329 held-out people ("The fitted
numbers", under RM396 below); a third panel, the reference-PCA `hgdp_1kgp_pca`, is built from the same 3,001
people for the vote and is described there.

`CSA` folds onto SAS and `MID` onto nothing: 1000 Genomes sampled no Middle Eastern group, so none of its five
continental names stands for one. lite's class table names `BergamoItalian`; this release's `.psam` spells the same
HGDP sample `Italian`, which is what is mapped onto `Bergamo`. A class with fewer than 8 unrelated people left is no
class, as there.

**Time and memory** on this machine (nice 18, `POLARS_MAX_THREADS=4`, beside two other test runs): the sites 732 s
and 1.9 GB resident; the genotypes 368 s, a 796 MB matrix on disk; both panels written in 143 s. Each `ref` was
checked against GRCh38 in the refget store, and the collection is in each panel's `ref_collection`.

### AADR v66.p1 (`aadr_ancient_sources` and `aadr_archaic`, GRCh37)

From the release's **1240K** files, not Human Origins: Vindija is read at 1,061,414 of the 1240K sites and a quarter
as many of the Human Origins ones. The source groups and the archaic genomes are ported from just-dna-lite
(docs/PROVENANCE.md); what changed is in `just_vcf.ancestry.aadr_sources`' docstring, and chiefly this: v66.p1
splits v62's group labels, so each source's pattern matches the release's own spelling.

**The build states GRCh37, as the `.snp` writes it, and lifts nothing.** lite carries its markers to GRCh38 while
building. Here the two panels are built on the assembly their source is on, and a second pair is made from them by
`just_vcf.ancestry.panel_lift.lift_counts_panel`, which carries the positions with this repository's own
`lift_positions` and says what the lift lost (below). Each panel names its own assembly, and a facet is matched on
that: put to the GRCh37 pair, the public genome of Zenodo 19487816 (GRCh38) answered `assembly_mismatch` for both
methods, which is the right answer and not a result.

| Panel | Groups | Sites | Built in |
|---|---|---|---|
| `aadr_ancient_sources` | `whg` 122, `farmer` 237, `steppe` 217 people, 575 of the 576 pseudo-haploid | 212,648 | 108 s |
| `aadr_archaic` | `vindija` (Vindija.DG), `altai` (AltaiNeanderthal_snpAD.DG), `chimp` (Chimp.REF), `africa` (120 of the 126 Yoruba and YRI) | 185,950 | 55 s, peak 2.89 GB |

Who the sources hold, rule by rule: of 23,089 individuals, 21,640 pass the assessment, 18,535 are read at 100,000
autosomal 1240K sites or more, 17,474 have a group label with no QC qualifier, and 576 match one of the three
patterns inside its years, once each. The ancient panel keeps transversions only (ancient-DNA damage imitates C>T
and G>A): 213,539 of the autosomal, non-palindromic, reference-matched sites, of which 212,648 have at least 20
alleles in every source. The archaic panel keeps the 1,008,055 sites all three genomes read, cut to the 185,950
where Altai and the chimpanzee differ and the baseline has 50 alleles or more — lite's panel from v62.0 kept
185,779, which is near enough to be worth saying and is not the same set.

**To GRCh38, by our own liftover** (2026-12-29, UCSC's `hg19ToHg38.over.chain.gz`, each new `ref` read from the
GRCh38 collection of the refget store). A site is dropped where it does not lift, lands on another chromosome,
lands on the minus strand, or lands where another site lands; where the target's base is the panel's `alt` the two
change places and every group's `ac` becomes `an - ac`. Nothing is complemented and no count is invented.

| Panel | Sites, GRCh37 → GRCh38 | Did not lift | Another chromosome | Minus strand | Alleles changed places | Neither allele the base there |
|---|---|---|---|---|---|---|
| `aadr_ancient_sources` | 212,648 → 212,431 | 84 | 30 | 103 | 372 | 0 |
| `aadr_archaic` | 185,950 → 185,856 | 52 | 0 | 42 | 272 | 0 |

That no site lost its alleles at the target base is worth saying: a lift that had gone to the wrong places would
show there first. Each lifted panel's `parameters` carry `lifted_from`, `lift_chain`, `lift_dropped` and
`lift_swapped`, so it never reads as a panel built on GRCh38.

**The numbers each panel fits for its method**, as single finite values in `fitted`, which `ancient_mixture` and
`f4_ratio` read in place of their defaults:

| Panel | Method | Numbers | Where they come from |
|---|---|---|---|
| `aadr_ancient_sources` | `ancient_mixture` | `distance_limit` 0.095, `min_sites` 50,000, `min_alleles` 20 | the limit is just above the largest distance among **268 present-day diploid Europeans of this release** on these three sources — 0.0902, an `Italian_North`; mean 0.0171, median 0.0156, 99th percentile 0.0560 (measured 2026-12-29, straight from the `.geno` through `ancient.moment_fit`, no VCF in the way). The two floors are chosen, as lite chose them |
| `aadr_archaic` | `f4_ratio` | `min_sites` 90,000, `min_baseline_alleles` 50 | chosen, lite's |

That limit is looser than lite's 0.06, measured the same way on 254 Europeans of v62.0: the sources here are drawn
from v66.p1's finer labels and hold other people, which is exactly why a fitted number belongs to a panel and a
method together and is never carried from one panel to another. On lite's 0.06 two of the 268 would be refused.

**The HGDP panels' numbers are fitted after the build** ("The fitted numbers", below). Their methods are the frequency classifier's and the vote's (RM394,
RM396), whose prior, temperature and "not close" distance are fitted by those items on held-out people; this build
leaves 329 people out for them and names each one in `parameters.held_out`.

**Six baseline people are held out** of the archaic panel's counts (`B_Yoruba-3.DG`, `NA18489.DG`, `NA18873.DG`,
`NA19108.DG`, `NA19185.DG`, `S_Yoruba-2.DG`), because everyone in a panel is pulled towards their own group and a
share measured on one of them would not be a stranger's.

### The first use of them (2026-12-29)

`scripts/ancestry_panel_first_use.py` writes a named individual of the release out as a GRCh37 VCF over the 1240K
sites they were read at, loads it through `just_vcf.load`, and puts it to both AADR panels. Nothing below was tuned:
the panels were built once and these are the first numbers they gave. The run was made before the panels carried
their `fitted` numbers, so the distances were judged against the default limit of 0.06; against the panel's own
0.095 every one of them falls the same way, the `no_fit` refusals at 0.37 and 1.5 included.

| Person | `ancient_mixture` over farmer / steppe / whg | distance | heterozygosity excess | `f4_ratio` Neanderthal share |
|---|---|---|---|---|
| `S_Sardinian-1.DG` | 0.746 / 0.133 / 0.121 | 0.049 | −0.033 | 0.0191 ± 0.0034 |
| `S_French-1.DG` | 0.505 / 0.387 / 0.108 | 0.046 | −0.036 | 0.0164 ± 0.0034 |
| `B_French-3.DG` | 0.408 / 0.451 / 0.140 | 0.008 | −0.003 | 0.0135 ± 0.0033 |
| `S_Orcadian-1.DG` | 0.389 / 0.492 / 0.119 | 0.020 | −0.005 | 0.0180 ± 0.0031 |
| `S_Russian-1.DG` | 0.327 / 0.523 / 0.150 | 0.020 | −0.007 | 0.0196 ± 0.0033 |
| `B_Yoruba-3.DG` (held out) | `no_fit` | 0.373 | 0.048 | 0.0012 ± 0.0022 |
| `NA18489.DG` (held out) | `no_fit` | 0.372 | 0.042 | −0.0001 ± 0.0022 |
| `NA18873.DG` (held out) | `no_fit` | 0.368 | 0.043 | 0.0010 ± 0.0022 |
| `NA19108.DG` (held out) | `no_fit` | 0.378 | 0.036 | 0.0014 ± 0.0023 |
| `NA19185.DG` (held out) | `no_fit` | 0.367 | 0.046 | −0.0038 ± 0.0023 |
| `S_Yoruba-2.DG` (held out) | `no_fit` | 0.374 | 0.043 | 0.0003 ± 0.0023 |
| `Chagyrskaya8.DG` | `no_fit` | 1.500 | −0.953 | 1.0002 ± 0.0016 |
| `Denisova3_snpAD.DG` | `no_fit` | 1.520 | −0.960 | 0.2399 ± 0.0056 |

What that says, and what it does not:

- **The sanity check holds.** Every one of the six held-out Yoruba is within two standard errors of a zero
  Neanderthal share, and every present-day European is between 1.4 and 2.0 %. The Europeans sit a little under the
  2 % usually quoted; nothing here was moved towards it, and whether the gap is the panel, the sites or the ratio is
  not settled by these runs.
- **The two Neanderthal checks come out where just-dna-lite's did**: Chagyrskaya 100.0 % and Denisova 24 %, which
  are the numbers its docs give for the same two genomes on its own v62.0 panel. That is a check of the port, not of
  the truth of either number.
- **The mixtures fall where the published pattern falls**: the Sardinian is farmer-heavy with little steppe, the
  steppe share rises north and east (Orcadian 0.49, Russian 0.52), and every European fits inside the limit
  (distance 0.008 to 0.049, under 0.06). The Sardinian's 0.133 steppe is higher than the literature's near-zero;
  again, not tuned, and the panel states the limit it was measured against, not these numbers.
- **The refusals are right.** A Yoruba is no mixture of three European ancient sources and gets `no_fit` at a
  distance of about 0.37; the two archaic genomes get `no_fit` at about 1.5 with a heterozygosity excess near −0.95,
  which is what a genome called from one read a site looks like.
- **The public genome, on the lifted panels.** Zenodo 19487816's `SIMHIFQTILQ.hard-filtered.vcf.gz` is a GRCh38
  whole genome. Put to the GRCh37 panels it answers `assembly_mismatch` for both methods; put to the GRCh38 pair
  carried there by our own liftover it gives farmer 0.495 ± 0.015, steppe 0.424 ± 0.016, whg 0.081 ± 0.011, at a
  distance of 0.013, fit `inside`; and a Neanderthal share of **0.0209 ± 0.0033**. That is the 2 % the check looks
  for, on a whole genome read through the shipped surface, with a panel this repository built and lifted.

## The distance-weighted vote, and the gates (RM396)

`just_vcf.ancestry.vote_ancestry` is a second reading of a reference-PCA panel, beside `infer_ancestry`, which
is unchanged. D24 settles what each part does: **the vote names the group, a distance cut says "fits none", and
the frequency likelihood (`classify_frequency`) tells close groups apart.** There is no fallback to a broader
group; D23 puts that after phasing.

What the vote does, in order:

1. The facet is read at the panel's sites through `sites.site_dosages`, so the facet's own `absence_means` and
   `exclude_regions` decide what an absent site means, and projected on the sites it read and no others
   (`project_restricted`). A file that lists the person's variants and does not say what its silence means is
   refused with `carriers_only` — the shared check of `_counts_reading`, not a copy.
2. Up to 30 axes (`DEFAULT_VOTE_DIM`, or all a smaller panel stores) are whitened by the pooled
   within-population covariance of the panel's own people, shrunk toward its diagonal by 0.1.
3. The `knn_k` nearest reference people vote, each weighing `1 / (1 + squared distance)`, with 0.01 votes given
   to every group first so none reads as impossible.
4. The log shares are divided by one `temperature` and read as probabilities. Populations the panel's
   `label_merges` names are reported under one label, their probabilities added.
5. The whitened distance to the nearest population centre is `centroid_distance`. Against a cut it gives
   `fits_a_group`: True inside, False beyond — the group is still named, as `within_panel` leaves it named —
   and None with `fits_reason = no_distance_limit` where neither the caller nor the panel states a cut.

**Where the numbers live.** `temperature` and `distance_limit` belong to a panel and this method together, read
on the default axes, the panel's `knn_k` and its populations: asked for another `dim`, `knn_k` or `resolution`,
the vote leaves the panel's numbers unread (temperature 1.0, no cut, `fitted_from = default`). A
panel states them in its meta's `fitted`, a list of `{method, parameters, basis}` read by
`ancestry.fitted.fitted_setting` — the same rule a counts panel's `fitted` goes through, so the two kinds of
panel cannot drift apart. `fitted_from` on the result says `panel`, `caller` or `default`, and `fitted_basis`
what the panel says they were measured on. With none stated the temperature is 1.0 (the vote's log shares
unchanged) and there is no cut. just-dna-lite fitted 0.4467 and 7.68 for its `hgdp_1kg` panel; those hold for
that panel alone and are not defaults here. The panels this repository builds now state their own, measured
on held-out people (below).

**What just-dna-lite measured**, for comparison, on 3,329 held-out people of the `pgsc_HGDP+1kGP_v1` fileset,
five folds, each person projected from their own genotypes (its `docs/ancestry/panel_classifier.md`, round 2):
the weighted vote on 30 axes named the right one of 73 populations for 0.868 of them, the right broad group for
0.994, with an expected calibration error of 0.024; the counted vote on 10 axes, which is `infer_ancestry`'s
rule, 0.803 and 0.994 with an ECE of 0.028; a Gaussian on group centres at 30 axes 0.866 with an ECE of 0.095.
D24 keeps the vote for the calibration, not the accuracy. **Matching those numbers is not the goal**, and
what this repository measured on its own held-out people is below, beside them.

### The gates

`just_vcf.ancestry.gates` answers whether a method may be used at all, over estimates another method has
already made. A method whose groups are all of one part of the world would name one of them for anybody.

| Function | Reads | True | False |
|---|---|---|---|
| `reads_as` | shares or probabilities over groups (`group_mixture`, `classify_frequency`, a vote) | the groups outside the part of the world a method describes sum to no more than `max_outside_share`, and the ones next door to no more than `max_near_share` | either sum is above its limit (`outside_share`, `near_share`) |
| `parents_one_population` | an `AncientMixture`'s `heterozygosity_excess` | no more than `limit` | above it (`excess_heterozygosity`); without a `limit` it is None (`no_limit`) |
| `every` | several gates | all True | any False, whatever stands unknown beside it |

Three answers, never two (charter invariant 9). **A gate over an estimate that did not answer is None with
reason `no_estimate`, never False**: "we could not look" is not "we looked and it fails". A group the shares do
not name is `group_missing`, unknown — an absent group is not a group of share 0. `every` is the Kleene AND, so
one False settles it and one unknown beside only Trues withholds (`unknown_beside_true`); over no gates at all
it is None, because a gate that was never applied has not passed.

The near-group limit is counted apart from the outside one because southern Europeans carry up to 0.27 of
gnomAD's Middle Eastern group while a child of a European and a Druze parent carries 0.33 or more
(just-dna-lite measured both; its limits were 0.13 outside and 0.30 near). **The group names and both limits are
the caller's to pass**: which groups a panel has is the panel's business, and a limit measured against one
panel's groups means nothing against another's. Likewise `parents_one_population`'s limit, which has no
default: the excess a person of one population shows depends on the panel's sources and scatters around 0, so a cut
at 0 refused 9 of 16 made-up people of one population. Without a measured limit the gate is unknown (`no_limit`).

`heterozygosity_excess` is in the table because the ancient mixture's own fit distance does not notice a child
of parents from two populations: the shares describe such a person well and the distance stays small (RM395).
The excess is what sees it. **Which gate a page applies stays the application's**; nothing in the library runs
one by itself.

### The fitted numbers, measured on held-out people (RM396 item 2, 2026-12-29)

A temperature, a prior weight and a distance cut belong to one panel and one method, so each is measured on
people that panel has never seen and written into its own `fitted`. `scripts/ancestry_calibrate.py` is that
run, in three stages (`genotypes`, `pca`, `fit`), and everything below comes out of it.

**Who the people are.** RM402 holds 329 of the fileset's people out of every panel it builds, a tenth of each
region, named in each panel's `parameters.held_out`: AFR 68, AMR 40, CSA 67, EAS 73, EUR 66, MID 15. Their
genotypes are not in the builder's working matrix, so the `genotypes` stage reads them again out of the
`.pgen` at all 265,272 chosen sites — 410 s, a peak of 1.8 GB, 1.2 M of 87.3 M genotypes (1.4 %) unread.

**The split, fixed before the run.** The 329 sorted by IID, the even places fit (165) and the odd places
report (164). **Every number below is on the reporting half unless it says otherwise**, and the fitting
half's own figures are given beside them so that the gap between fitting on people and reading on them is
visible rather than hidden.

**A panel the held-out people are not in.** The installed `hgdp_1kg` panel holds all 3,330 people, the 329
among them, so a temperature fitted on it would be fitted on people who shaped its axes. The `pca` stage
builds `hgdp_1kgp_pca` on GRCh38 from the 3,001 counted people alone, at every fifth of the 243,554 sites the
`hgdp_1kgp_world` counts panel kept (48,711, near the 51,802 the installed panel carries), 71
populations after the two merges lite makes (CEU with GBR, the HGDP Tuscans with TSI; the HGDP `Italian`
sample is renamed `Bergamo`). The merge is in the panel's own `population` column, as the European counts
panel does it, and its `label_merges` is therefore empty: merging the label adds the two populations' **votes**
before the log, where `label_merges` adds their **probabilities** after the softmax, and the first is what
lite does and what a temperature is then fitted against. **224 s and a peak of 2.66 GB**, 16 MB of parquet.
It lives on `/cache` beside RM402's, and like them is neither committed nor shipped. Its leave-one-out
superpopulation accuracy is **0.9933**, against **0.9940** for the installed `hgdp_1kg`: the two panels
separate the broad groups alike.

#### The vote (`pca_weighted_vote` on `hgdp_1kgp_pca`, 30 axes, 71 populations)

| | top-1 | broad group | mean log loss | calibration error |
|---|---|---|---|---|
| report half (164), before, temperature 1.0 | 0.768 | 0.982 | 1.351 | 0.401 |
| **report half (164), after, temperature 0.553** | **0.768** | **0.982** | **0.787** | **0.062** |
| fit half (165), after — fitted on these people | 0.746 | 0.988 | 0.817 | 0.090 |

**Top-1 cannot move with the temperature** and does not: dividing fixed log shares by a positive number
leaves their order alone. What the fit buys is the probability attached to the name — the calibration error
falls from 0.401 to 0.062 and the log loss from 1.351 to 0.787. Casting the 329 votes took 547 s; the scores
are kept in `vote_scores.npz` so a second `fit` run does not repeat it.

The **distance cut** is the 95th percentile of the fitting half's whitened distance to the nearest population
centre, **7.008** (lite's number for its own panel is 7.68). **3.1 %** of the reporting half sit beyond it, where 5 %
is the mark if the two halves are alike; on 164 people that share carries a standard error of 1.7 points, so
the two agree.

#### The frequency classifier (`frequency_likelihood`)

Fitted on the same split: a grid of eleven prior weights from 2 to 1,600 alleles, a temperature fitted by
golden-section search inside each, and the pair with the least fit-half log loss taken.

| Panel | groups | people (fit / report) | prior | temperature | report half before | report half after |
|---|---|---|---|---|---|---|
| `hgdp_1kgp_world` | 6 regions | 165 / 164 | 2 | 3,299.4 | top-1 0.945, loss 37.91, ECE 0.055 | top-1 0.945, loss 0.231, **ECE 0.034** |
| `hgdp_1kgp_europe` | 11 classes | 31 / 35 | 100 | 199.4 | top-1 0.886, loss 62.19, ECE 0.114 | top-1 0.886, loss 0.452, **ECE 0.069** |

On the fitting half, after: the world panel 0.952 top-1, loss 0.247, ECE 0.047; Europe 0.903 top-1, loss
0.440, ECE 0.100.

**The temperature is of the order of a thousand, not of one.** A score here is a log-likelihood summed over a
quarter of a million sites whose genotypes are nowhere near independent draws, so the untempered posterior is
one-hot and a wrong answer costs 38 nats on the world panel and 62 on Europe. That is why the default of 1.0
only orders the groups and says so (`temperature_fitted` False). A first run fitted every panel at 20.0,
which is `fit_temperature`'s own ceiling: the script now refuses a temperature that comes back at either end
of its bracket, and asks for 0.02 to 1,000,000 here.

**The prior weight is identified on Europe and barely on the world panel.** Europe's fit-half loss is a
genuine curve — 1.349 at a prior of 2, least at 0.440 at 100, back to 0.914 at 1,600 — which is what a panel
with classes of 10 to 190 people should show. The world panel's runs the other way and hardly at all, 0.247
at 2 rising to 0.325 at 1,600: its six groups hold 142 to 662 people each, so there is nothing for a prior to
pull, and the least value sits at the grid's lowest point. Each panel's `basis` says which of the two it is,
with the span of the loss. Top-1 did not move with the prior on either panel.

#### Beside just-dna-lite's published figures

lite measured its own weighted vote on 3,329 held-out people of the same fileset, five folds, on **its**
`hgdp_1kg` panel: top-1 0.868, broad group 0.994, calibration error 0.024, at 30 axes, with a temperature of
0.4467 and a cut of 7.68 (its `docs/ancestry/panel_classifier.md`, round 2).

| | ours (164 held-out people) | just-dna-lite (3,329, five folds) |
|---|---|---|
| top-1 over fine populations | 0.768 | 0.868 |
| broad group | 0.982 | 0.994 |
| calibration error | 0.062 | 0.024 |
| temperature | 0.553 | 0.4467 |
| distance cut | 7.008 | 7.68 |

The two fitted numbers land close. The three measures do not, and **matching lite is not the goal** (D24).
What can be supported about the gap:

- **They are not the same panel.** Ours has 48,711 sites chosen one to a 50 kb stretch out of a 10 kb
  candidate list, with **no LD pruning** — lite prunes with `plink2 --indep-pairwise`, which is not a
  dependency here — and without the Ukrainian cohort lite's candidates meet. 71 populations against 73.
- **They are not the same measurement.** Ours is 164 people, a tenth of each region, so a fine population is
  represented by nought to twenty of them; lite's is every one of 3,329 across five folds. At 0.768 on 164
  people the standard error alone is 0.033, so the 0.10 gap is about three of them: real, but measured on a
  sample that small.
- Which of the two does it is **supposed, not measured**. The panels' leave-one-out broad-group accuracies
  are within 0.0007 of each other, so whatever it is does not show at the continental level — consistent with
  the broad-group figures, 0.982 against 0.994.

Not measured here: the counted vote on 10 axes (`infer_ancestry`'s rule, lite's 0.803) on this panel and
these people, which would separate "our panel is weaker" from "our vote reads it differently". It needs a
second pass of the projection and is RM396's one leftover.

### A/T and C/G sites, measured (RM396 item 4)

The two readings of a counts panel disagree today: `ancient_mixture` and `f4_ratio` drop a site whose two bases
are each other's complement (`_counts_reading._usable`), because read from the other strand it looks like the
opposite genotype and nothing in the file shows it; `classify_frequency` and `group_mixture` read them.

**Measured on the RM402 panels (2026-12-29): every one of them holds no such site at all.**

| Panel | Sites | A/T or C/G |
|---|---|---|
| `hgdp_1kgp_world` GRCh38 | 243,554 | 0 |
| `hgdp_1kgp_europe` GRCh38 | 243,070 | 0 |
| `aadr_ancient_sources` GRCh37 | 212,648 | 0 |
| `aadr_ancient_sources` GRCh38 | 212,431 | 0 |
| `aadr_archaic` GRCh37 | 185,950 | 0 |
| `aadr_archaic` GRCh38 | 185,856 | 0 |

Both builders drop them before a panel is written (`ancestry.hgdp`'s site rule, `ancestry.aadr`'s rule 3), so
on these panels the difference between the two readings is exactly zero sites and exactly zero change to any
held-out person's answer; there is nothing to measure beyond the counts above, and a run on held-out people
could only reproduce them.

**The recommendation is to change nothing now**, and to keep the asymmetry written down here rather than
hidden: the drop is right for a panel that carries such sites, and the panels this repository builds carry
none, so making `classify_frequency` drop them too would be a change with no effect that someone would later
have to explain. It becomes a real question the day a panel from elsewhere is read — a panel built by another
project, or one of ours that stops filtering — and then the answer should be the same drop, applied in one
place for all four estimators, with its own item. Until then a panel that holds such sites is read two ways by
two methods, which this table says out loud.


## How the panels are checked

`tests/test_ancestry_panels.py`, opt-in through `JUST_VCF_ANCESTRY_DIR`, draws 12 people a group from the panel's own factors and
asks whether each lands where the panel's own neighbour vote puts the sample they were drawn from (not its label, for
the reason above). Measured 2026-12-16, misplaced people:

| | `1000g` (60) | `hgdp_1kg` (72) | `aadr_ho` (84) |
|---|---|---|---|
| as drawn | 0 | 0 | 0 |
| genotypes moved to other sites | 48 | 59 | 72 |
| alleles swapped at 10% of the sites | 3 | 3 | 11 |

The check cannot see a panel whose files are wrong throughout, since the people come from those files. For that: the
two worldwide panels, built apart, share 24,234 sites with the same alleles, and the mean ALT count differs by more than 0.3 at
one of them; and the two public genomes above are placed alike on both. Until 2026-12-16 the check rebuilt each
group's first sample by rounding its expected genotypes, which pulls a person to the panel's centre.

A second check, beside it (RM346): the same drawn people, two a population, with 20, 40 and 60 % of the panel's
sites removed at random, are placed in the fine population and broad group they are placed in reading every site.
Its control is the projection with an unread site at the panel's mean, which must lose most of them at 40 %.
Measured 2026-12-24, the share kept:

| | `hgdp_1kg` (145) | `1000g` (52) |
|---|---|---|
| fine population, sites read alone, at 20 / 40 / 60 % | 0.95 / 0.92 / 0.89 | 0.98 / 0.96 / 0.96 |
| fine population, mean at unread sites | 0.62 / 0.26 / 0.12 | 0.73 / 0.46 / 0.37 |
| broad group, sites read alone | 1.00 / 1.00 / 0.99 | 1.00 / 1.00 / 1.00 |
| broad group, mean at unread sites | 0.99 / 0.87 / 0.54 | 0.98 / 0.85 / 0.81 |

Its thresholds (0.85 fine, 0.97 broad, under 0.6 for the control) are read off these two panels, so the test runs
once per panel it was measured on (`MISSING_SITES_MEASURED`) and asserts nothing of any other: a panel there
without figures of its own, `aadr_ho` among them, is named in a skip with the reason (RM348 item 3). Each case
holds one panel at a time; on 2026-12-26 they took 19 s (`1000g`) and 62 s (`hgdp_1kg`).

AADR is a published research dataset. The builder reads it from the caller's path and nothing derived
from it is in the repository: the tests write synthetic EIGENSTRAT files with made-up individuals.

## Combining estimates from several panels

`consensus(estimates)` folds each estimate's vote and proportions onto the five 1000 Genomes groups.
Panels that share reference samples are one witness: their methods see the same people at the same
sites, so agreeing with each other is not more evidence. Inside a witness the answer is the mean of
its readings, with their spread per group beside it; witnesses are multiplied as independent only
where the caller declares their panels' reference samples disjoint. Nothing here can tell that from
the panels, so by default every panel given is one witness:

```python
fused = consensus([infer_ancestry(loaded, panels, "aadr_ho"), prive_proportions(loaded, panels)])
# one witness, combination "mean"
fused = consensus([...], disjoint_panels=[("aadr_ho", "prive")])
# two witnesses, combination "product_of_means": only if the caller knows no person is in both
```

Which of the panels above share people: `hgdp_1kg` holds `1000g`'s (HGDP+1kGP is the two projects
together); `aadr_ho` holds 1000 Genomes people (hu6ABACE's nearest population in it is `GBR`; read from its
labels, not checked by sample id), so it shares with both. Privé's groups are drawn from UK Biobank participants (Privé 2022); whether any of
them is in another panel here has not been checked, so no pair of these panels is known disjoint. The rule and
what was rejected for it are in docs/SCHEMA.md, "Combining ancestry estimates".

## Testing against a panel

`JUST_VCF_ANCESTRY_DIR` names one directory holding any of the above, and may hold AADR's
`compatibility_HO` release at its top level or one directory down (`dataverse_66p1/`):
`tests/test_ancestry_aadr.py` then builds `aadr_ho` from it into a temporary directory and places
PGP-HMS hu6ABACE, read from `JUST_VCF_SAMPLES_DIR`, with the GRCh37 store `JUST_VCF_TEST_REFERENCE_DIR`
names; it skips without any of the three. `tests/test_ancestry_panels.py`
draws people from the Privé groups' own frequencies, and rebuilds each PCA panel's reference samples
from its stored factors, and checks each lands in its own group or on that group's border with one
other (above), and that a shuffled copy of the panel fails the same check. Both skip without the
variable; the check's rule itself is tested always, on a synthetic panel.

## The frequency classifier and the group mixture (RM394)

Two estimators read a panel of the layout above, both in `just_vcf.ancestry.frequency`, both behind the `[ancestry]`
extra, both reading a facet through `ancestry.sites.site_dosages` with `exclude_regions` and nothing of their own:

```python
panel = load_panel(panel_dir, "hgdp_eur", "GRCh38")
named = classify_frequency(loaded, panel)                       # probabilities over the panel's groups
mixed = group_mixture(loaded, panel, n_bootstrap=100, seed=0)   # shares, with a block bootstrap
```

**`classify_frequency`** is a naive-Bayes classifier over the panel's groups. Each group is described at a site by
how many of its alleles are `alt` (`ac` of `an`), and a genotype's probability in it is the beta-binomial one for
two alleles, the group's counts shrunk toward the mean of all the groups' frequencies by a prior worth
`prior_alleles` alleles, so a group of 15 people is pulled further than one of 210. The log-likelihoods are summed
over the sites read, divided by one `temperature` and normalized over the groups. The temperature is there because
people of one group are not independent draws from one frequency vector; without a temperature fitted for the panel
the probabilities order the groups and are not calibrated, and `temperature_fitted` is False. The two HGDP+1kGP
counts panels state one measured on their own held-out people ("The fitted numbers" above), and it is of the order
of a thousand, which is how far from independent a quarter of a million linked sites are. It needs the sample
sizes, so it refuses a frequency-only panel (`frequencies_only`, from `AncestryPanel.carries_counts()`): no n
is assumed. `groups=` answers over a subset, which is how a worldwide panel is read as, say, its European groups.

**`group_mixture`** fits maximum-likelihood shares `q` over the panel's fixed frequencies: with `p = sum_k q_k f_k`
each of the person's two alleles carries `alt` with probability `p` (Hardy-Weinberg inside each group), so the
copies read are Binomial(2, p); EM with SQUAREM, never lowering the likelihood. Frequencies are kept within
`[af_floor, 1 - af_floor]`. With `n_bootstrap` replicates, whole stretches of `block_bp` base pairs are drawn with
replacement, so linked sites travel together: `proportion_errors` is the draws' standard deviation per group and
`proportion_low`/`proportion_high` their 2.5th and 97.5th percentiles. **The sites are sorted before the blocks are
drawn**, since a panel's file order carries no meaning. `broad_shares` sums the shares over the broad groups the
panel folds its groups onto (`UNASSIGNED_BROAD_GROUP` for those that fold onto none), and each broad interval comes
from the draws summed within each draw, never from its members' ends added: within one broad group a draw that gives
one member more gives another less. It reads frequencies alone, so a frequency-only panel runs.

**What they do not say.** A probability is how sure the classifier is among one panel's groups; a share is "like
this reference group", which reference groups' allele frequencies explain the genome best. Neither says where anyone
comes from, neither is clinical, and a person from a population the panel lacks still gets the nearest groups — as a
mixture of them, or as the nearest one. Both answer unknown with a reason (charter invariant 9): `too_few_sites`
(`min_sites`, `coverage_floor`), `frequencies_only`, `no_group_data`, `group_missing`, `assembly_unknown`,
`assembly_mismatch`, `carriers_only` — the same words the ancient mixture and the f4 ratio answer with. `min_sites`
comes from the caller, else from the panel's `fitted` entry for the method, else from `FREQUENCY_MIN_SITES`, as those
two read theirs; a group the panel lacks is `group_missing`, not an exception. Where the sites fitted lie in fewer than
20 stretches of 5 Mb, the mixture answers its shares with no errors and says why (`error_reason = too_few_blocks`):
every draw would come from the same few stretches.

**A file read only where the person carries ALT is refused** (`carriers_only`, the check described above for the ancient
mixture, shared by all four estimators and no second rule for absent sites). Both weigh the genotypes read against the
groups' frequencies, so a file that lists variants alone and does not say what its silence means (an exome, a lifted or
an imputed file) leans towards ALT at every site it was read at. Measured on made-up populations drifted from one
ancestor, 24,000 sites, before the check was shared (2026-12-29): of 20 people of one of two close groups, the
classifier named the *other* group for 16, against 0 of 20 when the same files' silence read as reference; the mixture's
share of the wrong group rose from 0.14 to 0.55. On three well-separated groups the name stayed right and the mixture
moved from 0.98 to 0.72 of the true group. About 36 to 40 % of the panel's sites are read that way, over the 0.2
coverage floor, so no other gate caught it.

**Fitted numbers belong to a panel and a method.** `prior_alleles` and `temperature` come from the caller, else
from the panel's own `fitted` entry for `frequency_likelihood` where it has one, else from the module's
defaults (60 alleles, temperature 1); every answer says which (`fitted_from`, `fitted_basis`). 60 is just-dna-lite's,
chosen on its own European panel by the log loss of five folds; on another panel it is a starting point, not a
measured value. The floors (`FREQUENCY_MIN_SITES` 1,000 sites, `DEFAULT_COVERAGE_FLOOR` 0.2) are chosen, not measured
here.

Tests: `tests/test_ancestry_frequency.py`, on counts panels built from made-up people whose frequencies are known
there. The classifier's log-likelihoods are recomputed in the test from the beta-binomial through `math.lgamma`, and
the mixture's truth is a person drawn with one allele from each of two groups. Two controls that must fail: a panel
whose group labels are shuffled among its reference people (watched failing 2026-12-28: on the true panel each of the
three people is named their own group, on the shuffled one the Sardinian is named Irish, and the likelihood spread
between groups falls to under a fifth), and a person drawn from a fourth population no panel group holds (watched
failing: fitted as 0.36/0.38/0.26 where a panel person is fitted as 0.96 to 0.98 of one group).

### Against just-dna-lite's published shares (RM394, measured 2026-12-28)

The mixture was run on the two consented-public genomes against just-dna-lite's own gnomAD v4.1 marker table
(`gnomad_aims.parquet`, 250,292 markers on GRCh38, frequencies without counts), converted into a frequency-only
panel of our layout for the run and never copied into this repository: its licence is unreviewed. just-dna-lite's
figures are its `restore` column in `docs/ancestry/gnomad_admixture.md` (measured 2026-12-23).

| Genome | Group | just-dna-lite | ours | difference |
|---|---|---|---|---|
| Zenodo 18370498 (`antonkulaga.vcf`, DeepVariant) | nfe | 0.783 | 0.795 | +0.012 |
| | fin | 0.168 | 0.164 | −0.004 |
| | sas | 0.020 | 0.016 | −0.004 |
| | asj | 0.019 | 0.019 | 0.000 |
| | mid | 0.010 | 0.007 | −0.003 |
| | afr, amr, eas | 0.000 | 0.000 | 0.000 |
| Zenodo 19487816 (`SIMHIFQTILQ.hard-filtered.vcf.gz`, DRAGEN) | nfe | 0.620 | 0.637 | +0.017 |
| | asj | 0.242 | 0.241 | −0.001 |
| | mid | 0.087 | 0.079 | −0.008 |
| | fin | 0.050 | 0.043 | −0.007 |
| | afr, amr, eas, sas | 0.000 | 0.000 | 0.000 |

So the port gives just-dna-lite's answer: the largest difference over both genomes and all eight groups is 0.017,
against its own two readings of one genome (`restore` and `truncated`) differing by up to 0.10, and against
bootstrap intervals about ±0.10 wide for a large share. `tests/test_ancestry_lite_mixture.py` allows 0.03, a limit chosen after
the measurement; it passes at that limit on both genomes (2026-12-30, RM403's branch).

**Where the two differ, and why ours stands** (D24: matching just-dna-lite checks the port, it is not the goal):

- **More sites are read.** On the DRAGEN genome we read 250,289 of 250,292 markers (124,650 from rows, 125,639
  from the facet's silence, 3 unusable), where just-dna-lite read 245,127 (124,572 called, 120,555 restored, 5,163
  absent and not restorable, 2 unreadable). On the DeepVariant genome, 250,236 against 243,728. The difference is
  its restoration gates: a passing call within 10 kb, nothing dropped by the quality filter, and the hard-region
  mask. Here the facet's `absence_means` decides (charter invariant 11) and a region file is the caller's to pass
  (`exclude_regions`); what the two rules do case by case is "Absent sites" above. The shares differ by at most
  0.017 in all; what the region mask accounts for is the next point.
- **Both shares lean the same way**: ours gives `nfe` a little more and the small groups a little less on both
  genomes. We read 5,162 and 6,508 more markers.
- **Our reading hardly moves with just-dna-lite's region map** (RM403, measured 2026-12-30: the map,
  `GRCh38_alllowmapandsegdupregions.bed.gz`, as `exclude_regions`; 6,835 sites out on each genome). `nfe` goes from
  0.7947 to 0.7942 and from 0.6368 to 0.6355, and no share moves by more than 0.002. just-dna-lite's published
  column left out the unlisted markers inside the map and kept the listed ones, and its shares moved by 0.009 and
  0.008 when it left both out (0.783 to 0.792, 0.620 to 0.628). With both out on both sides `nfe` differs by 0.002
  and 0.008, where the table has 0.012 and 0.017: about 0.009 of each difference goes with the mask, and what makes
  the rest was not measured.
- **Ours takes about a quarter of the CPU time** (RM403, 2026-12-30, Zenodo 18370498, two threads, 20 bootstrap
  replicates): 263 s here, `load` 118 s and `group_mixture` 145 s; 991 s in just-dna-lite's own steps, `normalize_vcf` 236 s,
  `read_sample` 9 s, the fit with its bootstrap 746 s. Its `normalize_vcf` loads through the released just-vcf it has installed.
  CPU seconds, one run each, since other runs shared the machine and wall times say little.
- **No hard-region mask is applied by default**, so a repeat-rich region's sites enter the fit. just-dna-lite
  measured 0.8 to 0.9 points of movement from leaving about 3,300 markers out; a caller who wants that reading
  passes the map as `exclude_regions`; the result counts the sites it took out (`n_sites_excluded_region`).
- **The column compared is the one read the way we read these files.** The shares above are just-dna-lite's with
  the markers its file lists inside hard-to-read regions kept, which is our default reading. Its shipped model
  (`gnomad_mixture` version 3, its docs/ANCESTRY.md "The two public genomes") leaves those 3,246 and 3,323
  markers out and reads non-Finnish European 0.792 and 0.628 against our 0.795 and 0.637, Finnish 0.163 and
  0.046 against 0.164 and 0.043: nearer still, though by a reading we did not run.

**The classifier could not be compared.** just-dna-lite's European model file (`european_population.npz`, 11
European groups, 185,292 sites) is not on this machine — only its gnomAD marker table is — and nothing was
downloaded for this. The classifier is checked against made-up panels with known truth
(`tests/test_ancestry_frequency.py`) and against the beta-binomial recomputed there; comparing it with
just-dna-lite's published European probabilities waits for that file, or for a panel of our own over those groups
(RM402).

## just-dna-lite's published answers beside ours (RM397, 2026-12-30)

`scripts/ancestry_lite_comparison.py` puts one of the two consented-public genomes (Zenodo 18370498, a Ukrainian; Zenodo
19487816, a Romanian) to every method here and writes the answers beside the panel they came from. just-dna-lite's
figures are its docs/ANCESTRY.md, "The two public genomes". Of its model files three are published (dataset
`just-dna-seq/ancestry-models` at f67d4c4) and were read locally, their hashes checked; `ancient_panel.parquet` and
`european_population.npz` are published nowhere, so those two models are compared on our panels alone.

| just-dna-lite's model | Panel here | Ukrainian: lite / ours | Romanian: lite / ours |
|---|---|---|---|
| `superpopulation` | `1000g`, `hgdp_1kg` | EUR 0.98 / EUR 1.0 on both | EUR 0.97 / EUR 1.0 on both; `within_panel` False on `hgdp_1kg` (ratio 1.48) |
| `fine_population` | its own, `hgdp_1kg` | CEU_GBR 0.92, FIN 0.01 / CEU_GBR 0.96, FIN 0.01 | TSI 0.89, CEU_GBR 0.06 / TSI 0.88, CEU_GBR 0.07 |
| its distance, cut 7.68 | the same | 9.29, not close / 8.04, not close | 8.63, not close / 8.23, not close |
| `fine_population` | ours, `hgdp_1kgp_pca` | CEU_GBR 0.92 / CEU_GBR 0.92 | TSI 0.89 / TSI 0.92 |
| our distance, cut 7.01 | the same | not close / **6.49, fits** | not close / **5.60, fits** |
| `european_population` | ours, `hgdp_1kgp_europe` | Eastern European 0.98 / **CEU_GBR 0.44, Russian 0.42** | Tuscan 0.69 / Tuscan 0.68 |
| `gnomad_mixture` | its own | differs by at most 0.012 | differs by at most 0.017 |
| `ancient_mixture` (hunter-gatherer, farmer, steppe) | ours, `aadr_ancient_sources` | 0.159, 0.400, 0.441 / 0.149, 0.392, 0.459 | 0.084, 0.499, 0.418 / 0.081, 0.495, 0.424 |
| `neanderthal_share` | its own, and ours | 1.8 % (1.1 to 2.5) / 1.8 % (1.1 to 2.4) on both | 2.1 % (1.4 to 2.7) / 2.1 % (1.4 to 2.7) on both |
| the European gate (0.13 outside, 0.30 near) | its gnomAD shares | passes / passes | passes / passes |

The gnomAD rows are "Against just-dna-lite's published shares" above. The two archaic panels rest on different AADR
releases (v62.0 and v66.p1) and give shares within 0.0001 of each other.

**What differs, and why:**

- **"Fits none" depends on the panel, and ours misses both people.** On just-dna-lite's panel with its numbers our vote
  says "not close" for both, as it does. On our own panel both pass. Neither person's population is in either panel, so
  "not close" is the better answer. Our cut, 7.01, is the 95th percentile over people of every region, and Americans
  and South Asians spread wider than Europeans do: the 66 held-out Europeans lie at a median of 4.56 and none beyond
  6.14. The Ukrainian at 6.49 is farther out than all 66, the Romanian at 5.60 farther than 63 of them. RM408 measures a
  cut for each broad group. **Until then a caller who wants just-dna-lite's warning reads its panel with its numbers**
  (`temperature` 0.4467, `distance_limit` 7.68, its label merges).
- **The two distances on its panel are not equal** (8.04 against 9.29, 8.23 against 8.63). The arithmetic is the same:
  just-dna-lite's own whitening, vote and softmax were run beside ours on 200 made-up panels and agree to the last bit or
  within 1e-18 (with 19 neighbours for 20, as a control, they do not); the distance to the nearest centre is one formula in
  both, read and not run, and just-dna-lite keeps its model in 32-bit floats. The sites are not: ours reads 50,642 and 51,068 of 51,802, it read 51,474 and
  51,206. Supposed, not measured, to be the cause. The verdict and the leading population are the same.
- **No Eastern European group.** just-dna-lite's comes from 96 Ukrainian genomes (GigaDB 100835) our panel does not hold,
  so the Ukrainian genome falls between the two nearest groups we have, and the small margin (0.02) says so. A panel with
  that group would answer it; the method is not what is missing.
- **The European classifier's other answers are on other sites** (243,070 of ours, 185,292 of its) and other reference
  people, so Tuscan 0.68 against 0.69 is agreement, not a check of the port.

**Which of our names replaces which of its functions**, all under `just_vcf.ancestry`:

| just-dna-lite | just-vcf | What the caller passes |
|---|---|---|
| `fine.classify`, `read_panel_dosage`, `project_dosage` | `vote_ancestry` | the panel; `temperature`, `distance_limit` and `merges` where the panel does not state them (`hgdp_1kg` does not) |
| `fine.fit_whitening`, `weighted_votes` | `fit_whitening`, `weighted_votes` | |
| `european.read_sample`, `classify` | `classify_frequency` | a counts panel; the prior and temperature from its `fitted`, or its own 60 alleles and 158.5 |
| `european.fit_temperature`, `posterior` | `fit_temperature`, `probabilities_at` | |
| `mixture.estimate_sample`, `block_bootstrap` | `group_mixture` | the marker table as a layout panel; the hard-region map as `exclude_regions` |
| `ancient.estimate_sample` | `ancient_mixture` | a counts panel; `distance_limit` from it, or its own 0.06 |
| `neanderthal.estimate_sample` | `f4_ratio` | the panel, and which group is `source`, `sister`, `outgroup` and `baseline` |
| `compute.european_gate`, `reads_as_european` | `reads_as`, joined by `every` | the group names and both limits |

just-dna-lite's marker and count tables become our panels through `write_panel`; the script's `gnomad`, `neanderthal` and
`ancient` functions are the three conversions.
