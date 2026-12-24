# Proposal: say when a person fits none of a panel's groups (from a reading of GenoPred)

By the pm seat, 2026-12-24, on the person's word ("Run analysis of genopred ancestry logic, whether we can/should borrow
something"). For the lead to file and size. GenoPred read at commit 278467b (2026-06-24), not run. It is GPL-3.0 and just-vcf is
MIT: no code of it may be copied; what follows is written from the idea and our own measurements.

## Answer

Take one idea, in a form of our own: an estimate that says the person is far from everyone in the panel. Everything else
GenoPred does for ancestry we already do at least as well, or it belongs to just-prs.

## What GenoPred does, beside ours

| Step | GenoPred | Ours | Take it? |
|---|---|---|---|
| Sites the file lacks | the PCA is rebuilt for each target on the sites both have | the panel's PCA restricted to the sites read (RM346) | no, same aim without the raw panel |
| Projection | plain score on the loadings | OADP, which corrects the shrinkage of a projected person | no |
| Group | elastic net on 6 PCs, trained on the reference | vote of the 20 nearest reference people | no: measured below, no useful gain |
| Uncertainty | the model's probability | vote, margin, leave-one-chromosome-out jackknife | no |
| Fits no group | probability of 0.95 or less is left unassigned; optional rule of 3 SD on every PC | **always names a group** | **yes, by distance, which did better than either rule** |
| Long-range LD regions | 24 regions removed before the PCA | not removed | no for the two worldwide panels, measured below; `aadr_ho` unchecked |
| Mixtures of groups | none | proportions with errors, two methods | nothing to take |
| Score adjusted by position on the PCs, not by group | mean and variance of each score modelled on the PCs | not ours: just-prs scores | an idea for just-prs, below |

## Measured

On just-prs's published `1000g` and `hgdp_1kg` panels (GRCh38), with this tree's `just_vcf.ancestry`. No personal genome was used.

**The gap.** `1000g` has no Middle Eastern group. 40 people of `hgdp_1kg`'s, drawn from that panel's stored factors at the 24,234
sites the two share, were placed on `1000g`: every one is given another group, and **16 of the 40 with a vote of 0.95 or more** (18 in
an earlier draw). The Mozabites mostly come out `AMR`. Nothing in the estimate says the panel lacks their group.

Three ways to notice, checked against people whose populations `1000g` does hold (they are in both panels; own sample left out; drawn the
same way). Both cuts are set on a separate 100 such people, 20 a group: the 95th percentile of the distance, and the mean and SD on 6 PCs.

| People | Vote below 0.95 | Outside 3 SD on some PC | Mean distance to the 20 neighbours past the cut |
|---|---|---|---|
| in the panel, should pass (100) | 0% | 4% | 6% |
| Middle Eastern, should be flagged (40) | 60% | 75%, none of 4 Mozabites | 98% |

Other populations `1000g` does not hold, inside a broad group it does: distance flags the Hazara (5 of 5), Yakut (5 of 5) and most Sardinians
(6 of 8), few or none of the Basques, French, Yoruba, Karitiana, Balochi and Kalash; 3 SD flags the Balochi, Brahui, Kalash and
Makrani, all of them. In an earlier draw with fewer people behind each cut, distance also flagged 2 of 6 Japanese, a population the panel holds under
another cohort; in this one none of 5. Flagged is therefore not the same as wrongly placed: a Sardinian called European is right, and far.

**Classifier.** Five folds on the reference people, right group: vote 99.65% and 99.34%, an elastic net on 6 PCs 99.77% and 99.70%
(`1000g`, `hgdp_1kg`). Both reach 99.9% or more on people past 0.95. A trained model to ship and version is not worth 0.1 to 0.4 points.

**Long-range LD**, the first 10 PCs of the two worldwide panels, which just-prs prunes for LD before the PCA. GenoPred's regions hold 1.3% and 1.6% of the panels' sites and 1.1 to 2.0% of any PC's weight; no 5 Mb window
holds more than 0.6%. No PC follows one region, so removing them would change next to nothing there. (The regions' build is not stated; taken as GRCh37's and used on GRCh38, so approximate.)

## Proposed

1. **`AncestryEstimate` gains the distance**: the mean distance to the neighbours that voted, and where that falls among the
   panel's own people of the leading group. Numbers, with the group still named. Additive, so minor.
2. **A flag derived from it, Kleene**: within the panel's range, outside it, or unknown where the panel cannot say.
   The estimate still answers: a Sardinian is European, and far. A caller wanting GenoPred's behaviour withholds on the flag.
3. **The consensus should not count a far placement as full evidence.** How is the lead's; at least it carries the flag.

Open, to be settled in the build:

- **The cut must be made like for like.** Projected people sit farther out than the panel's stored coordinates: with a cut
  taken from those, 75% of South Asians and all East Asians drawn from `hgdp_1kg` were flagged. It has to come from people projected as a facet is, at a like
  coverage; how the cut moves with coverage was not measured.
- **Real genotypes.** People drawn from factors carry only the 40 stored dimensions. Repeat on held-out HGDP genotypes, with RM348's first item, before a default is set.
- **`aadr_ho`**, which we build without LD pruning and with 20 PCs, was not on disk: run the long-range LD check on it, and the distance too.
- **The numbers of people here are small** (3 to 15 a population), so a share can move by 10 points or more between draws.

Charter check: invariant 9, "Unknown is a value", for anything answering a question. This closes a case where the answer reads as
certain and is not. No conflict seen.

## For just-prs, not for us

GenoPred also scales a polygenic score by where the person lies on the PCs: across all reference people it models the score's mean and
variance on the PCs, then standardises the person by the values predicted for them. It suits people between groups, whom one
group's curve fits badly. just-prs uses the group's curve. We already give what it would need from us, the person's coordinates and their errors
(`pc_coords`, `pc_errors`) and the reference people's (`load_pca_panel`); it would also need each reference person's score. Theirs to weigh.
