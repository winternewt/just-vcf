"""The answer every ancestry function gives: `AncestryEstimate` (charter invariant 9).

An estimate places a genome relative to the groups of one reference panel. It is a statistical
estimate with its uncertainty, never a statement of anyone's identity, and it can be "unknown": then
`estimate` is None and `reason` says why. Nothing here defaults to a group.
"""

from pydantic import BaseModel, ConfigDict, field_validator, model_validator

ANCESTRY_METHODS: frozenset[str] = frozenset(
    {"pca_knn", "pca_weighted_vote", "prive_qp", "consensus", "frequency_likelihood", "group_mixture"}
)
"""How an estimate was made. Grows additively, so it is a validated vocabulary, not an enum.

- `pca_knn`: projection onto a reference PCA (FRAPOSA's OADP), then a k-nearest-neighbour vote among
  the panel's reference samples; `proportions` are the PCA-centroid mixture (`pca_nnls`).
- `pca_weighted_vote`: the same projection read on more axes, whitened by the pooled within-population
  covariance, the nearest reference samples weighted by distance and the log shares divided by one
  temperature (`ancestry.vote.vote_ancestry`, RM396, D24). An added reading, not a change to `pca_knn`.
- `prive_qp`: Privé's worldwide reference (UK Biobank, 21 groups): projection onto its published PCs,
  then group proportions by simplex-constrained least squares.
- `consensus`: the answered estimates combined over five continental groups, one panel's methods as
  one witness (`consensus.consensus`, `CONSENSUS_COMBINATIONS`).
- `frequency_likelihood`: the likelihood of the genotypes under each group's allele frequencies on a panel of
  `ancestry.panels`' layout, a small group shrunk by a prior worth so many alleles, one temperature
  (`ancestry.frequency.classify_frequency`, RM394).
- `group_mixture`: maximum-likelihood shares over such a panel's fixed group frequencies, with a block bootstrap
  (`ancestry.frequency.group_mixture`, RM394); `proportions` are that fit.
"""

ANCESTRY_REASONS: frozenset[str] = frozenset(
    {
        "assembly_unknown",
        "assembly_mismatch",
        "panel_missing",
        "too_few_sites",
        "carriers_only",
        "group_missing",
        "no_estimates",
        "no_continental_groups",
        "frequencies_only",
        "no_group_data",
    }
)
"""Why an estimate is unknown. Grows additively.

- `assembly_unknown`: the facet's `assembly_label` is null, so its positions cannot be placed on the
  panel's assembly. Positions are never matched on an assumed build.
- `assembly_mismatch`: the facet's assembly is not the panel's (no liftover happens here).
- `panel_missing`: the panel path holds no panel of the asked name.
- `too_few_sites`: too few panel sites could be read from the facet (`coverage_floor`, `min_sites`), or, on a
  reference-PCA panel, no more than its `dim_online` whatever the floor (`pca.spans_kept_sites`: the projection on
  so few sites has no residual for OADP to augment with); `detail` says which.
- `carriers_only`: the file lists variants and does not say what its silence means, so it was read almost only where
  the person carries `alt` and every frequency read off it leans that way (`sites.carriers_only`, RM395, RM404). A consensus
  of estimates every one of which is unknown for this reason gives it too.
- `group_missing`: a group the caller asked for is not in the panel (`ancestry.frequency`, as `ancient_mixture` and
  `f4_ratio` answer it).
- `no_estimates`: a consensus was asked of estimates none of which answered (`carriers_only` where that is why none did).
- `frequencies_only`: the panel states frequencies without the alleles behind them, and the method reads
  that sample size (`AncestryPanel.carries_counts()`); no n is assumed for it.
- `no_group_data`: the panel holds loadings and nothing per group, so a frequency method has nothing to read.
- `no_continental_groups`: the estimates answered, but every group they put weight on folds onto none of
  the five continental groups (an `aadr_ho` placement in Central Asia or Siberia), so a consensus over
  those groups has nothing to read.
"""

ERROR_METHODS: frozenset[str] = frozenset({"block_bootstrap", "chromosome_jackknife"})
"""How an estimate's standard errors (`proportion_errors`, `pc_errors`) were computed. Grows additively.

- `block_bootstrap`: `prive_qp`'s, a bootstrap over contiguous blocks of the sites read; Privé's
  projection and centroids are sums over sites, so a resample is one weighted sum.
- `chromosome_jackknife`: `pca_knn`'s, a weighted delete-one-block jackknife whose blocks are the
  autosomes the facet and the panel share (Busing, Meijer and van der Leeden 1999, as ADMIXTOOLS uses
  it); each replicate projects the facet again by OADP on the other autosomes' sites
  (`pca.chromosome_jackknife`).
"""

JACKKNIFE_REASONS: frozenset[str] = frozenset({"not_requested", "too_few_blocks", "too_few_sites_per_block"})
"""Why a `pca_knn` estimate that answered carries no jackknife (`jackknife_reason`). Grows additively.

- `not_requested`: the caller passed `jackknife=False`.
- `too_few_blocks`: fewer autosomes with a site read than `MIN_JACKKNIFE_BLOCKS`
  (`n_jackknife_blocks` says how many), too few for a standard error worth reporting.
- `too_few_sites_per_block`: leaving some autosome out would keep no more sites read than the panel's
  `dim_online`, so that replicate's online loadings already span every kept site and OADP has nothing
  to augment them with (a panel, or a facet's reading of it, of a few dozen sites). Decided from the
  sites read per autosome, before any replicate is projected; `n_jackknife_blocks` still counts the
  blocks. Panel sites were counted, read or not, until RM346.
"""

FITS_REASONS: frozenset[str] = frozenset({"no_distance_limit"})
"""Why an answered `pca_weighted_vote` estimate says neither that it fits a group of the panel nor that it
fits none (`fits_reason`). Grows additively.

- `no_distance_limit`: neither the caller nor the panel states a cut for this panel and this method, read on
  the axes, neighbours and resolution it was fitted at. A cut is
  a quantile of that panel's own people's distances and means nothing on another, so none is assumed.
"""

WITHIN_PANEL_REASONS: frozenset[str] = frozenset({"not_requested", "too_few_group_samples"})
"""Why a `pca_knn` estimate that answered says neither within nor outside the panel's range (`within_panel_reason`).
Grows additively.

- `not_requested`: the caller passed `check_range=False`.
- `too_few_group_samples`: the leading group has fewer reference samples than `MIN_DISTANCE_REFERENCES`, too
  few to say how far from their neighbours the group's own people sit (a numbered AADR sub-group at
  `resolution="population"`, a panel's group of a handful of people). The distance is still reported.
"""

PROPORTION_METHODS: frozenset[str] = frozenset({"pca_nnls", "prive_qp", "group_mixture"})
"""How `proportions` were computed. `pca_nnls` and `prive_qp` are a projection-space approximation, not
haplotype-level admixture; `group_mixture` is a maximum-likelihood fit over a panel's group frequencies, and
likewise says which reference groups explain the genome, never where anyone comes from."""

CONSENSUS_COMBINATIONS: frozenset[str] = frozenset({"mean", "product_of_means"})
"""How a consensus combined its witnesses (a witness: the estimates whose panels are not known to have
disjoint reference samples, `ConsensusWitness`). Grows additively.

- `mean`: one witness and no prior. The answer is the mean of the witness's readings, which gives the
  leader no more than the most any one reading gave it: agreement does not sharpen it.
- `product_of_means`: two or more witnesses, or a prior. Each witness's mean, smoothed, is one factor of
  a product, as independent evidence is; the prior is one more.
"""

CONSENSUS_READINGS: frozenset[str] = frozenset({"probabilities", "proportions"})
"""Which distribution of an estimate a witness read: its `probabilities` (`pca_knn`'s neighbour vote) or
its `proportions` (`pca_nnls`, `prive_qp`). One estimate can give a witness both."""


class WitnessReading(BaseModel):
    """One distribution a consensus read, folded onto `CANONICAL_SUPERPOPS`."""

    model_config = ConfigDict(frozen=True)

    panel: str
    method: str
    """The estimate's `method`."""
    reading: str
    """`probabilities` or `proportions` (`CONSENSUS_READINGS`)."""
    facet_ids: tuple[str, ...] = ()
    distribution: dict[str, float] = {}
    """Over the five continental groups, summing to 1; empty for a reading left out because none of its
    groups folds onto one of them."""
    within_panel: bool | None = None
    """The estimate's `within_panel` (a `pca_weighted_vote`'s `fits_a_group`): False where the person lies beyond the range of that panel's own people
    of the group it named, so this reading says where they lie nearest, not that the panel holds their group."""

    @field_validator("reading")
    @classmethod
    def _known_reading(cls, value: str) -> str:
        if value not in CONSENSUS_READINGS:
            raise ValueError(f"unknown consensus reading {value!r}; known: {sorted(CONSENSUS_READINGS)}")
        return value


class ConsensusWitness(BaseModel):
    """The readings a consensus took as one witness: every estimate on these panels.

    Panels are one witness unless the caller declared their reference samples disjoint, since two
    methods on one set of reference samples and sites are not independent evidence. `mean` is what the
    witness says; `spread` is how far its readings disagree, per group the largest value a reading gave
    it minus the smallest (0 for a witness of one reading).
    """

    model_config = ConfigDict(frozen=True)

    panels: tuple[str, ...]
    readings: tuple[WitnessReading, ...] = ()
    mean: dict[str, float] = {}
    """The readings' mean per continental group; empty when every reading was left out."""
    spread: dict[str, float] = {}
    left_out: tuple[WitnessReading, ...] = ()
    """Readings none of whose groups folds onto a continental group; they enter neither `mean` nor
    `spread`."""
    set_aside: tuple[WitnessReading, ...] = ()
    """Readings of an estimate placed beyond its panel's range (`within_panel` False), set aside because another
    estimate in the consensus, within its own panel's range (`within_panel` True), gave a reading (RM363). They
    enter neither `mean` nor `spread`. Beside estimates that are far too, or that cannot say (`within_panel`
    None, as `prive_qp`'s), none is set aside: they answer, and the consensus is far."""


class AncestryEstimate(BaseModel):
    """A genome's placement against one reference panel, or the reason it could not be placed.

    `bool(estimate)` is True only when it answered. The site counts say how much of the panel the
    answer rests on, and how much of that came from absences read as reference rather than from rows
    the source wrote.
    """

    model_config = ConfigDict(frozen=True)

    method: str
    panel: str
    """The panel's name (for a consensus, the names it combined, `+`-joined, sorted)."""
    panel_assembly: str | None = None
    facet_ids: tuple[str, ...] = ()
    facet_assembly: str | None = None
    reason: str | None = None
    """Null exactly when the estimate answered. A value from `ANCESTRY_REASONS` otherwise."""
    detail: str | None = None
    """The reason in words, with the numbers behind it."""

    estimate: str | None = None
    """The panel group the genome lies nearest: the neighbour vote's leader (`pca_knn`), the largest
    proportion (`prive_qp`) or the combined support's leader (`consensus`). None = unknown."""
    probabilities: dict[str, float] = {}
    """`pca_knn`: the fraction of the k nearest reference samples per group (an uncertainty over the
    nearest group, not a genome fraction). `consensus`: the combined support over the continental
    groups, by the rule `combination` names; relative support, not a calibrated probability."""
    margin: float | None = None
    """The leading value of `probabilities` (or of `proportions` for `prive_qp`) minus the runner-up.
    A small margin means the leader barely won."""
    proportions: dict[str, float] | None = None
    """Group proportions summing to 1, an approximation in PC space."""
    proportion_method: str | None = None
    proportion_errors: dict[str, float] | None = None
    """Standard error per proportion, computed as `error_method` says: a block bootstrap (`prive_qp`) or
    a leave-one-chromosome-out jackknife (`pca_knn`). Null where none ran, never 0."""
    error_method: str | None = None
    """How `proportion_errors` and `pc_errors` were computed (`ERROR_METHODS`); null when neither was."""
    group_to_continental: dict[str, str | None] = {}
    """Each group of this panel folded onto `CANONICAL_SUPERPOPS`, None where none fits (Middle
    Eastern groups). The consensus reads it."""
    combination: str | None = None
    """`consensus` only: how its witnesses were combined (`CONSENSUS_COMBINATIONS`). Null otherwise, and
    on a consensus that did not answer."""
    witnesses: tuple[ConsensusWitness, ...] = ()
    """`consensus` only: the witnesses it combined, each with the readings pooled into it."""
    pc_coords: tuple[float, ...] | None = None
    """The projected principal-component coordinates. Their signs depend on the panel's build."""
    pc_errors: tuple[float, ...] | None = None
    """`pca_knn`: the jackknife standard error of each of `pc_coords`, in the same order. Null where the
    jackknife did not run (`jackknife_reason`), never 0."""
    vote_stability: float | None = None
    """`pca_knn`: the share of the jackknife's replicates, one per autosome left out, whose neighbour vote
    names `estimate`. 1.0 means no single chromosome's sites decide the vote. Null where the jackknife did
    not run."""
    n_jackknife_blocks: int | None = None
    """`pca_knn`: the autosomes the facet and the panel share, each with at least one site read: the
    jackknife's blocks. Set when they were counted (the jackknife ran, or was withheld as
    `too_few_blocks` or `too_few_sites_per_block`); null when it was not requested or the estimate did
    not answer."""
    jackknife_reason: str | None = None
    """`pca_knn` only: why an estimate that answered carries no jackknife (`JACKKNIFE_REASONS`). Null when
    the jackknife ran, and on an estimate that did not answer (its `reason` says why)."""

    neighbour_distance: float | None = None
    """`pca_knn`: the mean distance, in the panel's PC space (`pc_coords`' units), from the projection to
    the k reference samples nearest it, the neighbours that voted. Null where the estimate did not answer,
    on `prive_qp` (no neighbours) and on a consensus."""
    neighbour_distance_ratio: float | None = None
    """`pca_knn`: `neighbour_distance` over the median of the same distance for the leading group's own
    reference samples, each drawn from the panel's stored factors and projected on the sites this facet
    read, its own sample left out of its neighbours (`pca.panel_fit`). Around 0.6 to 0.8 for a real person
    held out of a panel whose group it holds, and around 0.9 for a person drawn from a panel's own factors
    (docs/ANCESTRY_PANELS.md); the panel's range ends at `distance_cut`. Null where `within_panel_reason`
    is `not_requested`."""
    neighbour_distance_rank: float | None = None
    """`pca_knn`: the share of those comparison samples whose own neighbour distance is below this facet's,
    0 to 1. 1.0 means farther out than every one of them. Null where the ratio is."""
    n_distance_references: int | None = None
    """`pca_knn`: how many of the leading group's reference samples the ratio and the rank were read from."""
    within_panel: bool | None = None
    """Whether the person lies within the range of the panel's own people of the group named (Kleene,
    charter invariant 9). True: `neighbour_distance_ratio` at or below the cut. False: beyond it, the
    person is farther from every reference sample than the group's own people are, as a person whose
    group the panel lacks is; `estimate` still names the nearest group. None: the panel cannot say
    (`within_panel_reason`), the method measures no distance (`prive_qp`), or the estimate did not answer.
    On a consensus, the Kleene AND of its answered estimates': False where any is False, True where all
    are True, None otherwise."""
    within_panel_reason: str | None = None
    """Why an answered `pca_knn` estimate's `within_panel` is None (`WITHIN_PANEL_REASONS`); a `pca_weighted_vote`,
    which has its own test (`fits_a_group`), always says `not_requested`. Null
    when it is True or False, and on an estimate that did not answer."""

    n_axes_read: int | None = None
    """`pca_weighted_vote` only: how many of the panel's axes the vote read (RM396). Null for every other
    method, and on an estimate that did not answer."""
    centroid_distance: float | None = None
    """`pca_weighted_vote` only: the whitened distance from the genome to the nearest of the panel's own
    population centres (RM396). Stated whether or not a cut exists to read it against."""
    centroid_distance_limit: float | None = None
    """The cut `centroid_distance` was read against, from the caller or the panel's `fitted`. Null where
    neither stated one; the distance is still given."""
    fits_a_group: bool | None = None
    """`pca_weighted_vote` only: whether the genome is close to any group of the panel (Kleene, charter
    invariant 9). True at or below `centroid_distance_limit`, False beyond it — `estimate` still names the
    nearest group, as `within_panel` leaves it named. None where no limit holds for this panel
    (`fits_reason`), and on an estimate that did not answer. It is the vote's counterpart of `within_panel`,
    measured against the panel's group centres rather than its neighbours, and the two are not the same test."""
    fits_reason: str | None = None
    """Why an answered `pca_weighted_vote` estimate's `fits_a_group` is None (`FITS_REASONS`)."""
    temperature: float | None = None
    """`pca_weighted_vote` only: the temperature the vote's log shares were divided by."""
    fitted_from: str | None = None
    """Where `temperature` and `centroid_distance_limit` came from together (`FITTED_SOURCES` of
    `ancestry.frequency`): `panel`, `caller` or `default`."""
    fitted_basis: str | None = None
    """What the panel says its fitted numbers were measured on, where one of them came from the panel."""

    n_sites_panel: int | None = None
    n_sites_used: int | None = None
    """Panel sites that entered the estimate: observed plus absent-as-reference."""
    n_sites_observed: int | None = None
    """Sites the source wrote a usable diploid call for."""
    n_sites_absent_as_reference: int | None = None
    """Sites the facet did not write, read as homozygous reference because its `absence_means` says
    absence is (weak) evidence of reference, or because a reference block covers them."""
    n_sites_unusable: int | None = None
    """Sites the source wrote but that could not be read against the panel's two alleles: a no-call
    or half-call, a haploid call, another allele, a row flagged by `split_signal`, or two rows that
    both fit."""
    n_sites_ref_unstated: int | None = None
    """Sites the source wrote only rows for whose REF states no base (`ref_check = unstated`, a
    copy-number caller's `N`) and whose ALT is a sequence allele spelled against it: unknown, never
    read as a genotype and never as an absence."""
    n_sites_panel_ref_mismatch: int | None = None
    """Sites the source wrote only rows for whose own REF is not the panel's reference allele (RM405):
    the row and the panel's site disagree about the reference there, so the row's alleles are not the
    panel's and no copy count is read from them. Unknown, never read as a genotype and never as an
    absence. An indel site of a panel that holds indels, Privé's among them, is where this happens."""
    n_sites_class_not_carried: int | None = None
    """Sites the source wrote rows at, from a facet that carries no SNV (none among its
    `variant_classes`, or its `content_filter` cut SNVs away): its rows say no more of a panel SNV than
    its silence would (RM302), so unknown, never read as a genotype and never as an absence."""
    n_sites_excluded_region: int = 0
    """Panel sites inside a region the caller asked to leave out (`exclude_regions`, RM398): unknown whatever
    the facet shows there, and in no other count but `n_sites_panel`. 0 where no region file was given, where the
    estimate stopped before the sites were read, and on a consensus, whose estimates carry their own."""
    filtered_absence_facets: tuple[str, ...] = ()
    """A caveat (RM400): those of `facet_ids` that are a whole genome cut to its SNVs (`content_filter = snv_only`)
    and had absent sites read as reference here (`n_sites_absent_as_reference`). The filter kept the SNVs, so the
    reading holds, but `absence_is_reference` holds such a silence back unless forced, and a panel read forces it:
    a cut file can have lost SNVs too, and each would read as reference. Empty where no such silence was read. A
    consensus names those of every estimate it was given."""
    coverage: float | None = None
    """`n_sites_used / n_sites_panel`."""

    @field_validator("method")
    @classmethod
    def _known_method(cls, value: str) -> str:
        if value not in ANCESTRY_METHODS:
            raise ValueError(f"unknown ancestry method {value!r}; known: {sorted(ANCESTRY_METHODS)}")
        return value

    @field_validator("reason")
    @classmethod
    def _known_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in ANCESTRY_REASONS:
            raise ValueError(f"unknown ancestry reason {value!r}; known: {sorted(ANCESTRY_REASONS)}")
        return value

    @field_validator("proportion_method")
    @classmethod
    def _known_proportion_method(cls, value: str | None) -> str | None:
        if value is not None and value not in PROPORTION_METHODS:
            raise ValueError(f"unknown proportion method {value!r}; known: {sorted(PROPORTION_METHODS)}")
        return value

    @field_validator("error_method")
    @classmethod
    def _known_error_method(cls, value: str | None) -> str | None:
        if value is not None and value not in ERROR_METHODS:
            raise ValueError(f"unknown error method {value!r}; known: {sorted(ERROR_METHODS)}")
        return value

    @field_validator("jackknife_reason")
    @classmethod
    def _known_jackknife_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in JACKKNIFE_REASONS:
            raise ValueError(f"unknown jackknife reason {value!r}; known: {sorted(JACKKNIFE_REASONS)}")
        return value

    @field_validator("combination")
    @classmethod
    def _known_combination(cls, value: str | None) -> str | None:
        if value is not None and value not in CONSENSUS_COMBINATIONS:
            raise ValueError(f"unknown consensus combination {value!r}; known: {sorted(CONSENSUS_COMBINATIONS)}")
        return value

    @field_validator("within_panel_reason")
    @classmethod
    def _known_within_panel_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in WITHIN_PANEL_REASONS:
            raise ValueError(f"unknown within-panel reason {value!r}; known: {sorted(WITHIN_PANEL_REASONS)}")
        return value

    @field_validator("fits_reason")
    @classmethod
    def _known_fits_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in FITS_REASONS:
            raise ValueError(f"unknown fits reason {value!r}; known: {sorted(FITS_REASONS)}")
        return value

    @model_validator(mode="after")
    def _answer_or_reason(self) -> "AncestryEstimate":
        if (self.estimate is None) == (self.reason is None):
            raise ValueError("an estimate carries exactly one of `estimate` and `reason`")
        if self.jackknife_reason is not None and (
            self.estimate is None or self.pc_errors is not None or self.vote_stability is not None
        ):
            raise ValueError("`jackknife_reason` says why an answered estimate has no jackknife; it cannot sit beside one")
        if self.within_panel_reason is not None and (self.estimate is None or self.within_panel is not None):
            raise ValueError("`within_panel_reason` says why an answered estimate's `within_panel` is unknown; it cannot sit beside a value")
        if self.estimate is None and self.within_panel is not None:
            raise ValueError("an estimate that did not answer says nothing of the panel's range")
        return self

    def __bool__(self) -> bool:
        return self.estimate is not None
