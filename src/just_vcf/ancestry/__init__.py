"""Population inference: where a facet's genotypes lie against a reference panel (RM5).

Behind the `[ancestry]` extra (numpy, and threadpoolctl to run the jackknife's replicates at one BLAS
thread). `just_vcf` itself never imports this package; import it as
`just_vcf.ancestry`. Every inference function takes a `Loaded` and answers with an `AncestryEstimate`,
which is an estimate with its uncertainty and its site counts, or unknown with a reason. A facet is matched
to a panel on its own `assembly_label`; a facet without one, or on another assembly, is never matched on an
assumed build.

Beneath them, the reference PCA itself works on numpy matrices of dosages, with no `Loaded`:
`build_reference_pca` makes a `ReferencePCA` from a (sites x people) matrix, `standardize` scales a matrix
per site against it, `project_samples` places people on it with FRAPOSA's shrinkage correction, and
`DEFAULT_MISSING` is the dosage that marks a site unread. They are public since RM391 under the names
`just_vcf.ancestry._projection` gave them, which stay there as the same objects through 0.3.0.

Ported from just-prs `ancestry/` (docs/PROVENANCE.md), without its `PRSCatalog` wrappers and without
its Hugging Face download: a panel is a local path the caller passes. `build_aadr_panel` builds one
from AADR's Human Origins release (`just_vcf.ancestry.aadr`), `build_ancient_panel` and `build_archaic_panel`
the counts panels of its 1240K release (`aadr_sources`), and `lift_counts_panel` carries a counts panel to
another assembly (`panel_lift`). The rules for a panel of the HGDP+1kGP fileset are in `just_vcf.ancestry.hgdp`.

`load_panel` reads a panel of the layout the frequency methods share (RM393, `just_vcf.ancestry.panels`,
docs/ANCESTRY_PANELS.md; a draft, layout version 0), `build_counts_panel` makes one from people's
genotypes and `write_panel` from numbers already counted. `load_pca_panel` reads just-prs's layout.

On a panel of that layout, `classify_frequency` gives the likelihood of a facet's genotypes under each group's
allele frequencies and `group_mixture` fits it as a mixture of the groups with a block bootstrap
(`just_vcf.ancestry.frequency`, RM394). Both read the facet through `sites.site_dosages` and answer unknown with
a reason; a share is always "like this reference group", never a statement of descent.

Two methods read such a panel's counts (RM395) and answer in types of their own, unknown with a reason among them:
`ancient_mixture`, a genome's shares over a few source groups with a distance that says when no mixture fits, and
`f4_ratio`, how much of a genome is like one group rather than another, with its error.
"""

try:
    import numpy  # noqa: F401
except ImportError as error:
    raise ImportError(
        "just_vcf.ancestry needs numpy, which comes with the `ancestry` extra: "
        "`uv add 'just-vcf[ancestry]'` or `pip install 'just-vcf[ancestry]'`"
    ) from error
try:
    import threadpoolctl  # noqa: F401
except ImportError as error:
    raise ImportError(
        "just_vcf.ancestry needs threadpoolctl, which comes with the `ancestry` extra: "
        "`uv add 'just-vcf[ancestry]'` or `pip install 'just-vcf[ancestry]'`"
    ) from error

from just_vcf.ancestry._projection import (
    DEFAULT_MISSING,
    ReferencePCA,
    build_reference_pca,
    project_samples,
    standardize,
)
from just_vcf.ancestry.aadr import (
    AADR_REGIONS,
    INDIVIDUAL_EXCLUSIONS,
    QC_QUALIFIERS,
    SITE_DROPS,
    WEST_EURASIA,
    AadrBuild,
    build_aadr_panel,
    group_label_flag,
    region_of,
)
from just_vcf.ancestry.ancient import (
    ANCIENT_MIXTURE_REASONS,
    DEFAULT_DISTANCE_LIMIT,
    MIXTURE_FITS,
    AncientMixture,
    ancient_mixture,
)
from just_vcf.ancestry.aadr_sources import (
    ANCIENT_PANEL,
    ARCHAIC_PANEL,
    AadrCountsBuild,
    build_ancient_panel,
    build_archaic_panel,
)
from just_vcf.ancestry.calibration import (
    accuracy,
    calibration_error,
    fit_temperature,
    mean_log_loss,
    probabilities_at,
)
from just_vcf.ancestry.consensus import CANONICAL_SUPERPOPS, consensus, continental_of, to_continental
from just_vcf.ancestry.f4 import F4_RATIO_REASONS, F4Ratio, f4_ratio
from just_vcf.ancestry.frequency import (
    AF_FLOOR,
    DEFAULT_PRIOR_ALLELES,
    DEFAULT_TEMPERATURE,
    FITTED_SOURCES,
    FREQUENCY_METHOD,
    FREQUENCY_MIN_SITES,
    MIXTURE_BLOCK_BP,
    MIXTURE_BOOTSTRAP,
    MIXTURE_ERROR_REASONS,
    MIXTURE_METHOD,
    UNASSIGNED_BROAD_GROUP,
    FrequencyClassification,
    GroupMixture,
    classify_frequency,
    genotype_log_tables,
    group_log_likelihoods,
    group_mixture,
)
from just_vcf.ancestry.gates import (
    DEFAULT_HETEROZYGOSITY_EXCESS,
    GATE_REASONS,
    GateAnswer,
    every,
    parents_one_population,
    reads_as,
    shares_of,
)
from just_vcf.ancestry.panel_lift import LiftReport, lift_counts_panel
from just_vcf.ancestry.panels import (
    COUNTS_METHOD,
    fitted_setting,
    settings_together,
    PANEL_ANSWER_REASONS,
    PANEL_LAYOUT_VERSION,
    PANEL_REFUSALS,
    AncestryPanel,
    FittedNumbers,
    GroupCounts,
    GroupData,
    PanelAnswer,
    PanelAxis,
    PanelGroup,
    PanelMetadata,
    PanelRefused,
    PanelSource,
    PanelTable,
    broad_groups,
    build_counts_panel,
    load_panel,
    metadata_sha256,
    panel_files,
    population_token,
    restate_fitted,
    table_sha256,
    write_panel,
)
from just_vcf.ancestry.pca import (
    DEFAULT_COVERAGE_FLOOR,
    DEFAULT_DIM_REF,
    DEFAULT_DISTANCE_CUT,
    DEFAULT_KNN_K,
    MIN_DISTANCE_REFERENCES,
    MIN_JACKKNIFE_BLOCKS,
    RESOLUTIONS,
    PanelBuild,
    PcaPanel,
    build_pca_panel,
    infer_ancestry,
    load_pca_panel,
    panel_assemblies,
    restate_fitted as restate_pca_fitted,
)
from just_vcf.ancestry.prive import PRIVE_ASSEMBLY, PriveBuild, build_prive_reference, prive_proportions
from just_vcf.ancestry.vote import (
    DEFAULT_CLOSE_DISTANCE,
    DEFAULT_VOTE_DIM,
    DEFAULT_VOTE_TEMPERATURE,
    VOTE_METHOD,
    VOTE_SMOOTHING,
    WITHIN_SHRINKAGE,
    VoteReading,
    Whitening,
    fit_whitening,
    panel_coordinates,
    vote_ancestry,
    vote_reading,
    weighted_votes,
)
from just_vcf.ancestry.result import (
    ANCESTRY_METHODS,
    ANCESTRY_REASONS,
    CONSENSUS_COMBINATIONS,
    CONSENSUS_READINGS,
    ERROR_METHODS,
    JACKKNIFE_REASONS,
    PROPORTION_METHODS,
    WITHIN_PANEL_REASONS,
    AncestryEstimate,
    ConsensusWitness,
    WitnessReading,
)

__all__ = [
    "AADR_REGIONS",
    "AF_FLOOR",
    "ANCESTRY_METHODS",
    "ANCESTRY_REASONS",
    "ANCIENT_MIXTURE_REASONS",
    "CANONICAL_SUPERPOPS",
    "CONSENSUS_COMBINATIONS",
    "CONSENSUS_READINGS",
    "COUNTS_METHOD",
    "DEFAULT_COVERAGE_FLOOR",
    "DEFAULT_DIM_REF",
    "DEFAULT_DISTANCE_CUT",
    "DEFAULT_DISTANCE_LIMIT",
    "DEFAULT_KNN_K",
    "DEFAULT_MISSING",
    "DEFAULT_PRIOR_ALLELES",
    "DEFAULT_TEMPERATURE",
    "ERROR_METHODS",
    "F4_RATIO_REASONS",
    "FITTED_SOURCES",
    "FREQUENCY_METHOD",
    "FREQUENCY_MIN_SITES",
    "INDIVIDUAL_EXCLUSIONS",
    "JACKKNIFE_REASONS",
    "MIN_DISTANCE_REFERENCES",
    "MIN_JACKKNIFE_BLOCKS",
    "MIXTURE_BLOCK_BP",
    "MIXTURE_BOOTSTRAP",
    "MIXTURE_ERROR_REASONS",
    "MIXTURE_FITS",
    "MIXTURE_METHOD",
    "PANEL_ANSWER_REASONS",
    "PANEL_LAYOUT_VERSION",
    "PANEL_REFUSALS",
    "PRIVE_ASSEMBLY",
    "PROPORTION_METHODS",
    "QC_QUALIFIERS",
    "RESOLUTIONS",
    "SITE_DROPS",
    "UNASSIGNED_BROAD_GROUP",
    "WEST_EURASIA",
    "WITHIN_PANEL_REASONS",
    "AadrBuild",
    "AncestryEstimate",
    "AncestryPanel",
    "AncientMixture",
    "ConsensusWitness",
    "F4Ratio",
    "FittedNumbers",
    "fitted_setting",
    "settings_together",
    "FrequencyClassification",
    "GroupCounts",
    "GroupData",
    "GroupMixture",
    "PanelAnswer",
    "PanelAxis",
    "PanelBuild",
    "PanelGroup",
    "PanelMetadata",
    "PanelRefused",
    "PanelSource",
    "PanelTable",
    "PcaPanel",
    "PriveBuild",
    "ReferencePCA",
    "WitnessReading",
    "ancient_mixture",
    "broad_groups",
    "ANCIENT_PANEL",
    "ARCHAIC_PANEL",
    "AadrCountsBuild",
    "LiftReport",
    "build_aadr_panel",
    "build_ancient_panel",
    "build_archaic_panel",
    "lift_counts_panel",
    "build_counts_panel",
    "build_pca_panel",
    "build_prive_reference",
    "build_reference_pca",
    "classify_frequency",
    "genotype_log_tables",
    "group_log_likelihoods",
    "consensus",
    "continental_of",
    "f4_ratio",
    "DEFAULT_HETEROZYGOSITY_EXCESS",
    "GATE_REASONS",
    "accuracy",
    "calibration_error",
    "fit_temperature",
    "mean_log_loss",
    "probabilities_at",
    "GateAnswer",
    "every",
    "parents_one_population",
    "reads_as",
    "shares_of",
    "group_label_flag",
    "group_mixture",
    "DEFAULT_CLOSE_DISTANCE",
    "DEFAULT_VOTE_DIM",
    "DEFAULT_VOTE_TEMPERATURE",
    "VOTE_METHOD",
    "VOTE_SMOOTHING",
    "WITHIN_SHRINKAGE",
    "VoteReading",
    "Whitening",
    "fit_whitening",
    "panel_coordinates",
    "vote_ancestry",
    "vote_reading",
    "weighted_votes",
    "infer_ancestry",
    "load_panel",
    "load_pca_panel",
    "metadata_sha256",
    "panel_assemblies",
    "panel_files",
    "population_token",
    "prive_proportions",
    "restate_fitted",
    "restate_pca_fitted",
    "project_samples",
    "region_of",
    "standardize",
    "table_sha256",
    "to_continental",
    "write_panel",
]
