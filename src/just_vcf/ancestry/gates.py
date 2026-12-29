"""Gates: whether one estimate may be used before another method is run (RM396, D24).

A method whose groups are all of one part of the world would name one of them for anybody. just-dna-lite put a
gate in front of each: its ancient mixture and its European population model answer only for a genome another
model already reads as European. The gates live here as plain functions over this package's results, so an
application can apply them; **which gate a page applies stays the application's**, and nothing here runs one by
itself.

Every gate answers in three values (charter invariant 9, Kleene): True the method may run, False it may not,
None nothing is known yet — and a reason token with it either way. **A gate over an estimate that did not
answer is None, never False**: "we could not look" is not "we looked and it fails". `every` combines gates the
Kleene way, so one False settles it whatever is unknown beside it, and one unknown withholds the rest.

Two things a gate reads:

- **shares or probabilities over groups** (`group_mixture`'s shares, `classify_frequency`'s or a vote's
  probabilities): how much of the genome is read as like groups outside the part of the world a method
  describes.
- **`heterozygosity_excess`** of an `AncientMixture`. The mixture's own fit distance does not notice a child of
  parents from two populations: such a person is fitted well by shares of the sources and is served three of
  them (RM395). The excess shows it, so `parents_one_population` reads that field and a page that runs the
  ancient mixture puts it in front.

Ported in shape from just-dna-lite `ancestry/compute.py` (`european_gate`, `reads_as_european`,
`continental_gate`) under MIT (D22, docs/PROVENANCE.md). What did not come over: its record store and model
registry, its reader-facing sentences, and its hardcoded gnomAD group names — here the caller names the groups,
because which groups a panel has is the panel's business. Its two-valued gate became three-valued.
"""

from collections.abc import Mapping
from typing import Iterable

from pydantic import BaseModel, ConfigDict, field_validator

from just_vcf.ancestry.ancient import AncientMixture
from just_vcf.ancestry.frequency import GroupMixture
from just_vcf.ancestry.result import AncestryEstimate

__all__ = [
    "GATE_REASONS",
    "GateAnswer",
    "every",
    "parents_one_population",
    "reads_as",
    "shares_of",
]

GATE_REASONS: frozenset[str] = frozenset(
    {
        "within",
        "outside_share",
        "near_share",
        "no_estimate",
        "no_shares",
        "group_missing",
        "no_limit",
        "no_measurement",
        "excess_heterozygosity",
        "one_population",
        "unknown_beside_true",
    }
)
"""Why a gate answers as it does. Grows additively.

- `within` (True): every share the gate reads is inside its limits.
- `outside_share` (False): the groups outside the part of the world the method describes hold more than the
  gate allows.
- `near_share` (False): the groups next to it hold more than the gate allows. They are counted apart because a
  southern European carries a quarter of a Middle Eastern group and must not be refused for it.
- `no_estimate` (None): the estimate given did not answer, or none was given. Nothing is known.
- `no_shares` (None): the estimate answered but carries no shares or probabilities to read.
- `group_missing` (None): a group the gate names is in neither the shares nor the estimate's groups, so the
  sum the gate needs cannot be formed. Never read as zero: an absent group is not a group of share 0.
- `no_measurement` (None): the field a gate reads was not measured (`heterozygosity_excess` is null).
- `no_limit` (None): the gate needs a limit measured for the panel, and the caller gave none.
- `one_population` (True): the heterozygosity is no higher than a person of one population shows.
- `excess_heterozygosity` (False): higher, so the parents are likely of two populations and a mixture's own
  fit distance would not notice.
- `unknown_beside_true` (None): `every` over gates of which none is False and at least one is None.
"""

class GateAnswer(BaseModel):
    """Whether a method may be used: yes, no, or not known yet, with the reason and what was measured."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    gate: str
    """The gate that answered, for a result that carries several."""
    answer: bool | None
    """True, False, or None where nothing is known (charter invariant 9). None is never read as False."""
    reason: str
    """A token from `GATE_REASONS`."""
    detail: str
    """One sentence a person can read, naming the numbers behind the answer."""
    measured: dict[str, float] = {}
    """What the gate read: the shares it summed, the limits it compared them with."""

    def __bool__(self) -> bool:
        """True only when the answer is True: an unknown gate does not open."""
        return self.answer is True

    @field_validator("reason")
    @classmethod
    def _known_reason(cls, value: str) -> str:
        if value not in GATE_REASONS:
            raise ValueError(f"unknown gate reason {value!r}; known: {sorted(GATE_REASONS)}")
        return value


def shares_of(estimate: GroupMixture | AncestryEstimate | None) -> dict[str, float] | None:
    """The shares or probabilities over groups an estimate carries, or None where it carries none.

    A `GroupMixture`'s `proportions`, an `AncestryEstimate`'s `proportions` where it has them and its
    `probabilities` otherwise. An estimate that did not answer gives None, and so does one with neither.
    """
    if estimate is None or not estimate:
        return None
    if isinstance(estimate, AncestryEstimate):
        if estimate.proportions:
            return dict(estimate.proportions)
        return dict(estimate.probabilities) or None
    shares = estimate.proportions
    return dict(shares) if shares else None


def reads_as(
    estimate: GroupMixture | AncestryEstimate | None,
    *,
    gate: str,
    outside_groups: Iterable[str],
    max_outside_share: float,
    near_groups: Iterable[str] = (),
    max_near_share: float = 1.0,
    shares: Mapping[str, float] | None = None,
) -> GateAnswer:
    """Whether a genome is read as of the part of the world a method describes, by the shares another
    estimate gives it.

    `outside_groups` are the panel's groups from outside that part; their shares may sum to at most
    `max_outside_share`. `near_groups` are its neighbours, counted apart with their own
    `max_near_share`, because a group next door is carried by people the gate must let through (southern
    Europeans carry up to 0.27 of gnomAD's Middle Eastern group, where a child of a European and a Druze
    parent carries 0.33 or more; just-dna-lite measured both).

    Both limits belong to the panel whose groups they name and to the method they guard. None is assumed
    here: the caller passes them, as it passes the group names.

    `shares` reads a mapping directly instead of an estimate, for a caller that has them already. A group
    the shares do not name is `group_missing`, unknown: an absent group is not a group of share 0.
    """
    outside_groups = tuple(outside_groups)
    near_groups = tuple(near_groups)
    found = dict(shares) if shares is not None else shares_of(estimate)
    if found is None:
        reason = "no_estimate" if estimate is None or not estimate else "no_shares"
        said = "no estimate was given" if estimate is None else ("the estimate did not answer" if not estimate else "the estimate carries no shares")
        return GateAnswer(gate=gate, answer=None, reason=reason, detail=f"{said}, so nothing is known here")
    missing = [group for group in (*outside_groups, *near_groups) if group not in found]
    if missing:
        return GateAnswer(
            gate=gate,
            answer=None,
            reason="group_missing",
            detail=(
                f"the estimate states no share for {', '.join(sorted(missing))}, which this gate reads; an absent "
                f"group is not a share of 0, so nothing is known here"
            ),
        )
    outside = sum(found[group] for group in outside_groups)
    near = sum(found[group] for group in near_groups)
    measured = {
        "outside_share": outside,
        "max_outside_share": max_outside_share,
        "near_share": near,
        "max_near_share": max_near_share,
    }
    if outside > max_outside_share:
        named = ", ".join(f"{group} {found[group]:.3f}" for group in sorted(outside_groups, key=lambda g: -found[g]))
        return GateAnswer(
            gate=gate,
            answer=False,
            reason="outside_share",
            detail=f"{outside:.3f} of the genome is read as like groups this method does not describe ({named}); it answers up to {max_outside_share:.3f}",
            measured=measured,
        )
    if near > max_near_share:
        return GateAnswer(
            gate=gate,
            answer=False,
            reason="near_share",
            detail=f"{near:.3f} of the genome is read as like the groups next to the ones this method describes; it answers up to {max_near_share:.3f}",
            measured=measured,
        )
    return GateAnswer(
        gate=gate,
        answer=True,
        reason="within",
        detail=f"{outside:.3f} outside (up to {max_outside_share:.3f}) and {near:.3f} next to it (up to {max_near_share:.3f})",
        measured=measured,
    )


def parents_one_population(
    mixture: AncientMixture | None,
    *,
    gate: str = "parents_one_population",
    limit: float | None = None,
) -> GateAnswer:
    """Whether a genome's heterozygosity is no higher than one population's, by an `AncientMixture`'s
    `heterozygosity_excess` (RM395).

    The mixture's fit distance does not see a child of parents from two populations: the shares describe them
    well and nothing in the fit says otherwise. The excess does, so this is the gate that catches what the
    distance cannot. A mixture that did not answer, or that measured no excess, is unknown.

    `limit` is the largest excess a person of one population shows on this panel's sources. It has no default:
    the excess scatters around 0 for such people, so a cut at 0 would refuse about half of them. Without a limit
    the answer is unknown (`no_limit`), with the excess in `measured`, as a vote without a distance cut says.
    """
    if mixture is None or not mixture:
        said = "no mixture was given" if mixture is None else "the mixture did not answer"
        return GateAnswer(gate=gate, answer=None, reason="no_estimate", detail=f"{said}, so nothing is known here")
    excess = mixture.heterozygosity_excess
    if excess is None:
        return GateAnswer(
            gate=gate,
            answer=None,
            reason="no_measurement",
            detail="the mixture states no heterozygosity excess, so nothing is known here",
        )
    if limit is None:
        return GateAnswer(
            gate=gate,
            answer=None,
            reason="no_limit",
            detail=(
                f"the heterozygosity excess is {excess:.4f}, and no limit measured for this panel was given to compare "
                f"it with, so nothing is known here"
            ),
            measured={"heterozygosity_excess": excess},
        )
    measured = {"heterozygosity_excess": excess, "limit": limit}
    if excess > limit:
        return GateAnswer(
            gate=gate,
            answer=False,
            reason="excess_heterozygosity",
            detail=(
                f"the genome is {excess:.4f} more heterozygous than the fitted shares predict, above {limit:.4f}: "
                f"its parents are likely of two populations, which the fit distance does not notice"
            ),
            measured=measured,
        )
    return GateAnswer(
        gate=gate,
        answer=True,
        reason="one_population",
        detail=f"the heterozygosity excess is {excess:.4f}, no more than the {limit:.4f} one population shows",
        measured=measured,
    )


def every(gates: Iterable[GateAnswer], *, gate: str = "every") -> GateAnswer:
    """The Kleene AND of several gates: False where any is False, True where all are True, None otherwise.

    One False settles it whatever stands unknown beside it (`unknown AND false` is `false`); one unknown with
    no False withholds (`unknown_beside_true`). Over no gates at all the answer is None, not True: a gate that
    was never applied has not passed.
    """
    gates = list(gates)
    refused = [answer for answer in gates if answer.answer is False]
    if refused:
        first = refused[0]
        return GateAnswer(
            gate=gate,
            answer=False,
            reason=first.reason,
            detail="; ".join(f"{answer.gate}: {answer.detail}" for answer in refused),
            measured=first.measured,
        )
    silent = [answer for answer in gates if answer.answer is None]
    if silent or not gates:
        detail = (
            "no gate was applied, so nothing is known"
            if not gates
            else "; ".join(f"{answer.gate}: {answer.detail}" for answer in silent)
        )
        return GateAnswer(
            gate=gate,
            answer=None,
            reason="no_estimate" if not gates else "unknown_beside_true",
            detail=detail,
        )
    return GateAnswer(
        gate=gate,
        answer=True,
        reason="within",
        detail="; ".join(f"{answer.gate}: {answer.detail}" for answer in gates),
    )
