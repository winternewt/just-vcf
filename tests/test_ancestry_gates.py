"""The gates (RM396): three answers, never two, and a Kleene AND over them.

Every case here is built, not measured: a gate is arithmetic on shares the caller supplies, so the truth is
known by construction. The controls are the pairs that must come out differently — an unknown estimate against
a refusing one, a share just under a limit against one just over.
"""

import pytest

from just_vcf.ancestry.ancient import AncientMixture
from just_vcf.ancestry.frequency import GroupMixture
from just_vcf.ancestry.gates import GateAnswer, every, parents_one_population, reads_as, shares_of

EUROPE = {"gate": "reads_as_european", "outside_groups": ("afr", "eas", "sas", "amr"), "max_outside_share": 0.13,
          "near_groups": ("mid",), "max_near_share": 0.30}


def _mixture(shares: dict[str, float]) -> GroupMixture:
    return GroupMixture(
        method="group_mixture",
        panel="test",
        facet_ids=("f",),
        estimate=max(shares, key=lambda g: shares[g]),
        proportions=shares,
        proportion_method="group_mixture",
        broad_shares={},
        broad_of_group={},
        groups_read=tuple(sorted(shares)),
    )


def _unknown_mixture() -> GroupMixture:
    return GroupMixture(method="group_mixture", panel="test", facet_ids=("f",), reason="too_few_sites",
                        detail="too few", broad_shares={}, broad_of_group={}, groups_read=())


def _ancient(**kwargs) -> AncientMixture:
    base = dict(panel="p", panel_version="1", panel_content_sha256="0" * 64, panel_assembly="GRCh37",
                facet_id="f", sources=("a", "b"))
    return AncientMixture(**base, **kwargs)


def test_a_european_reading_passes_and_one_from_elsewhere_does_not() -> None:
    inside = reads_as(_mixture({"eur": 0.90, "mid": 0.05, "afr": 0.02, "eas": 0.01, "sas": 0.01, "amr": 0.01}), **EUROPE)
    assert inside.answer is True and inside.reason == "within"
    # The same genome with the outside groups just over the limit: 0.14 against a limit of 0.13.
    outside = reads_as(_mixture({"eur": 0.76, "mid": 0.10, "afr": 0.05, "eas": 0.05, "sas": 0.02, "amr": 0.02}), **EUROPE)
    assert outside.answer is False and outside.reason == "outside_share"
    assert outside.measured["outside_share"] == pytest.approx(0.14)
    assert not outside, "a refused gate is falsy"


def test_a_group_next_door_is_counted_apart_from_the_ones_outside() -> None:
    """A southern European carries a quarter of a Middle Eastern group; a limit that refused that would be
    wrong. 0.27 passes, 0.31 does not, and the groups outside are inside their own limit in both."""
    southern = {"eur": 0.70, "mid": 0.27, "afr": 0.01, "eas": 0.01, "sas": 0.005, "amr": 0.005}
    assert reads_as(_mixture(southern), **EUROPE).answer is True
    half = {"eur": 0.66, "mid": 0.31, "afr": 0.01, "eas": 0.01, "sas": 0.005, "amr": 0.005}
    refused = reads_as(_mixture(half), **EUROPE)
    assert refused.answer is False and refused.reason == "near_share"


def test_a_gate_over_an_unknown_estimate_is_unknown_never_no() -> None:
    for estimate in (None, _unknown_mixture()):
        answer = reads_as(estimate, **EUROPE)
        assert answer.answer is None, "nothing was measured, so nothing is refused"
        assert answer.reason == "no_estimate"
        assert not answer, "unknown does not open the gate either"


def test_a_group_the_shares_do_not_name_is_unknown_not_a_share_of_zero() -> None:
    answer = reads_as(_mixture({"eur": 0.95, "mid": 0.05}), **EUROPE)
    assert answer.answer is None and answer.reason == "group_missing"
    # The control: the same shares with the named groups present at 0 pass, so it is the absence that withholds.
    whole = reads_as(_mixture({"eur": 0.95, "mid": 0.05, "afr": 0.0, "eas": 0.0, "sas": 0.0, "amr": 0.0}), **EUROPE)
    assert whole.answer is True


def test_shares_may_be_given_directly() -> None:
    assert reads_as(None, shares={"eur": 1.0, "mid": 0.0, "afr": 0.0, "eas": 0.0, "sas": 0.0, "amr": 0.0}, **EUROPE).answer is True


def test_shares_of_reads_probabilities_where_there_are_no_proportions() -> None:
    assert shares_of(None) is None
    assert shares_of(_unknown_mixture()) is None
    assert shares_of(_mixture({"eur": 1.0})) == {"eur": 1.0}


def test_the_heterozygosity_excess_catches_what_the_fit_distance_does_not() -> None:
    """A child of parents from two populations is fitted well — a small distance — and the excess shows it."""
    answered = dict(shares={"a": 0.5, "b": 0.5}, errors={"a": 0.01, "b": 0.01}, low={"a": 0.48, "b": 0.48},
                    high={"a": 0.52, "b": 0.52}, fit="inside", distance=0.01, distance_limit=0.06)
    child = _ancient(**answered, heterozygosity_excess=0.05)
    refused = parents_one_population(child, limit=0.01)
    assert refused.answer is False and refused.reason == "excess_heterozygosity"
    assert child.distance < child.distance_limit, "the fit itself says nothing is wrong, which is the point"
    # The control: the same mixture with an excess inside the limit passes.
    assert parents_one_population(_ancient(**answered, heterozygosity_excess=0.005), limit=0.01).answer is True
    # And one that measured no excess is unknown, not a pass.
    none = parents_one_population(_ancient(**answered))
    assert none.answer is None and none.reason == "no_measurement"


def test_a_mixture_that_did_not_answer_gates_nothing() -> None:
    nothing = parents_one_population(_ancient(reason="too_few_sites", detail="too few"))
    assert nothing.answer is None and nothing.reason == "no_estimate"
    assert parents_one_population(None).answer is None


@pytest.mark.parametrize(
    ("answers", "expected"),
    [
        ((True, True), True),
        ((True, None), None),
        ((None, None), None),
        ((True, False), False),
        ((None, False), False),
        ((False, False), False),
        ((), None),
    ],
)
def test_every_is_the_kleene_and(answers: tuple[bool | None, ...], expected: bool | None) -> None:
    """`unknown AND false` is `false`; `unknown AND true` is `unknown`; no gate at all is unknown, not a pass."""
    reasons = {True: "within", False: "outside_share", None: "no_estimate"}
    gates = [GateAnswer(gate=f"g{i}", answer=answer, reason=reasons[answer], detail="made up")
             for i, answer in enumerate(answers)]
    assert every(gates).answer is expected


def test_every_names_each_refusing_gate() -> None:
    gates = [
        reads_as(_mixture({"eur": 0.5, "mid": 0.1, "afr": 0.4, "eas": 0.0, "sas": 0.0, "amr": 0.0}), **EUROPE),
        parents_one_population(None),
    ]
    combined = every(gates)
    assert combined.answer is False
    assert "reads_as_european" in combined.detail


def test_an_excess_without_a_limit_is_unknown_whatever_its_sign() -> None:
    answered = dict(shares={"a": 1.0}, errors={"a": 0.01}, low={"a": 0.98}, high={"a": 1.0}, fit="inside",
                    distance=0.01, distance_limit=0.06)
    for excess in (-0.01, 0.0057):
        gate = parents_one_population(_ancient(**answered, heterozygosity_excess=excess))
        assert gate.answer is None and gate.reason == "no_limit"
        assert gate.measured == {"heterozygosity_excess": excess}
