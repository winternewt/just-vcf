"""Fitting a temperature and measuring calibration (RM396 item 2), on scores whose right answer is built in.

Each limit is derived from the construction before the fit is run: scores built *at* a known temperature must
be fitted back to it, a model that is right as often as it claims must have an error near 0, and one that
claims much more than it delivers must not.
"""

import numpy as np
import pytest

from just_vcf.ancestry.calibration import (
    accuracy,
    calibration_error,
    fit_temperature,
    mean_log_loss,
    probabilities_at,
)


def _scores(n: int, groups: int, spread: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Log scores whose largest entry is the person's own group `spread` of the time, by construction."""
    rng = np.random.default_rng(seed)
    truth = rng.integers(0, groups, n)
    scores = rng.normal(0.0, 1.0, (n, groups))
    scores[np.arange(n), truth] += spread
    return scores, truth


def test_probabilities_sum_to_one_and_sharpen_as_the_temperature_falls() -> None:
    scores, _ = _scores(50, 4, 2.0, seed=1)
    for temperature in (0.25, 1.0, 4.0):
        p = probabilities_at(scores, temperature)
        assert np.allclose(p.sum(axis=1), 1.0)
    assert probabilities_at(scores, 0.25).max(axis=1).mean() > probabilities_at(scores, 4.0).max(axis=1).mean()
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            probabilities_at(scores, bad)


@pytest.mark.parametrize("built_at", [0.4, 1.0, 2.5])
def test_the_fit_finds_the_temperature_the_scores_were_built_at(built_at: float) -> None:
    """Scores drawn as true log probabilities and then multiplied by `built_at` are correctly read at exactly
    that temperature, so the fit must land there. 15 % is the tolerance 4,000 people of 6 groups allow."""
    rng = np.random.default_rng(7)
    n, groups = 4000, 6
    logits = rng.normal(0.0, 2.0, (n, groups))
    truth = np.array([rng.choice(groups, p=p) for p in probabilities_at(logits, 1.0)])
    fitted = fit_temperature(logits * built_at, truth)
    assert fitted == pytest.approx(built_at, rel=0.15)


def test_the_fit_lowers_the_loss_it_is_fitted_on() -> None:
    scores, truth = _scores(2000, 5, 1.5, seed=3)
    fitted = fit_temperature(scores, truth)
    assert mean_log_loss(scores, truth, fitted) <= mean_log_loss(scores, truth, 1.0)


def test_the_temperature_moves_the_loss_but_never_the_accuracy() -> None:
    scores, truth = _scores(500, 4, 1.2, seed=4)
    assert accuracy(scores, truth) == accuracy(scores * 3.0, truth), "scaling cannot reorder the groups"
    assert mean_log_loss(scores, truth, 0.3) != mean_log_loss(scores, truth, 3.0)


def test_a_model_that_claims_what_it_delivers_is_calibrated_and_one_that_does_not_is_not() -> None:
    """The control: the same people, the same right answers, scores multiplied by 8 so the leading
    probability is near 1 while the accuracy is unchanged. The error must rise with the overclaiming."""
    rng = np.random.default_rng(5)
    n, groups = 5000, 4
    logits = rng.normal(0.0, 1.5, (n, groups))
    truth = np.array([rng.choice(groups, p=p) for p in probabilities_at(logits, 1.0)])
    honest = calibration_error(logits, truth, 1.0)
    overclaiming = calibration_error(logits * 8.0, truth, 1.0)
    assert honest < 0.05, "scores that are the true log probabilities are calibrated by construction"
    assert overclaiming > 0.3
    assert accuracy(logits, truth) == accuracy(logits * 8.0, truth)


def test_an_empty_fit_is_refused_rather_than_answered() -> None:
    with pytest.raises(ValueError):
        fit_temperature(np.empty((0, 3)), np.empty(0, dtype=np.int64))


def test_a_fit_that_ends_at_its_bracket_is_refused() -> None:
    """Scores 100 times too large need a temperature near 100: past the default ceiling, inside a wider one."""
    rng = np.random.default_rng(11)
    logits = rng.normal(0.0, 2.0, (2000, 5))
    truth = np.array([rng.choice(5, p=p) for p in probabilities_at(logits, 1.0)])
    with pytest.raises(ValueError, match="widen it"):
        fit_temperature(logits * 100.0, truth)
    assert fit_temperature(logits * 100.0, truth, high=5000.0) == pytest.approx(100.0, rel=0.15)
