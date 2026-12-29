"""Fitting the numbers a panel states for a method, and measuring how well they hold (RM396 item 2).

A temperature, a prior weight or a distance cut is not a constant of this code: it is measured on people held
out of the panel it belongs to and stored in that panel's `fitted` (`ancestry.fitted`). This module is the
measuring, over scores a caller has already computed; it reads no file and knows nothing of panels, so the
same two functions serve the vote's temperature and `classify_frequency`'s temperature and prior weight.

The shape of a run, which `scripts/ancestry_calibrate.py` carries out: score each held-out person under every
group, **fit on one half of them and report on the other** — a temperature read back on the people it was
fitted on flatters itself — and write the fitted numbers into the panel with a basis saying what they were
measured on.

Ported in idea from just-dna-lite's cross-fitted temperature (`ancestry/european.py` `fit_temperature`), under
MIT (D22, docs/PROVENANCE.md); the code is written here because lite fits inside its own model-building step
and this is over plain score matrices.
"""

import math

import numpy as np

__all__ = ["accuracy", "calibration_error", "fit_temperature", "mean_log_loss", "probabilities_at"]


def probabilities_at(scores: np.ndarray, temperature: float) -> np.ndarray:
    """`scores` (people by groups, a log score each) read as probabilities at `temperature`, row by row.

    Below 1 a temperature sharpens the distribution, above 1 it flattens it; at 1 the scores are read as they
    are. Shifted by each row's maximum first, so a large score cannot overflow.
    """
    if not math.isfinite(temperature) or temperature <= 0:
        raise ValueError(f"temperature is {temperature}, not a finite number above 0")
    scaled = np.asarray(scores, dtype=np.float64) / temperature
    shifted = scaled - scaled.max(axis=1, keepdims=True)
    exponentiated = np.exp(shifted)
    return exponentiated / exponentiated.sum(axis=1, keepdims=True)


def mean_log_loss(scores: np.ndarray, truth: np.ndarray, temperature: float) -> float:
    """The mean negative log probability the scores give each person's own group at `temperature`."""
    probabilities = probabilities_at(scores, temperature)
    taken = probabilities[np.arange(probabilities.shape[0]), np.asarray(truth, dtype=np.int64)]
    return float(-np.log(np.maximum(taken, 1e-300)).mean())


def fit_temperature(
    scores: np.ndarray,
    truth: np.ndarray,
    *,
    low: float = 0.02,
    high: float = 20.0,
    steps: int = 60,
) -> float:
    """The temperature between `low` and `high` at which the scores give each person's own group the highest
    probability on average (the smallest mean log loss).

    A golden-section search on the log of the temperature: the loss is smooth and has one minimum in the
    temperature, and searching the log spends its steps evenly over the decades the answer may lie in. No
    gradient and no random start, so the same scores give the same number (charter invariant 12).

    Accuracy does not move with the temperature at all — the ranking of the groups is unchanged — so a fit can
    only be judged by the loss and the calibration error, which is why both are reported beside it.

    A search that ends at `low` or `high` found the bracket's end, not a minimum, and is refused: summed
    log-likelihoods over many sites need temperatures in the hundreds or thousands, so pass a wider bracket.
    """
    if np.asarray(scores).shape[0] == 0:
        raise ValueError("no people to fit a temperature on")
    inverse_phi = (math.sqrt(5.0) - 1.0) / 2.0
    left, right = math.log(low), math.log(high)
    first, second = right - inverse_phi * (right - left), left + inverse_phi * (right - left)
    loss_first = mean_log_loss(scores, truth, math.exp(first))
    loss_second = mean_log_loss(scores, truth, math.exp(second))
    for _ in range(steps):
        if loss_first <= loss_second:
            right, second, loss_second = second, first, loss_first
            first = right - inverse_phi * (right - left)
            loss_first = mean_log_loss(scores, truth, math.exp(first))
        else:
            left, first, loss_first = first, second, loss_second
            second = left + inverse_phi * (right - left)
            loss_second = mean_log_loss(scores, truth, math.exp(second))
    fitted = math.exp((left + right) / 2.0)
    if fitted <= low * 1.01 or fitted >= high * 0.99:
        raise ValueError(f"the temperature came back at {fitted:.4g}, an end of the bracket {low:g} to {high:g}: widen it")
    return fitted


def accuracy(scores: np.ndarray, truth: np.ndarray) -> float:
    """The share of people whose own group has the highest score. Ties go to the lowest group index, so the
    same scores give the same number."""
    named = np.asarray(scores, dtype=np.float64).argmax(axis=1)
    return float((named == np.asarray(truth, dtype=np.int64)).mean())


def calibration_error(scores: np.ndarray, truth: np.ndarray, temperature: float, *, bins: int = 10) -> float:
    """The expected calibration error of the leading probability: people grouped into `bins` equal bands of
    it, and the gap between the mean probability and the share actually right in each band, weighted by how
    many fall in it.

    0 is perfect: when the model says 0.7 it is right 70 % of the time. An empty band contributes nothing.
    """
    probabilities = probabilities_at(scores, temperature)
    leading = probabilities.max(axis=1)
    named = probabilities.argmax(axis=1)
    right = (named == np.asarray(truth, dtype=np.int64)).astype(np.float64)
    edges = np.linspace(0.0, 1.0, bins + 1)
    # A probability of exactly 1 belongs in the last band, not past it.
    band = np.clip(np.digitize(leading, edges[1:-1], right=False), 0, bins - 1)
    error = 0.0
    for index in range(bins):
        here = band == index
        if here.any():
            error += float(here.mean()) * abs(float(leading[here].mean()) - float(right[here].mean()))
    return error
