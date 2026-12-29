"""Numbers fitted for one method on one panel, and the rule for reading them (RM393, RM396).

A temperature, a prior weight or a distance cut is measured on a panel's own people and holds for that panel
and that method together. It is stored with the panel, never in the code, and read the same way wherever it is
stored: a counts panel's `metadata.fitted` (`ancestry.panels`) and a reference-PCA panel's `fitted` meta key
(`ancestry.pca`) both come through `fitted_setting` here, so the two kinds of panel cannot drift apart.

This module imports nothing of the package, so both panel modules can read it.
"""

import math
from collections.abc import Mapping, Sequence
from typing import Annotated

from pydantic import BaseModel, ConfigDict, Field, JsonValue, StringConstraints

__all__ = ["FittedNumbers", "fitted_setting", "one_entry_a_method", "settings_together"]

_Text = Annotated[str, StringConstraints(min_length=1)]


class FittedNumbers(BaseModel):
    """Numbers fitted for one method on this panel. They belong to the two together and hold for no other panel."""

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    method: _Text
    parameters: dict[str, JsonValue] = Field(min_length=1)
    basis: _Text
    """What they were measured on, or that they were chosen."""


def one_entry_a_method(fitted: Sequence[FittedNumbers]) -> tuple[FittedNumbers, ...]:
    """`fitted` as given, or `ValueError` where two entries name one method: a reader takes one of them, and
    nothing says which it should be."""
    methods = [numbers.method for numbers in fitted]
    if len(set(methods)) != len(methods):
        raise ValueError("two entries share one fitted method")
    return tuple(fitted)


def fitted_setting(
    fitted: FittedNumbers | None, panel: str, name: str, given: float | None, default: float | None
) -> tuple[float | None, str]:
    """A number that belongs to a panel and a method together, and where it came from: the caller, the
    panel's `fitted` numbers for that method, or the calling module's default.

    Each is one finite number, so that a panel can be stored as a row a number (just-dna-compiler's tables);
    a limit that is no number would refuse nobody. A default of None is "no such number holds here", which is
    the caller's to read; a panel or a caller may still state one.
    """
    if given is not None:
        if not math.isfinite(given):
            raise ValueError(f"{name} is {given}, not a finite number")
        return given, "caller"
    if fitted is None or name not in fitted.parameters:
        return default, "default"
    value = fitted.parameters[name]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"panel {panel} states {name} for {fitted.method} as {value!r}, not a finite number")
    return value, "panel"


def settings_together(
    fitted: FittedNumbers | None,
    panel: str,
    asked: Mapping[str, float | None],
    defaults: Mapping[str, float | None],
) -> tuple[dict[str, float | None], str, str | None]:
    """Several such numbers at once: each one, where they came from together, and the panel's basis where it
    supplied one of them.

    Together is the one source when they agree, else the caller's where the caller gave any, else the
    default: a result says in one field what a reader would otherwise have to check number by number.
    """
    used: dict[str, float | None] = {}
    sources: dict[str, str] = {}
    for name, given in asked.items():
        used[name], sources[name] = fitted_setting(fitted, panel, name, given, defaults[name])
    # A number that holds nowhere (its default is None and nothing stated one) says nothing about where the
    # rest came from, so it is left out of the reckoning.
    kinds = {source for name, source in sources.items() if used[name] is not None}
    together = kinds.pop() if len(kinds) == 1 else "caller" if "caller" in kinds else "default"
    return used, together, fitted.basis if fitted is not None and "panel" in sources.values() else None
