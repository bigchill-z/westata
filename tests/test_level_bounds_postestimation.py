"""``level()`` bounds across the post-estimation functions: Stata refuses outside [10, 99.99].

Audit 13.200 recorded that ``normalize_level`` enforces Stata's range -- MEASURED on StataNow 19.5:

    level(10)     accepted
    level(99.99)  accepted
    level(9.99)   r(198) level() must be between 10 and 99.99 inclusive
    level(100) / level(150) / level(1.5)   likewise refused

and that the range check was added after ``level=1.5`` had been silently read as 1.5% and produced a
near-zero-width interval -- "a legal but absurd request becoming a plausible-looking table".

WHAT WAS STILL OPEN. Three post-estimation entry points declare their own ``level`` and never call the helper:

    ws.margins(result, dydx="x", level=0.015)   accepted, interval 0.549508 .. 0.552311
    result.lincom("x", level=0.015)             accepted
    ws.nlcom(result, "exp(_b[x])", level=0.015) accepted

Each produced exactly the defect 13.200 describes. They now route through the SAME ``normalize_level``, so the
bound cannot drift between the estimator path (which was already correct) and these.

WHY THE SHARED HELPER RATHER THAN A LOCAL CHECK: this project has recorded several cases where two
implementations of one rule disagreed later. The range is Stata's, it is already encoded once, and copying it
would create a third place to keep in step.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata._level import normalize_level

VALID = (10, 95, 99.99, 0.95)
INVALID = (1.5, 9.99, 100, 150, 0.015)


def _fitted():
    rng = np.random.default_rng(4401)
    n = 200
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()


def test_the_helper_itself_enforces_the_range() -> None:
    """The rule, asserted directly: 10 and 99.99 at the edges, and Stata's own message wording."""

    assert normalize_level(10) == pytest.approx(0.10)
    assert normalize_level(99.99) == pytest.approx(0.9999)
    # 1.5 and 9.99 are the values Stata names in its own r(198) message, so those are matched exactly.
    for bad in (1.5, 9.99):
        with pytest.raises(ValueError, match="between 10 and 99.99"):
            normalize_level(bad)
    # 100 is caught one step earlier -- read as a fraction it is already meaningless -- and is still refused.
    with pytest.raises(ValueError):
        normalize_level(100)


@pytest.mark.parametrize("value", VALID)
def test_margins_accepts_documented_levels(value: float) -> None:
    assert ws.margins(_fitted(), dydx="x", level=value) is not None


@pytest.mark.parametrize("value", INVALID)
def test_margins_refuses_levels_outside_the_range(value: float) -> None:
    """THE FIX. level=0.015 used to be accepted here and produced an interval of width .0028 -- which is what a
    correct 1.5% interval looks like, and exactly what Stata rejects.

    NOTE the message differs by failure: 100 and 150 are first caught by the (0, 1) test because reading them as
    fractions is already meaningless, while 1.5 and 9.99 pass that and are caught by Stata's [10, 99.99] range.
    Both are refusals, which is what matters; matching only one message would have made the check look narrower
    than it is.
    """

    with pytest.raises(ValueError):
        ws.margins(_fitted(), dydx="x", level=value)


@pytest.mark.parametrize("value", VALID)
def test_lincom_accepts_documented_levels(value: float) -> None:
    assert _fitted().lincom("x", level=value) is not None


@pytest.mark.parametrize("value", INVALID)
def test_lincom_refuses_levels_outside_the_range(value: float) -> None:
    with pytest.raises(ValueError):
        _fitted().lincom("x", level=value)


@pytest.mark.parametrize("value", VALID)
def test_nlcom_accepts_documented_levels(value: float) -> None:
    assert ws.nlcom(_fitted(), "exp(_b[x])", level=value) is not None


@pytest.mark.parametrize("value", INVALID)
def test_nlcom_refuses_levels_outside_the_range(value: float) -> None:
    with pytest.raises(ValueError):
        ws.nlcom(_fitted(), "exp(_b[x])", level=value)


def test_the_three_paths_share_one_rule() -> None:
    """The point of routing them through the helper: a value accepted by one and refused by another would mean the
    bound has been copied somewhere and drifted."""

    fitted = _fitted()
    callables = (
        lambda value: ws.margins(fitted, dydx="x", level=value),
        lambda value: fitted.lincom("x", level=value),
        lambda value: ws.nlcom(fitted, "exp(_b[x])", level=value),
    )
    for value in INVALID:
        for call in callables:
            with pytest.raises(ValueError):
                call(value)


def test_a_valid_level_still_changes_the_interval_width() -> None:
    """A guard against the check being added in a way that also neutralises the option: 90% must be NARROWER
    than 99%."""

    fitted = _fitted()

    def width(level):
        produced = fitted.lincom("x", level=level)
        return float(produced.ci_upper) - float(produced.ci_lower)

    assert width(90) < width(99)


def test_the_estimator_path_is_unchanged() -> None:
    """`fit(level=)` was already correct before this round; it must still be."""

    fitted = _fitted()
    assert fitted is not None
    with pytest.raises(ValueError):
        ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": np.zeros(200), "x": np.zeros(200)})).fit(
            level=1.5
        )


# ---------------------------------------------------------------- the same gap in three more entry points
#
# Found by scanning every function that DECLARES `level` and checking whether its body calls the shared helper:
# 63 such functions, of which these three were public entry points rather than internal helpers receiving an
# already-validated fraction. `contrast`/`pairwise_compare`/`estat_effect_size` each accepted level=0.015 and
# produced a near-zero-width interval, exactly the defect 13.200 describes.
#
# THE PATTERN IS GENERAL: any option injected by a decorator AND declared by the class is skipped by that
# decorator's "already has it" guard, so the class keeps full control of the value -- and of whether it is
# validated at all.

CONTRAST_INVALID = (1.5, 9.99, 100)
CONTRAST_VALID = (10, 95, 99.99)


def _factor_fit():
    rng = np.random.default_rng(4401)
    n = 200
    groups = np.tile([1, 2, 3], 67)[:n].astype(float)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * groups + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x + C(g)", pd.DataFrame({"y": y, "x": x, "g": groups})).fit()


@pytest.mark.parametrize("value", CONTRAST_VALID)
def test_contrast_accepts_documented_levels(value: float) -> None:
    assert ws.contrast(_factor_fit(), "C(g)", level=value) is not None


@pytest.mark.parametrize("value", CONTRAST_INVALID)
def test_contrast_refuses_levels_outside_the_range(value: float) -> None:
    with pytest.raises(ValueError):
        ws.contrast(_factor_fit(), "C(g)", level=value)


@pytest.mark.parametrize("value", CONTRAST_VALID)
def test_pairwise_compare_accepts_documented_levels(value: float) -> None:
    assert ws.pairwise_compare(_factor_fit(), "C(g)", level=value) is not None


@pytest.mark.parametrize("value", CONTRAST_INVALID)
def test_pairwise_compare_refuses_levels_outside_the_range(value: float) -> None:
    with pytest.raises(ValueError):
        ws.pairwise_compare(_factor_fit(), "C(g)", level=value)


@pytest.mark.parametrize("value", CONTRAST_VALID)
def test_effect_size_accepts_documented_levels(value: float) -> None:
    assert _fitted().estat_effect_size(level=value) is not None


@pytest.mark.parametrize("value", CONTRAST_INVALID)
def test_effect_size_refuses_levels_outside_the_range(value: float) -> None:
    with pytest.raises(ValueError):
        _fitted().estat_effect_size(level=value)
