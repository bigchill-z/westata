"""``didregress ..., nogteffects``: drop the absorbed group and time effects.

``didregress.sthlp:223`` -- "``nogteffects`` specifies to not include group and time effects."

MEASURED on StataNow 19.5 (20 groups x 8 periods, a time-varying treatment)::

    didregress (y) (d), group(g) time(t)                b 1.8881085490  se 0.1520378807
    didregress (y) (d), group(g) time(t) nogteffects    b 3.0849142292  se 0.1246352585

Both match to every printed digit.

A TRAP WORTH RECORDING IN THE TEST ITSELF: without a fixed-effects part the formula gains an intercept,
so ``param_names`` is ``['Intercept', 'd']`` for ``nogteffects`` against ``['d']`` for the within form.
Reading ``params[0]`` therefore picks up the INTERCEPT in the first case. Checking this implementation
that way made an exact fit look 17% wrong and cost a round. Every assertion here selects by NAME.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_DEFAULT = (1.8881085490, 0.1520378807)
STATA_NO_GTEFFECTS = (3.0849142292, 0.1246352585)


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups, periods = 20, 8
    group = np.repeat(np.arange(groups), periods)
    time = np.tile(np.arange(1, periods + 1), groups)
    treated_unit = (group >= groups // 2).astype(float)
    post = (time > periods // 2).astype(float)
    treatment = treated_unit * post
    y = (
        1.0
        + 0.5 * group / 10
        + 0.3 * time
        + 2.0 * treatment
        + rng.normal(size=group.size) * 0.5
    )
    return pd.DataFrame(
        {"y": y, "g": group, "t": time, "d": treatment}
    )


def _by_name(result) -> dict[str, float]:
    """Select BY NAME: the no-effects form adds an intercept, so positions are not comparable."""

    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params).ravel())
    )


def _se_by_name(result) -> dict[str, float]:
    return dict(
        zip(
            (str(n) for n in result.param_names),
            np.sqrt(np.diag(np.asarray(result.cov_params()))),
        )
    )


@pytest.fixture(scope="module")
def default_fit():
    frame = _frame()
    return ws.DIDRegress("y", "d", frame, group="g", time="t").fit()


@pytest.fixture(scope="module")
def no_gteffects_fit():
    frame = _frame()
    return ws.DIDRegress(
        "y", "d", frame, group="g", time="t", no_gteffects=True
    ).fit()


def test_the_default_matches_stata(default_fit) -> None:
    assert _by_name(default_fit)["d"] == pytest.approx(STATA_DEFAULT[0], rel=1e-9)
    assert _se_by_name(default_fit)["d"] == pytest.approx(STATA_DEFAULT[1], rel=1e-9)


def test_nogteffects_matches_stata(no_gteffects_fit) -> None:
    assert _by_name(no_gteffects_fit)["d"] == pytest.approx(
        STATA_NO_GTEFFECTS[0], rel=1e-9
    )
    assert _se_by_name(no_gteffects_fit)["d"] == pytest.approx(
        STATA_NO_GTEFFECTS[1], rel=1e-9
    )


def test_dropping_the_effects_changes_the_coefficient(default_fit, no_gteffects_fit) -> None:
    """A guard: if `no_gteffects` were parsed and dropped the two would coincide."""

    within = _by_name(default_fit)["d"]
    pooled = _by_name(no_gteffects_fit)["d"]
    assert abs(within - pooled) > 0.5


def test_the_no_effects_form_gains_an_intercept(no_gteffects_fit, default_fit) -> None:
    """THE TRAP THIS TEST EXISTS FOR.

    The within form has no intercept to report; the pooled form does. So ``params[0]`` means different
    things in the two fits, and any positional comparison silently reads the wrong number.
    """

    assert "d" in _by_name(default_fit)
    assert "Intercept" not in _by_name(default_fit)
    assert "Intercept" in _by_name(no_gteffects_fit)


def test_the_pooled_fit_equals_ordinary_least_squares() -> None:
    """`nogteffects` means "no group/time effects", so the answer is plain OLS on `d`.

    Computed independently here rather than against another westata path, so a shared mistake in the
    DID machinery could not hide.
    """

    frame = _frame()
    design = np.column_stack([np.ones(len(frame)), frame["d"].to_numpy()])
    coefficients = np.linalg.lstsq(design, frame["y"].to_numpy(), rcond=None)[0]
    result = ws.DIDRegress(
        "y", "d", frame, group="g", time="t", no_gteffects=True
    ).fit()
    assert _by_name(result)["d"] == pytest.approx(float(coefficients[1]), rel=1e-10)


def test_the_formula_reports_what_is_estimated() -> None:
    """The strategy is a formula change, so the public `formula` must show it rather than hide it."""

    frame = _frame()
    with_effects = ws.DIDRegress("y", "d", frame, group="g", time="t")
    without = ws.DIDRegress("y", "d", frame, group="g", time="t", no_gteffects=True)
    assert "|" in with_effects.formula
    assert "|" not in without.formula
    assert without.formula == "y ~ d"
