"""``xtnbreg ..., exposure()`` / ``offset()``: the shift reaches the fixed-effects likelihood.

``xtnbreg`` accepts both, MEASURED on StataNow 19.5 (25 panels x 6 periods, a time-varying exposure over
0.5..2.0)::

    xtnbreg y x, fe                 b 0.47176035   lnalpha 1.58823138
    xtnbreg y x, fe exposure(expo)  b 0.55570108   lnalpha 3.61864849
    xtnbreg y x, fe offset(logexpo) b 0.55570108   lnalpha 3.61864849

The two spellings agree with each other, as they must: ``exposure(e)`` and ``offset(log(e))`` are the same
shift.

THE DEFECT THIS TEST EXISTS FOR: the first attempt wired ``exposure`` into ``from_formula`` but not into the
likelihood, so all three fits returned the SAME coefficient (0.47176035) while the option appeared accepted.
The shift has to be applied to every linear predictor -- likelihood, gradient and Hessian -- or the
optimiser walks a likelihood that does not contain the exposure at all.

NOTE ON THE EXPOSURE'S ROLE UNDER `fe`: it is not absorbed by the panel effect, because it varies WITHIN a
panel. That is why `fe` needs it rather than being immune to it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_BASE = 0.47176035
STATA_EXPOSED = 0.55570108


def _frame(seed: int = 9911) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    exposure = rng.uniform(0.5, 2.0, size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.4
    mean = np.exp(0.3 + 0.5 * x + effect) * exposure
    y = rng.poisson(mean).astype(float)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "expo": exposure,
            "logexpo": np.log(exposure),
            "e": entity,
            "t": time,
        }
    )


def _coefficient(**kwargs) -> float:
    result = ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="e", time="t", **kwargs
    ).fit()
    names = [str(n) for n in result.param_names]
    return float(np.asarray(result.params, dtype=float)[names.index("x")])


def test_the_plain_fit_matches_stata() -> None:
    assert _coefficient() == pytest.approx(STATA_BASE, rel=1e-7)


def test_the_exposure_matches_stata() -> None:
    assert _coefficient(exposure="expo") == pytest.approx(STATA_EXPOSED, rel=1e-6)


def test_the_exposure_actually_changes_the_fit() -> None:
    """THE REGRESSION. The first implementation accepted `exposure` and returned the unexposed
    coefficient unchanged, which is exactly what this assertion rejects."""

    plain = _coefficient()
    exposed = _coefficient(exposure="expo")
    assert abs(exposed - plain) > 1e-3


def test_offset_and_exposure_are_the_same_model() -> None:
    """`offset(log(e))` and `exposure(e)` describe one shift, so they must agree exactly."""

    assert _coefficient(exposure="expo") == pytest.approx(
        _coefficient(offset="logexpo"), rel=1e-12
    )


def test_the_exposure_shift_is_recorded_on_the_model() -> None:
    """The shift has to live somewhere the likelihood can read; a missing attribute is how the
    first attempt silently fit the unexposed model."""

    model = ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="e", time="t", exposure="expo"
    )
    assert getattr(model, "_panel_offset", None) is not None
    np.testing.assert_allclose(
        np.asarray(model._panel_offset, dtype=float),
        np.log(_frame()["expo"].to_numpy()),
        rtol=1e-12,
    )


def test_passing_both_is_refused() -> None:
    """Stata treats them as alternatives; accepting both would double-count the shift."""

    with pytest.raises(ConsistencyError, match="alternatives"):
        ws.PanelNbRegress.from_formula(
            "y ~ x",
            _frame(),
            entity="e",
            time="t",
            exposure="expo",
            offset="logexpo",
        )


def test_a_non_positive_exposure_is_refused() -> None:
    """The log enters the predictor, so a non-positive value must be rejected rather than producing
    -inf rows that quietly drop observations."""

    frame = _frame()
    frame.loc[frame.index[0], "expo"] = 0.0
    with pytest.raises(ConsistencyError, match="strictly positive"):
        ws.PanelNbRegress.from_formula(
            "y ~ x", frame, entity="e", time="t", exposure="expo"
        )
