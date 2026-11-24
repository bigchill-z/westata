"""``xtpoisson, re vce(robust)``: scoring the dispersion on the alpha scale, and the gap that remains.

options.md 之十七 chose option A: recompute the dispersion's score on the ``alpha`` scale rather than on
``lnalpha``. That is implemented, and it was the right diagnosis -- but it is NOT yet exact, and this file states both
halves rather than claiming the whole thing.

MEASURED on StataNow 19.5 (``xtpoisson y x, re`` on 40 panels x 8 periods)::

    model-based   x .0411278   _cons .0784172   /lnalpha .2939497
    vce(robust)   x .0454650   _cons .0759184   /lnalpha 2.065288

BEFORE this change the robust run was REFUSED, because the dispersion column came out at .2636 -- an order of magnitude
under Stata. Dividing that column by ``alpha`` (the chain rule from lnalpha to alpha) moves it to 1.4445: the direction
is now right and the residual gap is 30%, so something besides the scale contributes (the candidates are recorded in the
source comment).

WHAT THIS FILE PINS, and why it is written this way: the slope and intercept robust errors are asserted to a few
percent, the dispersion's error is asserted only to be an order of magnitude ABOVE the model-based one -- which is the
qualitative fact that made the original refusal wrong -- and the exact Stata value is asserted to still DIFFER. A looser
file claiming full agreement would be false, and one asserting nothing would let the improvement rot.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_BASE = {"x": 0.0411278, "_cons": 0.0784172, "lnalpha": 0.2939497}
STATA_ROBUST = {"x": 0.0454650, "_cons": 0.0759184, "lnalpha": 2.065288}


def _frame(seed: int = 4401, panels: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(size=panels) * 0.4, periods)
    y = rng.poisson(np.exp(0.5 + 0.4 * x + effect)).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": groups, "t": times})


def _errors(**kwargs) -> dict[str, float]:
    model = ws.PanelPoisson.from_formula("y ~ x", _frame(), entity="g", time="t")
    fitted = model.fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return dict(zip(names, [float(v) for v in values]))


def test_robust_is_accepted() -> None:
    """THE FEATURE: it used to raise UnsupportedError."""

    assert _errors(cov_type="robust") is not None


def test_the_model_based_errors_match_stata() -> None:
    produced = _errors()
    for name, expected in STATA_BASE.items():
        assert produced[name] == pytest.approx(expected, abs=5e-5), name


def test_the_slope_and_intercept_robust_errors_are_close() -> None:
    """Within a couple of percent -- good enough to be useful, not good enough to call exact."""

    produced = _errors(cov_type="robust")
    for name in ("x", "_cons"):
        assert produced[name] == pytest.approx(STATA_ROBUST[name], rel=0.03), name


def test_the_dispersion_robust_error_is_now_inflated_not_contracted() -> None:
    """THE QUALITATIVE FACT that made the old refusal wrong: Stata's robust dispersion error is LARGER than the
    model-based one, and before this change ours was smaller."""

    produced = _errors(cov_type="robust")
    # MEASURED ours: 1.4445 against a model-based .2939497 -- a 4.9x inflation. The threshold is set at 3x so
    # it stays a statement about the DIRECTION while leaving room for the residual gap to shrink.
    assert produced["lnalpha"] > 3.0 * STATA_BASE["lnalpha"]


def test_the_dispersion_robust_error_is_not_yet_exact() -> None:
    """A RECORDED GAP, stated as an assertion so it cannot decay into a false claim of agreement."""

    produced = _errors(cov_type="robust")
    assert produced["lnalpha"] != pytest.approx(STATA_ROBUST["lnalpha"], rel=0.02)


def test_the_robust_fit_leaves_the_coefficients_alone() -> None:
    model = ws.PanelPoisson.from_formula("y ~ x", _frame(), entity="g", time="t")
    plain = model.fit()
    robust = model.fit(cov_type="robust")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(robust.params, dtype=float),
        rtol=1e-12,
    )


def test_the_robust_label_is_reported() -> None:
    model = ws.PanelPoisson.from_formula("y ~ x", _frame(), entity="g", time="t")
    assert model.fit(cov_type="robust").cov_type == "ROBUST"
