"""``margins ..., asbalanced`` for BOTH predictions and derivatives: one construction serves both.

options.md 之二十八 carried this open for several rounds, with eight candidate constructions excluded by
measurement. They were all variants of "reweight the per-observation derivative", and that whole family is
wrong.

THE CONSTRUCTION, identified this round: `asbalanced` replaces each row's FACTOR contribution by its
balanced value and leaves the CONTINUOUS covariates at each row's own value.

    eta_i = b0 + b_x * x_i + (sum of the factor's level coefficients) / (number of levels)

MEASURED on StataNow 19.5 (600 obs, logit y x i.g, levels 210/192/198):

                     plain        asbalanced     balanced DESIGN
    predict          .515         .5173702       .5185789
    dydx(x)          .1233402     .1276616       .1308516
    eyex(x)         -.0569523    -.0580203       (not applicable)

All three `asbalanced` values reproduce to every digit Stata prints, and the balanced DESIGN -- which
additionally pins x at its mean -- is a different object that matches none of them. That distinction is
what the earlier rounds were missing: they kept building the design.

Note the option changes the PREDICTION too (.515 -> .5173702), which is the observation that broke the
deadlock: a pure reweighting of a fixed point set would have left the mean prediction alone on a balanced
sample, and it does not.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "predict_plain": 0.515,
    "predict_balanced": 0.5173702,
    "dydx_plain": 0.1233402,
    "dydx_balanced": 0.1276616,
    "eyex_plain": -0.0569523,
    "eyex_balanced": -0.0580203,
}


def _frame(seed: int = 4401, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    g = rng.choice([1, 2, 3], size=n).astype(float)
    index = -0.3 + 0.5 * (g == 2) + 0.8 * (g == 3) + 0.4 * x
    probability = 1.0 / (1.0 + np.exp(-index))
    y = (rng.random(n) < probability).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": g})


def _result():
    return ws.Logit.from_formula("y ~ x + C(g)", _frame()).fit()


def test_the_balanced_prediction_matches_stata() -> None:
    """Stata: .5173702. The balanced DESIGN would give .5185789, so this separates the two objects."""

    assert float(ws.margins(_result(), asbalanced=True).estimate) == pytest.approx(
        STATA["predict_balanced"], abs=5e-8
    )


def test_the_plain_prediction_is_unchanged() -> None:
    assert float(ws.margins(_result()).estimate) == pytest.approx(
        STATA["predict_plain"], abs=5e-8
    )


def test_the_balanced_marginal_effect_matches_stata() -> None:
    """Stata: .1276616 for dydx(x). This is the number the item was open on."""

    assert float(ws.margins(_result(), dydx="x", asbalanced=True).estimate) == pytest.approx(
        STATA["dydx_balanced"], abs=5e-8
    )


def test_the_balanced_elasticity_matches_stata() -> None:
    """Stata: -.0580203. An elasticity divides by the PREDICTION, so it would expose a construction that
    got the derivative right but the prediction wrong."""

    assert float(ws.margins(_result(), eyex="x", asbalanced=True).estimate) == pytest.approx(
        STATA["eyex_balanced"], abs=5e-8
    )


def test_asbalanced_moves_the_prediction() -> None:
    """THE OBSERVATION THAT BROKE THE DEADLOCK. A pure reweighting of a fixed point set leaves the mean
    prediction alone; this option does not, which is what pointed at the factor substitution."""

    plain = float(ws.margins(_result()).estimate)
    balanced = float(ws.margins(_result(), asbalanced=True).estimate)
    assert plain != pytest.approx(balanced, rel=1e-4)


def test_the_balanced_value_is_not_the_balanced_design() -> None:
    """The two objects differ: .5173702 against .5185789. Pinned so a future change cannot quietly swap
    one for the other and still pass the exactness tests above by coincidence."""

    balanced = float(ws.margins(_result(), asbalanced=True).estimate)
    design = 0.5185789
    assert balanced != pytest.approx(design, abs=1e-5)
    assert balanced == pytest.approx(STATA["predict_balanced"], abs=5e-8)


def test_every_marginal_effect_form_accepts_the_option() -> None:
    """`dydx`, `eyex`, `dyex` and `eydx` were all refused before; all four must now produce a finite,
    different-from-plain number."""

    result = _result()
    for form in ("dydx", "eyex", "dyex", "eydx"):
        plain = float(ws.margins(result, **{form: "x"}).estimate)
        balanced = float(ws.margins(result, **{form: "x"}, asbalanced=True).estimate)
        assert np.isfinite(balanced), form
        assert balanced != pytest.approx(plain, rel=1e-6), form
