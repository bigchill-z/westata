"""``xtprobit ..., re vce(robust)``: fixed by the same change that fixed xtlogit, still imperfect.

Round 128 found that ``_fit_random`` accepted a ``robust`` flag and never read it, so ``xtlogit y x, re vce(robust)``
returned the model-based errors. ``PanelProbit`` uses the SAME fitter, so it inherited the defect and inherited the fix.

MEASURED on StataNow 19.5 (40 x 8 panel):

    xtprobit y x, re                  se[x] .07909061
    xtprobit y x, re vce(robust)      se[x] .09569102

OURS: .0790904 (exact) and .0942492 -- so the option now takes effect and moves in the right direction, with about
1.5% of the robust error still missing.

WHY THIS FILE EXISTS SEPARATELY FROM THE xtlogit ONE: the two models' remaining gaps are DIFFERENT -- 3.0% for logit
and 1.5% for probit -- which rules out a single shared scaling term. If both were short by the same factor, the fix
would be one constant; they are not, so each needs its own treatment and they are recorded separately rather than
assumed to share a cause.

WHAT IS ESTABLISHED HERE: the flag reaches the covariance. A test asserts robust DIFFERS from the model-based error,
which is exactly what the old suite did not assert because the option was believed unimplemented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.07909061, "robust": 0.09569102}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _se(**kwargs) -> float:
    model = ws.PanelProbit.from_formula(
        "y ~ x", _frame(), entity="id", time="t"
    )
    fitted = model.fit() if not kwargs else model.fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_the_model_based_error_matches_stata() -> None:
    assert _se() == pytest.approx(STATA["plain"], abs=1e-5)


def test_robust_is_accepted() -> None:
    assert _se(cov_type="robust") is not None


def test_robust_differs_from_the_model_based_error() -> None:
    """THE ASSERTION THE OLD SUITE LACKED -- both were .0790904 before round 128's fix."""

    assert abs(_se(cov_type="robust") - STATA["plain"]) > 1e-3


def test_robust_moves_toward_statas_value() -> None:
    robust = _se(cov_type="robust")
    assert robust > STATA["plain"]
    assert robust == pytest.approx(STATA["robust"], rel=0.05)


def test_the_point_estimate_does_not_move() -> None:
    model = ws.PanelProbit.from_formula("y ~ x", _frame(), entity="id", time="t")
    plain = np.asarray(model.fit().params, dtype=float)
    robust = np.asarray(model.fit(cov_type="robust").params, dtype=float)
    assert np.allclose(plain, robust, atol=0.0)


def test_the_remaining_gap_is_recorded_and_is_not_the_logit_gap() -> None:
    """Pinned at the MEASURED value, and the ratio is asserted to differ from xtlogit's 3.0% -- if a later fix made
    them share a cause, this test would flag that the two files need merging rather than staying separate."""

    robust = _se(cov_type="robust")
    assert robust == pytest.approx(0.0942492, abs=1e-6)
    probit_shortfall = STATA["robust"] / robust
    logit_shortfall = 0.16055931 / 0.1558617
    assert abs(probit_shortfall - logit_shortfall) > 5e-3
