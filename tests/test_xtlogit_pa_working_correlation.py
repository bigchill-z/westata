"""Pin the GEE working correlation to Stata's own ``e(R)``.

WHY THIS EXISTS
---------------
``xtlogit, pa`` is a GEE fit, and the only thing a GEE iteration actually estimates is the
working correlation ``alpha``; the coefficients are a weighted GLM solve GIVEN that alpha.
Stata stores the matrix directly as ``e(R)``, so it is a far sharper check than the
coefficients: the coefficients can look right while alpha is in the fifth digit, and the
standard errors move with alpha.

This matters because a reference implementation in the project's scratch area
(``复刻stata/need_to_improve/panel_fixed.py``) computes alpha from the Pearson-residual
moment WITHOUT the scale divisor that ``[XT] xtgee`` (xt.pdf p185) specifies, and lands at
``0.12277501`` against Stata's ``0.12276843`` -- a 5.4e-05 relative error that shows up as
1.0e-05 in the ``_cons`` standard error. westata's estimator divides by the Pearson scale
and agrees to 2.5e-08, i.e. ~2100x closer.

Measured on the 30x6 reference panel (``retest/stata_output/panel.md``), where Stata's
``e(R)`` off-diagonals are all ``0.12276842879047571``.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: Stata's ``e(R)`` off-diagonal, full precision (read from a live StataNow 19.5 run).
STATA_E_R = 0.12276842879047571
#: The value an implementation without the manual's scale divisor produces (panel_fixed.py).
WITHOUT_SCALE_DIVISOR = 0.1227750138150644


def _frame() -> pd.DataFrame:
    """The 30x6 panel the capture ran on (identical RNG order to _capture_all_stata)."""

    rng = np.random.default_rng(2026)
    rows = []
    for i in range(30):
        u = rng.normal()
        for t in range(6):
            x1 = rng.normal()
            x2 = rng.normal()
            z = rng.normal()
            y = 1.0 + 0.8 * x1 - 0.5 * x2 + u + rng.normal(scale=0.5)
            yb = int(y + rng.logistic() > 0.9)
            yc = int(rng.poisson(np.exp(0.5 + 0.4 * x1 - 0.2 * x2 + 0.3 * u)))
            rows.append((i, t, y, x1, x2, z, yb, yc, max(0.0, y)))
    return pd.DataFrame(
        rows, columns=["id", "t", "y", "x1", "x2", "z", "yb", "yc", "ytob"]
    )


@pytest.fixture(scope="module")
def pa():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ws.PanelLogit.from_formula(
            "yb ~ x1 + x2", _frame(), entity="id", time="t", method="pa"
        ).fit()


def test_the_working_correlation_matches_statas_e_R(pa) -> None:
    """The sharp check: alpha to 1e-7, not just the coefficients."""

    assert float(pa.e["alpha"]) == pytest.approx(STATA_E_R, rel=1e-7)


def test_the_scale_divisor_is_what_buys_that_precision(pa) -> None:
    """Without xt.pdf p185's divisor the estimate sits 5.4e-05 away, not 2.5e-08.

    Stating the rejected value keeps the rule from being "simplified" back later: the
    divisor looks cosmetic and is not.
    """

    got = float(pa.e["alpha"])
    error_with_divisor = abs(got - STATA_E_R) / STATA_E_R
    error_without = abs(WITHOUT_SCALE_DIVISOR - STATA_E_R) / STATA_E_R
    assert error_with_divisor < 1e-7
    # The two candidate alphas must remain distinguishable, or this test proves nothing.
    assert error_without > 1000.0 * error_with_divisor


def test_coefficients_match_stata(pa) -> None:
    """panel.md:71-73 -- these are the printed values."""

    assert float(pa.params["x1"]) == pytest.approx(0.3288973, rel=1e-6)
    assert float(pa.params["x2"]) == pytest.approx(-0.4722072, rel=1e-6)
    assert float(pa.params["_cons"]) == pytest.approx(0.0567476, rel=1e-6)


def test_standard_errors_match_stata(pa) -> None:
    """panel.md:71-73 -- the ``_cons`` standard error is where a wrong alpha shows up
    most clearly (1.0e-05 off without the divisor)."""

    assert float(pa.bse["x1"]) == pytest.approx(0.1657736, rel=1e-6)
    assert float(pa.bse["x2"]) == pytest.approx(0.1589391, rel=1e-6)
    assert float(pa.bse["_cons"]) == pytest.approx(0.1964498, rel=1e-6)
