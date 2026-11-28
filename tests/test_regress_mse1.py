"""``regress ..., mse1``: the mean square error asserted at 1 instead of estimated.

MEASURED on StataNow 19.5 (100 rows, `regress y x`):

    option      e(rmse)      e(mss)        e(rss)
    default     .9974439     13.5009022    97.4996448
    mse1        1.0000000    13.5009022    97.4996448

So mse1 changes EXACTLY ONE number. Stata documents it for models where the residual variance is known a priori, which is why the
reported scale is asserted rather than estimated -- and why leaving e(mss)/e(rss) alone is correct rather than an oversight.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    n = 100
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x + rng.normal(size=n), "x": x})


def test_mse1_sets_rmse_to_exactly_one() -> None:
    fitted = ws.Regress.from_formula("y ~ x", _frame()).fit(mse1=True)
    assert float(fitted.e["rmse"]) == 1.0


def test_the_default_reports_the_estimated_rmse() -> None:
    """THE OTHER HALF: without the option nothing changes."""

    fitted = ws.Regress.from_formula("y ~ x", _frame()).fit()
    assert float(fitted.e["rmse"]) == pytest.approx(0.9974439, abs=1e-6)


def test_mse1_leaves_the_sums_of_squares_alone() -> None:
    """Only the scale moves. A version that also touched mss/rss would change the reported R-squared inputs."""

    plain = ws.Regress.from_formula("y ~ x", _frame()).fit()
    with_option = ws.Regress.from_formula("y ~ x", _frame()).fit(mse1=True)

    for key in ("mss", "rss", "r2"):
        assert float(plain.e[key]) == pytest.approx(float(with_option.e[key]), abs=1e-12), key
    # and the coefficients are untouched
    assert float(plain.params["x"]) == pytest.approx(float(with_option.params["x"]), abs=1e-12)
