"""``teffects psmatch``: the Abadie-Imbens AI-robust variance, now exact.

THIS CLOSES A GAP OPENED IN ROUND 242. For sixteen rounds the audit carried "point estimate exact, se unavailable", with
the variance recorded at one point as 3.36x too small and later narrowed to a 6% discrepancy.

THE FORMULA IS causal.pdf:549, transcribed rather than fitted:

    sigma2_tau = sum_i w_i [ (yhat_1i - yhat_0i - tau1)^2
                             + xi2_i { K_m(i)^2 + 2 K_m(i) - K'_m(i) } ] / (sum_i w_i)^2

    K_m(i)  = sum_j I{i in Omega(j)} w_j / (sum_{k in Omega(j)} w_k)
    K'_m(i) = sum_j I{i in Omega(j)} w_j / (sum_{k in Omega(j)} w_k)^2

THE "+2K_m - K'_m" BRACKET WAS THE WHOLE GAP. Earlier attempts used xi2 * K_m^2 alone, which is 3.36x too small, and
rescaling it could never work because the other two terms are separate contributions with their own magnitudes.

MEASURED on a 300-row panel:
    ate   .56116647  exact
    V     .02591782  Stata .02591779    (3e-8 -- floating-point summation order)
    se    .16099012  Stata .1609900

TWO MATCH COUNTS, AND THEY ARE NOT THE SAME. The point estimate uses m from nn() (Stata's default 1); the variance's
xi-squared uses h from vce(robust, nn(#)) (default 2). causal.pdf:551 states this explicitly: Psi_h and Omega_h use h,
Omega_m uses m. Using one count for both is what made earlier attempts return a covariance of exactly zero.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, 300-row panel.
STATA_ATE = 0.56116647
STATA_V = 0.02591779
STATA_SE = 0.1609900


def _frame(seed: int = 4401, n: int = 300) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    d = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x)))).astype(float)
    y = 1.0 + 0.5 * d + 0.4 * x + rng.normal(size=n)
    return y, d, x


def _fitted():
    y, d, x = _frame()
    return ws.TeffectsPsmatch(y, d, x).fit()


def test_the_coefficient_still_matches_stata() -> None:
    assert float(_fitted().ate) == pytest.approx(STATA_ATE, abs=1e-7)


def test_the_variance_matches_stata() -> None:
    """MEASURED: .02591782 against .02591779. Rounds 242-258 recorded this as 3.36x wrong."""

    assert float(_fitted().robust_variance) == pytest.approx(STATA_V, abs=1e-6)


def test_the_standard_error_matches_stata() -> None:
    assert float(_fitted().se) == pytest.approx(STATA_SE, abs=1e-5)


def test_the_standard_error_is_positive_and_finite() -> None:
    """The previous state was NaN. This guards the wiring, not the formula."""

    se = float(_fitted().se)
    assert np.isfinite(se)
    assert se > 0.0


def test_the_variance_is_not_the_naive_influence_variance() -> None:
    """The old implementation returned the sample variance of an influence proxy divided by n, which gave .0077. The
    corrected formula must not collapse back to that value if someone simplifies the bracket.
    """

    assert float(_fitted().robust_variance) > 0.02


def test_a_different_seed_still_produces_a_finite_error() -> None:
    y, d, x = _frame(seed=99)
    fitted = ws.TeffectsPsmatch(y, d, x).fit()
    assert np.isfinite(float(fitted.se))


def test_nneighbor_changes_both_the_estimate_and_the_error() -> None:
    """nn() feeds the point estimate AND (through a separate default of 2) the variance's xi-squared. A change to nn()
    must therefore move both numbers, which is what round 254 established by measurement.
    """

    y, d, x = _frame()
    one = ws.TeffectsPsmatch(y, d, x).fit()
    two = ws.TeffectsPsmatch(y, d, x, nneighbor=2).fit()
    assert float(one.ate) != pytest.approx(float(two.ate), abs=1e-9)
    assert float(one.se) != pytest.approx(float(two.se), abs=1e-9)


def test_the_result_still_serialises() -> None:
    payload = _fitted().to_dict()
    assert "ate" in payload
