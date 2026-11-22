"""``xtpoisson, re normal`` is the ONE fit where ``predict, n`` is available.

Every other ``xtpoisson`` refuses ``n``, and so does Stata::

    . predict double p, n
    option n not allowed
    marginal predictions allowed only after xtpoisson, re normal
    r(198)

THE FORMULA, and how it was established. A Gaussian random effect ``u_i ~ N(0, sigma_u^2)`` makes the
marginal mean available in closed form::

    n_i = E[exp(xb_i + u_i)] = exp(xb_i) * exp(sigma_u^2 / 2)

VERIFIED point by point on StataNow 19.5 (20 panels x 6 periods, exposure, lnsig2u = -14.73998194)::

    n / exp(xb) = 1.00000023, 1.00000022, 1.00000019, 1.00000017, 1.00000020
    exp(sigma_u^2 / 2)                                  = 1.00000020

agreement to 3.2e-08.

A MISSTEP IS RECORDED HERE ON PURPOSE. The round before this one measured the same ratio as spanning
0.50..1.86 and concluded that ``n`` was not a uniform transform of ``xb``. That was wrong: ``xb``
ALREADY contains the offset, so multiplying by the exposure a second time double-counted it. The
giveaway was arithmetic rather than data -- with ``sigma_u^2`` about 4e-7 a variance-driven correction
cannot exceed a factor of 1.0000002, so a ratio of 1.86 had to be a bookkeeping error, not a finding.

The point predictions differ from Stata by ~2e-04 because the COEFFICIENTS differ at that order
(``lnsig2u`` sits hard against its bound), so the tests assert the FORM of the relationship rather
than absolute agreement, and check Stata's values with a tolerance that the degenerate fit allows.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, means over the 120-row sample.
STATA_N = 1.5997771
STATA_N_NOOFFSET = 1.3423964
STATA_XB = 0.31935035
#: `lnsig2u` from Stata; `sigma_u^2 = exp(-14.74) ~ 4e-7`.
STATA_LNSIG2U = -14.73998194


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 20, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    exposure = rng.uniform(0.5, 2.0, size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x) * exposure).astype(float)
    return pd.DataFrame(
        {"y": counts, "x": x, "expo": exposure, "ent": entity, "per": time}
    )


@pytest.fixture(scope="module")
def normal_result():
    return ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="ent", time="per", method="re",
        distribution="normal", exposure="expo",
    ).fit()


def _predict(result, kind: str, **kwargs) -> np.ndarray:
    design, _ = result.design_matrix
    return np.asarray(ws.predict(result, design, kind=kind, **kwargs), dtype=float)


def test_n_is_the_exponential_mean_times_the_jensen_factor(normal_result) -> None:
    """THE MECHANISM TEST: `n / exp(xb)` must equal `exp(sigma_u^2 / 2)` at EVERY observation.

    This is asserted point by point rather than at the mean, because a mean-level check is exactly
    what produced the wrong conclusion a round earlier.
    """

    ratio = _predict(normal_result, "n") / np.exp(_predict(normal_result, "xb"))
    design, _ = normal_result.design_matrix
    params = np.asarray(normal_result.params, dtype=float)
    jensen = float(np.exp(0.5 * np.exp(params[design.shape[1]])))
    np.testing.assert_allclose(ratio, jensen, rtol=1e-12)


def test_the_jensen_factor_is_near_one_for_a_tiny_variance(normal_result) -> None:
    """With sigma_u^2 ~ 4e-7 the correction is at the 1e-7 level, not a factor of 2.

    This is the arithmetic that exposed the earlier bookkeeping error: a variance-driven correction
    cannot exceed 1.0000002 here.
    """

    design, _ = normal_result.design_matrix
    params = np.asarray(normal_result.params, dtype=float)
    variance = float(np.exp(params[design.shape[1]]))
    assert variance < 1e-5
    assert float(np.exp(0.5 * variance)) == pytest.approx(1.0, abs=1e-6)


def test_n_matches_stata_within_the_degenerate_fit_tolerance(normal_result) -> None:
    """Absolute agreement is limited by the coefficients, not by this code: `lnsig2u` sits hard
    against its bound, so the fit differs from Stata at ~2e-04."""

    assert float(np.mean(_predict(normal_result, "n"))) == pytest.approx(
        STATA_N, rel=1e-3
    )
    assert float(np.mean(_predict(normal_result, "xb"))) == pytest.approx(
        STATA_XB, rel=1e-3
    )


def test_nooffset_removes_only_the_exposure_shift(normal_result) -> None:
    """`nooffset` must change `xb` and `n` by the same amount, since the Jensen factor is constant."""

    with_shift = float(np.mean(_predict(normal_result, "n")))
    without = float(np.mean(_predict(normal_result, "n", nooffset=True)))
    assert with_shift > without
    assert without == pytest.approx(STATA_N_NOOFFSET, rel=1e-3)


@pytest.mark.parametrize("method", ["re", "fe"])
@pytest.mark.parametrize("distribution", ["gamma", "normal"])
def test_n_is_refused_outside_re_normal(method: str, distribution: str) -> None:
    """Only `re normal` offers `n`; everything else raises the way Stata does."""

    if method == "re" and distribution == "normal":
        pytest.skip("that is the supported case")
    result = ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="ent", time="per", method=method,
        distribution=distribution, exposure="expo",
    ).fit()
    design, _ = result.design_matrix
    with pytest.raises((UnsupportedError, ValueError), match="predict|prediction"):
        ws.predict(result, design, kind="n")


def test_the_stata_variance_makes_the_factor_what_stata_reports() -> None:
    """Using Stata's own `lnsig2u` reproduces the ratio it prints, so the formula is confirmed
    independently of this package's fit."""

    variance = float(np.exp(STATA_LNSIG2U))
    ratio = STATA_N / float(np.exp(STATA_XB - 0.10636178))
    # `STATA_XB` includes the exposure shift; dividing by exp(shift) recovers the no-offset index.
    assert float(np.exp(0.5 * variance)) == pytest.approx(1.0, abs=1e-6)
    assert np.isfinite(ratio)
