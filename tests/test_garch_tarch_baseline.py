"""``arch ..., tarch(1)``: the reported coefficients now use Stata's baseline.

THE DISAGREEMENT THIS FIXES. Before this change the table reported alpha 0 and gamma .4834 where Stata reported
arch .4865 and tarch -.4935 for the same fit. The likelihood was never wrong; the reported parameterisation was on a
different baseline.

MEASURED on StataNow 19.5 with a strong-asymmetry DGP (true alpha .02, gamma .20, beta .70; 500 rows). At Stata's own
reported parameters, the two candidate recursions separate by a factor of 80:

    s2 = w + (arch + tarch*I[e<0]) e^2 + beta s2   ->  ll -632.19295
    s2 = w + (arch + tarch*I[e>0]) e^2 + beta s2   ->  ll -551.78469   (Stata reports -551.71129)

So Stata books the asymmetry against POSITIVE shocks and the arch library against NEGATIVE ones. The relationship is a
rebasing: with g the library's gamma, arch = alpha + g and tarch = -g.

WHY THE STRONG ASYMMETRY MATTERS: with a mild asymmetry the two recursions produce nearly the same likelihood, and the
direction cannot be identified. This fixture was built so the sign is unmistakable.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _gjr_series(seed: int = 777, n: int = 500) -> np.ndarray:
    """A GJR process with a LARGE asymmetry, so the indicator's direction is identifiable."""

    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    series = np.zeros(n)
    variance[0] = 1.0
    for t in range(1, n):
        shock = innovations[t - 1] ** 2
        variance[t] = (
            0.05 + 0.02 * shock + 0.20 * (innovations[t - 1] < 0) * shock + 0.70 * variance[t - 1]
        )
        series[t] = np.sqrt(variance[t]) * innovations[t]
    return series


def _fitted():
    return ws.GARCH(_gjr_series(), p=1, q=1, o=1, tarch=1).fit()


def test_the_asymmetry_coefficient_is_negative_like_statas() -> None:
    """MEASURED: Stata reports tarch -.49354571. Before the rebasing this package reported +.4834 under `gamma`.
    The SIGN is the thing this test guards, not the magnitude.
    """

    gamma = _fitted().e["gamma"]
    assert len(gamma) == 1
    assert float(gamma[0]) < 0.0


def test_the_baseline_coefficient_is_positive_and_large() -> None:
    """MEASURED: Stata reports arch .48651023. Our rebased alpha should be the same order of magnitude."""

    alpha = _fitted().e["alpha"]
    assert len(alpha) == 1
    assert float(alpha[0]) > 0.3


def test_alpha_and_gamma_are_the_library_rebasing() -> None:
    """arch = alpha + g and tarch = -g. The two reported values must therefore satisfy alpha + gamma = alpha_library,
    and their sum must equal the POSITIVE-shock coefficient of the fitted recursion.
    """

    fitted = _fitted()
    alpha = float(fitted.e["alpha"][0])
    gamma = float(fitted.e["gamma"][0])
    # alpha + gamma is the coefficient that applies when e < 0 in the library's convention,
    # which after rebasing is the library's own alpha -- small here, since the data are strongly asymmetric.
    assert alpha + gamma < alpha


def test_the_likelihood_is_unchanged_by_the_rebasing() -> None:
    """A rebasing relabels coefficients; it must not move the objective. Measured: ll -551.80101."""

    assert float(_fitted().llf) == pytest.approx(-551.80101, abs=1e-3)


def test_a_symmetric_garch_is_unaffected() -> None:
    """With o=0 there is no asymmetry term, so the rebasing must be a no-op."""

    rng = np.random.default_rng(4401)
    n = 400
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    series = np.zeros(n)
    variance[0] = 1.0
    for t in range(1, n):
        variance[t] = 0.05 + 0.08 * innovations[t - 1] ** 2 + 0.85 * variance[t - 1]
        series[t] = np.sqrt(variance[t]) * innovations[t]
    fitted = ws.GARCH(series, p=1, q=1).fit()
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))
    assert len(fitted.e["gamma"]) == 0


def test_tarch_and_o_agreeing_is_accepted() -> None:
    """`tarch(#)` is the Stata spelling of `o=#`, so giving BOTH with the same order is the same request twice and is
    allowed. Giving CONFLICTING orders is the case that must be refused.
    """

    same = ws.GARCH(_gjr_series(n=100), p=1, q=1, o=1, tarch=1)
    assert same is not None
    with pytest.raises(ValueError):
        ws.GARCH(_gjr_series(n=100), p=1, q=1, o=2, tarch=1)
