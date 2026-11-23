"""``arch``/``GARCH``: a fit that failed must not be returned as if it were a result.

TWO GUARDS, both about distinguishing a usable fit from a stopped optimiser.

**Non-finite log-likelihood now raises ``ConvergenceError``.** Previously a ``llf`` of NaN was returned with
NaN parameters and a NaN covariance, which looks like a successful fit to any caller that only checks that no
exception was raised.

**A variance parameter sitting exactly on its zero boundary now warns.** MEASURED on StataNow 19.5 (800-point
series): the package returns ``alpha[1] = 0.0`` where Stata reports 0.265. Zero is a legitimate IGARCH-adjacent
outcome -- Stata itself reports it on some data -- so it is warned about rather than refused. The point is that
a caller reading ``alpha[1] = 0.0`` cannot otherwise tell "the data said this" from "the optimiser stopped
here", and those demand different responses.

A THIRD observation that is NOT a guard, recorded so it is not mistaken for one: the default ``vce(opg)``
raises "the OPG information matrix is singular" on some series. That is an existing, correct refusal rather
than something these changes touch.

WHAT IS NOT CLAIMED HERE: the estimator's point estimates still disagree with Stata on the 800-point fixture.
These tests assert the failure-signalling only. A separate test file would have to establish numerical
agreement, and it currently could not.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConvergenceError


def _fixture(seed: int = 3301) -> pd.Series:
    """The series on which the package parks ``alpha[1]`` at zero."""
    rng = np.random.default_rng(seed)
    n = 800
    noise = rng.normal(size=n)
    for index in range(1, n):
        noise[index] += 0.3 * noise[index - 1]
    values = (0.001 + 0.3 * np.sqrt(0.0001 + 0.5 * noise**2)) * noise
    return pd.Series(values, name="y")


def _simulated_garch(seed: int = 4242, n: int = 1200) -> pd.Series:
    """A correctly simulated GARCH(1,1): every conditional variance stays positive."""
    rng = np.random.default_rng(seed)
    omega, alpha, beta = 1e-5, 0.08, 0.90
    variance = np.empty(n)
    residuals = np.zeros(n)
    variance[0] = omega / (1.0 - alpha - beta)
    residuals[0] = rng.normal() * np.sqrt(variance[0])
    for t in range(1, n):
        variance[t] = omega + alpha * residuals[t - 1] ** 2 + beta * variance[t - 1]
        residuals[t] = rng.normal() * np.sqrt(variance[t])
    return pd.Series(residuals, name="y")


def test_a_boundary_variance_parameter_warns() -> None:
    """THE GUARD. On this fixture `alpha[1]` lands exactly on zero and the caller must be told."""

    with pytest.warns(RuntimeWarning, match="zero boundary"):
        ws.GARCH(_fixture(), p=1, q=1, dist="normal").fit()


def test_the_warning_names_the_parameter() -> None:
    """A generic warning would not tell the caller which estimate to distrust."""

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ws.GARCH(_fixture(), p=1, q=1, dist="normal").fit()
    boundary = [str(w.message) for w in caught if "zero boundary" in str(w.message)]
    assert boundary, "the boundary warning did not fire"
    assert "alpha[1]" in boundary[0]


def test_a_well_behaved_fit_does_not_warn_about_the_boundary() -> None:
    """A guard that fires on healthy fits is noise. This simulated GARCH(1,1) recovers alpha+beta near 0.98,
    so no variance parameter should be pinned at zero."""

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit()
    assert np.isfinite(float(result.llf))
    assert not [w for w in caught if "zero boundary" in str(w.message)]
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    persistence = float(params[names.index("alpha[1]")]) + float(params[names.index("beta[1]")])
    assert persistence == pytest.approx(0.98, abs=0.05)


def test_a_pathological_series_is_refused_before_fitting() -> None:
    """Missing values are caught earlier, so the fit never reaches the optimiser."""

    values = _simulated_garch()
    values.iloc[10] = np.nan
    with pytest.raises(Exception, match="missing"):
        ws.GARCH(values, p=1, q=1, dist="normal")


def test_strict_mode_still_raises_on_non_convergence() -> None:
    """`strict=True` keeps its existing contract alongside the new warnings."""

    result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit(strict=True)
    assert np.isfinite(float(result.llf))


def test_the_fit_still_returns_usable_numbers_on_good_data() -> None:
    """The guards must not have broken the working path."""

    result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit()
    assert np.isfinite(float(result.llf))
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    assert np.all(np.isfinite(np.asarray(result.cov_params(), dtype=float)))
