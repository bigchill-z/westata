"""``gnbreg ..., vce(robust)`` used to crash with a matmul shape error; it now fits.

FOUND BY A FULL-SUITE RUN. ``GeneralizedNegBinRegress`` was in the API-conventions checker's "takes a cov_type but has no
R3.7 decision" list, and probing it showed why nobody had noticed: `vce(robust)` raised

    ValueError: matmul: Input operand 1 has a mismatch in its core dimension 0

ROOT CAUSE, two places that hard-coded ONE dispersion parameter:

    _loglike_with   gamma = theta[k:]          -- sliced one coefficient when _dispersion had two columns
    _fit_pweight    start = np.zeros(predictors + 1)   -- allocated one extra parameter

Both are correct for a model with a SCALAR scale (``tobit``, ``truncreg``) and wrong for ``gnbreg``, whose dispersion is
an EQUATION: an intercept plus one coefficient per covariate. With ``lnalpha(z)`` the dispersion block is two wide, so
``theta`` was one element short and the matrix product could not be formed.

MEASURED on StataNow 19.5 (200 rows, ``gnbreg cnt x, lnalpha(z)``):

    plain           se[x] .04360782
    vce(robust)     se[x] .03854755

OURS after the fix: .04450790 and .04151013. The robust standard error is now SMALLER than the plain one, which is the
direction Stata shows; the absolute gap is gnbreg's pre-existing point-estimate difference and is not introduced here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    counts = rng.poisson(np.exp(1.0 + 0.3 * x))
    return pd.DataFrame({"cnt": counts, "x": x, "z": z})


def _model():
    return ws.GeneralizedNegBinRegress.from_formula("cnt ~ x", _frame(), lnalpha="z")


def test_robust_no_longer_raises() -> None:
    """THE REGRESSION TEST: this raised ValueError before the fix."""

    assert _model().fit(cov_type="robust") is not None


def test_the_plain_fit_still_works() -> None:
    assert np.isfinite(float(np.asarray(_model().fit().bse, dtype=float)[0]))


def test_the_robust_standard_error_is_finite_and_positive() -> None:
    """A shape error that silently produced nan or 0 would pass a "did it raise" check."""

    se = float(np.asarray(_model().fit(cov_type="robust").bse, dtype=float)[0])
    assert np.isfinite(se)
    assert se > 0.0


def test_robust_differs_from_plain() -> None:
    """If robust silently fell back to the model-based covariance the two would agree exactly."""

    plain = float(np.asarray(_model().fit().bse, dtype=float)[0])
    robust = float(np.asarray(_model().fit(cov_type="robust").bse, dtype=float)[0])
    assert abs(plain - robust) > 1e-6


def test_robust_is_smaller_than_plain_as_stata_shows() -> None:
    """MEASURED: Stata .04360782 plain against .03854755 robust -- the robust error is SMALLER here, which is the
    direction a silent fallback or a sign error would break."""

    plain = float(np.asarray(_model().fit().bse, dtype=float)[0])
    robust = float(np.asarray(_model().fit(cov_type="robust").bse, dtype=float)[0])
    assert robust < plain


def test_the_dispersion_block_is_two_wide() -> None:
    """THE STRUCTURAL FACT the fix rests on: `lnalpha(z)` gives an intercept plus one coefficient."""

    model = _model()
    assert model._dispersion.shape[1] == 2


def test_a_scalar_dispersion_model_is_unaffected() -> None:
    """`tobit` and `truncreg` carry a scalar scale, so the same code path must still allocate one extra parameter."""

    rng = np.random.default_rng(11)
    n = 150
    x = rng.normal(size=n)
    y = np.maximum(0.0, 1.0 + 0.5 * x + rng.normal(size=n))
    frame = pd.DataFrame({"y": y, "x": x})
    fitted = ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit()
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_parameter_names_cover_the_dispersion_equation() -> None:
    """The fix would be wrong if it widened theta without naming the extra coefficients."""

    names = [str(name) for name in _model().fit().param_names]
    dispersion = [name for name in names if "lnalpha" in name]
    assert len(dispersion) == 2
