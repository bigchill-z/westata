"""``gnbreg``: the heteroskedastic negative binomial, where ``ln(alpha)`` has its own equation.

Audit 5.4 recorded this as missing ("未映射 gnbreg"). ``nbreg`` fits ONE dispersion; ``gnbreg`` lets ``ln(alpha)``
depend on covariates, so the model has a mean equation AND a dispersion equation.

MEASURED on StataNow 19.5 (400 rows, ``gnbreg y x, lnalpha(z)``):

    y:x         .3428465   .0524185
    lnalpha:z   .0527813   .1967965

against ``nbreg y x`` giving ``y:x .3426402`` -- close but not identical, because the dispersion is now modelled
rather than held constant.

OURS: .3428473 / .0524184 and .0528248 / .1967955.

THE LIKELIHOOD IS NB2 WITH alpha_i = exp(z_i gamma):

    lnL_i = gammaln(y_i + 1/a_i) - gammaln(y_i + 1) - gammaln(1/a_i)
            + (1/a_i) ln(1/(1 + a_i mu_i)) + y_i ln(a_i mu_i/(1 + a_i mu_i))

TWO BASE-CLASS METHODS HAD TO BE OVERRIDDEN, and the reason is worth recording because it is the same shape twice:
``_make_sm_model`` and ``_null_loglike`` both assume the parameter vector is ``[beta, one scale]``. The first built a
start of the wrong LENGTH, so every evaluation returned non-finite; the second called the likelihood with a vector
sized for a scalar scale, so the gamma block no longer matched the dispersion design and the matrix product raised.
Neither is a tolerance problem -- both are the base class's assumption about the model's shape.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "slope": 0.3428465,
    "slope_se": 0.0524185,
    "dispersion": 0.0527813,
    "dispersion_se": 0.1967965,
    "nbreg_slope": 0.3426402,
}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    mu = np.exp(0.5 + 0.4 * x)
    alpha = np.exp(-0.5 + 0.3 * z)
    y = rng.negative_binomial(1.0 / alpha, 1.0 / (1.0 + alpha * mu))
    return pd.DataFrame({"y": y.astype(float), "x": x, "z": z})


def _fit():
    return ws.GeneralizedNegBinRegress.from_formula(
        "y ~ x", _frame(), lnalpha="z"
    ).fit()


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_gnbreg_is_available() -> None:
    """THE FEATURE: the model did not exist in the package."""

    assert ws.GeneralizedNegBinRegress is not None


def test_the_mean_equation_matches_stata() -> None:
    assert _by_name(_fit(), "params", "x") == pytest.approx(STATA["slope"], abs=1e-5)
    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["slope_se"], abs=1e-5)


def test_the_dispersion_equation_matches_stata() -> None:
    """The whole point of the model: a SECOND equation, reported as `lnalpha:z`."""

    assert _by_name(_fit(), "params", "lnalpha:z") == pytest.approx(
        STATA["dispersion"], abs=1e-4
    )
    assert _by_name(_fit(), "bse", "lnalpha:z") == pytest.approx(
        STATA["dispersion_se"], abs=1e-4
    )


def test_the_parameter_vector_carries_both_blocks() -> None:
    """Four coefficients, not three: an intercept and z for the dispersion as well as for the mean."""

    fitted = _fit()
    names = [str(name) for name in fitted.param_names]
    assert len(names) == 4
    assert "lnalpha:Intercept" in names
    assert "lnalpha:z" in names


def test_the_mean_slope_differs_from_nbreg() -> None:
    """MEASURED: Stata's gnbreg gives .3428465 where its nbreg gives .3426402. If the two were identical the
    dispersion equation would not be doing anything."""

    assert _by_name(_fit(), "params", "x") != pytest.approx(
        STATA["nbreg_slope"], abs=1e-6
    )


def test_lnalpha_is_required() -> None:
    """Without dispersion covariates the model IS `nbreg`, so the option is not optional -- passing nothing would
    silently fit a different model than the caller asked for."""

    with pytest.raises(Exception, match="lnalpha|nbreg"):
        ws.GeneralizedNegBinRegress.from_formula("y ~ x", _frame())


def test_the_loglikelihood_is_finite() -> None:
    """The first symptom of the base-class shape mismatch was a log-likelihood that could not be evaluated at
    all, so its finiteness is worth asserting directly."""

    assert np.isfinite(float(_fit().llf))
