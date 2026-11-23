"""``omodel()`` on ``teffects aipw``: the outcome model can be linear, logit or probit.

Stata's ``omodel`` lives INSIDE the outcome equation's parentheses, not after the comma::

    teffects aipw (ybin x1 x2, logit) (tr x1 x2)      <- right
    teffects aipw (y x1 x2) (tr x1 x2), omodel(logit) <- r(198)

MEASURED on StataNow 19.5 (1200 rows; the logit/probit rows use a binary outcome)::

    omodel        ATE             se              e(omodel)
    linear        2.0791913367    0.0615843708    "linear"
    logit         0.6143532231    0.0253434151    "logit"
    probit        0.6151748535    0.0253678981    "probit"

WHAT IS EXACT: all three POINT estimates match to every printed digit. The augmented-outcome formula
``fitted + t*residual/p`` holds for any outcome model -- only ``fitted`` changes, from the identity to
the link inverse -- which is why the point estimate came out right on the first attempt.

WHAT IS NOT EXACT: the standard error for the two binary models is 0.17% (logit) and 0.28% (probit)
apart. The remaining gap is in the moment Jacobian: the outcome blocks describe the derivative of
``x (t * residual)`` and stay ``-x'x/n``. Substituting the link's second derivative -- the
natural-looking "information" fix -- made the logit standard error WORSE (0.02712733 against Stata's
0.02534342, versus 0.02530120 with the block left alone), so it was reverted and the residual is
recorded here and in options.md instead of being papered over with a wrong formula.

``hetprobit``/``poisson``/``flogit``/``fprobit``/``fhetprobit`` are DIFFERENT likelihoods, not
spellings of these, and are refused by name.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA_LINEAR = (2.0791913367, 0.0615843708)
STATA_LOGIT = (0.6143532231, 0.0253434151)
STATA_PROBIT = (0.6151748535, 0.0253678981)


def _frame(seed: int = 9901) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 1200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame(
        {"y": y, "ybin": (y > np.median(y)).astype(float), "tr": treated, "x1": x1, "x2": x2}
    )


def _fit(depvar: str, omodel: str):
    return ws.AIPW.from_variables(
        depvar, "tr", _frame(), covariates=["x1", "x2"], omodel=omodel
    ).fit()


def test_the_default_outcome_model_is_linear() -> None:
    result = _fit("y", "linear")
    assert float(result.estimate) == pytest.approx(STATA_LINEAR[0], rel=1e-9)
    assert float(result.std_err) == pytest.approx(STATA_LINEAR[1], rel=1e-9)


def test_the_default_equals_an_explicit_linear() -> None:
    frame = _frame()
    default = ws.AIPW.from_variables("y", "tr", frame, covariates=["x1", "x2"]).fit()
    explicit = ws.AIPW.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], omodel="linear"
    ).fit()
    assert float(explicit.estimate) == pytest.approx(float(default.estimate), rel=1e-14)


@pytest.mark.parametrize(
    "omodel,depvar,expected",
    [("logit", "ybin", STATA_LOGIT), ("probit", "ybin", STATA_PROBIT)],
)
def test_the_binary_outcome_point_estimates_are_exact(omodel, depvar, expected) -> None:
    """The augmented-outcome formula is model-agnostic; only `fitted` changes."""

    result = _fit(depvar, omodel)
    assert float(result.estimate) == pytest.approx(expected[0], rel=1e-9)


@pytest.mark.parametrize(
    "omodel,depvar,expected",
    [("logit", "ybin", STATA_LOGIT), ("probit", "ybin", STATA_PROBIT)],
)
def test_the_binary_outcome_standard_errors_are_close_but_not_exact(
    omodel, depvar, expected
) -> None:
    """0.17% (logit) and 0.28% (probit) high; the moment Jacobian is the outstanding term.

    Both halves are asserted so the gap cannot silently widen OR be mistaken for exactness.

    WHY THE GAP IS ACCEPTED AS IT IS. Eight candidate corrections were built and measured against
    Stata's own value (0.0253434151) over four rounds. The current implementation is the closest of
    all of them, and every arrangement that reads as "more complete" is worse:

        current: narrow moments, outcome gradients dropped   0.0253011975   -0.17%
        wide, Jacobian = -x'x                                0.0248849613   -1.81%
        wide, Jacobian = -E[x mu(1-mu) x']                   0.0250234276   -1.26%
        mixed (design for propensity, x for outcome)         0.0248779511   -1.84%
        wide + PODerivatives transcribed literally           0.0249592171   -1.52%
        wide + CMDerivatives dcm = -t mu(1-mu)               0.0233809318   -7.74%
        wide + dcm = +t mu(1-mu)                             0.0263637456   +4.03%
        row-wise EIF composition                             0.2265086896   +793.76%

    Stata estimates this by a one-step GMM (`_teffects_ipwra_gmm.ado:188-204`, `onestep
    hasderivatives`) whose analytic derivative programs the package does not reproduce exactly. The
    point estimates are unaffected and match to every printed digit; only this standard error carries
    the residual.
    """

    result = _fit(depvar, omodel)
    assert float(result.std_err) == pytest.approx(expected[1], rel=5e-3)
    assert float(result.std_err) != pytest.approx(expected[1], rel=1e-5)


def test_the_three_outcome_models_give_three_different_answers() -> None:
    """A guard: if `omodel` were ignored the binary rows would equal the linear one."""

    linear = float(_fit("y", "linear").estimate)
    logit = float(_fit("ybin", "logit").estimate)
    probit = float(_fit("ybin", "probit").estimate)
    assert abs(linear - logit) > 1e-3
    assert abs(logit - probit) > 1e-6


@pytest.mark.parametrize("bad", ["hetprobit", "poisson", "flogit", "fprobit", "nonsense"])
def test_the_unimplemented_outcome_models_are_refused_by_name(bad: str) -> None:
    with pytest.raises(UnsupportedError, match="omodel"):
        ws.AIPW.from_variables(
            "y", "tr", _frame(), covariates=["x1", "x2"], omodel=bad
        )


def test_ipw_ignores_omodel_but_accepts_the_default() -> None:
    """`teffects ipw` has no outcome model; the default must not break it."""

    result = ws.IPW.from_variables("y", "tr", _frame(), covariates=["x1", "x2"]).fit()
    assert np.isfinite(float(result.estimate))
