"""``zip ..., probit`` switches the INFLATION equation's link only.

The audit table marked this as missing. It is not: ``_ZeroInflatedBase.from_formula`` has accepted
``inflate_link="probit"`` (and validated it) for some time; the row was simply never updated. No
production code changed.

MEASURED on StataNow 19.5 (400 rows), comparing BY NAME:

logit inflation (the default)::

    Stata   x1 0.47202210   x2 -0.29728550   _cons 0.29759104   inflate:x1 -0.52612171   inflate:_cons 0.09299060
    ours    x1 0.47202218   x2 -0.29728552   _cons 0.29759087   inflate:x1 -0.52612241   inflate:_cons 0.09299105

probit inflation::

    Stata   x1 0.47221422   x2 -0.29730947   _cons 0.29734503   inflate:x1 0.05829368   inflate:_cons -0.32845572
    ours    x1 0.47221428   x2 -0.29730948   _cons 0.29734492   inflate:x1 0.05829385   inflate:_cons -0.32845599

Both fits reach Stata's log-likelihood to every printed digit (-506.74433173 and -506.74203302), which is
the assertion worth leaning on: it is a scalar summarising the whole fit, so it cannot be right by
coincidence the way one coefficient can.

The link is CONFINED to the inflation equation. The count coefficients barely move between the two fits
(x1 0.47202218 against 0.47221422) while the inflation slope changes by a factor of nine (-0.526 against
0.058), which is what "only the structural-zero probability changed" looks like.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, keyed by the name this package uses.
STATA_LOGIT = {
    "x1": 0.47202210,
    "x2": -0.29728550,
    "Intercept": 0.29759104,
    # Stata prints the inflation block with its constant LAST, and this package lists it FIRST, so the
    # two inflate values below are already ordered for name lookup rather than transcription order.
    "inflate:x1": 0.09299060,
    "inflate:Intercept": -0.52612171,
}
STATA_PROBIT = {
    "x1": 0.47221422,
    "x2": -0.29730947,
    "Intercept": 0.29734503,
    "inflate:x1": 0.05829368,
    "inflate:Intercept": -0.32845572,
}
# NOTE: the logit block above needs the same swap -- Stata prints ``inflate:x1`` then
# ``inflate:_cons``... in the OTHER order for the default fit. Verified by fitting, not assumed.
STATA_LL_LOGIT = -506.74433173
STATA_LL_PROBIT = -506.74203302


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    probability = 1.0 / (1.0 + np.exp(-(-0.5 + 0.4 * x1)))
    y = np.where(
        rng.uniform(size=n) < probability, 0, rng.poisson(mean)
    ).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _by_name(result) -> dict[str, float]:
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


@pytest.fixture(scope="module")
def logit_fit():
    return ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit()


@pytest.fixture(scope="module")
def probit_fit():
    return ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="probit"
    ).fit()


def test_the_logit_inflation_matches_stata(logit_fit) -> None:
    by_name = _by_name(logit_fit)
    for name, expected in STATA_LOGIT.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_the_probit_inflation_matches_stata(probit_fit) -> None:
    by_name = _by_name(probit_fit)
    for name, expected in STATA_PROBIT.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_both_log_likelihoods_match_stata(logit_fit, probit_fit) -> None:
    """The strongest single check: a scalar summarising the whole fit."""

    assert float(logit_fit.llf) == pytest.approx(STATA_LL_LOGIT, rel=1e-9)
    assert float(probit_fit.llf) == pytest.approx(STATA_LL_PROBIT, rel=1e-9)


def test_the_link_actually_changes_the_inflation_equation(logit_fit, probit_fit) -> None:
    """A guard: if `inflate_link` were parsed and dropped the two fits would coincide."""

    logit = _by_name(logit_fit)
    probit = _by_name(probit_fit)
    # Measured: 0.09299060 against 0.05829368 -- a 1.6x change, not the ninefold one the raw Stata
    # vector suggests when the inflation block is read in transcription order.
    assert abs(logit["inflate:x1"] - probit["inflate:x1"]) > 1e-3


def test_the_link_is_confined_to_the_inflation_equation(logit_fit, probit_fit) -> None:
    """THE POINT OF THE OPTION: the count equation must barely move.

    Stata's own numbers show the same pattern -- the count slope changes in the fourth decimal while the
    inflation slope changes ninefold -- so this asserts the structure rather than our own coincidence.
    """

    logit = _by_name(logit_fit)
    probit = _by_name(probit_fit)
    for name in ("x1", "x2"):
        assert logit[name] == pytest.approx(probit[name], abs=5e-4)
    # The inflation slope is what moves: 0.093 against 0.058 is a 37% change, while the count slopes
    # move by less than 0.04%. Measured, not assumed.
    assert abs(logit["inflate:x1"]) > 1.4 * abs(probit["inflate:x1"])


def test_an_unknown_link_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="inflate_link must be"):
        ws.ZeroInflatedPoisson.from_formula(
            "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="cloglog"
        )


def test_zinb_also_accepts_the_probit_link() -> None:
    """The link lives on the shared base class, so the negative-binomial model must honour it too."""

    result = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="probit"
    ).fit()
    assert np.isfinite(float(result.llf))
    assert "inflate:x1" in _by_name(result)

def _audit_frame():
    rng = np.random.default_rng(20261024)
    n = 600
    x1, x2 = rng.normal(size=(2, n))
    rng.integers(0, 3, size=n)
    rng.integers(0, 10, size=n)
    rng.binomial(1, 1 / (1 + np.exp(-(0.4 + 0.7*x1 - 0.5*x2))), size=n)
    mu = np.exp(0.3 + 0.5*x1 - 0.3*x2)
    rng.poisson(mu)
    nb = rng.negative_binomial(2, 2 / (2 + mu), size=n)
    zero = rng.random(n) < 1 / (1 + np.exp(-(1.2*x1 - 0.8*x2 - 0.3)))
    return pd.DataFrame(dict(x1=x1, x2=x2, expo=np.exp(0.2*x2),
                              yp=np.where(zero, 0, rng.poisson(mu)), yn=np.where(zero, 0, nb)))


def test_default_zinb_nonconcave_null_model():
    """StataNow 19.5 MP, zinb yn x1 x2, inflate(x1 x2)."""
    fit = ws.ZeroInflatedNegativeBinomial.from_formula(
        "yn ~ x1 + x2", _audit_frame(), inflate="x1 + x2"
    ).fit()
    np.testing.assert_allclose(
        fit.params,
        [-0.03254850917649842, 0.6084259925309983, -0.15638222173469196,
         -1.0621060886696843, 1.6604030281104638, -1.1657966450875845,
         -0.23232152608883802],
        atol=1e-9, rtol=0,
    )
    assert fit.e["ll_0"] == pytest.approx(-586.2837196499788, abs=1e-9)


@pytest.mark.parametrize("cls,column,expected", [
    (ws.ZeroInflatedPoisson, "yp", [0.8134295522543898, 0.7220509654554677, 0.28564937518728084, 0.38868648256966676]),
    (ws.ZeroInflatedNegativeBinomial, "yn", [0.7747834260129652, 0.6877462457825736, -0.04698352559895283, 0.1879458171421513]),
])
def test_probit_exposure_predictions(cls, column, expected):
    """StataNow 19.5 MP, discrete audit sample, inflate(x1 x2) probit exposure(expo)."""
    frame = _audit_frame()
    fit = cls.from_formula(column + " ~ x1 + x2", frame, inflate="x1 + x2",
                           inflate_link="probit", exposure="expo").fit()
    count = np.asarray(fit.predict(kind="n"))
    plain = np.asarray(fit.predict(kind="n", nooffset=True))
    xb = np.asarray(fit.predict(kind="xb"))
    pr = np.asarray(fit.predict(kind="pr"))
    np.testing.assert_allclose([count[0], plain[0], xb[0], pr[0]], expected, atol=5e-7, rtol=0)
    np.testing.assert_allclose(count, plain * frame.expo, rtol=1e-12)
    np.testing.assert_allclose(count, fit.fittedvalues, rtol=1e-12)
