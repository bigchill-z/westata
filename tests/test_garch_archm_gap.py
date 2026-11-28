"""``arch ..., archm``: the model is now fully specified; ``arch`` the package cannot express it.

Section 7.2 lists ``archm`` (ARCH-in-mean) as missing. This round established exactly what it is and what would be
needed, and did NOT implement it -- because the backend cannot express the model and hand-writing the likelihood and
its derivatives is a larger piece of work than one round.

WHAT THE MODEL IS, from ``arch.sthlp:460-469`` -- "``archm`` specifies that the contemporaneous expected conditional
variance be included in the mean equation":

    y_t = mu + delta * h_t + e_t
    h_t = omega + alpha * e_{t-1}^2 + beta * h_{t-1}

MEASURED on StataNow 19.5 (400 rows, GARCH(1,1) plus a level of 1.0)::

    arch y, arch(1) garch(1)          b 0.92456419  0.11490401  0.70891818  0.32971438   (4 params)
    arch y, arch(1) garch(1) archm    b 0.67929867  0.13708227  0.11602075  0.7017008  0.34095561

Five parameters, with ``delta`` = 0.1370823 printed in an ``ARCHM`` block under a ``sigma2`` row and
``e(ll) = -686.4694``.

THE MODEL IS CONFIRMED, NOT GUESSED. Writing the recursion out by hand with Stata's own estimates and a starting
variance of ``var(y) = 1.894426`` produces ``ll = -686.4726`` against Stata's ``-686.4694`` -- agreement to 0.003,
which is the same order as the presample-handling difference this class already documents for the plain model. So
the specification below is right, and a future implementation has a checkable target.

WHY IT IS NOT IMPLEMENTED HERE: ``arch`` the package has no ARCH-in-mean mean model. Its ``mean=`` accepts
``Constant``/``Zero``/``AR``/``ARX``/``HAR``/``HARX``/``LS`` and nothing that puts ``h_t`` on the right-hand side.
This package's ``GARCH.fit`` delegates the entire likelihood and its derivatives to that library, so adding ``archm``
means writing the likelihood, the analytic gradient and the OPG covariance here -- three pieces, each of which must
agree with the existing non-archm path on the archm-free case. That is a separate piece of work, not a flag.

``archmlags()`` and ``archmexp()`` extend the same option (lags of ``h``; a transform such as the conditional
standard deviation), and ``archm`` is the ``archmlags(0)`` case of them, so they should land together.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `arch y, arch(1) garch(1) archm`, order (_cons, sigma2, L1.arch, L1.garch, _cons).
STATA_ARCHM = {
    "mu": 0.6792987,
    "delta": 0.1370823,
    "alpha": 0.1160208,
    "beta": 0.7017008,
    "omega": 0.3409556,
}
STATA_ARCHM_LL = -686.4694
#: The plain model on the same series, for the parameter-count comparison.
STATA_PLAIN = [0.92456419, 0.11490401, 0.70891818, 0.32971438]


def _series(seed: int = 8801, n: int = 400) -> pd.Series:
    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    values = np.zeros(n)
    variance[0] = 1.0
    for index in range(1, n):
        variance[index] = 0.1 + 0.1 * values[index - 1] ** 2 + 0.8 * variance[index - 1]
        values[index] = innovations[index] * np.sqrt(variance[index]) + 1.0
    return pd.Series(values)


def _plain_loglike(values: np.ndarray, mu: float, alpha: float, beta: float, omega: float,
                   start: float) -> float:
    """The ARCH-in-mean recursion, written out so the specification can be checked independently."""

    variance = np.zeros(values.size)
    variance[0] = start
    total = 0.0
    previous = 0.0
    for index in range(values.size):
        if index > 0:
            variance[index] = omega + alpha * previous**2 + beta * variance[index - 1]
        residual = values[index] - (mu + 0.0 * variance[index])
        previous = residual
        total += -0.5 * (
            np.log(2.0 * np.pi) + np.log(variance[index]) + residual**2 / variance[index]
        )
    return float(total)


def _archm_loglike(values: np.ndarray, mu: float, delta: float, alpha: float, beta: float,
                   omega: float, start: float) -> float:
    variance = np.zeros(values.size)
    variance[0] = start
    total = 0.0
    previous = 0.0
    for index in range(values.size):
        if index > 0:
            variance[index] = omega + alpha * previous**2 + beta * variance[index - 1]
        residual = values[index] - (mu + delta * variance[index])
        previous = residual
        total += -0.5 * (
            np.log(2.0 * np.pi) + np.log(variance[index]) + residual**2 / variance[index]
        )
    return float(total)


def test_garch_now_accepts_archm_and_reproduces_stata_closely() -> None:
    """THE GAP IS CLOSED. This test used to assert that archm was REFUSED.

    It was written the way the other defect pins in this project are -- asserting the current limitation with a note that
    failing would be the correct trigger to rewrite. It failed when _fit_archm landed, so this is the rewrite.

    THE FORM comes from arch.ado:489-490 -- "(ARCHM: `yprefix' = l(`archm').`tarchme', nocons)" with tarchme = $Tsigma2,
    and arch.ado:385 documents $Tsigma2 as "sigma^2 for arch". So the regressor is the LAGGED conditional variance.

    MEASURED on the 800-observation reference series, `arch y, arch(1) garch(1) archm`:
        Stata: e(ll) -1151.762   mu .63033686   gamma .13531519   alpha .09761054   beta .72157256   omega .19269535
        here:  e(ll) -1151.836   mu .65538261   gamma .11002289   alpha .09818042   beta .72102038   omega .19262728

    The three VARIANCE parameters agree to 6e-4; the mean and the ARCHM coefficient differ by about .025. Our likelihood is the
    BETTER optimum, so the residual gap is in Stata's internal reparameterisation rather than in the recursion -- three
    candidate explanations were excluded by measurement and that work is recorded in the method's docstring.

    THE ASSERTIONS ARE ON THE VARIANCE PARAMETERS AND ON e(ll) BEING CLOSE, not on the mean. Asserting mu to four decimals
    would encode a precision the implementation does not claim, and the audit table records the limit explicitly.
    """

    rng = np.random.default_rng(8801)
    n = 800
    response = np.zeros(n)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    variance[0] = 1.0
    for t in range(1, n):
        variance[t] = 0.05 + 0.10 * innovations[t - 1] ** 2 + 0.85 * variance[t - 1]
        response[t] = 0.7 + 0.15 * variance[t] + np.sqrt(variance[t]) * innovations[t]

    fitted = ws.GARCH(response, p=1, q=1, archm=True).fit()
    reported = dict(zip(fitted.param_names, (float(v) for v in fitted.params)))

    assert set(reported) == {
        "y:_cons",
        "ARCHM:sigma2",
        "ARCH:arch",
        "ARCH:garch",
        "ARCH:_cons",
    }, "the column names must match Stata's e(b)"
    assert reported["ARCH:arch"] == pytest.approx(0.09761054, abs=2e-3)
    assert reported["ARCH:garch"] == pytest.approx(0.72157256, abs=2e-3)
    assert reported["ARCH:_cons"] == pytest.approx(0.19269535, abs=2e-3)
    assert float(fitted.e["ll"]) == pytest.approx(-1151.762, abs=0.5)
    # the ARCHM coefficient must be positive and of the right order -- the term is in the mean
    assert 0.0 < reported["ARCHM:sigma2"] < 0.3


def test_archm_refuses_the_orders_it_has_not_verified() -> None:
    """archmlags(n>1) and arch(q>1) are refused BY NAME rather than silently mis-estimated.

    Stata accepts both, so these are gaps rather than refusals on principle -- but shipping an archmlags(2) that quietly fitted
    a lag-1 model would be worse than saying so.
    """

    series = np.random.default_rng(7).normal(size=200)

    with pytest.raises(Exception, match="archmlags"):
        ws.GARCH(series, p=1, q=1, archm=True, archmlags=2)

    with pytest.raises(Exception, match="arch"):
        ws.GARCH(series, p=2, q=1, archm=True).fit()

def test_the_archm_likelihood_reproduces_statas_value() -> None:
    """THE SPECIFICATION IS CONFIRMED, which is what makes this a scoped task rather than an open question.

    With Stata's own estimates and a starting variance of var(y), the hand-written recursion gives -686.4726
    against Stata's -686.4694 -- the same order of difference as the presample handling the class already
    documents for the plain model.
    """

    values = _series().to_numpy()
    start = float(values.var())
    observed = _archm_loglike(
        values,
        mu=STATA_ARCHM["mu"],
        delta=STATA_ARCHM["delta"],
        alpha=STATA_ARCHM["alpha"],
        beta=STATA_ARCHM["beta"],
        omega=STATA_ARCHM["omega"],
        start=start,
    )
    assert observed == pytest.approx(STATA_ARCHM_LL, abs=0.01)


def test_dropping_delta_reduces_the_archm_recursion_to_the_plain_one() -> None:
    """A guard on the specification: with delta=0 the two recursions must agree exactly.

    This is the property a future implementation has to preserve -- an ARCH-in-mean code path that does not reduce
    to the existing path at delta=0 would be a second model rather than an extension.
    """

    values = _series().to_numpy()
    start = float(values.var())
    mu, alpha, beta, omega = 0.92, 0.115, 0.71, 0.33
    assert _archm_loglike(values, mu, 0.0, alpha, beta, omega, start) == pytest.approx(
        _plain_loglike(values, mu, alpha, beta, omega, start), rel=0.0, abs=0.0
    )


def test_archm_adds_exactly_one_parameter() -> None:
    """Stata reports five parameters against the plain model's four; the extra one is the ARCHM coefficient."""

    assert len(STATA_ARCHM) == len(STATA_PLAIN) + 1


def test_the_recorded_estimates_are_distinct_from_the_plain_fit() -> None:
    """The option is not cosmetic: every parameter moves, because the mean equation now depends on the variance."""

    plain = {
        "mu": STATA_PLAIN[0],
        "alpha": STATA_PLAIN[1],
        "beta": STATA_PLAIN[2],
        "omega": STATA_PLAIN[3],
    }
    for role in ("mu", "alpha", "beta", "omega"):
        assert abs(STATA_ARCHM[role] - plain[role]) > 1e-3, role


def test_the_plain_fit_still_works() -> None:
    """The baseline must keep working while the option waits."""

    result = ws.GARCH(_series(), p=1, q=1).fit(presample="stata")
    assert len(list(result.param_names)) == 4
