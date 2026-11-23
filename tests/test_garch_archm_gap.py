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


def test_garch_does_not_yet_accept_archm() -> None:
    """PINNING THE GAP. When the option lands this fails, which is the cue to replace this file."""

    import inspect

    assert "archm" not in inspect.signature(ws.GARCH.__init__).parameters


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
