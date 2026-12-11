"""``rdrobust ..., kernel()``: uniform used to be accepted and silently identical to triangular.

MEASURED on StataNow 19.5 (600 rows, ``h(0.6 0.6)``, sharp RD)::

    kernel(triangular)  tau -0.0571924028
    kernel(uniform)     tau -0.0933689571

THE DEFECT: the validator admitted ``"uniform"`` and the estimator then called the triangular weighting
anyway. Both spellings returned -0.0571924028, and ``e(kernel)`` reported "Triangular" even when the caller
asked for uniform -- so nothing about the output revealed that the option had been ignored. That is the worst
combination of the several "accepted but inert" shapes recorded in this repository: no error, no warning, a
wrong number, and a label that contradicts the request.

The 63% gap is not a detail. Triangular tapers to zero at the bandwidth edge; uniform gives every observation
inside the band equal weight and does not taper, so the two weight different parts of the local sample and can
differ substantially in finite samples.

``_kernel_weights`` is the single dispatcher now used by the local-polynomial fit, the covariate-adjusted fit
and the variance, so all three see the same kernel -- the same one-place rule that fixed the ordered-model
offset.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA = {"triangular": -0.0571924028, "uniform": -0.0933689571}


def _data(seed: int = 7001):
    rng = np.random.default_rng(seed)
    n = 600
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return y, x


def _frame(y, x) -> "pd.DataFrame":
    import pandas as pd

    return pd.DataFrame({"y": y, "x": x})


@pytest.mark.parametrize("kernel", ["triangular", "uniform"])
def test_each_kernel_matches_stata(kernel: str) -> None:
    y, x = _data()
    result = ws.RDRobust.from_variables("y", "x", _frame(y, x), bandwidth=0.6, kernel=kernel).fit()
    assert float(result.tau) == pytest.approx(STATA[kernel], rel=1e-9)


def test_the_two_kernels_give_different_estimates() -> None:
    """THE REGRESSION: these were identical before the fix, because uniform silently used triangular."""

    y, x = _data()
    triangular = float(ws.RDRobust.from_variables("y", "x", _frame(y, x), bandwidth=0.6, kernel="triangular").fit().tau)
    uniform = float(ws.RDRobust.from_variables("y", "x", _frame(y, x), bandwidth=0.6, kernel="uniform").fit().tau)
    assert abs(uniform - triangular) > 1e-3


@pytest.mark.parametrize(
    "kernel,label",
    [("triangular", "Triangular"), ("uniform", "Uniform")],
)
def test_the_reported_kernel_is_the_one_requested(kernel: str, label: str) -> None:
    """`e(kernel)` contradicted the request before: asking for uniform still reported "Triangular"."""

    y, x = _data()
    result = ws.RDRobust.from_variables("y", "x", _frame(y, x), bandwidth=0.6, kernel=kernel).fit()
    assert str(result.kernel) == label


def test_the_kernel_weights_themselves_differ() -> None:
    """The dispatcher directly, so a refactor cannot re-point the call sites.

    Stata's ``rdrobust_kweight()`` divides every kernel by ``h`` and has its own constant:

        triangular     (1 - |u|)
        uniform         0.5
        epanechnikov     0.75 * (1 - u^2)

    With ``h = 0.6`` and ``u = distance / h``, the weights are those shapes over ``h``.
    """

    from westata.estimators.rdrobust import _kernel_weights

    distance = np.array([-0.6, -0.3, 0.0, 0.3, 0.6])
    triangular = _kernel_weights(distance, 0.6, "triangular")
    uniform = _kernel_weights(distance, 0.6, "uniform")
    epanechnikov = _kernel_weights(distance, 0.6, "epanechnikov")

    # the shapes, each divided by h
    np.testing.assert_allclose(triangular, np.array([0.0, 0.5, 1.0, 0.5, 0.0]) / 0.6, rtol=1e-12)
    np.testing.assert_allclose(uniform, np.full(5, 0.5 / 0.6), rtol=1e-12)
    np.testing.assert_allclose(
        epanechnikov, np.array([0.0, 0.5625, 0.75, 0.5625, 0.0]) / 0.6, rtol=1e-12
    )


def test_uniform_does_not_taper_at_the_edge() -> None:
    """The structural difference: triangular vanishes at |d| = h, uniform stays at its constant."""

    from westata.estimators.rdrobust import _kernel_weights

    edge = np.array([0.6])
    assert float(_kernel_weights(edge, 0.6, "triangular")[0]) == pytest.approx(0.0, abs=1e-12)
    assert float(_kernel_weights(edge, 0.6, "uniform")[0]) == pytest.approx(0.5 / 0.6, rel=1e-12)
    assert float(_kernel_weights(edge, 0.6, "epanechnikov")[0]) == pytest.approx(0.0, abs=1e-12)


def test_every_kernel_is_divided_by_the_bandwidth() -> None:
    """The /h factor is load-bearing: it enters Q_q as a PRODUCT and does not cancel.

    Leaving it out left a 7.3e-05 error in e(se_tau_rb) under uniform, which showed in the last
    printed digit.
    """

    from westata.estimators.rdrobust import _kernel_weights

    near_zero = np.array([0.0])
    for kernel in ("triangular", "uniform", "epanechnikov"):
        wide = float(_kernel_weights(near_zero, 2.0, kernel)[0])
        narrow = float(_kernel_weights(near_zero, 1.0, kernel)[0])
        assert narrow == pytest.approx(2.0 * wide, rel=1e-12), kernel


def test_an_unknown_kernel_is_refused() -> None:
    """Supported are triangular, uniform and epanechnikov; anything else must raise."""

    from westata.estimators.rdrobust import _kernel_weights

    with pytest.raises(UnsupportedError, match="kernel"):
        _kernel_weights(np.zeros(3), 0.6, "gaussian")
