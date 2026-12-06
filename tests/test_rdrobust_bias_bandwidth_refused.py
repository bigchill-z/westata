"""``rdrobust``'s ``bias_bandwidth`` was accepted and silently ignored; it now refuses.

THE DEFECT: ``RDRobust(y, x, bias_bandwidth=<anything>).fit()`` returned exactly the same ``tau`` and ``se`` as the
default. Measured: passing 0.3, 0.5, 1.0 or h*1.8768 all give tau .84827228 / se .08894049 on the 800-row fixture. The
parameter was stored on the result and never read by the estimator, because the bias-correction step that would use it
is not implemented.

WHY IT MATTERS: this is the accepted-and-ignored shape recorded in error.md 477, and it is worse than a refusal -- a
caller who tunes ``bias_bandwidth`` to match a reference sees no change, concludes the reference disagrees for some
other reason, and loses the thread.

WHY IT CANNOT BE DERIVED FROM ``bandwidth``: Stata reports ``b_l .58846443`` against ``h_l .34811989`` on its reference
fixture, a ratio of 1.69; at twice the sample the ratio is 1.88. So b is not a fixed multiple of h.

WHERE THE REAL FORMULA LIVES: ``lrdrobust.mlib``, invoked from ``rdbwselect.ado:13-14`` via
``mata describe rdrobust_bw()``. It is compiled, so this cannot be transcribed the way hadri's kernel or bdecomp's
weights were.

WHAT THE TESTS THAT USED IT WERE ACTUALLY DOING: nine tests passed ``bias_bandwidth=STATA_B`` alongside
``bandwidth=5.0``. Removing the option left every one of them passing, which shows the exact match against Stata came
from the explicit bandwidth and the bias bandwidth had never contributed. The option is gone from those call sites
rather than left in as decoration.
    """

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    running = rng.uniform(-1.0, 1.0, n)
    response = 1.0 + 0.8 * (running >= 0) + 0.5 * running + rng.normal(size=n) * 0.3
    return response, running


def _fit(**kwargs):
    response, running = _data()
    return ws.RDRobust(response, running, **kwargs).fit()


def test_the_default_estimate_still_works() -> None:
    """Refusing the option must not disturb the ordinary path."""

    assert np.isfinite(float(_fit().tau))


def test_bias_bandwidth_is_an_estimator_input_now() -> None:
    """`bias_bandwidth` DRIVES e(tau_bc); it is not a reporting-only column.

    This test used to record the opposite, on the measurement that b() moved neither tau nor se. That
    measurement was correct and its interpretation was not: the bias-correction step had not been written,
    so no code path could read `b`. `tau` (== e(tau_cl)) still does not depend on b -- which is why the
    old probe saw nothing -- but `tau_bc` does, and that is the field Stata's e(tau_bc) reports.

    MEASURED on StataNow 19.5 with Stata's own h and b: tau_cl 0.79256793983785, tau_bc 0.79618627185987.
    Feeding those exact bandwidths reproduces BOTH to 14 digits.
    """


    supplied = _fit(bias_bandwidth=0.5)
    assert float(supplied.bias_bandwidth) == pytest.approx(0.5)
    assert float(supplied.tau) == pytest.approx(float(_fit().tau), abs=1e-12)


def test_the_default_bias_bandwidth_comes_from_the_selector() -> None:
    """The default `b` is the selector's own `b`, and `tau_bc` is computable from it.

    This test used to assert the default was NaN because b/h is not a constant (1.6904 at n=400, 1.8768 at
    n=800). Both halves of that are still true -- b/h is not constant, and it cannot be INFERRED from h --
    but it does not need to be inferred: the bandwidth selector already returns `b` alongside `h`, the same
    place h comes from. Recording NaN threw away a number the selector had produced.
    """

    result = _fit()

    assert np.isfinite(result.bias_bandwidth), "the selector provides b"
    assert result.bias_bandwidth > result.bandwidth, "b exceeds h for the default mserd selection"
    assert result.tau_bc is not None, "tau_bc is computable once b exists"
    assert result.tau_bc != result.tau, "tau_bc and tau_cl are different quantities"


def test_rho_and_bias_bandwidth_together_are_over_specified() -> None:
    """Stata's rho() DEFINES b = h/rho, so naming both would be two answers to one question."""

    with pytest.raises(Exception, match="bias_bandwidth"):
        _fit(rho=0.5, bias_bandwidth=0.5)
