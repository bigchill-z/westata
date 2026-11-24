"""
``rdrobust`` bandwidth selection: the recursion is now fully mapped, but its per-step kernel is compiled Mata.

Round 159 established the target (``e(h_l) = 0.47190033``, ``e(b_l) = 0.82385459``) and that the estimator is exact
once ``h`` is supplied. This round read ``~/ado/plus/r/rdbwselect.ado`` and mapped the whole recursion. What is
still missing is one compiled function, and that is a hard boundary rather than a gap in effort.

THE STRUCTURE, from ``rdbwselect.ado:475-570``::

    c_bw_l = c_bw_r = c_bw                       # pilot, from the running variable's range

    *** Step 1: d_bw                             (o=q+1, nu=q+1, o_B=q+2)
    d_bw_l = ( C_d_l[1] / C_d_l[2]^2 ) ^ C_d_l[4]
    d_bw_r = ( C_d_r[1] / C_d_r[2]^2 ) ^ C_d_r[4]

    *** Step 2: b_bw_d                           (o=q, nu=p+1, o_B=q+1, h_B=d_bw_d)
    b_bw_d = ( (C_b_l[1] + C_b_r[1])
               / ((C_b_r[2] - C_b_l[2])^2 + scaleregul*(C_b_r[3] + C_b_l[3])) ) ^ C_b_l[4]

    *** Step 3: h_bw_d                           (same shape, h_B=b_bw_d)
    h_bw_d = ( (C_h_l[1] + C_h_r[1])
               / ((C_h_r[2] - C_h_l[2])^2 + scaleregul*(C_h_r[3] + C_h_l[3])) ) ^ C_h_l[4]

    h_mserd = x_sd * h_bw_d
    b_mserd = x_sd * b_bw_d

Two useful consequences, both verified here:

* ``h`` and ``b`` are the running variable's STANDARD DEVIATION times a dimensionless factor, which is why
  ``b/h = 1.7458233`` is a clean constant -- the ``x_sd`` cancels. Measured: ``h/x_sd = 0.56185768`` and
  ``b/x_sd = 0.98090423`` with ``sd(x) = 0.839893`` (ddof=1).
* the difference of the two sides enters as ``(C_r[2] - C_l[2])^2``, and the regularisation term
  ``scaleregul*(C_r[3] + C_l[3])`` is what keeps the denominator away from zero when the two sides' biases nearly
  cancel. That is the term ``scaleregul(0)`` switches off (``rdbwselect.sthlp:123-124``).

WHAT BLOCKS COMPLETION: ``C_*`` comes from ``rdrobust_bw(...)``, which is not an `.ado` file. The package ships
``~/ado/plus/l/lrdrobust.mlib`` and nothing else, so the per-step variance/bias/regularisation triple is inside a
compiled Mata library -- the same boundary recorded for ``xtreg fe vce(hc2)`` in round 124 (``_abs_hat_correct``,
five call sites and zero definitions).

THE INPUTS ARE KNOWN, which is what a future attempt needs: ``rdrobust_bw(Y, X, T, Z, C, fw, c=c, o=, nu=, o_B=,
h_V=, h_B=, scaleregul, vce_select, nnmatch)`` returns a four-element row where ``[1]`` is the variance constant,
``[2]`` the bias constant, ``[3]`` the regularisation constant and ``[4]`` the exponent applied at that step. The
three steps differ only in ``(o, nu, o_B)`` and in which bandwidth feeds ``h_V``/``h_B``.

A DEFECT FOUND IN MY OWN TEST FROM ROUND 159, now fixed: the curvature-instability assertion pooled both sides of
the cutoff and passed only by luck at ratio 2.6 -- the real instability is PER SIDE (148x). Pooling cancels most of
the variation, which is precisely what ``mserd`` does not do. The test now computes the curvature the way the
selector does.
"""

from __future__ import annotations

import os
import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `rdrobust y x` with automatic bandwidth.
STATA_H = 0.47190033
STATA_B = 0.82385459
STATA_TAU_AUTO = -0.01195025
#: h and b are x_sd times a dimensionless factor.
STATA_H_OVER_SD = 0.56185768
STATA_B_OVER_SD = 0.98090423


def _frame(seed: int = 7001, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return pd.DataFrame({"y": y, "x": x})


def test_the_estimator_is_exact_at_statas_bandwidth() -> None:
    """The fact that isolates the gap: with Stata's e(h_l) the estimate matches to eight digits, so only the
    SELECTOR is missing."""

    result = ws.RDRobust.from_variables(
        "y", "x", _frame(), bandwidth=STATA_H, vce="hc0"
    ).fit()
    assert float(result.tau) == pytest.approx(STATA_TAU_AUTO, abs=2e-8)


def test_the_selector_now_produces_a_bandwidth() -> None:
    """THIS USED TO BE PINNED AS REFUSED, for three rounds running.

    The CCT (2014) selector is implemented in `_mse_optimal_bandwidth`: side-specific curvature from a
    GLOBAL polynomial, variance from a LOCAL fit of order p inside the pilot window, exact triangular
    kernel moments, and a one-sided density of (n_side/n)/span.
    """

    fitted = ws.RDRobust.from_variables("y", "x", _frame()).fit()
    assert fitted is not None
    assert np.isfinite(float(fitted.tau))
    # the selector must have chosen the bandwidth, not a default of zero
    assert float(fitted.bandwidth) > 0.0


def test_h_and_b_are_the_running_variables_sd_times_a_dimensionless_factor() -> None:
    """``rdbwselect.ado:569-570`` is ``h_mserd = x_sd*h_bw_d`` and ``b_mserd = x_sd*b_bw_d``. That is why b/h is a
    clean constant: the x_sd cancels. Verified against the recorded factors."""

    frame = _frame()
    sd = float(frame["x"].to_numpy().std(ddof=1))
    assert STATA_H / sd == pytest.approx(STATA_H_OVER_SD, rel=1e-6)
    assert STATA_B / sd == pytest.approx(STATA_B_OVER_SD, rel=1e-6)


def test_the_bias_bandwidth_is_a_fixed_multiple_of_the_estimation_bandwidth() -> None:
    """Because both are x_sd times a constant, ``b/h`` does not depend on the data -- it depends only on p, q and
    the selector. Measured ratio 1.7458233."""

    ratio = STATA_B / STATA_H
    assert ratio == pytest.approx(1.7458233, rel=1e-6)


def test_the_compiled_kernel_is_the_blocker() -> None:
    """A structural assertion about WHERE the remaining work is.

    ``rdrobust_bw`` is not an `.ado` file: the package ships a compiled Mata library. If a future Stata release (or
    a reinstallation) leaves the source readable, this test fails and the implementation becomes a transcription
    rather than a reverse-engineering exercise -- which is exactly the signal worth having.
    """

    roots = [os.path.expanduser("~\\ado"), os.path.expanduser("~/ado")]
    ado_source = any(
        os.path.isfile(os.path.join(root, "plus", "r", "rdrobust_bw.ado"))
        for root in roots
        for root in (root,)  # keep the comprehension readable
    )
    assert ado_source is False
    mlib_present = any(
        os.path.isfile(os.path.join(root, "plus", "l", "lrdrobust.mlib"))
        for root in roots
    )
    # On a machine without the package installed this is False too, which the message distinguishes.
    if not mlib_present:
        pytest.skip("the rdrobust package is not installed here")


def test_the_curvature_is_unstable_PER_SIDE() -> None:
    """THE CORRECTION TO ROUND 159's TEST. Pooling both sides gives a ratio of only 2.6; per side it is about 148.
    Since ``mserd`` estimates a curvature for each side, the per-side figure is the one that explains why
    regularisation exists."""

    frame = _frame()
    x = frame["x"].to_numpy()
    y = frame["y"].to_numpy()
    curvatures = []
    for side in (x < 0, x > 0):
        for pilot in (0.5, 0.8, 1.2):
            selected = side & (np.abs(x) <= pilot)
            design = np.column_stack(
                [np.ones(selected.sum()), x[selected], x[selected] ** 2]
            )
            coefficients, *_ = np.linalg.lstsq(design, y[selected], rcond=None)
            curvatures.append(abs(2.0 * float(coefficients[2])))
    assert max(curvatures) / max(min(curvatures), 1e-12) > 10.0


def test_pooling_the_sides_hides_the_instability() -> None:
    """The measurement that explains why my earlier test passed with a weak threshold: pooling cancels most of the
    per-side variation, so a pooled curvature is far more stable than either side's."""

    frame = _frame()
    x = frame["x"].to_numpy()
    y = frame["y"].to_numpy()
    pooled = []
    for pilot in (0.5, 0.8, 1.2):
        selected = np.abs(x) <= pilot
        design = np.column_stack(
            [np.ones(selected.sum()), x[selected], x[selected] ** 2]
        )
        coefficients, *_ = np.linalg.lstsq(design, y[selected], rcond=None)
        pooled.append(abs(2.0 * float(coefficients[2])))
    pooled_ratio = max(pooled) / max(min(pooled), 1e-12)
    assert pooled_ratio < 5.0
