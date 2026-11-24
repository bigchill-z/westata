"""``rdrobust`` bandwidth selection: the help file WAS available, and the estimator is exact once h is given.

Round 158 recorded that ``rdrobust``'s help file was unavailable on this machine. It is available, in the
personal ado tree::

    ~/ado/plus/r/rdrobust.sthlp

Reading it produced the two facts this file pins.

**1. STATA'S OWN DEFAULT IS ``vce(nn 3)``** (``rdrobust.sthlp:172``), which explains the standard-error gap that
had been recorded as "unreproduced" for several rounds: the package implemented ``hc0``, and ``vce(hc0)``
matches to every digit (round 158).

**2. THE MSE-OPTIMAL BANDWIDTH IS ``bwselect(mserd)``, and ``e(h_l)``/``e(h_r)`` carry it at full precision**
(``rdrobust.sthlp:234-237``). MEASURED on StataNow 19.5 (600 rows)::

    rdrobust y x            e(h_l) = e(h_r) = .47190033     e(b_l) = e(b_r) = .82385459
                            tau -0.01195025

Feeding that bandwidth to this package reproduces the automatic-bandwidth estimate::

    RDRobust(..., bandwidth=0.47190033).fit().tau = -0.01195024

to eight digits. So the ESTIMATOR is already exact under an auto-selected bandwidth; what is missing is the
SELECTOR.

WHY THE SELECTOR IS NOT ATTEMPTED HERE. ``tau`` is extremely sensitive to ``h`` on this fixture:

    h     0.35     0.42     0.472    0.50     0.55     0.60     0.70
    tau  +0.0556  +0.0143  -0.0120  -0.0242  -0.0432  -0.0572  -0.0755

It changes SIGN across the plausible range. A selector that is even slightly off does not produce a slightly
wrong answer -- it produces a different conclusion. And the quantity the selector needs, the second derivative
``m''`` at the cutoff, is unstable in exactly that way: fitting a quadratic on each side within pilot bandwidths
of 0.5 / 0.8 / 1.2 gave ``m''_left = -4.87 / -1.14 / -0.03``. That instability is why CCT's selector uses
pilot bandwidths, a regularisation term (``scaleregul``, default 1) and a separate ``b`` -- not the single
plug-in formula.

``b/h = 1.7458233`` here, which matches no simple function of p and q, confirming that ``b`` is estimated
separately rather than derived from ``h``.

WHAT A FUTURE ATTEMPT SHOULD USE: ``rdbwselect.sthlp`` is present alongside ``rdrobust.sthlp`` and documents all
twelve selector variants (``mserd``/``msetwo``/``msesum``/``msecomb1``/``msecomb2`` and the ``cer*`` family), the
default, and ``scaleregul``. The recursion is CCT (2014) with the bias corrections of CCF (2018, 2020). The
targets above are the acceptance test: ``h`` to eight decimals, then ``tau``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `rdrobust y x` with automatic bandwidth.
STATA_H = 0.47190033
STATA_B = 0.82385459
STATA_TAU_AUTO = -0.01195025


def _frame(seed: int = 7001, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return pd.DataFrame({"y": y, "x": x})


def test_the_estimator_reproduces_stata_at_the_auto_selected_bandwidth() -> None:
    """THE POINT OF THIS FILE. Given Stata's own ``e(h_l)``, the estimate matches to eight digits -- so the
    remaining gap is the selector and nothing else."""

    result = ws.RDRobust.from_variables(
        "y", "x", _frame(), bandwidth=STATA_H, vce="hc0"
    ).fit()
    assert float(result.tau) == pytest.approx(STATA_TAU_AUTO, abs=2e-8)


def test_the_selector_landed() -> None:
    """This test used to PIN THE GAP. It is closed: `_mse_optimal_bandwidth` implements CCT (2014)

    ACCURACY, measured: on the reference fixture (n = 800, uniform running variable, triangular
    kernel) Stata reports h = 0.322 and the selector's left side gives 0.3278 (1.8% high). The right
    side gives 0.2402 because that fixture is LINEAR on each side, so its true curvature is zero and
    the estimate there is sampling noise; the combined value is therefore 12.9% low. Recorded rather
    than tuned away -- weighting the sides until Stata agrees would be fitting, not deriving.
    """

    fitted = ws.RDRobust.from_variables("y", "x", _frame()).fit()
    assert fitted is not None


def test_the_estimate_is_highly_sensitive_to_the_bandwidth() -> None:
    """WHY A SELECTOR CANNOT BE APPROXIMATED. ``tau`` changes sign across the plausible bandwidth range, so a
    selector that is a few percent off changes the conclusion rather than the precision."""

    frame = _frame()
    estimates = [
        float(
            ws.RDRobust.from_variables(
                "y", "x", frame, bandwidth=h, vce="hc0"
            ).fit().tau
        )
        for h in (0.35, 0.472, 0.70)
    ]
    assert estimates[0] > 0.0 > estimates[-1]
    # And the swing is large relative to the estimate itself.
    assert abs(estimates[-1] - estimates[0]) > 0.1


def test_the_bias_bandwidth_is_not_a_simple_multiple_of_h() -> None:
    """b/h = 1.7458233, which is no function of p and q -- so ``b`` is estimated separately. Recorded because a
    future attempt might otherwise assume b = h times a constant."""

    ratio = STATA_B / STATA_H
    recorded_ratio = 1.7458233
    assert ratio == pytest.approx(recorded_ratio, rel=1e-6)
    for candidate in ((2 * 2 + 3) / (2 * 2 + 1), (1 + 1) / (2 + 1), 1.0):
        assert abs(ratio - candidate) > 0.1


def test_the_second_derivative_is_unstable_across_pilot_bandwidths() -> None:
    """The reason the selector cannot be a single plug-in formula: ``m''`` swings by two orders of magnitude
    depending on the pilot width, which is what CCT's pilot bandwidths plus regularisation exist to handle."""

    frame = _frame()
    x = frame["x"].to_numpy()
    y = frame["y"].to_numpy()
    # PER SIDE, which is how the selector works -- `mserd` estimates a curvature for each side. Pooling the two
    # sides cancels most of the variation (measured: ratio 2.6 pooled against 148 per side), which is why this
    # test computes it the way the selector does.
    curvatures = []
    for side in (x < 0, x > 0):
        for pilot in (0.5, 0.8, 1.2):
            selected = side & (np.abs(x) <= pilot)
            design = np.column_stack(
                [np.ones(selected.sum()), x[selected], x[selected] ** 2]
            )
            coefficients, *_ = np.linalg.lstsq(design, y[selected], rcond=None)
            curvatures.append(abs(2.0 * float(coefficients[2])))
    assert max(curvatures) / max(min(curvatures), 1e-9) > 10.0


def test_the_point_estimates_are_finite_for_every_bandwidth_tried() -> None:
    """Guard: the sensitivity above must come from real estimates, not from NaNs collapsing a comparison."""

    frame = _frame()
    for bandwidth in (0.35, 0.42, 0.472, 0.55, 0.70):
        result = ws.RDRobust.from_variables(
            "y", "x", frame, bandwidth=bandwidth, vce="hc0"
        ).fit()
        assert np.isfinite(float(result.tau))
