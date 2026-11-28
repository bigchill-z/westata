"""``xtpoisson, re`` when the random effect collapses: warn, do not silently mis-report.

MEASURED on StataNow 19.5 (40 panels x 8 periods). While alpha stays away from zero the fit is exact:

    alpha 1.526    se[x] .0323893   Stata .0323894
    alpha 0.0826   se[x] .0418783   Stata .0418784
    alpha 0.0186   se[x] .0423383   Stata .0423387

But at alpha = 4.5e-8, where the random effect has collapsed, se[x] comes out .0146018 against Stata's .0437960 -- the whole
covariance is short by exactly a factor of 9 (var[x]*9 = 1.9189e-3 against Stata's 1.9181e-3).

THE CAUSE IS NUMERICAL AND CANNOT BE FIXED CHEAPLY. With lnalpha near -17 the likelihood is flat along that direction, so the
central-difference Hessian there is dominated by noise; that noise contaminates the cross terms and the 2x2 inverse then misreports
var[x]. Inverting such a matrix can produce a negative variance, which is how one knows the information is absent rather than
merely imprecise. pinv gives an identical result (tested), and the step size is already scaled per parameter.

b AND ll STAY EXACT in every case, so the honest response is a warning about the standard errors specifically -- these tests pin
both halves: the warning appears when it should, and does NOT appear when the fit is fine.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _degenerate_panel() -> pd.DataFrame:
    """The fixture that actually collapses: a ROUNDED normal response, not a Poisson draw.

    alpha comes out 4.47e-08 here. My first version used rng.poisson(exp(...)) per panel and gave alpha .43 instead -- the
    response's discreteness and the rounding both matter, and a warning test built on the wrong fixture asserts the wrong thing
    while appearing to pass.
    """

    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 41):
        for period in range(1, 9):
            x = rng.normal()
            shock = rng.normal(scale=0.6)
            count = float(max(0, round(2.0 + 0.5 * x + shock * 2)))
            rows.append((unit, period, count, x))
    return pd.DataFrame(rows, columns=["id", "t", "yc", "x"])


def _panel(scale: float, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, 41):
        effect = rng.normal(scale=scale)
        for period in range(1, 9):
            x = rng.normal()
            rows.append((unit, period, float(rng.poisson(np.exp(0.5 + 0.5 * x + effect))), x))
    return pd.DataFrame(rows, columns=["id", "t", "yc", "x"])


def _fit(scale: float, seed: int, *, degenerate: bool = False):
    frame = _degenerate_panel() if degenerate else _panel(scale, seed)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fitted = ws.PanelPoisson.from_formula(
            "yc ~ x", frame, entity="id", time="t"
        ).fit()
    collapsed = [w for w in caught if "collapsed" in str(w.message)]
    return fitted, collapsed


def test_a_collapsed_random_effect_warns_about_the_standard_errors() -> None:
    """seed 4401 with a small scale drives alpha to 4.5e-8 -- the degenerate case."""

    fitted, collapsed = _fit(0.6, 4401, degenerate=True)

    assert float(np.exp(float(fitted.params["lnalpha"]))) < 1e-6
    assert collapsed, "a collapsed random effect must warn rather than report SEs as if they were fine"
    message = str(collapsed[0].message)
    assert "PLAIN-POISSON" in message, (
        "the warning must say WHICH standard errors are being reported, not merely that something changed"
    )
    assert "coefficients" in message and "log-likelihood" in message, (
        "the warning must say what is unaffected, not only what changed"
    )


@pytest.mark.parametrize("scale,seed", [(1.5, 2201), (0.3, 4401), (0.05, 5501)])
def test_a_healthy_random_effect_does_not_warn(scale: float, seed: int) -> None:
    """THE OTHER HALF: no false positives.

    A warning that fires on ordinary fits would be worse than none, and alpha at 0.0186 still matches Stata exactly, so the
    threshold has to sit well below it.
    """

    fitted, collapsed = _fit(scale, seed)

    alpha = float(np.exp(float(fitted.params["lnalpha"])))
    assert alpha > 1e-6, "the fixture should not be degenerate"
    assert not collapsed, f"alpha {alpha:.4g} is healthy but the warning fired"

def test_the_collapsed_case_reports_the_plain_poisson_standard_error() -> None:
    """THE FIX. Before: se[x] .0146018 against Stata's .0437960 (short by 3x, variance by 9).

    Stata reports e(alpha) = 0.000000 for this fixture, meaning the gamma mixing distribution is a point mass and the model IS
    Poisson. A plain Poisson fit gives se .0437949, and the random-effects path now reports .0437942 after replacing the mean
    block with the ordinary X'WX information -- within 2e-6 of Stata instead of a factor of three away.
    """

    fitted, _ = _fit(0.6, 4401, degenerate=True)

    assert float(fitted.bse["x"]) == pytest.approx(0.0437960, abs=1e-4)
    assert float(fitted.params["x"]) == pytest.approx(0.2807143, abs=1e-4)
