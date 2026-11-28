"""``xtpoisson, re, lrmodel``: the Wald test replaced by a likelihood-ratio test.

MEASURED on StataNow 19.5 (40 panels x 8 periods, a healthy alpha of 1.5261):

    default      e(chi2) 274.882998    e(ll) -568.057109
    lrmodel      e(chi2) 284.435620    e(ll) -568.057109

and the package reproduces both: 274.88450 and 284.43562. THE DIRECTION IS UPWARD here, unlike xttobit -- which is the point of
round 219's finding that the null log-likelihood, not "LR exceeds Wald", is the reliable check.

THE SWITCH REFUSES WHEN THE RANDOM EFFECT COLLAPSES. On the rounded fixture alpha falls to 4.5e-8, where rounds 219-225 showed the
numerical Hessian cannot resolve the lnalpha direction and the full model's own chi2 is already wrong by a factor of 9. An LR
statistic computed on top of that would inherit the error, so the code falls back to reporting Wald in that case -- and the warning
from round 225 already tells the reader the standard errors are unreliable there.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _healthy_panel() -> pd.DataFrame:
    """alpha comes out 1.5261 -- far from the degenerate region."""

    rng = np.random.default_rng(2201)
    rows = []
    for unit in range(1, 41):
        effect = rng.normal(scale=1.5)
        for period in range(1, 9):
            x = rng.normal()
            rows.append((unit, period, float(rng.poisson(np.exp(0.5 + 0.5 * x + effect))), x))
    return pd.DataFrame(rows, columns=["id", "t", "yc", "x"])


def _degenerate_panel() -> pd.DataFrame:
    """The rounded response that collapses alpha to ~4.5e-8."""

    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 41):
        for period in range(1, 9):
            x = rng.normal()
            shock = rng.normal(scale=0.6)
            rows.append((unit, period, float(max(0, round(2.0 + 0.5 * x + shock * 2))), x))
    return pd.DataFrame(rows, columns=["id", "t", "yc", "x"])


def test_the_default_still_reports_the_wald_statistic() -> None:
    fitted = ws.PanelPoisson.from_formula(
        "yc ~ x", _healthy_panel(), entity="id", time="t"
    ).fit()

    assert str(fitted.e["chi2type"]) == "Wald"
    assert float(fitted.e["chi2"]) == pytest.approx(274.882998, abs=2e-2)


def test_lrmodel_reports_the_likelihood_ratio_statistic() -> None:
    fitted = ws.PanelPoisson.from_formula(
        "yc ~ x", _healthy_panel(), entity="id", time="t"
    ).fit(lrmodel=True)

    assert str(fitted.e["chi2type"]) == "LR"
    assert float(fitted.e["chi2"]) == pytest.approx(284.435620, abs=2e-2)


def test_lrmodel_leaves_the_log_likelihood_untouched() -> None:
    plain = ws.PanelPoisson.from_formula(
        "yc ~ x", _healthy_panel(), entity="id", time="t"
    ).fit()
    with_lr = ws.PanelPoisson.from_formula(
        "yc ~ x", _healthy_panel(), entity="id", time="t"
    ).fit(lrmodel=True)

    assert float(plain.e["ll"]) == pytest.approx(float(with_lr.e["ll"]), abs=1e-9)
    assert float(plain.e["ll"]) == pytest.approx(-568.057109, abs=1e-5)


def test_lrmodel_falls_back_to_wald_when_the_random_effect_collapses() -> None:
    """THE GUARD, and the reason it exists rather than an LR statistic built on a broken chi2.

    On the rounded fixture alpha is 4.5e-8, where the covariance is short by a factor of 9 (rounds 219-225). Asking for lrmodel
    there must not produce a number derived from that: the fit keeps chi2type Wald and warns about the standard errors.
    """

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fitted = ws.PanelPoisson.from_formula(
            "yc ~ x", _degenerate_panel(), entity="id", time="t"
        ).fit(lrmodel=True)

    assert float(np.exp(float(fitted.params["lnalpha"]))) < 1e-6
    assert str(fitted.e["chi2type"]) == "Wald", (
        "an LR statistic must not be built on a chi2 that is itself unreliable"
    )
    assert any("collapsed" in str(w.message) for w in caught)
