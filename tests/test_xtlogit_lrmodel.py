"""``xtlogit, re, lrmodel``: the Wald test replaced by a likelihood-ratio test.

MEASURED on StataNow 19.5 (40 panels x 8 periods, `xtlogit y x`):

    default        e(chi2) 60.6301    e(ll) -176.259421
    lrmodel        e(chi2) 87.5875    e(ll) -176.259421
    xtlogit y      --                e(ll) -220.053163

and 2 * (-176.259421 - (-220.053163)) = 87.58748, so the statistic is exactly 2*(ll_full - ll0) against the
INTERCEPT-ONLY model under the same random-effects structure -- not against a pooled logit, which would give a
very different figure.

The default path is unchanged and still matches Stata's Wald statistic, so these tests cover both halves: the switch
works, and not switching still behaves as before.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _panel() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 41):
        for period in range(1, 9):
            x = rng.normal()
            shock = rng.normal(scale=0.6)
            rows.append((unit, period, 1.0 if (0.5 * x + shock) > 0 else 0.0, x))
    return pd.DataFrame(rows, columns=["id", "t", "y", "x"])


def test_the_default_still_reports_the_wald_statistic() -> None:
    """Not switching must keep behaving exactly as before -- this is the regression guard."""

    fitted = ws.PanelLogit.from_formula("y ~ x", _panel(), entity="id", time="t").fit()

    assert str(fitted.e["chi2type"]) == "Wald"
    assert float(fitted.e["chi2"]) == pytest.approx(60.6301, abs=2e-3)


def test_lrmodel_reports_the_likelihood_ratio_statistic() -> None:
    """THE FIX. ``lrmodel`` swaps in 2*(ll_full - ll_null) and labels the test LR."""

    fitted = ws.PanelLogit.from_formula("y ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert str(fitted.e["chi2type"]) == "LR"
    assert float(fitted.e["chi2"]) == pytest.approx(87.5875, abs=2e-3)


def test_lrmodel_leaves_the_log_likelihood_untouched() -> None:
    """The two tests differ in the STATISTIC only; the fit itself must be identical.

    Stata reports e(ll) -176.259421 under both. If the null refit leaked into the full model, this would move --
    which is the failure mode of computing the null by refitting in place.
    """

    plain = ws.PanelLogit.from_formula("y ~ x", _panel(), entity="id", time="t").fit()
    with_lr = ws.PanelLogit.from_formula("y ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert float(plain.e["ll"]) == pytest.approx(float(with_lr.e["ll"]), abs=1e-9)
    assert float(plain.e["ll"]) == pytest.approx(-176.259421, abs=1e-5)
    # and the LR statistic is exactly twice the gap to the intercept-only model
    assert float(with_lr.e["chi2"]) > float(plain.e["chi2"])
