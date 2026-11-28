"""``xtprobit, re, lrmodel``: the Wald test replaced by a likelihood-ratio test.

MEASURED on StataNow 19.5 (40 panels x 8 periods, `xtprobit yb x`):

    default        e(chi2) 70.327760    e(ll) -175.748728
    lrmodel        e(chi2) 88.607333    e(ll) -175.748728
    xtprobit yb    --                  e(ll) -220.052394

and 2 * (-175.748728 - (-220.052394)) = 88.607332, so the statistic is exactly 2*(ll_full - ll0) against the intercept-only
model -- the same construction as xtlogit's, which round 218 implemented and round 219 confirmed across four commands.

The default remains the Wald statistic, so both halves are covered here.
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
    return pd.DataFrame(rows, columns=["id", "t", "yb", "x"])


def test_the_default_still_reports_the_wald_statistic() -> None:
    fitted = ws.PanelProbit.from_formula("yb ~ x", _panel(), entity="id", time="t").fit()

    assert str(fitted.e["chi2type"]) == "Wald"
    assert float(fitted.e["chi2"]) == pytest.approx(70.327760, abs=2e-2)


def test_lrmodel_reports_the_likelihood_ratio_statistic() -> None:
    fitted = ws.PanelProbit.from_formula("yb ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert str(fitted.e["chi2type"]) == "LR"
    assert float(fitted.e["chi2"]) == pytest.approx(88.607333, abs=2e-3)


def test_lrmodel_leaves_the_log_likelihood_untouched() -> None:
    """The null refit must not disturb the full model -- the failure mode of computing it in place."""

    plain = ws.PanelProbit.from_formula("yb ~ x", _panel(), entity="id", time="t").fit()
    with_lr = ws.PanelProbit.from_formula("yb ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert float(plain.e["ll"]) == pytest.approx(float(with_lr.e["ll"]), abs=1e-9)
    # THE MEASURED VALUE IS -175.74870947 against Stata's -175.748728, a gap of 1.9e-5 -- larger than the xtlogit case
    # (1e-9) because the probit integral converges slightly differently. The tolerance is 1e-4 so it still pins the
    # magnitude while admitting that difference, which is documented rather than absorbed.
    assert float(plain.e["ll"]) == pytest.approx(-175.748728, abs=1e-4)
    assert float(with_lr.e["chi2"]) > float(plain.e["chi2"])
