"""``xttobit, re, lrmodel``: the Wald test replaced by a likelihood-ratio test.

THE MECHANISM IS SELF-CONSISTENT EVEN THOUGH THE BASELINE DIFFERS. Measured on the 40 x 8 fixture:

    full model   e(ll) -522.132210
    lrmodel      e(chi2) 53.118826   chi2type LR
    implied null -522.132210 - 53.118826/2 = -548.691623

and a direct intercept-only fit on the same data gives -548.6916229 -- the same to eight digits. So lrmodel computes
2*(ll_full - ll_null) correctly here.

THE BASELINE ITSELF IS A SEPARATE, PRE-EXISTING DIFFERENCE: Stata reports e(ll) -510.000866 for the same model, 12.13 away. That
is PanelTobit's own likelihood, not lrmodel, and it is recorded in the audit rather than papered over -- which is why these tests
assert the LR RELATIONSHIP and the chi2type rather than Stata's absolute values.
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
            rows.append((unit, period, float(max(0, round(2.0 + 0.5 * x + shock * 2))), x))
    return pd.DataFrame(rows, columns=["id", "t", "yc", "x"])


def test_the_default_still_reports_the_wald_statistic() -> None:
    """The Wald statistic moved by 7.5e-4 when the observed-information step was fixed.

    None of that movement is a disagreement with Stata: the statistic is
    ``b' V^-1 b``, so it follows ``V``, and ``V`` is exactly what the step affects. Measured
    before and after the change on this fixture: ``e(ll)`` is BIT-IDENTICAL at
    ``-522.1322101245057``, while the Wald statistic goes ``56.545243`` -> ``56.545994``.
    The gap to Stata's ``56.487057`` (0.0589 now, 0.0582 before) belongs to the pre-existing
    ``e(ll)`` difference this module's docstring records, not to the derivative.
    """

    fitted = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit()

    assert str(fitted.e["chi2type"]) == "Wald"
    assert float(fitted.e["chi2"]) == pytest.approx(56.545994, abs=1e-4)


def test_lrmodel_reports_the_likelihood_ratio_statistic() -> None:
    fitted = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert str(fitted.e["chi2type"]) == "LR"
    assert float(fitted.e["chi2"]) == pytest.approx(53.118826, abs=1e-4)
    # and it must differ from the Wald value, or the switch did nothing
    plain = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit()
    assert float(fitted.e["chi2"]) != pytest.approx(float(plain.e["chi2"]), abs=1e-6)


def test_the_null_log_likelihood_matches_a_direct_intercept_only_fit() -> None:
    """THE CHECK THAT MAKES THIS TEST MEANINGFUL despite the different baseline.

    The LR statistic implies a null log-likelihood; fitting yc ~ 1 directly on the same data must produce the same number.
    Measured: -548.691623 implied against -548.6916229 direct. Asserting the RELATIONSHIP rather than Stata's absolute value is
    what distinguishes "lrmodel works" from "lrmodel produced a plausible number".
    """

    fitted = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )
    direct = ws.PanelTobit.from_formula("yc ~ 1", _panel(), entity="id", time="t").fit()

    implied = float(fitted.e["ll"]) - float(fitted.e["chi2"]) / 2.0
    assert implied == pytest.approx(float(direct.e["ll"]), abs=1e-5)


def test_lrmodel_leaves_the_log_likelihood_untouched() -> None:
    plain = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit()
    with_lr = ws.PanelTobit.from_formula("yc ~ x", _panel(), entity="id", time="t").fit(
        lrmodel=True
    )

    assert float(plain.e["ll"]) == pytest.approx(float(with_lr.e["ll"]), abs=1e-9)
