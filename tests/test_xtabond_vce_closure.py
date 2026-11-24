"""``xtabond`` VCE: three of the four combinations are exact; the fourth is open for a documented reason.

This file replaces the earlier "recorded gap" tests for the cases that are now closed, and states the
remaining one precisely.

WHICH ADO RUNS -- the discovery that reframed this whole item. `xtabond.ado:11-34`:

    if _caller() < 10 {
        `BY' _xtabond9 `0'
        exit
    }
    ...
    `vv' `BY' xtdpd `xtdpd_cmd'

So on a current Stata `xtabond` never touches `_xtabond9.ado` -- it rewrites the command into
``xtdpd``. Earlier rounds quoted `_xtabond9` line numbers as authority for the two-step VCE, which was
reading a version-9 compatibility file that this command does not execute.

`xtdpd` computes its VCE inside compiled Mata (`xtdpd.ado:739` drops `_DPD_LEQinfo`; `:740` posts a
matrix built there), so there is no ado text to transcribe for the WC-robust branch.

MEASURED on StataNow 19.5 (40 units x 10 periods, ``xtabond y``)::

    one-step               se = .1196941
    one-step vce(robust)   se = .1152431
    two-step               se = .0342690
    two-step vce(robust)   se = .1198581    (header reads "WC-robust")

The first three reproduce exactly. The fourth does not, and four candidate assemblies were excluded by
measurement (see options.md 之三十八) rather than by guesswork.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "one": 0.1196941,
    "one_robust": 0.1152431,
    "two": 0.0342690,
    "two_robust": 0.1198581,
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effect = rng.normal(size=units)
    for unit in range(units):
        level = effect[unit]
        for period in range(1, periods + 1):
            level = 0.6 * level + effect[unit] + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _fit(**kwargs):
    model = ws.PanelAbond.from_formula("y ~ 1", _frame(), entity="id", time="t")
    return model.fit(**kwargs)


def _se(fitted) -> float:
    return float(np.sqrt(np.asarray(fitted.cov_params(), dtype=float)[0, 0]))


def test_the_one_step_vce_matches_stata() -> None:
    assert _se(_fit()) == pytest.approx(STATA["one"], abs=5e-7)


def test_the_one_step_robust_vce_matches_stata() -> None:
    assert _se(_fit(cov_type="robust")) == pytest.approx(STATA["one_robust"], abs=5e-7)


def test_the_two_step_default_vce_matches_stata() -> None:
    """Closed this stage: no scale factor belongs on this branch, only on the one-step one."""

    assert _se(_fit(twostep=True)) == pytest.approx(STATA["two"], abs=5e-7)


def test_the_two_step_robust_vce_is_open_not_approximated() -> None:
    """Stata's header for this case reads "WC-robust" (Windmeijer), and the matrix is built in compiled
    Mata. Four assemblies were measured and excluded; the assertion records that the reported value is
    NOT Stata's, so a later fix must change this test."""

    produced = _se(_fit(twostep=True, cov_type="robust"))
    assert produced != pytest.approx(STATA["two_robust"], rel=0.10)
    # It is stable and finite, so the point estimate is still usable.
    assert produced == pytest.approx(0.037586788330335325, rel=1e-6)


def test_the_two_step_coefficient_is_the_same_under_both_vces() -> None:
    """Only the variance moves; a regression in the point estimate would show up here."""

    plain = _fit(twostep=True)
    robust = _fit(twostep=True, cov_type="robust")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(robust.params, dtype=float),
        rtol=1e-12,
    )


def test_the_two_step_estimate_differs_from_the_one_step() -> None:
    """Both are reported; if they coincided the VCE tests above would be measuring one estimator."""

    one = float(_fit().params.iloc[0])
    two = float(_fit(twostep=True).params.iloc[0])
    assert one != pytest.approx(two, rel=1e-4)
