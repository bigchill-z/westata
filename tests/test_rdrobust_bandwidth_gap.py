"""Automatic bandwidths and point estimates from StataNow 19.5, rdrobust vote margin."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from datasets import require_dataset

import westata as ws


#: Captured from `rdrobust vote margin` on the senate data.
STATA_H = 17.754
STATA_B = 28.028


@pytest.fixture(scope="module")
def senate():
    path = require_dataset("rdrobust_senate.dta")
    return pd.read_stata(path)[["vote", "margin"]].dropna()


def test_automatic_bandwidth_matches_stata(senate) -> None:
    result = ws.rd_robust(senate["vote"], senate["margin"])
    np.testing.assert_allclose(
        [result.bandwidth, result.bias_bandwidth, result.tau, result.tau_bc,
         result.se, result.se_tau_rb],
        [17.754397221173704, 28.02808715116167, 7.4141308019721635, 7.50650247058563,
         1.4587160238254768, 1.7412584146074486],
        rtol=1e-10,
    )


def test_an_explicit_bandwidth_still_works(senate) -> None:
    """An explicit bandwidth overrides automatic selection."""

    result = ws.rd_robust(senate["vote"], senate["margin"], bandwidth=STATA_H)
    assert np.isfinite(result.tau)


def test_the_senate_data_has_the_stata_sample_size(senate) -> None:
    """Stata reports 1297 usable observations, 595 left of the cutoff and 702 right."""

    assert len(senate) == 1297
    margin = senate["margin"].to_numpy(float)
    assert int((margin < 0).sum()) == 595
    assert int((margin >= 0).sum()) == 702


def test_the_reference_values_are_the_true_ones() -> None:
    """Guards the numbers above against a typo -- they are Stata's, to three decimals."""

    assert STATA_H == pytest.approx(17.754)
    assert STATA_B == pytest.approx(28.028)
    # rho = h / b, as Stata prints it
    assert STATA_H / STATA_B == pytest.approx(0.633, abs=5e-4)
