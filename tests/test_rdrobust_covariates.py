"""`covs()` -- the covariate-adjusted RD, end to end against a live Stata run.

Three defects were fixed here:

1. covariate rows were not filtered for missing values, so N was wrong and the shape check raised;
2. the covariate path skipped the variance entirely, so `se` and `se_rb` were NaN;
3. the bandwidth selector ignored the covariates, so h/b were the no-covariate values.

Reference: 复刻stata/rdrobust_cer_covs.py.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")

# `rdrobust vote margin, all covs(class termshouse termssenate)`
STATA = dict(
    nobs=1108,
    h=18.033363, b=28.988229,
    tau=6.8499, tau_bc=6.9884,
    se=1.4067, se_rb=1.6636,
    ci_l=4.09275, ci_u=9.607, rb_l=3.7279, rb_u=10.249,
)

COVARIATES = ("class", "termshouse", "termssenate")


def _frame_and_covariates():
    frame = pd.read_stata(FIXTURE)
    covs = frame[list(COVARIATES)].to_numpy(dtype=float)
    return frame, covs


@needs_fixture
def test_covariates_drop_rows_with_missing_values() -> None:
    """termshouse and termssenate are each missing 282 times; N is 1108, not 1297."""

    frame, covs = _frame_and_covariates()
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, covs=covs
    ).fit()
    assert result.nobs == STATA["nobs"]


@needs_fixture
def test_the_selector_sees_the_covariates() -> None:
    """With covariates h=18.033 b=28.988; without them 17.754 / 28.028."""

    frame, covs = _frame_and_covariates()
    keep = (
        np.isfinite(frame["vote"].to_numpy(dtype=float))
        & np.isfinite(frame["margin"].to_numpy(dtype=float))
        & np.isfinite(covs).all(axis=1)
    )
    selected = ws.rdbwselect(
        frame["vote"].to_numpy(dtype=float)[keep],
        frame["margin"].to_numpy(dtype=float)[keep],
        cutoff=0.0,
        order=1,
        covs=covs[keep],
        bwselect="mserd",
    )
    assert selected.h["mserd"][0] == pytest.approx(STATA["h"], rel=1e-6)
    assert selected.b["mserd"][0] == pytest.approx(STATA["b"], rel=1e-6)


@needs_fixture
def test_covariate_adjusted_estimates_and_both_standard_errors() -> None:
    frame, covs = _frame_and_covariates()
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, covs=covs
    ).fit()
    assert result.bandwidth == pytest.approx(STATA["h"], rel=1e-6)
    assert result.bias_bandwidth == pytest.approx(STATA["b"], rel=1e-6)
    assert result.tau == pytest.approx(STATA["tau"], rel=1e-4)
    assert result.tau_bc == pytest.approx(STATA["tau_bc"], rel=1e-4)
    # these two were NaN before the variance was implemented
    assert np.isfinite(result.se)
    assert np.isfinite(result.se_tau_rb)
    assert result.se == pytest.approx(STATA["se"], rel=1e-4)
    assert result.se_tau_rb == pytest.approx(STATA["se_rb"], rel=1e-4)


@needs_fixture
def test_covariate_adjusted_intervals() -> None:
    frame, covs = _frame_and_covariates()
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, covs=covs
    ).fit()
    assert result.ci_lower == pytest.approx(STATA["ci_l"], rel=1e-4)
    assert result.ci_upper == pytest.approx(STATA["ci_u"], rel=1e-4)
    assert result.ci_l_rb == pytest.approx(STATA["rb_l"], rel=1e-4)
    assert result.ci_r_rb == pytest.approx(STATA["rb_u"], rel=1e-4)


@needs_fixture
def test_covariates_change_the_answer() -> None:
    """A covariate run must differ from a plain one, or the covariates are being ignored."""

    frame, covs = _frame_and_covariates()
    plain = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    adjusted = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, covs=covs
    ).fit()
    assert plain.nobs != adjusted.nobs
    assert plain.bandwidth != pytest.approx(adjusted.bandwidth, rel=1e-3)


@needs_fixture
def test_the_covariate_table_prints_the_adjusted_title() -> None:
    frame, covs = _frame_and_covariates()
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, covs=covs, all_output=True
    ).fit()
    assert "Covariate-adjusted" in str(result).splitlines()[0]
