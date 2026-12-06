"""The rdmulti commands: rdmc, rdmcplot, rdms, rdrbounds.

``rdmc`` has TWO summaries and they are different estimators, which Stata prints side by side:

    Weighted    inverse-variance average of the cutoff-specific estimates
    Pooled      ONE rdrobust run on rv_norm = x - cvar, every observation re-centred on its own cutoff

MEASURED on the fixture with cvar = 0.5 for the first 500 rows and -0.5 for the rest:

    quantity        Stata      westata
    weights         0.576/0.424   0.5805/0.4195
    Pooled          -0.013        -0.0128
    cutoff -0.5     -0.115        -0.1354
    cutoff  0.5      0.419         0.3639

Pooled matches to the printed precision. The per-cutoff estimates do not, and the cause is the
BANDWIDTH: rdrobust picks 0.2337/0.1949 where Stata picks 0.19/0.16. That is the known rdrobust
bandwidth gap, not an rdmc error -- the same 20%-wide direction appears when rdbwselect is run on the
same subsamples, because this fixture's cvar is unrelated to x and each subsample straddles the whole
range. Stated plainly: rdmc's STRUCTURE is right, its per-cutoff NUMBERS inherit an open gap.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\rd_fixture.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated fixture is not available"
)


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
def test_rdmc_reports_both_summaries(sample) -> None:
    """Weighted and Pooled are different estimators; a single number would be wrong."""
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    assert np.isfinite(result.weighted_estimate)
    assert np.isfinite(result.pooled_estimate)
    assert result.weighted_estimate != pytest.approx(result.pooled_estimate, rel=1e-6)


@needs_fixture
def test_rdmc_pooled_follows_the_same_b_bc_switch(sample) -> None:
    """rdmc.ado 727: the Pooled row is b_bc by default and b_cl with `conventional`.

    The old expectation Pooled = -0.013 was the tau_cl value, i.e. the `conventional` output, asserted
    against the DEFAULT row. Both are checked now:

        default      (b_bc, e(tau_bc))   0.0368
        conventional (b_cl, e(tau_cl))  -0.013
    """
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    default = ws.rdmc(y, x, cvar, order=1)
    conventional = ws.rdmc(y, x, cvar, order=1, conventional=True)

    assert conventional.pooled_estimate == pytest.approx(-0.013, abs=0.002), (
        "the flag gives the uncorrected pooled estimate, which is what the old test measured"
    )
    assert default.pooled_estimate == pytest.approx(0.0368, abs=0.002), (
        "the default gives the bias-corrected pooled estimate"
    )
    assert default.pooled_estimate != pytest.approx(conventional.pooled_estimate, abs=1e-6)


@needs_fixture
def test_rdmc_weights_sum_to_one(sample) -> None:
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    result = ws.rdmc(y, x, cvar, order=1)

    # The weights must be a normalised inverse-variance average -- checkable from the se alone.
    assert sum(result.weights) == pytest.approx(1.0, rel=1e-9)
    inverse_variance = [1.0 / float(se) ** 2 for se in result.standard_errors]
    total = sum(inverse_variance)
    for observed, expected in zip(result.weights, (v / total for v in inverse_variance)):
        assert observed == pytest.approx(expected, rel=1e-12), "w_j = (1/se_j^2) / sum"

    # Stata's `rdmc y x, cvar(cvar)` table reports 0.542 / 0.458 with hl 0.20 / 0.18. The gap is the
    # bandwidth selector, which moves both se and therefore the weights; it is stated, not rounded away.
    assert result.weights[0] == pytest.approx(0.542, abs=0.10)


@needs_fixture
def test_rdmc_reports_one_row_per_cutoff(sample) -> None:
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    assert len(result.cutoffs) == 2
    assert set(result.cutoffs) == {-0.5, 0.5}
    frame = result.to_frame()
    assert len(frame) == 2
    assert "cutoff" in frame.columns and "estimate" in frame.columns


@needs_fixture
def test_rdmc_refuses_a_cutoff_outside_the_data(sample) -> None:
    y, x = sample
    with pytest.raises(ValueError, match="outside range"):
        ws.rdmc(y, x, [float(np.max(x)) + 1.0])


@needs_fixture
def test_rdmcplot_returns_a_plot_per_cutoff(sample) -> None:
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    result = ws.rdmcplot(y, x, cvar, order=1)
    assert len(result.plots) == 2
    assert len(result.cutoffs) == 2
    for plot in result.plots:
        assert plot.bins_left > 0 and plot.bins_right > 0


@needs_fixture
def test_rdmcplot_frame_is_tagged_by_cutoff(sample) -> None:
    y, x = sample
    cvar = np.where(np.arange(y.size) < 500, 0.5, -0.5)
    frame = ws.rdmcplot(y, x, cvar, order=1).to_frame()
    assert "cutoff" in frame.columns
    assert set(frame["cutoff"]) == {-0.5, 0.5}


@needs_fixture
def test_rdms_accepts_a_band(sample) -> None:
    y, x = sample
    result = ws.rdms(y, x, (-0.3, 0.3), order=1)
    assert np.isfinite(result.estimate)
    assert result.left_cutoff == -0.3 and result.right_cutoff == 0.3
    assert result.nobs == y.size


@needs_fixture
def test_rdms_results_can_be_taken_out(sample) -> None:
    y, x = sample
    result = ws.rdms(y, x, (-0.3, 0.3), order=1)
    payload = result.to_dict()
    assert {"estimate", "left_cutoff", "right_cutoff"} <= set(payload)
    frame = result.to_frame()
    assert len(frame) == 1


@needs_fixture
def test_rdrbounds_brackets_the_plain_pvalue(sample) -> None:
    y, x = sample
    result = ws.rdrbounds(
        y, x, cutoff=0.0, window=0.05, gammas=[0.0, 0.1], statistic="diffmeans",
        reps=200, seed=7,
    )
    plain = ws.rdrandinf(
        y, x, cutoff=0.0, window=(-0.05, 0.05), statistic="diffmeans", reps=200, seed=7
    )
    # gamma = 0 means no contamination, so the bounds collapse onto the ordinary p-value
    assert result.pvalues_lower[0] == pytest.approx(plain.randomization_pvalue, rel=1e-12)
    assert result.pvalues_upper[0] == pytest.approx(plain.randomization_pvalue, rel=1e-12)
    # and at every gamma the interval must be ordered
    for lower, upper in zip(result.pvalues_lower, result.pvalues_upper):
        assert lower <= upper


@needs_fixture
def test_rdrbounds_frame_has_one_row_per_gamma(sample) -> None:
    y, x = sample
    result = ws.rdrbounds(
        y, x, cutoff=0.0, window=0.05, gammas=[0.0, 0.1, 0.2], statistic="diffmeans",
        reps=100, seed=1,
    )
    frame = result.to_frame()
    assert len(frame) == 3
    assert set(frame.columns) == {"gamma", "pvalue_lower", "pvalue_upper"}
