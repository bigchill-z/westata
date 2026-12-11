"""rdrobust bwselect(msetwo): a bandwidth PER SIDE.

Reference: 复刻stata/rdrobust_msetwo.py. Stata's msetwo selects h and b independently on each side, so
h_l != h_r and b_l != b_r -- a single `bandwidth` cannot express it. The fits are per side too.
"""

from __future__ import annotations

import pathlib

import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")

# `rdrobust vote margin, bwselect(msetwo) all` -> e(bws), e(b), e(V), e(ci)
STATA = dict(
    h_left=16.16982, h_right=18.126462, b_left=27.10389, b_right=29.343552,
    tau=7.4536069, tau_bc=7.533526,
    v_cl=2.2414653, v_rb=3.0957815,
    ci_l=4.5192422, ci_u=10.387972, rb_l=4.0850021, rb_u=10.98205,
)


@needs_fixture
def test_msetwo_is_accepted_and_selects_a_bandwidth_per_side() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo"
    ).fit()
    assert result.bandwidth_left == pytest.approx(STATA["h_left"], rel=1e-6)
    assert result.bandwidth_right == pytest.approx(STATA["h_right"], rel=1e-6)
    assert result.bias_bandwidth_left == pytest.approx(STATA["b_left"], rel=1e-6)
    assert result.bias_bandwidth_right == pytest.approx(STATA["b_right"], rel=1e-6)
    # the two sides genuinely differ, which is the whole point of the selector
    assert result.bandwidth_left != pytest.approx(result.bandwidth_right, rel=1e-4)


@needs_fixture
def test_msetwo_matches_statas_point_estimates_and_intervals() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo"
    ).fit()
    assert result.tau == pytest.approx(STATA["tau"], rel=1e-6)
    assert result.tau_bc == pytest.approx(STATA["tau_bc"], rel=1e-6)
    # e(V) is the variance, so compare its square root against the reported SE
    assert result.se**2 == pytest.approx(STATA["v_cl"], rel=1e-5)
    assert result.se_tau_rb**2 == pytest.approx(STATA["v_rb"], rel=1e-5)
    assert result.ci_lower == pytest.approx(STATA["ci_l"], rel=1e-6)
    assert result.ci_upper == pytest.approx(STATA["ci_u"], rel=1e-6)
    assert result.ci_l_rb == pytest.approx(STATA["rb_l"], rel=1e-6)
    assert result.ci_r_rb == pytest.approx(STATA["rb_u"], rel=1e-6)


@needs_fixture
def test_msetwo_prints_both_bandwidths() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo"
    ).fit()
    text = str(result)
    h_row = next(line for line in text.splitlines() if "BW est. (h)" in line)
    b_row = next(line for line in text.splitlines() if "BW bias (b)" in line)
    assert "16.170" in h_row and "18.126" in h_row
    assert "27.104" in b_row and "29.344" in b_row


@needs_fixture
def test_mserd_still_reports_one_bandwidth_on_both_sides() -> None:
    """The default must not change: mserd uses the same value on both sides."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    assert result.bandwidth_left == pytest.approx(result.bandwidth_right, rel=1e-12)
    assert result.bias_bandwidth_left == pytest.approx(
        result.bias_bandwidth_right, rel=1e-12
    )


@needs_fixture
def test_an_unknown_selector_is_still_refused() -> None:
    from westata.errors import UnsupportedError

    frame = pd.read_stata(FIXTURE)
    with pytest.raises(UnsupportedError, match="bwselect"):
        ws.RDRobust(
            frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="cctt"
        ).fit()
