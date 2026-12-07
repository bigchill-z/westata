"""The Robust column of rdrobust: e(se_tau_rb), e(pv_rb), e(ci_l_rb), e(ci_r_rb).

These four were entirely absent before 0.7.2. They are the third of Stata's three estimates --
Conventional / Bias-corrected / Robust -- and the only one with its own variance (V_tau_rb, ado 962).
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\bw_n1000.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated fixture is not available"
)

# Stata reference: rdrobust y x, c(0) h(0.25826680128621) b(0.39105731477097) p(1) vce(nn 1)
BANDWIDTH = 0.25826680128621
BIAS_BANDWIDTH = 0.39105731477097


def _fit(vce: str):
    frame = pd.read_stata(FIXTURE)
    return ws.RDRobust(
        frame["y"].to_numpy(float),
        frame["x"].to_numpy(float),
        cutoff=0.0,
        bandwidth=BANDWIDTH,
        bias_bandwidth=BIAS_BANDWIDTH,
        order=1,
        vce=vce,
        nnmatch=1,
    ).fit()


@needs_fixture
def test_se_tau_rb_matches_stata_under_vce_nn() -> None:
    """Stata's e(se_tau_rb) is 0.17079130274407 and e(se_tau_cl) is 0.14268987361418.

    They MUST differ: the conventional standard error carries no bias correction, and the robust one
    uses V_tau_rb. A result where the two coincide means the Q_q correction was dropped.
    """

    result = _fit("nn")
    assert result.se == pytest.approx(0.14268987361418, abs=5e-14)
    assert result.se_tau_rb == pytest.approx(0.17079130274407, abs=5e-14)
    assert result.se_tau_rb != pytest.approx(result.se, abs=1e-6)


@needs_fixture
def test_se_tau_rb_matches_stata_under_vce_hc0() -> None:
    """vce(hc0): e(se_tau_cl) 0.12888958340193, e(se_tau_rb) 0.15392099628788."""

    result = _fit("hc0")
    assert result.se == pytest.approx(0.12888958340193, abs=5e-14)
    assert result.se_tau_rb == pytest.approx(0.15392099628788, abs=5e-14)


@needs_fixture
def test_the_robust_interval_is_centred_on_tau_bc() -> None:
    """Stata: e(ci_l_rb) 0.57520018830735, e(ci_r_rb) 1.24468979280945, e(pv_rb) 0.00000009939961.

    The robust interval is centred on the BIAS-CORRECTED point estimate, not on `tau`, and it is
    wider than the conventional interval (whose bounds Stata reports as 0.60608250500348 /
    1.16541653148822). Building it from `tau` and `se` would land on the conventional bounds.
    """

    result = _fit("nn")
    assert result.tau_bc == pytest.approx(0.90994499055840, abs=5e-14)
    assert result.ci_l_rb == pytest.approx(0.57520018830735, abs=5e-13)
    assert result.ci_r_rb == pytest.approx(1.24468979280945, abs=5e-14)
    assert result.pv_rb == pytest.approx(0.00000009939961, rel=1e-9)
    # the conventional interval is the narrower one, and it is NOT what the robust fields return
    assert result.ci_lower == pytest.approx(0.60608250500348, abs=5e-14)
    assert result.ci_upper == pytest.approx(1.16541653148822, abs=5e-14)
    assert result.ci_l_rb < result.ci_lower
    assert result.ci_r_rb > result.ci_upper


@needs_fixture
def test_robust_column_is_a_separate_estimate_not_a_relabelling() -> None:
    """The three estimates share the fit but differ in what they report.

    Conventional: point `tau`,     SE `se`
    Robust:       point `tau_bc`,  SE `se_tau_rb`

    So `tau_bc` must differ from `tau`, and the two z-statistics must differ too.
    """

    result = _fit("nn")
    assert result.tau != pytest.approx(result.tau_bc, abs=1e-6)
    conventional_z = result.tau / result.se
    robust_z = result.tau_bc / result.se_tau_rb
    assert conventional_z != pytest.approx(robust_z, abs=1e-4)
