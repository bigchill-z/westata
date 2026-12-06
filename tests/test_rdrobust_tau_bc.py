"""tau_bc against Stata at three polynomial orders, and the rdmc/rdms switch it unlocks.

This is the round-8 result. For several rounds `tau_bc` was recorded as unreproducible, with three failed
derivations and a 32-point grid that could not close it. The actual cause was a single wrong index:

    rdrobust.ado 898:  tau_cl = scalepar * factorial(`deriv') * beta_p[(`deriv'+1), 1]

`deriv` is the DERIVATIVE order (default 0), not the polynomial order p. Indexing by p extracts the SLOPE
instead of the INTERCEPT, which is why every bias derivation came out wrong by tens of times: the slope
difference is a different number entirely from the intercept difference.

Second fact confirmed: R_q is built from RAW distances (ado 839-847), so R_p and R_q are powers of the same
raw distance and differ only in column count. Dividing by the bandwidth rescales every column.

MEASURED on StataNow 19.5, rd_fixture.dta, `rdrobust y x, p(P)` with Stata's own h and b:

    p=0  h 0.12133280030626  b 0.49328534471216  tau_cl 0.84311554954519  tau_bc 0.78850522757083
    p=1  h 0.25826680128621  b 0.39105731477097  tau_cl 0.79256793983785  tau_bc 0.79618627185987
    p=2  h 0.42696048203316  b 0.59364152790231  tau_cl 0.78992231152867  tau_bc 0.79988856219598

and at two cutoffs of the rdmc fixture:

    cutoff -0.5  tau_cl -11.03250192532264  tau_bc -11.08466086849260
    cutoff +0.5  tau_cl   0.31439689673452  tau_bc   0.48048276087311

Three orders and two cutoffs is what rules out a coincidence; one match would not.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = r"C:\Users\zjl\psmprobe\rd_fixture.dta"
MULTI = r"C:\Users\zjl\psmprobe\rdmc_fixture.dta"


def _fixture():
    try:
        return pd.read_stata(FIXTURE)
    except OSError:  # pragma: no cover
        pytest.skip(f"reference fixture not available at {FIXTURE}")


needs_fixture = pytest.mark.skipif(
    not __import__("os").path.exists(FIXTURE), reason="reference fixture not available"
)
needs_multi = pytest.mark.skipif(
    not __import__("os").path.exists(MULTI), reason="multi-cutoff fixture not available"
)

CASES = {
    0: (0.12133280030626, 0.49328534471216, 0.84311554954519, 0.78850522757083),
    1: (0.25826680128621, 0.39105731477097, 0.79256793983785, 0.79618627185987),
    2: (0.42696048203316, 0.59364152790231, 0.78992231152867, 0.79988856219598),
}


@needs_fixture
@pytest.mark.parametrize("order", [0, 1, 2])
def test_tau_bc_is_digit_exact_at_three_polynomial_orders(order) -> None:
    """Both e(tau_cl) and e(tau_bc) reproduce to 14 digits when fed Stata's own h and b.

    Testing three orders is the point: a formula that happens to work at p=1 but has the wrong q, the
    wrong support or the wrong `deriv` index would fail at p=0 or p=2.
    """

    frame = _fixture()
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    bandwidth, bias_bandwidth, tau_cl, tau_bc = CASES[order]

    result = ws.RDRobust(
        y, x, bandwidth=bandwidth, bias_bandwidth=bias_bandwidth, order=order, bias_order=order + 1
    ).fit()

    assert result.tau == pytest.approx(tau_cl, abs=1e-12)
    assert result.tau_bc == pytest.approx(tau_bc, abs=1e-12)


@needs_fixture
def test_tau_bc_differs_from_tau_cl_which_is_why_the_field_exists() -> None:
    """A bias correction that returns the uncorrected value would be the plausible-but-wrong number."""

    frame = _fixture()
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    result = ws.RDRobust(
        y, x, bandwidth=0.25826680128621, bias_bandwidth=0.39105731477097
    ).fit()

    assert result.tau_bc is not None
    assert result.tau_bc != result.tau
    assert abs(result.tau_bc - result.tau) > 1e-3


@needs_fixture
def test_the_default_bias_bandwidth_comes_from_the_selector() -> None:
    """`b` is not NaN any more: the selector returns it next to h, and tau_bc needs it."""

    frame = _fixture()
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    result = ws.RDRobust(y, x).fit()

    assert np.isfinite(result.bias_bandwidth)
    assert result.bias_bandwidth > result.bandwidth
    assert result.tau_bc is not None
    # the selector is 0.28% low on b, which is the documented rdbwselect accuracy
    assert result.bias_bandwidth == pytest.approx(0.39105731477097, rel=0.01)


@needs_multi
@pytest.mark.parametrize("cutoff", [-0.5, 0.5])
def test_tau_bc_is_exact_at_a_second_fixture_and_two_cutoffs(cutoff) -> None:
    """A different dataset and two cutoffs: the formula is not tuned to one sample."""

    frame = pd.read_stata(MULTI).dropna(subset=["cvar"])
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    cvar = frame["cvar"].to_numpy(float)

    expected = {
        -0.5: (0.04087047366353, 0.07232884200745, -11.03250192532264, -11.08466086849260),
        0.5: (0.04050241001602, 0.07567282409731, 0.31439689673452, 0.48048276087311),
    }[cutoff]
    bandwidth, bias_bandwidth, tau_cl, tau_bc = expected

    mask = cvar == cutoff
    result = ws.RDRobust(
        y[mask], x[mask], cutoff=cutoff, bandwidth=bandwidth, bias_bandwidth=bias_bandwidth
    ).fit()

    assert result.tau == pytest.approx(tau_cl, abs=1e-10)
    assert result.tau_bc == pytest.approx(tau_bc, abs=1e-10)


@needs_multi
def test_conventional_selects_between_the_two_estimates() -> None:
    """rdmc.ado 534-537: b_bc = e(tau_bc) by default, b_cl = e(tau_cl) with the flag.

    MEASURED Stata e(b) on this fixture:
        default       -11.084661   .48048276
        conventional  -11.032502   .3143969
    """

    frame = pd.read_stata(MULTI).dropna(subset=["cvar"])
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    cvar = frame["cvar"].to_numpy(float)

    default = ws.rdmc(y, x, cvar)
    flagged = ws.rdmc(y, x, cvar, conventional=True)

    # The switch is real: the two modes must not agree.
    assert default.estimates[0] != pytest.approx(flagged.estimates[0], abs=1e-6)

    # Direction, which survives the bandwidth error: at the -0.5 cutoff Stata's tau_bc is LARGER in
    # magnitude than tau_cl (-11.0847 vs -11.0325), and that ordering must hold here too.
    assert abs(default.estimates[0]) > abs(flagged.estimates[0]), (
        "default is b_bc, which Stata reports as the larger magnitude at this cutoff"
    )

    # Order of magnitude only. The absolute gap to Stata (-8.07 against -11.08) is rdbwselect's h being
    # 2.6% high on a 13-observation subsample, not a formula error -- the formula is pinned to 1e-10 in
    # test_tau_bc_is_exact_at_a_second_fixture_and_two_cutoffs above, which feeds Stata's own h and b.
    assert -20.0 < default.estimates[0] < 0.0
    assert -20.0 < flagged.estimates[0] < 0.0
