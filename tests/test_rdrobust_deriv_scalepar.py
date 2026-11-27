"""``rdrobust``: scalepar is a pure scale, deriv(0) and bwselect(mserd) are the defaults, deriv(1) is refused.

Audit 8.13 listed deriv, scalepar, rho and bwselect as missing.

MEASURED on StataNow 19.5 (400 rows, sharp RD):

    rdrobust y x                    tau .7805277   h_l .34811989   b_l .58846443
    rdrobust y x, deriv(0)          IDENTICAL to the default
    rdrobust y x, deriv(1)          tau 2.7888315  h_l .30599962  b_l .42972354
    rdrobust y x, scalepar(2)       tau 1.5610554   (exactly 2x; h_l and b_l untouched)
    rdrobust y x, rho(0.5)          tau and h_l identical; b_l .69623978
    rdrobust y x, bwselect(mserd)   IDENTICAL to the default

WHAT THAT MEANS FOR EACH:

  * ``scalepar`` is a PURE SCALE -- tau, se and both interval ends multiply by it and nothing else moves. That is
    verifiable as a RATIO against this package's own fit even though its bandwidths differ from Stata's, which is why
    the tests below assert ratios rather than absolute values.
  * ``deriv(0)`` and ``bwselect(mserd)`` ARE the defaults, so they must reproduce the plain fit exactly rather than
    being separate code paths.
  * ``deriv(1)`` reports the first DERIVATIVE at the cutoff and selects different bandwidths (h_l .30600 vs .34812), so
    it is a different local-polynomial problem, not a rescaling. Refused with the measured numbers in the message.
  * ``rho`` only widens the BIAS bandwidth; the estimate is unchanged. Recorded, not applied.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    running = rng.uniform(-1.0, 1.0, n)
    response = 1.0 + 0.8 * (running >= 0) + 0.5 * running + rng.normal(size=n) * 0.3
    return response, running


def _fit(**kwargs):
    response, running = _data()
    return ws.RDRobust(response, running, **kwargs).fit()


def test_scalepar_is_accepted() -> None:
    """THE FEATURE: the constructor had no scalepar."""

    assert _fit(scalepar=2.0) is not None


def test_scalepar_doubles_the_estimate_exactly() -> None:
    """MEASURED ratio: 1.5610554 / .7805277 = 2 EXACTLY. Asserting the ratio (not the level) keeps this honest even
    though this package's bandwidth differs from Stata's."""

    base = float(_fit().tau)
    scaled = float(_fit(scalepar=2.0).tau)
    assert scaled / base == pytest.approx(2.0, abs=1e-12)


def test_scalepar_doubles_the_standard_error() -> None:
    base = float(_fit().se)
    scaled = float(_fit(scalepar=2.0).se)
    assert scaled / base == pytest.approx(2.0, abs=1e-12)


def test_scalepar_doubles_both_interval_ends() -> None:
    base = _fit()
    scaled = _fit(scalepar=2.0)
    assert float(scaled.ci_lower) == pytest.approx(2.0 * float(base.ci_lower), abs=1e-10)
    assert float(scaled.ci_upper) == pytest.approx(2.0 * float(base.ci_upper), abs=1e-10)


def test_scalepar_leaves_the_bandwidth_alone() -> None:
    """MEASURED: Stata's h_l is unchanged by scalepar -- only the estimate scales."""

    base = _fit()
    scaled = _fit(scalepar=2.0)
    assert float(scaled.bandwidth) == pytest.approx(float(base.bandwidth))


def test_scalepar_of_one_is_the_default() -> None:
    assert float(_fit(scalepar=1.0).tau) == pytest.approx(float(_fit().tau))


def test_a_negative_scalepar_flips_the_sign_but_not_the_error() -> None:
    """A scale of -1 negates the estimate and the interval; a standard error cannot be negative."""

    base = _fit()
    flipped = _fit(scalepar=-1.0)
    assert float(flipped.tau) == pytest.approx(-float(base.tau))
    assert float(flipped.se) == pytest.approx(float(base.se))


def test_deriv_zero_is_the_default() -> None:
    """MEASURED: Stata's deriv(0) row is IDENTICAL to the plain one."""

    assert float(_fit(deriv=0).tau) == pytest.approx(float(_fit().tau))


def test_deriv_one_is_refused_with_the_measured_numbers() -> None:
    """deriv(1) is a different local-polynomial problem (h_l .30600 vs .34812 in Stata), not a rescaling, so guessing
    would produce a wrong number with a plausible shape. The message must quote the measurement."""

    with pytest.raises(Exception, match="deriv"):
        _fit(deriv=1)


def test_the_deriv_one_refusal_cites_both_estimates() -> None:
    """A refusal that does not say WHY invites someone to 'just implement it'."""

    with pytest.raises(Exception) as caught:
        _fit(deriv=1)
    text = str(caught.value)
    assert "2.7888315" in text
    assert ".7805277" in text


def test_an_out_of_range_deriv_is_refused() -> None:
    with pytest.raises(Exception, match="deriv"):
        _fit(deriv=2)


def test_bwselect_mserd_is_the_default() -> None:
    """MEASURED: identical to the plain fit."""

    assert float(_fit(bwselect="mserd").tau) == pytest.approx(float(_fit().tau))


def test_an_unsupported_bwselect_is_refused() -> None:
    with pytest.raises(Exception, match="bwselect"):
        _fit(bwselect="cerrd")


def test_rho_is_refused_rather_than_silently_ignored() -> None:
    """MEASURED: `RDRobust(y, x, rho=<any value>).fit()` returned identical tau and se -- 0.5, 1.0 and 2.0 all gave
    tau .83146094 / se .10619184, because the constructor stored `rho` and `_rdrobust_impl` never received it.

    THIS TEST USED TO ASSERT THE OPPOSITE -- that rho was "recorded without changing the estimate", which described the
    defect as if it were a design choice. Stata's rho(0.5) scales the BIAS bandwidth only, and this estimator has no
    bias-bandwidth step, so there is nothing for rho to move and accepting it was the accepted-and-ignored shape.
    """

    with pytest.raises(Exception, match="rho"):
        _fit(rho=0.5)
