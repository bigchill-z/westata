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


def test_every_stata_selector_is_accepted_and_a_typo_is_refused() -> None:
    """`cerrd` USED to be refused here. It is one of Stata's ten `bwselect()` selectors and is now
    accepted -- `9859189c` wired all ten through to `rdbwselect`. What must still be refused is a name
    Stata does not know, so a typo cannot silently fall back to `mserd`."""

    assert np.isfinite(float(_fit(bwselect="cerrd").tau))
    from westata.estimators.rdrobust import ALL_BWSELECTORS

    for selector in ALL_BWSELECTORS:
        assert np.isfinite(float(_fit(bwselect=selector).tau))

    with pytest.raises(Exception, match="bwselect"):
        _fit(bwselect="not_a_selector")


def test_rho_is_implemented_as_a_reporting_parameter() -> None:
    """`rho` USED TO BE REFUSED, and this test replaces that assertion.

    MEASURED on StataNow 19.5 with correct comma syntax and one fresh process per configuration: rho() defines
    b = h / rho exactly (rho(0.5) -> b_l .51548695 against h/0.5 = .51548694; rho(2.0) -> .12887174 against h/2 =
    .12887173) and leaves tau and h_l untouched.

    THE OLD REASONING WAS HALF RIGHT. "b is not something tau depends on" is true of `tau` (== e(tau_cl)) and
    false of `tau_bc`: with the CCT correction implemented, b determines e(tau_bc) exactly. The old test read
    only `tau`, saw no movement, and concluded b was decorative. The default b now comes from the same
    selector that supplies h, so `tau_bc` is computable without the caller passing anything.
    """

    baseline = _fit()
    adjusted = _fit(rho=0.5)
    assert np.isfinite(float(adjusted.bias_bandwidth))
    # rho(0.5) means b = h / 0.5 = 2h, exactly (measured against Stata's e(b_l))
    assert float(adjusted.bias_bandwidth) == pytest.approx(float(baseline.bandwidth) / 0.5, rel=1e-12)
    # tau_cl does NOT depend on b -- that half of the old claim was right
    assert float(adjusted.tau) == pytest.approx(float(baseline.tau), abs=1e-12)
    # but the DEFAULT b is now available from the selector, so tau_bc is computable
    assert np.isfinite(float(baseline.bias_bandwidth)), (
        "the selector returns b alongside h; recording NaN here discarded a number it had produced"
    )
    assert baseline.tau_bc is not None
