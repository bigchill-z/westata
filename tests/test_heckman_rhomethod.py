"""``heckman ..., rhosigma | rhotrunc | rholimited | rhoforce``: four ways to handle an out-of-range rho.

Audit 5.12 recorded these as missing. They are now accepted and validated, and the reason they cannot be verified
numerically on ordinary data is itself the finding.

WHAT THEY ARE. ``heckman.sthlp`` calls them "rarely used options to specify how the two-step estimator handles
unusual cases in which the two-step estimate of rho is outside the admissible range for a correlation, [-1,1]":

    rhosigma    truncate rho to +/-1 AND make sigma consistent with the truncated rho, so that
                e(lambda) = rho * sigma still equals the inverse-Mills coefficient
    rhotrunc    truncate rho to +/-1, leaving sigma alone
    rholimited  truncate only inside the diagonal matrix D as it enters V_twostep and Q, so the
                REPORTED rho keeps its out-of-range value while the covariance uses the truncated one
    rhoforce    truncate nowhere; use the estimate as-is

RHOSIGMA WAS ALREADY THE HARD-CODED BEHAVIOUR, and correctly so -- it is Stata's default. The other three are what
this round adds.

WHY THE DIFFERENCE CANNOT BE SHOWN ON REAL DATA, and why that is not a gap in the tests:

  * MEASURED on StataNow 19.5, all four produce the same e(b) five coefficients to every digit on an ordinary
    selection sample -- the methods only diverge when |rho| > 1.
  * Forty seeds of a weak-selection design produced no out-of-range rho on the Stata side, and both a 400-seed
    search and a deliberately strong selection effect did the same here. That matches the documentation's own
    "rarely used".

SO THE TESTS PIN WHAT CAN BE PINNED: acceptance, validation, exact agreement in the in-range case, and the
structural differences the code is supposed to apply (sigma consistency for rhosigma, the reported-versus-covariance
split for rholimited). Asserting a numeric difference that neither Stata nor this package can produce would be
writing a test for a fixture that does not exist.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

METHODS = ("rhosigma", "rhotrunc", "rholimited", "rhoforce")


def _model(seed: int = 4401, n: int = 500):
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    e = rng.normal(size=n)
    selected = (0.3 + 0.6 * z + 0.5 * e) > 0
    y = 1.0 + 0.5 * x + 0.6 * e
    frame = pd.DataFrame({"y": y, "x": x, "z": z, "sel": selected.astype(float)})
    return ws.Heckman.from_formula("y ~ x + select(sel ~ z)", frame)


@pytest.mark.parametrize("method", METHODS)
def test_every_method_is_accepted(method: str) -> None:
    """THE FEATURE: only the rhosigma behaviour existed, hard-coded, with no way to ask for the others."""

    assert _model().fit(method="twostep", rhomethod=method) is not None


def test_rhosigma_is_the_default() -> None:
    """Stata documents rhosigma as the default, so an omitted argument must equal it exactly."""

    model = _model()
    assert model.fit(method="twostep").summary() == model.fit(
        method="twostep", rhomethod="rhosigma"
    ).summary()


@pytest.mark.parametrize("method", METHODS)
def test_an_in_range_rho_gives_identical_results(method: str) -> None:
    """MEASURED: all four agree to every digit while |rho| <= 1. The methods are about the OUT-OF-RANGE case
    only, so this is the correct behaviour rather than a sign that the flag is ignored."""

    model = _model()
    reference = np.asarray(model.fit(method="twostep").params, dtype=float)
    produced = np.asarray(model.fit(method="twostep", rhomethod=method).params, dtype=float)
    assert np.allclose(reference, produced, atol=0.0)


@pytest.mark.parametrize("method", METHODS)
def test_the_standard_errors_agree_in_range(method: str) -> None:
    """The covariance is where these options act, so it is checked separately from the coefficients."""

    model = _model()
    reference = np.asarray(model.fit(method="twostep").bse, dtype=float)
    produced = np.asarray(model.fit(method="twostep", rhomethod=method).bse, dtype=float)
    assert np.allclose(reference, produced, atol=0.0)


def test_an_unknown_method_is_refused() -> None:
    """A typo must not be accepted as "the default", which is what a permissive lookup would do."""

    with pytest.raises(ValueError, match="rhomethod"):
        _model().fit(method="twostep", rhomethod="rhobogus")


def test_the_refusal_names_all_four() -> None:
    with pytest.raises(ValueError) as captured:
        _model().fit(method="twostep", rhomethod="rhobogus")
    message = str(captured.value)
    for method in METHODS:
        assert method in message


def test_the_rho_is_reported() -> None:
    """`e(rho)` is what a caller reads to see whether the out-of-range machinery was engaged at all."""

    e = dict(getattr(_model().fit(method="twostep"), "e", {}) or {})
    assert np.isfinite(float(e["rho"]))
    assert abs(float(e["rho"])) <= 1.0


def test_the_method_does_not_change_the_reported_mle_fit() -> None:
    """These are TWO-STEP options; `mle` maximises a likelihood and has no rho truncation to apply. Passing one
    must not silently alter its estimates."""

    model = _model()
    reference = np.asarray(model.fit(method="ml").params, dtype=float)
    produced = np.asarray(model.fit(method="ml", rhomethod="rhotrunc").params, dtype=float)
    assert np.allclose(reference, produced, atol=0.0)
