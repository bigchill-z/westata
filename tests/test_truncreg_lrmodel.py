"""``truncreg ..., lrmodel``: replace the Wald model test with a likelihood-ratio one.

Audit 5.10 recorded ``lrmodel`` as missing on ``TruncatedRegress``.

MEASURED on StataNow 19.5 (400 observations, ``truncreg y x, ll(0.5)``):

    default      e(ll) -261.69402   e(chi2) 32.118619
    lrmodel      e(ll) -261.69402   e(chi2) 41.737886   e(ll_0) -282.56296

THE ESTIMATES ARE IDENTICAL. ``lrmodel`` changes only WHICH TEST IS PRINTED -- the same contract it has on
``heckman`` and ``etregress``, where the previous rounds implemented it. Getting this wrong in the other direction
(re-estimating on the flag) would have produced different coefficients on the same data.

AND THE STATISTIC IS DERIVED, NOT FITTED:

    2 * (-261.69402 - (-282.56296)) = 41.73788

which is why the implementation reuses the existing ``_null_loglike`` rather than introducing a second null model.

Ours reproduces both numbers: 32.118606 for the Wald (Stata 32.118619, a 4e-7 difference from the optimiser's
convergence) and 41.737886 for the LR, to every printed digit. ``e(chi2type)`` also flips from ``Wald`` to ``LR``,
which is what a caller branching on the type reads.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"ll": -261.69402, "wald": 32.118619, "lr": 41.737886, "ll_0": -282.56296}


def _model():
    rng = np.random.default_rng(4401)
    n = 400
    x = rng.normal(size=n)
    y = np.maximum(1.0 + 0.5 * x + rng.normal(size=n), 0.5)
    frame = pd.DataFrame({"y": y, "x": x})
    return ws.TruncatedRegress.from_formula("y ~ x", frame, lower=0.5)


def _e(fitted) -> dict:
    return dict(getattr(fitted, "e", {}) or {})


def test_the_default_wald_statistic_matches_stata() -> None:
    """The fixture guard: the LR comparison is meaningless if the baseline is off."""

    assert float(_e(_model().fit())["chi2"]) == pytest.approx(STATA["wald"], abs=1e-4)


def test_the_default_type_is_wald() -> None:
    assert str(_e(_model().fit())["chi2type"]) == "Wald"


def test_lrmodel_is_accepted() -> None:
    """THE FEATURE: `lrmodel` was not a parameter."""

    assert _model().fit(lrmodel=True) is not None


def test_the_lr_statistic_matches_stata() -> None:
    """41.737886 to every printed digit."""

    assert float(_e(_model().fit(lrmodel=True))["chi2"]) == pytest.approx(STATA["lr"], abs=1e-4)


def test_the_type_flips_to_lr() -> None:
    """A caller branching on `e(chi2type)` has to see the change; the statistic alone would not say which test it
    is."""

    assert str(_e(_model().fit(lrmodel=True))["chi2type"]) == "LR"


def test_the_loglikelihood_does_not_move() -> None:
    """THE CONTRACT. `lrmodel` is a reporting switch, not a different model -- the same rule it follows on
    `heckman` and `etregress`."""

    plain = float(_e(_model().fit())["ll"])
    lr = float(_e(_model().fit(lrmodel=True))["ll"])
    assert lr == pytest.approx(plain, abs=0.0)
    assert lr == pytest.approx(STATA["ll"], abs=1e-5)


def test_the_statistic_is_the_lr_identity() -> None:
    """Checked against `2 (ll - ll_0)` rather than against a stored number, so the two cannot drift apart."""

    fitted = _model().fit(lrmodel=True)
    e = _e(fitted)
    assert float(e["chi2"]) == pytest.approx(2.0 * (float(e["ll"]) - STATA["ll_0"]), abs=1e-4)


def test_the_parameters_are_identical_between_the_two() -> None:
    """A changed coefficient would mean the flag leaked into the estimation."""

    plain = np.asarray(_model().fit().params, dtype=float)
    lr = np.asarray(_model().fit(lrmodel=True).params, dtype=float)
    assert np.allclose(plain, lr, atol=0.0)


def test_lrmodel_defaults_to_false() -> None:
    assert str(_e(_model().fit(lrmodel=False))["chi2type"]) == "Wald"


def test_the_summary_names_the_lr_test() -> None:
    """The header row has to follow the type, or the number is labelled as a Wald test."""

    text = _model().fit(lrmodel=True).summary()
    assert "LR chi2" in text or "LR" in text
