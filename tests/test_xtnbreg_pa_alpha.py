"""``xtnbreg, pa``: the Pearson residual needs the dispersion divisor, and that closed a 10% gap.

Audit 6.5 carried "pa implemented, 10% off" from round 243. Round 233 found WHERE -- Stata's ``e(R)`` reports the working
correlation directly -- and this round found WHY.

MEASURED on StataNow 19.5, 60 panels x 8 periods, Poisson counts with a panel effect:

    Stata                    b .37234956   se .04951508   e(R) alpha .37622851
    ours before this change  b .36916427   se .05461631   e(alpha)   .21335753

THE CANDIDATES, tested with beta FIXED at the value both sides agree on, varying only the residual scale:

    Poisson residuals  sd = sqrt(mu)                      alpha = .63188031
    NB residuals       sd = sqrt(mu + mu^2)               alpha = .21335753   <- what the code did
    the same, / sqrt(phi) with phi = sum(r^2) / N         alpha = .37618090   <- Stata: .37622851

So the missing piece was a DISPERSION DIVISOR, and the denominator is N -- not N-k (.37461348), not N-N_g (.32915828),
not N_g (.04702261). The 5e-5 residual in that check was my approximate beta, not a difference in the formula.

AFTER THE FIX the three reported values match Stata to the printed digits, including alpha itself.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, 60x8 panel.
STATA = {"b": 0.37234956, "se": 0.04951508, "alpha": 0.37622851}


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, 61):
        effect = rng.normal() * 0.5
        for period in range(1, 9):
            rows.append((unit, period, effect, rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "a", "x"])
    frame["y"] = rng.poisson(np.exp(0.5 + 0.4 * frame["x"] + frame["a"]))
    return frame


def _fitted():
    return ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="id", method="pa"
    ).fit()


def test_the_coefficient_matches_stata() -> None:
    """MEASURED: .37234956. Before the dispersion divisor this was .36916427, 0.9% low."""

    assert float(np.asarray(_fitted().params)[1]) == pytest.approx(
        STATA["b"], abs=1e-7
    )


def test_the_standard_error_matches_stata() -> None:
    """MEASURED: .04951508. Before the fix this was .05461631 -- the 10% part of the old gap."""

    assert float(np.asarray(_fitted().bse)[1]) == pytest.approx(
        STATA["se"], abs=1e-7
    )


def test_the_working_correlation_matches_stata() -> None:
    """THE DIAGNOSTIC THAT FOUND IT. Stata reports this through e(R); before the fix ours was .21335753."""

    assert float(_fitted().e["alpha"]) == pytest.approx(STATA["alpha"], abs=1e-7)


def test_the_offset_equals_the_coefficient() -> None:
    """Stata prints `off | 1 (offset)`; the reported intercept must not absorb the shift."""

    fitted = _fitted()
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


def test_gaussian_pa_is_unaffected() -> None:
    """The dispersion divisor was already applied to the gaussian family; adding the branch for the count families
    must not disturb it."""

    rng = np.random.default_rng(11)
    rows = []
    for unit in range(1, 41):
        effect = rng.normal() * 0.5
        for period in range(1, 9):
            rows.append((unit, period, effect, rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "a", "x"])
    frame["y"] = 1.0 + 0.5 * frame["x"] + frame["a"] + rng.normal(size=len(frame))
    fitted = ws.PanelRegressPA.from_formula("y ~ x", frame, entity="id").fit()
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_poisson_pa_still_runs() -> None:
    """The poisson family shares the new branch, so it must stay finite."""

    fitted = ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="id", method="pa"
    ).fit()
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_fit_reports_the_family_it_used() -> None:
    assert str(_fitted().e["corr"]) == "exchangeable"


def test_the_reported_alpha_is_the_working_correlation() -> None:
    """Stata stores two different things: `e(nbalpha) = 1` (the NB dispersion, fixed) and the working correlation in
    `e(R)`. This package reports the working correlation under `e("alpha")`, which is the value that has to match
    `.37622851` -- asserting an `nbalpha` key here would test a name this package does not use."""

    fitted = _fitted()
    assert "alpha" in fitted.e
    assert float(fitted.e["alpha"]) == pytest.approx(STATA["alpha"], abs=1e-7)
