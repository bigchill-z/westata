"""``etregress, hazard()``: the treatment equation's hazard variable.

Audit 5.13 listed `hazard()` as missing. It works now.

`etregress.sthlp`, Reporting: "hazard(newvar) -- create newvar containing hazard from treatment equation".

MEASURED on StataNow 19.5 (400 rows, t = 1[.6 + .7 z + noise > 0]):

    etregress y x, treat(t = z) hazard(haz)
    summarize haz

        Variable |  Obs     Mean    Std. dev.      Min       Max
             haz |  400  1.38e-12   .7165317  -1.827347  1.646204

Ours reproduces the standard deviation, minimum and maximum exactly, and the mean to the same order of
magnitude (1.842e-09 against 1.38e-12 -- both floating-point residue around zero, which is what the formula
gives and not something to be chased).

THE FORMULA: the inverse Mills ratio at each observation's treatment index, signed by the branch,

    haz_i =  phi(eta_i) / Phi(eta_i)     when t_i = 1
    haz_i = -phi(eta_i) / Phi(-eta_i)    when t_i = 0

THE PART THAT WAS ALMOST WRONG. `eta` must come from a STAND-ALONE PROBIT of the treatment equation, not from
the joint `etregress` fit. Using the joint coefficients produced sd .7163792 and min -1.825063 -- the right
shape, wrong in the third decimal -- because the two coefficient vectors differ slightly. Refitting the probit is
what reproduces Stata, and the difference is large enough to notice only because the extremes were checked, not
just the mean.

NO CENTRING IS APPLIED. Stata's mean is not exactly zero, and forcing it would be inventing a transformation the
reference does not perform.

THE VARIABLE IS A DIAGNOSTIC: it enters no estimate. It is exposed in `e()["hazard"]` rather than written into the
caller's DataFrame, because this package does not own that frame.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.limited import _treatment_hazard

STATA = {"sd": 0.7165317, "min": -1.827347, "max": 1.646204}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    treated = ((0.6 + 0.7 * z + rng.normal(size=n)) > 0).astype(float)
    y = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z, "t": treated})


def _fit(**kwargs):
    return ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _frame()).fit(**kwargs)


def _hazard(fitted):
    return np.asarray((getattr(fitted, "e", {}) or {}).get("hazard"), dtype=float)


def test_the_helper_reproduces_stata() -> None:
    """THE MEASUREMENT CHECK, on the design directly: sd, min and max to every printed digit."""

    frame = _frame()
    design = np.column_stack([np.ones(len(frame)), frame["z"].to_numpy(float)])
    produced = _treatment_hazard(design, frame["t"].to_numpy(float))
    assert float(produced.std(ddof=1)) == pytest.approx(STATA["sd"], abs=1e-6)
    assert float(produced.min()) == pytest.approx(STATA["min"], abs=1e-6)
    assert float(produced.max()) == pytest.approx(STATA["max"], abs=1e-6)


def test_the_option_is_accepted() -> None:
    """THE FEATURE: `hazard` was not a parameter before."""

    assert _fit(hazard=True) is not None


def test_the_hazard_is_exposed_under_that_key() -> None:
    """An inert flag would leave `e()` without it -- which is the check that separates an implementation from an
    accepted option."""

    assert "hazard" in (getattr(_fit(hazard=True), "e", {}) or {})


def test_the_two_step_values_match_stata() -> None:
    produced = _hazard(_fit(hazard=True))
    assert float(produced.std(ddof=1)) == pytest.approx(STATA["sd"], abs=1e-6)
    assert float(produced.min()) == pytest.approx(STATA["min"], abs=1e-6)
    assert float(produced.max()) == pytest.approx(STATA["max"], abs=1e-6)


def test_the_ml_values_match_stata_too() -> None:
    """The ML branch returns BEFORE the shared tail, so a tail-only wiring would miss this exit entirely."""

    produced = _hazard(_fit(method="ml", hazard=True))
    assert float(produced.std(ddof=1)) == pytest.approx(STATA["sd"], abs=1e-6)
    assert float(produced.min()) == pytest.approx(STATA["min"], abs=1e-6)


def test_the_mean_is_near_zero_without_being_forced_to_it() -> None:
    """Stata's mean is 1.38e-12, i.e. floating-point residue. Centring would be inventing a transformation the
    reference does not perform, so the test checks the magnitude and NOT an exact zero."""

    produced = _hazard(_fit(hazard=True))
    assert abs(float(produced.mean())) < 1e-6


def test_the_sign_follows_the_branch() -> None:
    """The treated rows get the positive Mills ratio and the untreated ones the negative one -- the property that
    makes the variable a hazard rather than a plain ratio. Asserted structurally on the two branches."""

    frame = _frame()
    design = np.column_stack([np.ones(len(frame)), frame["z"].to_numpy(float)])
    treated = frame["t"].to_numpy(float)
    produced = _treatment_hazard(design, treated)
    assert np.all(produced[treated > 0] > 0.0)
    assert np.all(produced[treated <= 0] < 0.0)


def test_without_the_option_no_hazard_key_appears() -> None:
    assert "hazard" not in (getattr(_fit(), "e", {}) or {})


def test_the_option_does_not_change_the_estimates() -> None:
    """`hazard()` is reporting only -- the coefficients must be identical either way."""

    plain = np.asarray(_fit().params, dtype=float)
    with_hazard = np.asarray(_fit(hazard=True).params, dtype=float)
    np.testing.assert_allclose(with_hazard, plain, rtol=1e-12)
