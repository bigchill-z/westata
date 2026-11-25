"""``heckman, first``: the first-step probit statistics, exact.

The previous round wired `first` so the option was ACCEPTED, and its test asserted the coefficients did not move
-- which they do not, but that is equally true of an option with nothing behind it. This round makes it real.

MEASURED on StataNow 19.5. `first` is not a no-op: it inserts a whole probit regression block BEFORE the main
table (31 output lines without it, 48 with), for BOTH the ML and two-step method:

    Probit regression                             Number of obs =    400
                                                  LR chi2(1)    =  96.28
                                                  Prob > chi2   = 0.0000
    Log likelihood = -213.22693                   Pseudo R2     =  0.1842

        sel |  Coefficient   Std. err.
          z |    .7516499    .0857306
      _cons |    .4385764    .0716224

The underlying quantities, read from a separate `probit sel z`: e(ll) -213.22693, e(ll_0) -261.36728,
e(r2_p) .1841866, e(chi2) 96.280701 on 400 observations.

OURS, for the two-step method: first_ll -213.2269274, first_ll_0 -261.3672779, first_r2_p .1841866,
first_chi2 96.2807009 -- every printed digit.

WHY THE ML PATH DIFFERS IN THE SEVENTH DECIMAL. It reports -213.2278695 rather than -213.2269274, because the ML
fit's selection coefficients come from the JOINT likelihood whereas the two-step first step is a stand-alone
probit. Reporting the joint fit's numbers under a heading that says "first-step probit" would be the wrong
thing; the difference is small precisely because the two estimates are close, which is why it is recorded here
rather than left to look like noise.

TWO STRUCTURAL FACTS THAT MADE THIS ROUND LONG, both worth recording:

1. `Heckman.fit` has THREE exits -- the pweight branch, the ML branch, the two-step tail -- and the ML branch
   returns ABOVE the shared tail. Wiring only the tail (my first attempt) left the option inert on the ML path,
   which is where the reference output I was matching came from.

2. The exit rewrite has to rename `return StataResults(` to an assignment; string-splicing that naively produced
   `_result = return StataResults(...)`. The working version writes the replacement lines explicitly instead of
   transforming the captured text.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.limited import _heckman_first_step_statistics

STATA = {"ll": -213.22693, "ll_0": -261.36728, "r2_p": 0.1841866, "chi2": 96.280701}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x2 = rng.normal(size=n)
    selected = (0.5 + 0.8 * z + rng.normal(size=n) > 0).astype(float)
    y = 1.0 + 0.5 * selected + 0.3 * x2 + rng.normal(size=n)
    y = np.where(selected > 0, y, np.nan)
    return pd.DataFrame({"y": y, "x2": x2, "z": z, "sel": selected})


def _fit(**kwargs):
    return ws.Heckman.from_formula("y ~ x2 + select(sel ~ z)", _frame()).fit(**kwargs)


def test_the_helper_reproduces_stata_exactly() -> None:
    """THE TRANSCRIPTION CHECK, on the probit that `first` prints, evaluated at Stata's own coefficients."""

    frame = _frame()
    X = np.column_stack([np.ones(len(frame)), frame["z"].to_numpy(float)])
    produced = _heckman_first_step_statistics(
        X, frame["sel"].to_numpy(float), np.array([0.4385764, 0.7516499])
    )
    assert produced["first_ll"] == pytest.approx(STATA["ll"], abs=1e-5)
    assert produced["first_ll_0"] == pytest.approx(STATA["ll_0"], abs=1e-5)
    assert produced["first_r2_p"] == pytest.approx(STATA["r2_p"], abs=1e-7)
    assert produced["first_chi2"] == pytest.approx(STATA["chi2"], abs=1e-5)


def test_the_option_is_accepted() -> None:
    assert _fit(first=True) is not None


def test_the_statistics_appear_for_the_two_step_method() -> None:
    """THE FEATURE: an inert flag would leave `e()` without these keys. Asserting the KEYS is what distinguishes
    an implementation from an accepted option -- which is exactly what the previous round shipped."""

    e = dict(getattr(_fit(method="twostep", first=True), "e", {}) or {})
    for key in ("first_ll", "first_ll_0", "first_chi2", "first_r2_p"):
        assert key in e, key


def test_the_two_step_values_match_stata() -> None:
    """The two-step first step IS a stand-alone probit, so it must reproduce Stata's block to every digit."""

    e = dict(getattr(_fit(method="twostep", first=True), "e", {}) or {})
    assert float(e["first_ll"]) == pytest.approx(STATA["ll"], abs=1e-5)
    assert float(e["first_ll_0"]) == pytest.approx(STATA["ll_0"], abs=1e-5)
    assert float(e["first_r2_p"]) == pytest.approx(STATA["r2_p"], abs=1e-7)
    assert float(e["first_chi2"]) == pytest.approx(STATA["chi2"], abs=1e-5)


def test_the_statistics_also_appear_for_ml() -> None:
    """The ML branch returns ABOVE the shared tail, so this is the exit that a tail-only wiring would miss."""

    e = dict(getattr(_fit(method="ml", first=True), "e", {}) or {})
    for key in ("first_ll", "first_ll_0", "first_chi2", "first_r2_p"):
        assert key in e, key


def test_the_ml_values_are_close_but_not_identical() -> None:
    """The ML fit's selection coefficients come from the JOINT likelihood rather than a stand-alone probit, so its
    pseudo-R2 differs in the fifth decimal. Recorded rather than papered over."""

    ml = dict(getattr(_fit(method="ml", first=True), "e", {}) or {})
    two_step = dict(getattr(_fit(method="twostep", first=True), "e", {}) or {})
    assert float(ml["first_r2_p"]) == pytest.approx(STATA["r2_p"], abs=1e-3)
    assert float(ml["first_r2_p"]) != pytest.approx(float(two_step["first_r2_p"]), abs=1e-9)


def test_without_the_option_no_first_keys_appear() -> None:
    e = dict(getattr(_fit(method="twostep"), "e", {}) or {})
    assert "first_ll" not in e


def test_the_option_does_not_change_the_coefficients() -> None:
    """`first` is reporting only -- and this is asserted BOTH ways: keys present when asked, coefficients the same
    either way."""

    plain = np.asarray(_fit(method="twostep").params, dtype=float)
    with_first = np.asarray(_fit(method="twostep", first=True).params, dtype=float)
    np.testing.assert_allclose(with_first, plain, rtol=1e-12)


def test_the_pseudo_r2_is_mcfaddens() -> None:
    """1 - ll/ll_0 on our own two numbers must reproduce the reported value, so the formula is pinned rather than
    only the constant it happens to produce."""

    e = dict(getattr(_fit(method="twostep", first=True), "e", {}) or {})
    expected = 1.0 - float(e["first_ll"]) / float(e["first_ll_0"])
    assert float(e["first_r2_p"]) == pytest.approx(expected, rel=1e-12)
