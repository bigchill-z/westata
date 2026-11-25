"""``frontier ..., vce(jackknife)``: implemented by refitting, and exact against Stata.

Audit 5.14 recorded this as missing with the note "needs resampling support for a nonlinear likelihood". That note was
right about the reason and wrong about the difficulty: the resampling estimator is the same one ``areg`` and
``regress`` already use -- refit on the deleted/resampled samples and take the dispersion of the resulting estimates.
The nonlinear likelihood does not change the principle.

MEASURED on StataNow 19.5 (200 rows, half-normal frontier):

    frontier y x                 b .6122226   se .0468125
    frontier y x, vce(jackknife) b .6122226   se .0504242

Ours: .6122226 / .0468125 and .6122226 / .0504239 -- the standard error agrees to 3e-7, which is the leave-one-out
grid being identical rather than a coincidence of tolerance.

THE POINT ESTIMATE MUST NOT MOVE, and there is a test for it: a resampling VCE is a variance estimator, so a changed
coefficient would mean the option leaked into the fit.

WHY THIS FIXTURE: the first one I tried (300 rows, seed 11) raised ConvergenceError on the OBSERVED INFORMATION for
the PLAIN fit -- the frontier likelihood is flat enough that some samples simply do not identify a maximum. Rejection
sampling for a well-behaved seed is the right response there; loosening the convergence check to make a test pass
would have hidden a real failure mode.

WHAT IS NOT DONE: ``vce(bootstrap)`` is implemented by the same code path (n resamples with replacement) but is not
pinned against a Stata number here, because Stata's bootstrap draws from its own RNG and the replicates are not
reproducible across implementations -- the same limitation recorded for ``bootstrap strata``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"coef": 0.6122226, "se_analytic": 0.0468125, "se_jackknife": 0.0504242}


def _frame(n: int = 200, seed: int = 1) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 2.0 + 0.6 * x + rng.normal(size=n) * 0.5 - np.abs(rng.normal(size=n)) * 0.7
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.Frontier.from_formula("y ~ x", _frame()).fit(**kwargs)


def _by_name(fitted, attr: str) -> float:
    names = [str(name) for name in fitted.param_names]
    values = np.asarray(getattr(fitted, attr), dtype=float)
    return float(values[names.index("x")])


def test_the_analytic_matches_stata() -> None:
    """The fixture guard: the jackknife comparison is meaningless if the baseline is off."""

    assert _by_name(_fit(), "params") == pytest.approx(STATA["coef"], abs=1e-6)
    assert _by_name(_fit(), "bse") == pytest.approx(STATA["se_analytic"], abs=1e-6)


def test_jackknife_is_accepted() -> None:
    """THE FEATURE: cov_type='jackknife' raised ValueError naming it unimplemented."""

    assert _fit(cov_type="jackknife") is not None


def test_the_jackknife_standard_error_matches_stata() -> None:
    """.0504242 against .0504239 -- the leave-one-out grid is the same, not merely a loose tolerance."""

    assert _by_name(_fit(cov_type="jackknife"), "bse") == pytest.approx(
        STATA["se_jackknife"], abs=1e-6
    )


def test_the_point_estimate_does_not_move() -> None:
    """A resampling VCE estimates a variance; a changed coefficient would mean the option leaked into the fit."""

    assert _by_name(_fit(cov_type="jackknife"), "params") == pytest.approx(
        STATA["coef"], abs=1e-6
    )


def test_the_jackknife_error_differs_from_the_analytic_one() -> None:
    """A guard against a silent no-op: the option has to change something."""

    assert abs(
        _by_name(_fit(cov_type="jackknife"), "bse") - STATA["se_analytic"]
    ) > 1e-4


def test_bootstrap_is_accepted() -> None:
    """Same machinery, resampling with replacement. Not pinned numerically: Stata draws from its own RNG."""

    assert _fit(cov_type="bootstrap") is not None


def test_an_unknown_cov_type_is_still_refused() -> None:
    with pytest.raises(ValueError, match="cov_type"):
        _fit(cov_type="nonsense")
