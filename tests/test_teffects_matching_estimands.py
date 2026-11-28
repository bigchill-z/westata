"""``teffects psmatch`` / ``teffects nnmatch``: the ATE and the ATET are DIFFERENT numbers.

Both matching estimators looped over the TREATED observations only, so the quantity they computed
was the ATET -- but it was stored in a field named ``ate`` and docstrings called it the "ATET ... as
``teffects psmatch ..., atet``". Stata's DEFAULT is the ATE, so the package reported a number Stata
prints under a different name and with a different value.

MEASURED on StataNow 19.5 (400 rows, 151 treated), 1 covariate for psmatch and 2 for nnmatch::

    teffects psmatch (y) (tr x1)          ATE  2.16854318     ATET 2.07016393
    teffects nnmatch (y x1 x2) (tr)       ATE  2.10671263     ATET 2.12275267

The package reproduced the ATET exactly in both cases (2.0701639306969124 and the matching nnmatch
value), which is what makes this a LABELLING defect rather than an arithmetic one: the match itself
was right, only the estimand it was called was wrong.

Both numbers are now computed and both are stored on the result; ``estimand`` (Stata's ``ate``
default, or ``atet`` for its ``atet`` option) selects which one lands in ``ate``, i.e. in the value
the result renders as the reported estimate.

NOTE ON STANDARD ERRORS: ``se`` remains NaN for both. The variance is not in ``teffects.ado`` at all
-- that file is 83 lines with zero occurrences of influence/variance/psi/robust/score -- so it lives
in Stata's builtin GMM machinery. That is recorded rather than guessed at.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws

#: StataNow 19.5, one covariate.
STATA_PSMATCH_ATE = 2.16854318
STATA_PSMATCH_ATET = 2.07016393

#: StataNow 19.5, two covariates (nnmatch needs a non-singular covariance).
STATA_NNMATCH_ATE = 2.10671263
STATA_NNMATCH_ATET = 2.12275267


def _one_covariate():
    rng = np.random.default_rng(811)
    n = 400
    x1 = rng.normal(size=n)
    treated = (
        rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1)))
    ).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + rng.normal(size=n)
    return y, treated, x1.reshape(-1, 1)


def _two_covariates():
    rng = np.random.default_rng(811)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    treated = (
        rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    ).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return y, treated, np.column_stack([x1, x2])


# ------------------------------------------------------------------ psmatch
def test_psmatch_default_estimand_is_the_ate() -> None:
    """Stata's bare ``teffects psmatch`` reports the ATE, not the ATET."""

    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x)
    assert result.estimand == "ate"
    assert result.ate == pytest.approx(STATA_PSMATCH_ATE, abs=1e-7)


def test_psmatch_atet_matches_stata() -> None:
    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x, estimand="atet")
    assert result.ate == pytest.approx(STATA_PSMATCH_ATET, abs=1e-7)


def test_psmatch_stores_both_estimands() -> None:
    """One fit yields both numbers, so a caller never has to refit to compare them."""

    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x)
    assert result.ate == pytest.approx(STATA_PSMATCH_ATE, abs=1e-7)
    assert result.atet == pytest.approx(STATA_PSMATCH_ATET, abs=1e-7)


def test_psmatch_the_two_estimands_really_differ() -> None:
    """A guard: if the ATE path silently returned the ATET they would coincide."""

    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x)
    assert abs(result.ate - result.atet) > 1e-2


# ------------------------------------------------------------------ nnmatch
def test_nnmatch_default_estimand_is_the_ate() -> None:
    y, treated, x = _two_covariates()
    result = ws.treatment_effects_nnmatch(y, treated, x)
    assert result.estimand == "ate"
    assert result.ate == pytest.approx(STATA_NNMATCH_ATE, abs=1e-7)


def test_nnmatch_atet_matches_stata() -> None:
    y, treated, x = _two_covariates()
    result = ws.treatment_effects_nnmatch(y, treated, x, estimand="atet")
    assert result.ate == pytest.approx(STATA_NNMATCH_ATET, abs=1e-7)


def test_nnmatch_stores_both_estimands() -> None:
    y, treated, x = _two_covariates()
    result = ws.treatment_effects_nnmatch(y, treated, x)
    assert result.ate == pytest.approx(STATA_NNMATCH_ATE, abs=1e-7)
    assert result.atet == pytest.approx(STATA_NNMATCH_ATET, abs=1e-7)


def test_nnmatch_the_two_estimands_really_differ() -> None:
    y, treated, x = _two_covariates()
    result = ws.treatment_effects_nnmatch(y, treated, x)
    assert abs(result.ate - result.atet) > 1e-2


# ------------------------------------------------------------------ shared contract
@pytest.mark.parametrize("estimand", ["ate", "atet"])
def test_the_selected_estimand_is_what_statistic_reports(estimand: str) -> None:
    """``statistic`` is Stata's name for the printed point estimate."""

    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x, estimand=estimand)
    assert result.statistic == pytest.approx(result.ate)


def test_the_estimand_is_recorded_on_the_result() -> None:
    y, treated, x = _one_covariate()
    assert ws.treatment_effects_psmatch(y, treated, x).estimand == "ate"
    assert (
        ws.treatment_effects_psmatch(y, treated, x, estimand="atet").estimand == "atet"
    )


def test_the_ra_estimator_reports_both_estimands_already() -> None:
    """``teffects ra`` had separate ``ate``/``atet`` fields from the start -- measured agreement.

    StataNow 19.5 on this fixture: ATE 2.18989884, ATET 2.18588391.
    """

    rng = np.random.default_rng(811)
    n = 400
    x1 = rng.normal(size=n)
    treated = (
        rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1)))
    ).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + rng.normal(size=n)
    result = ws.treatment_effects_ra(y, treated, x1.reshape(-1, 1))
    assert result.ate == pytest.approx(2.18989884, abs=1e-7)
    assert result.atet == pytest.approx(2.18588391, abs=1e-7)


def test_the_standard_error_is_reported_but_unverified() -> None:
    """THE OLD FORM ASSERTED NaN HERE, and it has been updated because the code moved on.

    The historical reasoning was that the variance lives in Stata's builtin GMM rather than in teffects.ado (83 lines with
    zero occurrences of influence/variance/psi/robust/score), so there was nothing to reproduce. A variance has since been
    implemented for psmatch, so ``se`` is now finite on this fixture.

    WHAT IS STILL TRUE, and is what this test now pins: the number is REPORTED, not VERIFIED. ``variance_matches_stata``
    remains False and the interval stays nan. Conflating "has a value" with "has been checked" is precisely the defect this
    suite exists to catch, so the assertion keeps both halves.
    """

    y, treated, x = _one_covariate()
    result = ws.treatment_effects_psmatch(y, treated, x)
    assert np.isfinite(float(result.se)) and float(result.se) > 0.0
    assert getattr(result, "variance_matches_stata", False) is False
