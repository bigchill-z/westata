"""``zinb ..., zip``: likelihood-ratio test of the ZINB fit against a zero-inflated POISSON fit.

``zinb.sthlp:180-181`` -- "requests that a likelihood-ratio test comparing the ZINB model with the
zero-inflated Poisson model be included in the output". ``zinb.ado:310-319`` implements it by refitting
``zip ... inflate(...)`` on the same variables and keeping that ``e(ll)`` as ``e(ll_cp)``.

MEASURED on StataNow 19.5 (400 rows)::

    e(ll)    = -506.50129      (the ZINB fit)
    e(ll_cp) = -506.74433      (the ZIP fit)
    LR       = 2*(ll_zinb - ll_zip) = 0.48608
    printed  = "chibar2(01) = 0.49   Pr>=chibar2 = 0.2428"

THE ``(01)`` IS THE WHOLE TRAP. ``alpha = 0`` is on the BOUNDARY of the parameter space, so this is a
mixed chi-square and the tail is HALF the ordinary chi-square(1) one:

    ordinary tail 0.485678 / 2 = 0.242839

Reporting the ordinary tail doubles the p-value, and the result still looks like a perfectly ordinary
test. That is why the halving is asserted against Stata's published 0.2428 rather than left implicit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_LL_ZINB = -506.50129
STATA_LL_ZIP = -506.74433
STATA_STATISTIC = 0.48608
STATA_PVALUE = 0.2428


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    probability = 1.0 / (1.0 + np.exp(-(-0.5 + 0.4 * x1)))
    y = np.where(
        rng.uniform(size=n) < probability, 0, rng.poisson(mean)
    ).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def zip_test_result():
    return ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit(zip=True)


def test_the_zinb_log_likelihood_matches_stata(zip_test_result) -> None:
    assert float(zip_test_result.llf) == pytest.approx(STATA_LL_ZINB, rel=1e-7)


def test_the_comparison_log_likelihood_matches_stata(zip_test_result) -> None:
    """`e(ll_cp)` is the ZIP fit's log-likelihood, which Stata stores under exactly that name."""

    assert float(zip_test_result.zip_ll) == pytest.approx(STATA_LL_ZIP, rel=1e-7)
    assert float(zip_test_result.e["ll_cp"]) == pytest.approx(STATA_LL_ZIP, rel=1e-7)


def test_the_statistic_matches_stata(zip_test_result) -> None:
    assert float(zip_test_result.zip_statistic) == pytest.approx(
        STATA_STATISTIC, rel=1e-4
    )


def test_the_p_value_is_the_halved_boundary_tail(zip_test_result) -> None:
    """THE ASSERTION THAT MATTERS: `chibar2(01)` halves the ordinary chi-square(1) tail."""

    from scipy.stats import chi2

    statistic = float(zip_test_result.zip_statistic)
    ordinary = float(chi2.sf(statistic, 1))
    assert float(zip_test_result.zip_pvalue) == pytest.approx(ordinary / 2.0, rel=1e-12)
    assert float(zip_test_result.zip_pvalue) == pytest.approx(STATA_PVALUE, rel=1e-3)


def test_the_test_is_not_attached_unless_requested() -> None:
    """A guard: if `zip` were always computed the plain fit would carry the attributes too."""

    result = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit()
    assert not hasattr(result, "zip_statistic")


def test_the_statistic_is_twice_the_log_likelihood_difference(zip_test_result) -> None:
    """Pins the direction: ZINB nests ZIP, so its log-likelihood must be the LARGER one."""

    difference = float(zip_test_result.llf) - float(zip_test_result.zip_ll)
    assert difference > 0.0
    assert float(zip_test_result.zip_statistic) == pytest.approx(
        2.0 * difference, rel=1e-12
    )


def test_the_comparison_fit_uses_the_same_inflation_equation() -> None:
    """`zinb.ado:311-318` passes `inflate(\\`inflt')`, i.e. the SAME inflation variables.

    A comparison fit with a different inflation equation would produce a different `ll_cp` while still
    looking like a valid LR test.
    """

    result = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit(zip=True)
    separate_zip = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit()
    assert float(result.zip_ll) == pytest.approx(float(separate_zip.llf), rel=1e-12)


def test_zip_on_the_poisson_model_is_not_meaningful() -> None:
    """`zip` belongs to `zinb`; on `zip` itself there is nothing to nest, so Stata has no such option.

    Asserted as absence rather than a refusal message, so the option cannot silently appear on the
    wrong model later.
    """

    model = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    )
    result = model.fit()
    assert not hasattr(result, "zip_statistic")
