"""``sureg ..., isure``: iterate the Sigma -> beta step to convergence, and report ``e(method)``.

``sureg.sthlp:162-166``: "``isure`` specifies that ``sureg`` iterate over the estimated disturbance
covariance matrix and parameter estimates until the parameter estimates converge. Under seemingly
unrelated regression, this iteration converges to the maximum likelihood results. If this option is not
specified, ``sureg`` produces two-step estimates."

``sureg.sthlp:316`` records ``e(method)`` as ``sure`` or ``isure``.

WHY THE LABEL IS THE TEST'S BACKBONE: MEASURED on StataNow 19.5, on a 200-row fixture with independent
errors AND on one with strongly cross-correlated errors, the coefficients came out IDENTICAL with and
without ``isure`` -- the iteration converges immediately at these sizes. So a test asserting only
"``iterate=True`` runs" would pass even if the loop did nothing. ``e(method)`` is the observable that
distinguishes the two, and the coefficients are asserted to match Stata in both modes.

The earlier implementation raised ``UnsupportedError`` for ``iterate=True``, with a stated reason ("needs a
convergence criterion Stata does not document precisely"). Stata does document the criterion as "until the
parameter estimates converge", and the option is a genuine, if often behaviourally invisible, feature.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, equation order (y1: x1, x2, _cons; y2: x1, x2, _cons).
STATA_B = [
    0.5622523796,
    -0.2185391073,
    0.9950411335,
    -0.4759760786,
    0.5762673609,
    2.0407219397,
]
#: The strongly cross-correlated fixture, for the second dataset.
STATA_B_CORRELATED = [
    0.28860603,
    -0.18466510,
    0.99218941,
    -0.77877398,
    0.82614646,
    1.98434056,
]


def _frame(seed: int = 7701, correlated: bool = False) -> pd.DataFrame:
    # THE CORRELATED FIXTURE MUST USE THE SEED THE STATIC REFERENCE VALUES WERE CAPTURED WITH.
    # Writing it with the default seed produced a different dataset whose coefficients matched neither
    # Stata column -- and both of our modes still agreed with each other, which is exactly the shape of
    # a wrong-fixture failure rather than an implementation one.
    if correlated:
        seed = 8802
    rng = np.random.default_rng(seed)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    if correlated:
        common = rng.normal(size=n) * 2.0
        y1 = 1.0 + 0.5 * x1 - 0.3 * x2 + common + rng.normal(size=n) * 0.3
        y2 = 2.0 - 0.4 * x1 + 0.6 * x2 + common * 1.5 + rng.normal(size=n) * 0.3
    else:
        y1 = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
        y2 = 2.0 - 0.4 * x1 + 0.6 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2})


def _fit(frame: pd.DataFrame, iterate: bool):
    return ws.Sureg.from_formula(
        ["y1 ~ x1 + x2", "y2 ~ x1 + x2"], frame
    ).fit(iterate=iterate)


def test_isure_no_longer_raises() -> None:
    """THE REGRESSION: `iterate=True` used to raise UnsupportedError."""

    result = _fit(_frame(), True)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


@pytest.mark.parametrize("iterate", [False, True])
def test_the_coefficients_match_stata_in_both_modes(iterate: bool) -> None:
    result = _fit(_frame(), iterate)
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_B, rtol=1e-8
    )


def test_the_method_label_reports_which_estimator_ran() -> None:
    """THE ASSERTION THAT MAKES THE OPTION OBSERVABLE. Without it, a no-op loop would pass."""

    assert str(_fit(_frame(), False).e["method"]) == "sure"
    assert str(_fit(_frame(), True).e["method"]) == "isure"


def test_convergence_leaves_the_coefficients_where_stata_leaves_them() -> None:
    """On these fixtures the iteration converges immediately, so both modes agree -- which is what
    Stata reports too. Asserting they agree keeps a future change to the loop from silently moving
    the two-step answer as well."""

    plain = np.asarray(_fit(_frame(), False).params, dtype=float)
    iterated = np.asarray(_fit(_frame(), True).params, dtype=float)
    np.testing.assert_allclose(iterated, plain, rtol=1e-12)


def test_isure_also_matches_on_strongly_correlated_errors() -> None:
    """The case most likely to need extra passes. Stata still reports the same coefficients here."""

    result = _fit(_frame(correlated=True), True)
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_B_CORRELATED, rtol=1e-6
    )
    assert str(result.e["method"]) == "isure"


def test_the_standard_errors_stay_finite_under_iteration() -> None:
    result = _fit(_frame(), True)
    covariance = np.asarray(result.cov_params(), dtype=float)
    assert covariance.shape == (6, 6)
    assert np.all(np.isfinite(covariance))
    assert np.all(np.diag(covariance) > 0.0)
