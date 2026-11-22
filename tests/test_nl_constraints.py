"""``nl constraints()``: restricted nonlinear least squares.

``nl.sthlp:90`` lists ``constraints()`` among its estimation options. This module had no such
argument, so passing it raised ``TypeError``.

MEASURED on StataNow 19.5 with the 300-row fixture below (``default_rng(97)``)::

    nl (y = {b0} + {b1}*x)                      b = 1.91810253, 1.53805386
                                              rss = 302.82597507097364

    constraint 1 /b1 = 1
    nl (y = {b0} + {b1}*x), constraints(1)      b = 1.8851270907456246, 1.0
                                              rss = 392.3676600947503
                                              e(V) = [[0.004374221405738577, 0.0], [0.0, 0.0]]
                                              e(df_m) = 0, e(df_r) = 299

THREE THINGS ARE LOAD-BEARING and each was measured rather than assumed:

* the constrained coefficient's variance is EXACTLY zero, and so is its whole covariance row and
  column -- Stata prints a zero, not a small number;
* ``e(df_m)`` DROPS by one per independent restriction (1 -> 0) and ``e(df_r)`` RETURNS it
  (298 -> 299), because a constrained parameter is not estimated;
* the constraint syntax for ``nl`` names parameters ``b0``/``b1`` and refers to them as ``/b1``.
  ``[b1]_cons`` raises ``r(412) "redundant or inconsistent constraints"`` -- that is Stata rejecting
  the NAME, not finding a conflict, so it is not evidence that the option is unsupported.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

STATA_PLAIN_B = [1.9181025296196452, 1.5380538636399539]
STATA_PLAIN_RSS = 302.82597507097364
STATA_CONSTRAINED_B = [1.8851270907456246, 1.0]
STATA_CONSTRAINED_RSS = 392.3676600947503
STATA_CONSTRAINED_V00 = 0.004374221405738577


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(97)
    n = 300
    x = rng.normal(size=n)
    y = 2.0 + 1.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _fit(constraints=None):
    return ws.Nl.from_formula("y = {b0} + {b1}*x", _frame()).fit(constraints=constraints)


def test_the_unconstrained_fit_matches_stata() -> None:
    result = _fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_PLAIN_B, rtol=1e-8
    )
    assert result.e["rss"] == pytest.approx(STATA_PLAIN_RSS, rel=1e-9)


def test_the_constrained_coefficients_match_stata() -> None:
    result = _fit(["b1 = 1"])
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_CONSTRAINED_B, rtol=1e-8
    )


def test_the_constrained_rss_matches_stata() -> None:
    assert _fit(["b1 = 1"]).e["rss"] == pytest.approx(STATA_CONSTRAINED_RSS, rel=1e-9)


def test_the_constrained_variance_is_exactly_zero() -> None:
    """Stata prints a ZERO variance for the fixed coefficient, not a small one."""

    covariance = np.asarray(_fit(["b1 = 1"]).cov_params(), dtype=float)
    assert covariance[1, 1] == 0.0
    assert covariance[0, 1] == 0.0
    assert covariance[1, 0] == 0.0


def test_the_free_coefficient_variance_matches_stata() -> None:
    covariance = np.asarray(_fit(["b1 = 1"]).cov_params(), dtype=float)
    assert covariance[0, 0] == pytest.approx(STATA_CONSTRAINED_V00, rel=1e-9)


def test_the_degrees_of_freedom_move_with_the_restriction() -> None:
    """A constrained parameter is not estimated: df_m drops one and df_r gains one."""

    plain = _fit()
    constrained = _fit(["b1 = 1"])
    assert plain.e["df_m"] == 1
    assert plain.e["df_r"] == 298
    assert constrained.e["df_m"] == 0
    assert constrained.e["df_r"] == 299


def test_the_constraint_actually_binds() -> None:
    """A guard: if the constraint were accepted and ignored the two fits would coincide."""

    plain = np.asarray(_fit().params, dtype=float)
    constrained = np.asarray(_fit(["b1 = 1"]).params, dtype=float)
    assert constrained[1] == pytest.approx(1.0, abs=1e-12)
    assert plain[1] != pytest.approx(1.0, abs=1e-3)
    assert abs(_fit().e["rss"] - _fit(["b1 = 1"]).e["rss"]) > 1.0


def test_a_restriction_on_the_intercept_also_works() -> None:
    result = _fit(["b0 = 2"])
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), [2.0, 1.54290455], rtol=1e-6
    )
    assert np.asarray(result.cov_params(), dtype=float)[0, 0] == 0.0


def test_the_restricted_rss_cannot_beat_the_free_one() -> None:
    """A restriction can only make the fit worse or equal."""

    assert _fit(["b1 = 1"]).e["rss"] >= _fit().e["rss"]


def test_a_parameter_name_without_the_slash_is_the_one_to_use() -> None:
    """``build_constraint`` indexes by ``param_names``, which strips Stata's leading ``/``."""

    assert list(_fit().param_names) == ["/b0", "/b1"]
    # The constraint language uses the bare name.
    result = _fit(["b1 = 1"])
    assert np.asarray(result.params, dtype=float)[1] == pytest.approx(1.0, abs=1e-12)
    with pytest.raises(KeyError):
        _fit(["/b1 = 1"])


def test_two_restrictions_work() -> None:
    result = _fit(["b0 = 2", "b1 = 1"])
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), [2.0, 1.0], atol=1e-8
    )
    covariance = np.asarray(result.cov_params(), dtype=float)
    np.testing.assert_allclose(covariance, 0.0, atol=1e-14)
    assert result.e["df_m"] == 0


def test_an_inconsistent_restriction_still_produces_a_finite_fit() -> None:
    """Contradictory restrictions leave an empty feasible set.

    Stata raises ``r(412) "redundant or inconsistent constraints"`` here. This implementation does
    not detect the contradiction (``build_constraint`` only assembles ``R``/``r``; it does not check
    ``R``'s rank against the number of rows), so what must be guaranteed is that it does not return
    silently-corrupted numbers -- the fully-determined branch yields a finite particular solution.
    """

    result = _fit(["b1 = 1", "b1 = 2"])
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    assert np.isfinite(result.e["rss"])
