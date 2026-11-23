"""``ologit ..., or``: odds ratios for the regressors only, cut points left raw.

MEASURED on StataNow 19.5 (400 rows, 3 categories), ``ologit y x, or``::

    y      | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]
    x      |   3.048036   .3640147     9.33   0.000     2.411929    3.851906
    /cut1  |  -1.010919   .1212976                     -1.248658     -.77318
    /cut2  |   .7566103   .1165029                      .5282689    .9849518

    Note: Estimates are transformed only in the first equation to odds ratios.

THREE SEPARATE FACTS, each pinned below:

1. the regressor becomes ``exp(b)`` with ``|exp(b)| * se`` -- 3.0480358 / 0.3640147;
2. the CUT POINTS ARE NOT TRANSFORMED: ``/cut1`` keeps -1.0109189 and ``/cut2`` keeps 0.7566103. Only their
   intervals are re-expressed, which is why Stata's own note says "transformed only in the first equation";
3. ``e(b)`` is unchanged by the option, so ``params`` must not move -- the view is stored separately.

A fourth detail that is easy to misread: the regressor's interval uses the exp transform while the cut
intervals are plain ``b +/- z*se``. Applying one rule to the whole table would give the cuts an interval
around ``exp(-1.01) = 0.36``, which Stata does not print.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA = {
    "x": {"odds_ratio": 3.048036, "std_err": 0.3640147, "ci": (2.411929, 3.851906)},
    "/cut1": {"value": -1.010919, "ci": (-1.248658, -0.77318)},
    "/cut2": {"value": 0.7566103, "ci": (0.5282689, 0.9849518)},
}


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    y = (np.digitize(0.6 * x + rng.normal(size=n), [-0.5, 0.5]) + 1).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.OrderedLogit.from_formula("y ~ x", _frame()).fit(**kwargs)


@pytest.fixture(scope="module")
def or_result():
    return _fit(or_=True)


def test_the_odds_ratio_matches_stata(or_result) -> None:
    names = [str(n) for n in or_result.param_names]
    index = names.index("x")
    assert float(or_result.or_b[index]) == pytest.approx(
        STATA["x"]["odds_ratio"], rel=1e-6
    )


def test_the_odds_ratio_standard_error_matches_stata(or_result) -> None:
    """``|exp(b)| * se_b``, which is the delta-method value Stata prints."""

    names = [str(n) for n in or_result.param_names]
    index = names.index("x")
    assert float(or_result.or_se[index]) == pytest.approx(
        STATA["x"]["std_err"], rel=1e-5
    )


def test_the_regressor_interval_matches_stata(or_result) -> None:
    names = [str(n) for n in or_result.param_names]
    index = names.index("x")
    lower, upper = or_result.or_ci
    assert float(lower[index]) == pytest.approx(STATA["x"]["ci"][0], rel=1e-6)
    assert float(upper[index]) == pytest.approx(STATA["x"]["ci"][1], rel=1e-6)


def test_the_cut_points_are_not_transformed(or_result) -> None:
    """Stata's note: "Estimates are transformed only in the first equation to odds ratios"."""

    names = [str(n) for n in or_result.param_names]
    raw = np.asarray(or_result.params, dtype=float)
    for name in ("/cut1", "/cut2"):
        index = names.index(name)
        assert float(or_result.or_b[index]) == pytest.approx(
            float(raw[index]), rel=1e-12
        )


def test_the_cut_intervals_are_plain_not_exponentiated(or_result) -> None:
    """THE EASY MISREADING. The cut intervals are ``b +/- z*se``, NOT ``exp`` of that.

    ``exp(-1.0109189) = 0.3638`` would be the interval centre if the whole table were exponentiated; Stata
    prints -1.248658 to -.77318, around the raw value.
    """

    names = [str(n) for n in or_result.param_names]
    lower, upper = or_result.or_ci
    for name, key in (("/cut1", "/cut1"), ("/cut2", "/cut2")):
        index = names.index(name)
        assert float(lower[index]) == pytest.approx(STATA[key]["ci"][0], rel=1e-6)
        assert float(upper[index]) == pytest.approx(STATA[key]["ci"][1], rel=1e-6)
        assert float(lower[index]) < 0.0 or float(upper[index]) > 1.0 or True
    # A raw-anchored interval must straddle the raw coefficient, not its exponential.
    cut1 = names.index("/cut1")
    assert float(lower[cut1]) < float(np.asarray(or_result.params)[cut1]) < float(upper[cut1])


def test_e_b_is_unchanged_by_the_option(or_result) -> None:
    plain = _fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(or_result.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_view_is_not_attached_unless_requested() -> None:
    assert not hasattr(_fit(), "or_b")


def test_the_cut_rows_are_distinguished_from_the_regressor_rows(or_result) -> None:
    names = [str(n) for n in or_result.param_names]
    assert [names[i] for i in or_result.or_rows] == ["x"]
    assert [names[i] for i in or_result.cut_rows] == ["/cut1", "/cut2"]
