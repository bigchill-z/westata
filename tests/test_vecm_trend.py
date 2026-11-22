"""``vec``'s five ``trend()`` settings.

Stata's ``trend()`` names a MODEL, not a list of terms, and two of the five settings therefore do
not map to the statsmodels code their names suggest: ``trend(trend)`` is ``"colo"`` (a constant and
a trend, both outside the cointegrating relation) and ``trend(rtrend)`` is ``"coli"`` (both inside).
Passing them through as ``"lo"`` / ``"cili"`` fits a different model and lands 7.3e-01 / 4.8e-01
away in the log likelihood -- numbers that still look plausible, which is exactly why the mapping
is pinned here rather than left to a comment.

Every expected value below was measured on a live StataNow 19.5 run; ``_expected`` carries them
verbatim so a failure points at a specific quantity rather than at "the model".
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError
from westata.estimators.tseries import (
    _VECM_DETERMINISTIC_CODES,
    _VECM_DETERMINISTIC_TERMS,
    _vecm_deterministic_code,
    _vecm_deterministic_terms,
)

#: Measured on ``vec y1 y2, rank(1) lags(2) trend(<spec>)`` with ``tsset t``, N = 198.
EXPECTED: dict[str, dict[str, float]] = {
    "constant": {
        "ll": -248.93630385122037,
        "df_m": 4.0,
        "rank": 8.0,
        "k_rank": 9.0,
        "df_m1": 4.0,
        "k_1": 4.0,
        "rmse_1": 0.5426106333553686,
        "r2_1": 0.0232869761229682,
        "chi2_1": 4.625384588323632,
        "detsig_ml": 0.04237291097128876,
    },
    "none": {
        "ll": -250.21960318157244,
        "df_m": 3.0,
        "rank": 6.0,
        "k_rank": 7.0,
        "df_m1": 3.0,
        "k_1": 3.0,
        "rmse_1": 0.5427146013965225,
        "r2_1": 0.0178761172640183,
        "chi2_1": 3.549290397839376,
        "detsig_ml": 0.042925750274934296,
    },
    "rconstant": {
        "ll": -250.20499028521078,
        "df_m": 4.0,
        "rank": 6.0,
        "k_rank": 8.0,
        "df_m1": 3.0,
        "k_1": 3.0,
        "rmse_1": 0.5431414260872691,
        "r2_1": 0.016330702558342,
        "chi2_1": 3.220753463138597,
        "detsig_ml": 0.042919414686568354,
    },
    "trend": {
        "ll": -246.56338473569372,
        "df_m": 5.0,
        "rank": 10.0,
        "k_rank": 11.0,
        "df_m1": 5.0,
        "k_1": 5.0,
        "rmse_1": 0.5373542400895497,
        "r2_1": 0.0470561367489871,
        "chi2_1": 9.53029317128019,
        "detsig_ml": 0.04136935485827381,
    },
    "rtrend": {
        "ll": -246.56387530687390,
        "df_m": 5.0,
        "rank": 8.0,
        "k_rank": 10.0,
        "df_m1": 4.0,
        "k_1": 4.0,
        "rmse_1": 0.5359668482403327,
        "r2_1": 0.0470585154034264,
        "chi2_1": 9.530798710800445,
        "detsig_ml": 0.04136955985487502,
    },
}

SPECS = ("constant", "none", "rconstant", "trend", "rtrend")


def _data() -> np.ndarray:
    """Two cointegrated series with a deterministic drift, 200 points."""

    rng = np.random.default_rng(1234)
    n = 200
    level = np.cumsum(rng.normal(size=n)) * 0.5 + 10.0
    other = level * 0.6 + np.cumsum(rng.normal(scale=0.4, size=n))
    trend = np.arange(n) * 0.02
    return np.column_stack([level + trend, other + trend * 0.5])


def _fit(spec: str):
    return ws.VECM(_data(), coint_rank=1, lags=2, deterministic=spec).fit()


@pytest.mark.parametrize("spec", SPECS)
def test_each_trend_setting_reproduces_the_stata_log_likelihood(spec: str) -> None:
    """The likelihood is the sharpest test: it moves by whole units between wrong mappings."""

    result = _fit(spec)
    assert float(result.e["ll"]) == pytest.approx(EXPECTED[spec]["ll"], abs=1e-11)


@pytest.mark.parametrize("spec", SPECS)
def test_reporting_counts_follow_the_deterministic_terms(spec: str) -> None:
    """``e(df_m)``, ``e(rank)`` and ``e(k_rank)`` are not constants across settings.

    Before this, all five reported the ``trend(constant)`` counts -- 4 / 8 / 9 -- because the
    builder assumed exactly one deterministic term outside the relation.
    """

    result = _fit(spec)
    for key in ("df_m", "rank", "k_rank", "df_m1", "k_1"):
        assert float(result.e[key]) == EXPECTED[spec][key], key


@pytest.mark.parametrize("spec", SPECS)
def test_per_equation_statistics_follow_the_deterministic_terms(spec: str) -> None:
    result = _fit(spec)
    for key in ("rmse_1", "r2_1", "chi2_1", "detsig_ml"):
        assert float(result.e[key]) == pytest.approx(EXPECTED[spec][key], rel=1e-10), key


def test_trend_is_not_a_bare_linear_trend() -> None:
    """``trend(trend)`` carries an unrestricted constant, so it is NOT statsmodels' ``"lo"``.

    Drawn from the numbers: ``"lo"`` gives -247.2983042301, which is 7.3e-01 away from Stata's
    -246.5633847357 -- a difference no amount of numerical noise explains, yet small enough that
    only a careful check catches it.
    """

    assert _vecm_deterministic_code("trend") == "colo"
    assert _vecm_deterministic_code("trend") != "lo"
    assert _vecm_deterministic_code("lo") == "lo"


def test_rtrend_keeps_the_constant_inside_the_relation() -> None:
    """``rtrend`` is ``"coli"``; the plausible-looking ``"cili"`` puts the constant inside only."""

    assert _vecm_deterministic_code("rtrend") == "coli"
    assert _vecm_deterministic_code("rtrend") != "cili"


def test_the_two_restricted_settings_differ_although_they_share_a_count() -> None:
    """``rtrend`` and ``trend`` both report ``e(df_m) = 5`` but their ``e(rank)`` differs.

    This is why the mapping cannot be inferred from the reported counts alone: 10 vs 8 comes from
    the outside term being multiplied by the number of equations.
    """

    assert EXPECTED["rtrend"]["df_m"] == EXPECTED["trend"]["df_m"] == 5.0
    assert EXPECTED["rtrend"]["rank"] == 8.0
    assert EXPECTED["trend"]["rank"] == 10.0


def test_none_contributes_nothing_outside_the_relation() -> None:
    """``trend(none)`` is the only setting whose differenced equation has no intercept."""

    result = _fit("none")
    assert float(result.e["df_m"]) == 3.0
    assert _vecm_deterministic_terms("n") == (0, 0)


def test_the_term_table_matches_the_code_table() -> None:
    """Every mappable spelling has a term count, and the two tables agree on the codes."""

    assert set(_VECM_DETERMINISTIC_CODES.values()) <= set(_VECM_DETERMINISTIC_TERMS)
    for spelling in ("none", "constant", "rconstant", "trend", "rtrend"):
        code = _vecm_deterministic_code(spelling)
        assert code in _VECM_DETERMINISTIC_TERMS
    # "cilo" and "coli" share a count but are different models -- the table must not merge them.
    assert _vecm_deterministic_terms("cilo") == _vecm_deterministic_terms("coli")


def test_getters_accept_the_statsmodels_codes_too() -> None:
    """Callers who pass a statsmodels code get it back unchanged rather than a KeyError."""

    for code in ("n", "co", "ci", "colo", "coli", "lo", "li"):
        assert _vecm_deterministic_code(code) == code


def test_an_unknown_spelling_raises_instead_of_fitting_another_model() -> None:
    """A typo must not silently pick a default: the numbers would look fine and be wrong."""

    with pytest.raises(UnsupportedError, match="unknown deterministic specification"):
        _vecm_deterministic_code("tren")
    with pytest.raises(UnsupportedError, match="unknown deterministic specification"):
        _vecm_deterministic_code("trending")
    with pytest.raises(UnsupportedError, match="unknown deterministic specification"):
        ws.VECM(_data(), coint_rank=1, lags=2, deterministic="bogus").fit()


def test_the_error_names_the_five_valid_spellings() -> None:
    with pytest.raises(UnsupportedError) as caught:
        _vecm_deterministic_code("gamma")
    message = str(caught.value)
    for spelling in ("none", "constant", "rconstant", "trend", "rtrend"):
        assert spelling in message


def test_case_and_surrounding_space_are_tolerated() -> None:
    assert _vecm_deterministic_code("Trend") == "colo"
    assert _vecm_deterministic_code("  CONSTANT  ") == "co"


def test_the_default_still_matches_stata() -> None:
    """``vec``'s documented default is "an unrestricted constant in model" -- ``co``."""

    default = ws.VECM(_data(), coint_rank=1, lags=2).fit()
    assert float(default.e["ll"]) == pytest.approx(EXPECTED["constant"]["ll"], abs=1e-11)
    assert float(default.e["df_m"]) == 4.0


def test_the_differenced_residuals_keep_the_row_count() -> None:
    """Whatever the deterministic setting, the results carry one residual per observation.

    The reported ``e(N)`` is a scalar and never the residual length; a trend() switch that changed
    the container's ``nobs`` would break ``resid``/``fittedvalues`` silently.
    """

    for spec in SPECS:
        result = _fit(spec)
        assert float(result.e["N"]) == 198.0
        assert np.asarray(result.resid).shape[0] == result.nobs
