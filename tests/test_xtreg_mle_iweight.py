"""``xtreg, mle [iw=w]`` -- the iweight path of the random-effects ML estimator.

Stata accepts IWEIGHTS here and nothing else: ``[fw=]``, ``[aw=]`` and ``[pw=]`` all raise r(101),
while an iweight that varies within a panel raises r(199) "weight must be constant within panel".
That asymmetry is what proves the type is accepted -- a command that took no weights at all would
raise r(101) for the varying case too.

Every target here was measured with ``ereturn list`` / ``matrix list e(...)`` on StataNow 19.5 on
the fixture this module builds, and the package reproduces each of them (the numbers in the
assertions are Stata's, not this package's).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: 20 entities x 6 periods, the fixture every target value belongs to.
N_ENTITIES = 20
PERIODS = 6


@pytest.fixture(scope="module")
def panel() -> pd.DataFrame:
    rng = np.random.default_rng(11)
    entity = np.repeat(np.arange(N_ENTITIES), PERIODS)
    period = np.tile(np.arange(1, PERIODS + 1), N_ENTITIES)
    size = entity.size
    x = rng.normal(size=size)
    y = 0.5 * x + 0.3 * rng.normal(size=size) + np.repeat(rng.normal(size=N_ENTITIES), PERIODS)
    base = (np.arange(N_ENTITIES) % 4 + 1).astype(float)
    frame = pd.DataFrame(
        {
            "y": y,
            "x": x,
            "entity": entity,
            "period": period,
            # One weight per PANEL, repeated onto every row of that panel.
            "cw": np.repeat(base, PERIODS),
            "cw_double": np.repeat(base * 2.0, PERIODS),
            "cw_fractional": np.repeat(base + 0.5, PERIODS),
            # Varies INSIDE the panel -- Stata's r(199) case.
            "vw": (np.arange(size) % 4 + 1).astype(float),
        }
    )
    return frame


def _fit(frame: pd.DataFrame, column: str | None):
    kwargs = {}
    if column is not None:
        kwargs["weights"] = frame[column]
        kwargs["weight_type"] = "iweight"
    return ws.PanelRegressMLE.from_formula(
        "y ~ x", frame, entity="entity", time="period", **kwargs
    ).fit()


#: (coefficients for x and _cons, e(V) diagonal for the two fixed effects, ll, ll_0, ll_c,
#: chi2, chi2_c, sigma_u, sigma_e, rho) -- all straight from Stata.
STATA = {
    None: {
        "b": (0.5261812851342537, 0.3699362387983356),
        "var": (7.3305108574861153e-04, 4.0285867579875248e-02),
        "ll": -52.0978928108629020,
        "ll_0": -130.8745652798068022,
        "ll_c": -161.3727408631575884,
        "chi2": 157.5533449378878004,
        "chi2_c": 218.5496961045893727,
        "sigma_u": 0.8912094235847000,
        "sigma_e": 0.2620241754610384,
        "rho": 0.9204359707226637,
        "n": 120,
    },
    "cw": {
        "b": (0.5461271953223712, 0.5085530780119178),
        "var": (2.4854677197005547e-04, 1.7849364889889526e-02),
        "ll": -122.7732499380997382,
        "ll_0": -343.4613165370575985,
        "ll_c": -417.2172031116704147,
        "chi2": 441.3761331979156921,
        "chi2_c": 588.8879063471413247,
        "sigma_u": 0.9390885132534784,
        "sigma_e": 0.2517218750939106,
        "rho": 0.9329660660060620,
        "n": 120,
    },
    "cw_double": {
        "b": (0.5461271951884183, 0.5085530780173368),
        "var": (1.2425738266012452e-04, 8.9246853269498057e-03),
        "ll": -245.5465020130499738,
        "ll_0": -686.9226330735136798,
        "ll_c": -834.4344062233407158,
        "chi2": 882.7522621209274121,
        "chi2_c": 1177.7758084205815976,
        "sigma_u": 0.9390885133993816,
        "sigma_e": 0.2517218724079724,
        "rho": 0.9329660673601399,
        "n": 120,
    },
    "cw_fractional": {
        "b": (0.5430264782603688, 0.4854502851709278),
        "var": (2.1308150797039719e-04, 1.4676996851564324e-02),
        "ll": -149.1270894620094509,
        "ll_0": -409.1347260880772865,
        "ll_c": -498.5274277440694277,
        "chi2": 520.0152732521356711,
        "chi2_c": 698.8006765641199536,
        "sigma_u": 0.9326750394743192,
        "sigma_e": 0.2535747457776070,
        "rho": 0.9311696317636730,
        "n": 120,
    },
}


def _coefficients(result) -> tuple[float, float]:
    names = ["_cons" if str(v) == "Intercept" else str(v) for v in result.params.index]
    values = np.asarray(result.params, dtype=float)
    return float(values[names.index("x")]), float(values[names.index("_cons")])


def _variances(result) -> tuple[float, float]:
    names = ["_cons" if str(v) == "Intercept" else str(v) for v in result.params.index]
    matrix = np.asarray(result.cov_params(), dtype=float)
    return (
        float(matrix[names.index("x"), names.index("x")]),
        float(matrix[names.index("_cons"), names.index("_cons")]),
    )


@pytest.mark.parametrize("column", [None, "cw", "cw_double", "cw_fractional"])
def test_coefficients_match_stata(panel: pd.DataFrame, column: str | None) -> None:
    """The weighted likelihood maximises ``sum_g w_g ll_g``; b lands on Stata's value."""

    target = STATA[column]
    fitted = _fit(panel, column)
    for got, want in zip(_coefficients(fitted), target["b"]):
        assert got == pytest.approx(want, abs=5e-9)


@pytest.mark.parametrize("column", [None, "cw", "cw_double", "cw_fractional"])
def test_standard_errors_match_stata(panel: pd.DataFrame, column: str | None) -> None:
    """e(V) is the inverse of the observed information of the WEIGHTED objective.

    Tolerance: 5e-4 relative. This is not slop for slop's sake -- Stata's own e(V) is not
    exactly proportional between the ``cw`` and ``cw_double`` runs either (the two disagree by
    1.3e-4 relative), because both sides invert a numerically differentiated Hessian. The
    package is exactly proportional there, so the difference is Stata's noise, not a formula
    error: every case is still within 1.4e-4 of the measured value.
    """

    target = STATA[column]
    fitted = _fit(panel, column)
    for got, want in zip(_variances(fitted), target["var"]):
        assert got == pytest.approx(want, rel=5e-4)


@pytest.mark.parametrize("column", [None, "cw", "cw_double", "cw_fractional"])
def test_likelihoods_and_model_tests_match_stata(panel: pd.DataFrame, column: str | None) -> None:
    """``ll``, ``ll_0``, ``ll_c``, ``chi2`` and ``chi2_c`` all scale with the weights."""

    target = STATA[column]
    fitted = _fit(panel, column)
    for key, tolerance in [
        ("ll", 5e-6),
        ("ll_0", 1e-8),
        ("ll_c", 1e-9),
        ("chi2", 5e-5),
        ("chi2_c", 5e-5),
    ]:
        assert float(fitted.e[key]) == pytest.approx(target[key], abs=tolerance)

    assert float(fitted.e["sigma_u"]) == pytest.approx(target["sigma_u"], rel=1e-8)
    # ``sigma_e`` gets 1e-7 rather than 1e-8: on the doubled weights Stata's own two runs
    # disagree by 1.0e-8 relative (cw gives .2517218750939106, cw_double .2517218724079724,
    # although the two differ only by a factor of 2 in the weights and therefore describe the
    # same optimum). The gap is the optimiser's, not the formula's.
    assert float(fitted.e["sigma_e"]) == pytest.approx(target["sigma_e"], rel=1e-7)
    assert float(fitted.e["rho"]) == pytest.approx(target["rho"], rel=1e-8)


def test_a_constant_multiplier_doubles_the_likelihood_and_halves_the_variance(
    panel: pd.DataFrame,
) -> None:
    """MEASURED scaling law: doubling every weight doubles e(ll)/e(ll_0)/e(chi2) and halves e(V).

    This is the structural fact that identifies "weights multiply the panel likelihood". A
    weighting applied per ROW, or a weight leaking into the residuals instead of the
    likelihood, would move ``b`` and ``sigma_u`` as well -- and those are unchanged here.
    """

    single = _fit(panel, "cw")
    doubled = _fit(panel, "cw_double")

    assert float(doubled.e["ll"]) == pytest.approx(2.0 * float(single.e["ll"]), rel=1e-6)
    assert float(doubled.e["ll_0"]) == pytest.approx(2.0 * float(single.e["ll_0"]), rel=1e-9)
    assert float(doubled.e["chi2"]) == pytest.approx(2.0 * float(single.e["chi2"]), rel=1e-6)

    for got, want in zip(_variances(doubled), _variances(single)):
        assert got == pytest.approx(0.5 * want, rel=1e-5)

    # The estimates themselves do NOT move.
    for got, want in zip(_coefficients(doubled), _coefficients(single)):
        assert got == pytest.approx(want, abs=1e-9)
    assert float(doubled.e["sigma_u"]) == pytest.approx(float(single.e["sigma_u"]), rel=1e-8)
    assert float(doubled.e["sigma_e"]) == pytest.approx(float(single.e["sigma_e"]), rel=1e-8)
    assert float(doubled.e["rho"]) == pytest.approx(float(single.e["rho"]), rel=1e-8)


def test_unit_weights_reproduce_the_unweighted_fit(panel: pd.DataFrame) -> None:
    """A constant weight of 1 must be a no-op -- otherwise the weight is entering somewhere odd."""

    weighted_frame = panel.copy()
    weighted_frame["ones"] = 1.0
    plain = _fit(panel, None)
    weighted = _fit(weighted_frame, "ones")

    for got, want in zip(_coefficients(weighted), _coefficients(plain)):
        assert got == pytest.approx(want, abs=1e-9)
    assert float(weighted.e["ll"]) == pytest.approx(float(plain.e["ll"]), rel=1e-9)


def test_a_constant_weight_scales_the_likelihood_by_that_constant(panel: pd.DataFrame) -> None:
    """``[iw=k]`` is not a no-op in Stata -- e(ll) is multiplied by k, so it cannot be here."""

    weighted_frame = panel.copy()
    weighted_frame["three"] = 3.0
    plain = _fit(panel, None)
    weighted = _fit(weighted_frame, "three")

    assert float(weighted.e["ll"]) == pytest.approx(3.0 * float(plain.e["ll"]), rel=1e-9)
    assert float(weighted.e["ll_0"]) == pytest.approx(3.0 * float(plain.e["ll_0"]), rel=1e-9)


def test_the_reported_sample_size_stays_at_the_row_count(panel: pd.DataFrame) -> None:
    """iweight does NOT inflate e(N): it is 120 for every case, including the doubled weights.

    (This is the opposite of ``xtreg, fe``, where an fweight reports the weight sum. An iweight
    of 2 on every panel still describes 120 observations.)
    """

    for column in [None, "cw", "cw_double", "cw_fractional"]:
        assert int(_fit(panel, column).e["N"]) == 120


def test_weight_macros_are_absent_without_a_weight(panel: pd.DataFrame) -> None:
    """Stata emits no e(wtype) line at all when unweighted -- not an empty macro."""

    plain = _fit(panel, None)
    assert "wtype" not in plain.e
    assert "wexp" not in plain.e


@pytest.mark.parametrize("column", ["cw", "cw_double", "cw_fractional"])
def test_weight_macros_are_reported_when_weighted(panel: pd.DataFrame, column: str) -> None:
    """``[iw=cw]`` gives ``e(wtype) = "iweight"`` and ``e(wexp) = "= cw"``."""

    fitted = _fit(panel, column)
    assert fitted.e["wtype"] == "iweight"
    assert fitted.e["wexp"] == f"= {column}"


@pytest.mark.parametrize("column", ["cw", "cw_double", "cw_fractional"])
def test_an_iweight_may_be_fractional(panel: pd.DataFrame, column: str) -> None:
    """iweights are not counts: Stata accepts 1.5 and so must this package.

    (An fweight of 1.5 raises r(401) "may not use noninteger frequency weights" -- that rule
    belongs to fweights only and must not leak into iweights.)
    """

    fitted = _fit(panel, column)
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


@pytest.mark.parametrize("weight_type", ["fweight", "aweight", "pweight"])
def test_the_other_three_weight_types_are_refused(panel: pd.DataFrame, weight_type: str) -> None:
    """MEASURED: ``xtreg y x [fw=w], mle`` raises r(101) "fweights not allowed" (and likewise)."""

    with pytest.raises(ConsistencyError, match=r"iweight|r\(101\)"):
        ws.PanelRegressMLE.from_formula(
            "y ~ x",
            panel,
            entity="entity",
            time="period",
            weights=panel["cw"],
            weight_type=weight_type,
        ).fit()


def test_a_weight_that_varies_within_panel_raises_r199(panel: pd.DataFrame) -> None:
    """MEASURED: a varying iweight gives r(199), NOT r(101) -- which is how we know iweight is taken."""

    with pytest.raises(ConsistencyError, match=r"r\(199\)|constant within panel"):
        ws.PanelRegressMLE.from_formula(
            "y ~ x",
            panel,
            entity="entity",
            time="period",
            weights=panel["vw"],
            weight_type="iweight",
        ).fit()


def test_a_weight_without_a_type_is_refused(panel: pd.DataFrame) -> None:
    """Stata never infers the weight type ([U] 20.24), so neither does this package.

    Raised from ``__init__`` (as ``ValueError``, the shared panel-family contract) rather than
    from ``fit``, so the rejection costs nothing.
    """

    with pytest.raises((ConsistencyError, ValueError), match="weight_type"):
        ws.PanelRegressMLE.from_formula(
            "y ~ x",
            panel,
            entity="entity",
            time="period",
            weights=panel["cw"],
        ).fit()


def test_the_parent_estimator_still_refuses_every_weight(panel: pd.DataFrame) -> None:
    """``xtreg, re`` takes no weight at all -- the mle override must not leak into its parent."""

    for weight_type in ["fweight", "aweight", "pweight", "iweight"]:
        with pytest.raises(ConsistencyError, match=r"no weights at all|r\(101\)"):
            ws.PanelRegressRE.from_formula(
                "y ~ x",
                panel,
                entity="entity",
                time="period",
                weights=panel["cw"],
                weight_type=weight_type,
            ).fit()


def test_an_unweighted_series_supplies_no_expression(panel: pd.DataFrame) -> None:
    """A bare array carries no column name, so e(wexp) is honestly empty rather than invented."""

    fitted = ws.PanelRegressMLE.from_formula(
        "y ~ x",
        panel,
        entity="entity",
        time="period",
        weights=np.repeat(np.arange(N_ENTITIES) % 4 + 1, PERIODS).astype(float),
        weight_type="iweight",
    ).fit()
    assert fitted.e["wtype"] == "iweight"
    assert fitted.e["wexp"] == ""
