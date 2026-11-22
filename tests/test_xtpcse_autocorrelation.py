"""``xtpcse correlation(ar1)`` and ``correlation(psar1)``: Prais-Winsten on a panel.

``xtpcse`` used to refuse both here on the belief that ``xtpcse.ado`` had the autocorrelation code
commented out. That reading is wrong: ``:143`` only has the WEIGHT-CONSTANT check commented out,
while the estimation at ``:257-290`` calls ``doPrais`` and refits, with ``Getar1`` (``:616``)
estimating one common rho and ``Getpsar1`` (``:662``) one per panel. Measured on StataNow 19.5, all
three settings are accepted and ``e(n_cr)`` is 0 / 1 / M.

The three pieces that have to be right, all measured rather than inferred:

* **rho** comes from the OLS residuals by ``_crcar1.ado``'s default ``rhotype(regress)``:
  ``sum(e_t e_{t-1}) / sum(e_{t-1}^2)``, clamped to ``[-1, 1]``. ``ar1`` averages the per-panel
  values WEIGHTED BY THE NUMBER OF USABLE LAG PAIRS (``Getar1``:642-653), it does not take a plain
  mean of the panel rhos.
* **the transform** is Prais-Winsten, not Cochrane-Orcutt: the FIRST row of every panel is scaled by
  ``sqrt(1 - rho^2)`` and later rows are ``x_t - rho x_{t-1}`` (``doPrais``:727-739). The constant
  column is transformed as an ordinary variable.
* **the model is refitted once** on the transformed data -- Stata does not iterate to convergence.

``e(r2)``/``e(rss)``/``e(rmse)`` are all computed on the TRANSFORMED series; using the raw response
for the total sum of squares left r2 at 0.509 against Stata's 0.464.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError
from westata.estimators.panel_iv import PanelPcse

#: StataNow 19.5, ``xtpcse y x1 x2 [, correlation(...)]`` on the 20-panel x 6-period fixture below.
STATA = {
    "independent": {
        "b": [0.42249334299462116, -0.20106354890037548, 1.0840816334184722],
        "var": [0.005723861545071735, 0.003149191224658649, 0.002587401262585988],
        "r2": 0.3114801257833234,
        "rmse": 0.7145398559258915,
        "rss": 59.736363067671476,
        "mss": 27.024187069872553,
        "chi2": 40.43513750093753,
        "n_cr": 0.0,
    },
    "ar1": {
        "b": [0.4705962205337388, -0.2626832302377601, 1.0744135403209516],
        "var": [0.0032338524457708054, 0.001965100189528604, 0.005363907984072735],
        "r2": 0.463589812219825,
        "rmse": 0.6032544450571196,
        "rss": 42.57816328129728,
        "mss": 36.79796389014663,
        "chi2": 108.41192895088996,
        "n_cr": 1.0,
        # e(rho) as Stata prints it, in panel order.
        "rho": 0.359085202786039,
    },
    "psar1": {
        "b": [0.46737449120537583, -0.28176893041772877, 0.9907435857138668],
        "var": [0.0016828488185906202, 0.001909770931018235, 0.0020360124797177753],
        "r2": 0.7157642259316431,
        "rmse": 0.5004457978977604,
        "rss": 29.30218160612256,
        "mss": 73.78892894168474,
        "chi2": 207.28678181581398,
        "n_cr": 20.0,
        "rho": [
            -0.4412522607147202,
            1.0,
            0.8610304114947677,
            0.5739020354418033,
            1.0,
            -0.3437451291139448,
            -0.1238975537420285,
            -0.6723356530462306,
            0.0561726714346107,
            0.919244759471226,
            0.7566067635865379,
            0.3124026763391706,
            -0.0715953374373014,
            0.5463478111933042,
            -0.0358196112336851,
            0.7167883687397456,
            0.7484214316209286,
            0.8615941456807973,
            0.0029760837337768,
            0.5148624422720236,
        ],
    },
}

#: Stata's e(b) order is (x1, x2, _cons); the package puts the intercept first.
STATA_ORDER = ("x1", "x2", "Intercept")


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(2024)
    panels, periods = 20, 6
    entity = np.repeat(np.arange(panels), periods)
    period = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.5 * x1
        - 0.3 * x2
        + np.repeat(rng.normal(scale=0.6, size=panels), periods)
        + 0.4 * rng.normal(size=n)
    )
    return pd.DataFrame(
        {"entity": entity, "period": period, "x1": x1, "x2": x2, "y": y}
    )


def _fit(correlation: str, frame: pd.DataFrame | None = None):
    data = _frame() if frame is None else frame
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation=correlation
    )
    return model.fit()


def _in_stata_order(result) -> tuple[np.ndarray, np.ndarray]:
    names = list(result.param_names)
    positions = [names.index(name) for name in STATA_ORDER]
    params = np.asarray(result.params, dtype=float)[positions]
    variance = np.diag(np.asarray(result.cov_params(), dtype=float))[positions]
    return params, variance


@pytest.mark.parametrize("correlation", ["independent", "ar1", "psar1"])
def test_coefficients_match_stata(correlation: str) -> None:
    result = _fit(correlation)
    params, _ = _in_stata_order(result)
    np.testing.assert_allclose(params, STATA[correlation]["b"], rtol=1e-10)


@pytest.mark.parametrize("correlation", ["independent", "ar1", "psar1"])
def test_variances_match_stata(correlation: str) -> None:
    """The PCSE sandwich has to run on the TRANSFORMED design under ar1/psar1."""
    result = _fit(correlation)
    _, variance = _in_stata_order(result)
    np.testing.assert_allclose(variance, STATA[correlation]["var"], rtol=1e-10)


@pytest.mark.parametrize("correlation", ["independent", "ar1", "psar1"])
def test_fit_statistics_match_stata(correlation: str) -> None:
    """r2/rss/rmse are all on the transformed series, not the raw response."""
    result = _fit(correlation)
    expected = STATA[correlation]
    assert result.e["r2"] == pytest.approx(expected["r2"], rel=1e-10)
    assert result.e["rss"] == pytest.approx(expected["rss"], rel=1e-10)
    assert result.e["rmse"] == pytest.approx(expected["rmse"], rel=1e-10)
    assert result.e["mss"] == pytest.approx(expected["mss"], rel=1e-10)
    assert result.e["chi2"] == pytest.approx(expected["chi2"], rel=1e-10)


@pytest.mark.parametrize("correlation", ["independent", "ar1", "psar1"])
def test_the_correlation_macros_match_stata(correlation: str) -> None:
    """``e(corr)`` names the setting and ``e(n_cr)`` counts the estimated rho parameters."""
    result = _fit(correlation)
    assert result.e["corr"] == correlation
    assert result.e["n_cr"] == STATA[correlation]["n_cr"]
    assert result.e["n_cv"] == 210.0  # every pair of panels, all three settings
    assert result.e["n_cf"] == 3.0


def test_ar1_reports_one_common_rho() -> None:
    """MEASURED: ``correlation(ar1)`` fits a SINGLE rho, posted as a scalar."""

    result = _fit("ar1")
    assert result.e["rho"] == pytest.approx(STATA["ar1"]["rho"], rel=1e-10)


def test_psar1_reports_one_rho_per_panel() -> None:
    """MEASURED: ``correlation(psar1)`` fits one rho per panel, posted in panel order."""

    result = _fit("psar1")
    rho = np.asarray(result.e["rho"], dtype=float)
    assert rho.size == 20
    np.testing.assert_allclose(rho, STATA["psar1"]["rho"], rtol=1e-9)


def test_the_rho_estimator_is_the_default_regression_form() -> None:
    """``_crcar1.ado``'s default ``rhotype(regress)``: ``sum(e_t e_{t-1}) / sum(e_{t-1}^2)``.

    Reproduced by hand from the OLS residuals, which is what ``xtpcse.ado:196-200`` passes to
    ``doPrais``. A plain mean of the per-panel rho values gives a different number, so this also
    rules out that reading of ``Getar1``.
    """

    data = _frame()
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
    )
    design = model._X
    response = model._y
    beta = np.linalg.solve(design.T @ design, design.T @ response)
    residual = response - design @ beta

    before, after = model._lag_pairs()
    # `_panel_rho` is the implementation's own per-panel estimator, so comparing against it only
    # re-checks the AVERAGING -- it cannot hide a wrong rho formula. The formula itself is checked
    # by `test_the_panel_rho_is_sum_of_products_over_lagged_squares` below, which recomputes it
    # from the residual autocovariances by hand.
    per_panel = model._panel_rho(residual, before, after)
    counts = np.zeros(model._sizes.size, dtype=float)
    np.add.at(counts, model._codes[after], 1.0)
    weighted_mean = float((counts * per_panel).sum() / counts.sum())

    assert weighted_mean == pytest.approx(STATA["ar1"]["rho"], rel=1e-10)
    # On this BALANCED fixture every panel contributes the same number of lag pairs (5), so the
    # pair-weighted average and the plain mean of the panel rhos coincide -- which is exactly why
    # the distinction needs an UNBALANCED panel to be observable. It is checked in
    # `test_the_ar1_rho_weights_panels_by_their_lag_count` below.
    assert per_panel.size == 20
    assert np.allclose(counts, 5.0)


def test_the_panel_rho_is_sum_of_products_over_lagged_squares() -> None:
    """``_crcar1.ado``'s default ``rhotype(regress)``, recomputed without using our own helper.

    For one panel: ``rho = sum_t e_t e_{t-1} / sum_t e_{t-1}^2``, with no intercept and no
    small-sample correction -- and then clamped to ``[-1, 1]`` (``_crcar1.ado:32-44``).
    """

    data = _frame()
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
    )
    design = model._X
    response = model._y
    beta = np.linalg.solve(design.T @ design, design.T @ response)
    residual = response - design @ beta
    periods = model._period_values()

    code = int(model._codes[0])
    rows = np.flatnonzero(model._codes == code)
    ordered = rows[np.argsort(periods[rows], kind="stable")]
    lagged, current = ordered[:-1], ordered[1:]
    numerator = float((residual[current] * residual[lagged]).sum())
    denominator = float((residual[lagged] ** 2).sum())
    by_hand = float(np.clip(numerator / denominator, -1.0, 1.0))

    before, after = model._lag_pairs()
    per_panel = model._panel_rho(residual, before, after)
    assert per_panel[code] == pytest.approx(by_hand, rel=1e-12)


def test_the_panel_rho_is_clamped_to_plus_or_minus_one() -> None:
    """``_crcar1.ado`` bounds rho to ``[-1, 1]`` unless ``forcerho`` was given.

    A panel whose residual series alternates in sign gives an unprotected rho below -1; Stata
    reports -1 and prints "estimates of rho outside [-1,1] bounded to be in the range [-1,1]".
    """

    data = _frame()
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
    )
    codes = model._codes
    before, after = model._lag_pairs()
    # An alternating residual gives rho = -sum(e^2)/sum(e^2) scaled past -1 when the magnitudes
    # shrink; construct one directly instead of relying on a fitted model.
    artificial = np.ones(model._y.size)
    artificial[model._codes == 0] = np.array(
        [1.0, -2.0, 3.0, -4.0, 5.0, -6.0][: int((codes == 0).sum())]
    )
    per_panel = model._panel_rho(artificial, before, after)
    assert np.all(per_panel >= -1.0) and np.all(per_panel <= 1.0)


def test_the_ar1_rho_weights_panels_by_their_lag_count() -> None:
    """``Getar1``:642-653 weights each panel's rho by ``r(N)``, the usable lag count.

    Only an UNBALANCED panel separates that from a plain mean of the panel rhos. Dropping one period
    from half the panels is enough: the two readings then differ by ~1e-3 while the estimate itself
    is stable.
    """

    data = _frame()
    # Drop the LAST period from every other panel, so the panels have 5 or 4 lag pairs.
    drop = (data["entity"] % 2 == 0) & (data["period"] == 6)
    unbalanced = data.loc[~drop].reset_index(drop=True)
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", unbalanced, entity="entity", time="period", correlation="ar1"
    )
    design = model._X
    response = model._y
    beta = np.linalg.solve(design.T @ design, design.T @ response)
    residual = response - design @ beta

    before, after = model._lag_pairs()
    per_panel = model._panel_rho(residual, before, after)
    lengths = np.zeros(model._sizes.size, dtype=float)
    np.add.at(lengths, model._codes[after], 1.0)
    assert not np.allclose(lengths, lengths[0]), "the fixture must be unbalanced"

    weighted_mean = float((lengths * per_panel).sum() / lengths.sum())
    plain_mean = float(per_panel.mean())
    assert abs(weighted_mean - plain_mean) > 1e-6
    assert model.fit().e["rho"] == pytest.approx(weighted_mean, rel=1e-10)


def test_prais_winsten_keeps_the_first_row_of_every_panel() -> None:
    """The transform is Prais-Winsten, not Cochrane-Orcutt.

    Dropping the first row of each panel instead of scaling it by ``sqrt(1 - rho^2)`` is the other
    convention, and it moves the coefficients -- so the distinction is observable, not cosmetic.
    """

    data = _frame()
    model = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
    )
    values = model._y.copy()
    before, after = model._lag_pairs()
    rho = np.full(model._sizes.size, STATA["ar1"]["rho"])
    transformed = model._prais_winsten(values, before, after, rho)
    # The first row of the first panel is scaled, not left alone.
    first = int(np.flatnonzero(model._codes == 0)[0])
    assert transformed[first] == pytest.approx(
        values[first] * np.sqrt(1.0 - STATA["ar1"]["rho"] ** 2), rel=1e-12
    )
    # A later row is x_t - rho*x_{t-1}.
    second = int(np.flatnonzero(model._codes == 0)[1])
    previous = first
    assert transformed[second] == pytest.approx(
        values[second] - STATA["ar1"]["rho"] * values[previous], rel=1e-12
    )


def test_ar1_and_psar1_really_differ() -> None:
    """A guard: if psar1 collapsed to ar1 the whole per-panel rho would be dead code."""

    ar1 = _fit("ar1")
    psar1 = _fit("psar1")
    ar1_params, ar1_var = _in_stata_order(ar1)
    psar1_params, psar1_var = _in_stata_order(psar1)
    assert np.max(np.abs(ar1_params - psar1_params)) > 1e-2
    assert np.max(np.abs(np.log(ar1_var / psar1_var))) > 0.1


@pytest.mark.parametrize("correlation", ["ar1", "psar1"])
def test_autocorrelation_changes_the_estimate(correlation: str) -> None:
    """Both settings are a different estimator from plain OLS, not a relabelling."""

    plain, _ = _in_stata_order(_fit("independent"))
    adjusted, _ = _in_stata_order(_fit(correlation))
    assert np.max(np.abs(plain - adjusted)) > 1e-2


def test_an_unknown_correlation_is_rejected() -> None:
    with pytest.raises(ValueError, match="correlation"):
        PanelPcse.from_formula(
            "y ~ x1 + x2", _frame(), entity="entity", time="period", correlation="nonsense"
        )


def test_a_panel_without_a_second_period_is_rejected() -> None:
    """A one-row panel has no lag pair, so rho cannot be formed at all."""

    data = _frame().groupby("entity").head(1).reset_index(drop=True)
    with pytest.raises(ConsistencyError, match="consecutive periods"):
        PanelPcse.from_formula(
            "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
        ).fit()


def test_autocorrelation_combines_with_the_weight_types() -> None:
    """The transform and the weight scaling compose; neither may double-apply the other.

    This is the regression guard for the bug that swapped the aweight and iweight variances: the
    transformed design already carries ``sqrt(w)``, so passing it to the meat assembly together with
    ``weight_scale`` applied the weight twice.
    """

    data = _frame()
    data["w"] = (np.arange(len(data)) % 4 + 1).astype(float)
    unweighted = PanelPcse.from_formula(
        "y ~ x1 + x2", data, entity="entity", time="period", correlation="ar1"
    ).fit()
    for weight_type in ("aweight", "iweight"):
        weighted = PanelPcse.from_formula(
            "y ~ x1 + x2", data, entity="entity", time="period",
            correlation="ar1", weights=data["w"], weight_type=weight_type,
        ).fit()
        assert np.all(np.isfinite(np.asarray(weighted.params, dtype=float)))
        # A non-constant weight has to move the point estimate, but only slightly -- if the weight
        # were applied twice the change would be an order of magnitude larger.
        shift = float(
            np.max(np.abs(np.asarray(weighted.params, dtype=float)
                          - np.asarray(unweighted.params, dtype=float)))
        )
        assert 1e-6 < shift < 0.5, (weight_type, shift)
