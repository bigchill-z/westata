"""Selection equations with categorical terms and noncontiguous outcome rows."""

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _sample(heckman):
    rng = np.random.default_rng(4401)
    z, x, u, v = rng.normal(size=(4, 400))
    if heckman:
        t = (0.5 + 0.8 * z + u > 0).astype(float)
        y = np.where(t > 0, 1 + 0.5 * t + 0.3 * x + v, np.nan)
    else:
        t = (0.6 + 0.7 * z + u > 0).astype(float)
        y = 1 + 0.5 * t + 0.4 * x + v
    return pd.DataFrame(dict(y=y, x=x, t=t, z=z, g=np.arange(400) % 3))


@pytest.mark.parametrize("heckman,rhs,ll,probabilities", [
    (True, "z * C(g)", -551.1818557486504,
     [0.5256890210560151, 0.7776666394956784, 0.5084022807544306]),
    (True, "z + C(g, base=1)", -553.1993435646081,
     [0.5183736865447166, 0.7857401832040076, 0.5402512463224668]),
    (False, "z * C(g)", -759.401988655435,
     [0.5778913411990312, 0.7824846931722932, 0.5305978693280096]),
    (False, "z + C(g, base=1)", -761.4735169385721,
     [0.5686179905353042, 0.7913651568283057, 0.564563795728792]),
])
def test_selection_factors_match_stata(heckman, rhs, ll, probabilities):
    """StataNow 19.5, c.z##i.g or z ib1.g with tight convergence tolerances."""
    frame = _sample(heckman)
    if heckman:
        model = ws.Heckman.from_formula(f"y ~ x + select(t ~ {rhs})", frame)
    else:
        model = ws.EndogenousTreatmentRegress.from_formula(f"y ~ x + treat(t ~ {rhs})", frame)
    result = model.fit(method="ml")
    assert result.e["ll"] == pytest.approx(ll, abs=1e-9)
    prediction = result.predict(kind="psel" if heckman else "ptrt")
    np.testing.assert_allclose(prediction[:3], probabilities, atol=1e-10, rtol=0)


def test_twostep_aligns_by_selection_even_when_all_outcomes_are_finite():
    data = _sample(True).fillna(0)
    result = ws.Heckman.from_formula("y ~ x + select(t ~ z * C(g))", data).fit(method="twostep")
    selected = data.t.to_numpy() == 1
    expected = result.predict(kind="xb") + result.e["lambda"] * result.predict(kind="mills")[selected]
    np.testing.assert_allclose(result.predict(kind="ycond"), expected, atol=1e-12, rtol=0)
    np.testing.assert_allclose(expected, result.fittedvalues, atol=1e-12, rtol=0)


@pytest.mark.parametrize("formula", [
    "y ~ x + select(t ~ C(g)",
    "y ~ x + select(t ~ z) + C(g)",
    "y ~ x + select(t ~ z + select(t ~ g))",
])
def test_invalid_selection_block_is_rejected(formula):
    with pytest.raises(ws.ConsistencyError):
        ws.Heckman.from_formula(formula, _sample(True))


def _incomplete_sample():
    data = _sample(True)
    selected = data.index[data.t == 1]
    censored = data.index[data.t == 0]
    data.loc[censored[:80], "x"] = np.nan
    data.loc[selected[:6], "x"] = np.nan
    data.loc[selected[6:10], "y"] = np.nan
    data.loc[censored[-3:], "z"] = np.nan
    data.index = 3 * data.index + 100
    return data


@pytest.mark.parametrize("method,expected", [
    ("ml", [1.6783466495113473, 0.33887891910430484, 0.42007599837925413,
            0.7389377018902965, -0.3465873573492585, -0.056455283188307254]),
    ("twostep", [1.6918396698013072, 0.33897588599052053, -0.3431821285953813,
                 0.4221196671074133, 0.7428882016056694]),
])
def test_missing_outcome_data_only_exclude_selected_rows(method, expected):
    """StataNow 19.5 heckman y x, select(t = z), with tight ML tolerances."""
    data = _incomplete_sample()
    result = ws.Heckman.from_formula("y ~ x + select(t ~ z)", data).fit(method=method)
    keep = data.z.notna() & ((data.t == 0) | (data.x.notna() & data.y.notna()))
    assert result.e["N"] == 387
    assert result.e["N_selected"] == 246
    np.testing.assert_array_equal(result.model_data.index, data.index[keep])
    np.testing.assert_allclose(result.params, expected, rtol=5e-9, atol=0)
    for kind in ("psel", "mills"):
        assert np.isfinite(result.predict(kind=kind)).sum() == 387
    if method == "ml":
        for kind in ("xb", "stdp", "ycond", "yexpected"):
            np.testing.assert_array_equal(np.isnan(result.predict(kind=kind)), data.loc[keep, "x"].isna())
    else:
        np.testing.assert_allclose(result.bse, [
            0.10992666196810962, 0.05908999817221023, 0.19091342919326457,
            0.07247147735202934, 0.08638096661073684,
        ], rtol=1e-10, atol=0)
        assert np.isfinite(result.predict(kind="ycond")).sum() == 246


def test_cluster_labels_follow_equation_specific_row_filter():
    data = _incomplete_sample()
    groups = np.arange(len(data)) % 24
    model = ws.Heckman.from_formula("y ~ x + select(t ~ z)", data)
    result = model.fit(method="ml", cov_type="cluster", cov_kwds={"groups": groups})
    np.testing.assert_allclose(result.bse, [
        0.09656577184094209, 0.062316644083360635, 0.07700939521245215,
        0.09164961700037391, 0.1468249034800143, 0.048332438245682535,
    ], rtol=1e-9, atol=0)
    filtered = groups[data.index.isin(result.model_data.index)]
    other = model.fit(method="ml", cov_type="cluster", cov_kwds={"groups": filtered})
    np.testing.assert_allclose(result.cov_params(), other.cov_params(), rtol=1e-12)


def test_weighted_missing_outcome_offset_only_masks_predictions_that_use_it():
    data = _incomplete_sample()
    data["off"] = data.x.fillna(0) * 0.1
    data["w"] = np.arange(len(data)) % 4 + 1.0
    data.loc[data.index[data.t == 0][80:90], "off"] = np.nan
    data.loc[data.index[data.t == 1][10:14], "off"] = np.nan
    result = ws.Heckman.from_formula(
        "y ~ x + select(t ~ z)", data, offset="off", pweight="w"
    ).fit(method="ml", cov_type="robust")
    assert result.e["N"] == 383
    assert result.e["N_selected"] == 242
    assert np.isfinite(result.predict(kind="psel")).all()
    for kind in ("xb", "stdp", "ycond", "yexpected"):
        assert np.isnan(result.predict(kind=kind)).sum() == 90
        assert np.isnan(result.predict(kind=kind, nooffset=True)).sum() == 80
