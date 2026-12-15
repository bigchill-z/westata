"""``truncreg`` / ``intreg``: ``vce(robust)`` and ``vce(cluster g)``, and why ``vce(opg)`` is refused.

This family used to accept only ``cov_type="nonrobust"`` and reject everything else with a
``ValueError``. Stata implements three of the four VCEs for it, and two of them reproduce exactly.

MEASURED on StataNow 19.5 -- ``truncreg y x1 x2, ll(0.5)`` on the fixture in ``_frame`` (308 rows
survive the truncation at 0.5), with 8 clusters::

    vce        se (x1, x2, _cons, /sigma)
    oim        0.11343    0.08470699  0.1617522   0.07282593
    robust     0.10123088 0.09299814  0.14969376  0.06415154
    cluster    0.07797021 0.0507377   0.09723469  0.02889724
    opg        0.12828255 0.07802428  0.17754827  0.08321681

``oim``/``robust``/``cluster`` reproduce to ~3e-7. ``opg`` does NOT: Stata's opg standard errors are
1.2672 / 0.8390 / 1.1861 / 1.2972 times its robust ones -- the ratio is not constant, so it cannot be
a factor difference, and an OPG built from this family's per-observation scores lands within 0.1% of
the ROBUST answer instead. That means Stata scores a different parameterisation of the scale, so the
option is refused rather than approximated.

``e(vce)``/``e(vcetype)`` were missing on BOTH paths and are now published; ``e(b)``/``e(V)`` were
right the whole time, which is exactly the kind of hole a numeric comparison cannot catch.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _inference_data():
    x1, x2, u = np.random.default_rng(2024).normal(size=(3, 500))
    y = 1 + 0.8 * x1 - 0.5 * x2 + u
    return pd.DataFrame(dict(y=y, x1=x1, x2=x2, lo=np.floor(y), hi=np.floor(y) + 1,
                             g=np.arange(500) % 14, w=1 + np.arange(500) % 3, cut=0.1 * x1))


@pytest.mark.parametrize("interval", [True, False])
def test_duplicate_labels_preserve_sample_and_cluster_alignment(interval):
    data = _inference_data()
    data.loc[::19, "x1"] = np.nan
    data["off"] = data.x2 * 0.05
    model, formula, options = (
        (ws.IntervalRegress, "lo hi ~ x1 + x2", {}) if interval else
        (ws.TruncatedRegress, "y ~ x1 + x2", {"lower": "cut"})
    )
    duplicate = data.copy()
    duplicate.index = [f"row{i % 250}" for i in range(len(data))]
    keep = data.x1.notna()
    if not interval:
        keep &= data.y > data.cut
    for weighted in (False, True):
        def fit(frame):
            estimator = model.from_formula(
                formula, frame, offset="off", pweight="w" if weighted else None, **options
            )
            assert estimator._model_data.index.equals(frame.index[keep])
            if weighted:
                return estimator.fit()
            return estimator.fit(cov_type="cluster", cov_kwds={"groups": frame.g})

        reference = fit(data)
        result = fit(duplicate)
        assert result.nobs == keep.sum()
        np.testing.assert_allclose(result.params, reference.params, rtol=1e-12)
        np.testing.assert_allclose(result.cov_params(), reference.cov_params(), rtol=1e-12)


def test_intreg_cluster_preserves_right_censored_observations():
    """StataNow 19.5 intreg lo hi x, vce(cluster g)."""
    x, u = np.random.default_rng(56).normal(size=(2, 300))
    y = 0.6 * x + u
    data = pd.DataFrame(dict(x=x, lo=np.floor(y), hi=np.floor(y) + 1, g=np.arange(300) % 17))
    data.loc[y > 1, "hi"] = np.nan
    data.loc[y < -1, "lo"] = np.nan
    data.loc[0, ["lo", "hi"]] = np.nan
    data.loc[1, "x"] = np.nan
    fit = ws.IntervalRegress.from_formula("lo hi ~ x", data).fit(
        cov_type="cluster", cov_kwds={"groups": data.g}
    )
    assert [fit.e[k] for k in ("N", "N_lc", "N_rc", "N_int")] == [298, 60, 63, 175]
    assert fit.e["ll"] == pytest.approx(-398.24521518957545, abs=1e-9)
    np.testing.assert_allclose(fit.params, [
        -0.020922883050192215, 0.8335828034929592, 0.22477452421063443,
    ], rtol=1e-8)
    np.testing.assert_allclose(fit.bse, [
        0.08084468312050232, 0.08199201971248694, 0.06158665204248217,
    ], rtol=1e-8)


@pytest.mark.parametrize("vce,truncated,interval", [
    ("robust", 135.58147572717462, 422.0513368128349),
    ("cluster", 201.15454287995166, 263.1009456309414),
    ("opg", 109.7965847813011, 310.32969055261856),
    ("pweight", 105.27338245316778, 346.63084571576655),
])
def test_limited_model_tests_match_stata(vce, truncated, interval):
    """StataNow 19.5 truncreg y x1 x2, ll(0) and intreg lo hi x1 x2."""
    from scipy.stats import chi2

    data = _inference_data()
    weight = "w" if vce == "pweight" else None
    options = dict(cov_type=None if weight else vce)
    if vce == "cluster":
        options["cov_kwds"] = {"groups": data.g}
    models = [
        ws.TruncatedRegress.from_formula("y ~ x1 + x2", data, lower=0, pweight=weight),
        ws.IntervalRegress.from_formula("lo hi ~ x1 + x2", data, pweight=weight),
    ]
    for model, target in zip(models, [truncated, interval]):
        result = model.fit(**options)
        e = result.e
        assert result.df_model == e["df_m"] == 2
        assert e["chi2type"] == ("LR" if model is models[1] and vce == "opg" else "Wald")
        assert e["chi2"] == pytest.approx(target, rel=5e-7 if model is models[0] else 1e-9)
        assert e["p"] == pytest.approx(chi2.sf(e["chi2"], 2), rel=1e-12, abs=0)
        if vce == "cluster":
            assert e["N_clust"] == 14
    assert e["N_int"] == 500
    assert e["ll_0"] == pytest.approx(-1781.499836493193 if weight else -898.1755744815347, abs=1e-9)


def test_cluster_and_variable_limits_share_the_truncation_mask():
    data = _inference_data()
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", data, lower="cut")
    result = model.fit(cov_type="cluster", cov_kwds={"groups": data.g})
    assert result.nobs == 368
    assert result.e["chi2"] == pytest.approx(249.80239314320502, rel=1e-7)
    kept = data.loc[data.y > data.cut, "g"]
    filtered = model.fit(cov_type="cluster", cov_kwds={"clusters": kept})
    np.testing.assert_allclose(result.cov_params(), filtered.cov_params(), rtol=1e-12)


def test_truncated_lrmodel_vce_compatibility():
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _inference_data(), lower=0)
    e = model.fit(cov_type="opg", lrmodel=True).e
    assert e["chi2type"] == "LR"
    assert e["chi2"] == pytest.approx(142.35874829906072, abs=1e-8)
    with pytest.raises(ws.ConsistencyError, match="lrmodel"):
        model.fit(cov_type="robust", lrmodel=True)

#: StataNow 19.5, in Stata's order (x1, x2, _cons, /sigma).
STATA = {
    "oim": [0.11343, 0.08470699, 0.1617522, 0.07282593],
    "robust": [0.10123088, 0.09299814, 0.14969376, 0.06415154],
    "cluster": [0.07797021, 0.0507377, 0.09723469, 0.02889724],
    "opg": [0.12828255, 0.07802428, 0.17754827, 0.08321681],
}

#: The package puts the intercept first, so the comparison is done by name.
_ORDER = ("x1", "x2", "Intercept", "/sigma")


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(71)
    n = 500
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.8 * x1 - 0.4 * x2 + rng.normal(size=n)
    data = pd.DataFrame({"y": y, "x1": x1, "x2": x2, "g": np.arange(n) % 8})
    # Left-truncated at 0.5: every retained y is above the truncation point, which `truncreg`
    # requires, and only 308 of the 500 rows survive.
    return data[data["y"] > 0.5].reset_index(drop=True)


def _fit(cov_type: str | None = None, cov_kwds=None):
    frame = _frame()
    extra: dict = {}
    if cov_type is not None:
        extra["cov_type"] = cov_type
    if cov_kwds is not None:
        extra["cov_kwds"] = cov_kwds
    return ws.TruncatedRegress.from_formula("y ~ x1 + x2", frame, lower=0.5).fit(**extra)


def _errors_in_stata_order(result) -> np.ndarray:
    names = list(result.param_names)
    positions = [names.index(name) for name in _ORDER]
    return np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))[positions]


def test_the_fixture_loses_rows_to_the_truncation() -> None:
    """A guard on the fixture: if nothing were truncated the test would prove less."""

    assert len(_frame()) == 308


def test_robust_matches_stata() -> None:
    errors = _errors_in_stata_order(_fit("robust"))
    np.testing.assert_allclose(errors, STATA["robust"], rtol=1e-5, atol=1e-9)


def test_cluster_matches_stata() -> None:
    frame = _frame()
    errors = _errors_in_stata_order(
        _fit("cluster", {"groups": frame["g"].to_numpy()})
    )
    np.testing.assert_allclose(errors, STATA["cluster"], rtol=1e-5, atol=1e-9)


def test_the_point_estimates_are_the_same_under_every_vce() -> None:
    """A VCE changes the standard errors and nothing else."""

    plain = np.asarray(_fit().params, dtype=float)
    for cov_type in ("robust", "cluster"):
        kwds = {"groups": _frame()["g"].to_numpy()} if cov_type == "cluster" else None
        other = np.asarray(_fit(cov_type, kwds).params, dtype=float)
        # rtol 1e-8, not 1e-10: the robust/cluster routes re-optimise through the weighted routine
        # (with unit weights) rather than the analytic-Newton path, so they land within ~1e-10 of
        # the same optimum -- a tighter bound would be pinning optimiser noise.
        np.testing.assert_allclose(other, plain, rtol=1e-8)


def test_e_vce_is_published_on_every_path() -> None:
    """`e(vce)`/`e(vcetype)` were missing on both the unweighted and the weighted route."""

    assert _fit().e["vce"] == "oim"
    assert _fit().e["vcetype"] == ""
    assert _fit("robust").e["vce"] == "robust"
    assert _fit("robust").e["vcetype"] == "Robust"
    assert _fit("cluster", {"groups": _frame()["g"].to_numpy()}).e["vce"] == "cluster"


def test_the_observed_information_matches_stata() -> None:
    errors = _errors_in_stata_order(_fit())
    np.testing.assert_allclose(errors, STATA["oim"], rtol=1e-5, atol=1e-9)


def test_opg_is_now_implemented() -> None:
    """SUPERSEDED REFUSAL: the non-constant opg/robust ratio was the CLUE, not the obstacle.

    A ratio that varies across parameters means the two matrices have a different STRUCTURE. OPG here
    is ``(sum_i s_i s_i')^-1`` -- the inverse of the outer product, with NO bread -- which reproduces
    Stata to 1e-8. See ``tests/test_limited_opg.py`` for the measured values.
    """

    result = _fit("opg")
    assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))
    assert result.e["vce"] == "opg"


def test_the_opg_ratio_is_genuinely_not_constant() -> None:
    """The evidence behind refusing: the per-entry ratios differ enough to rule out one factor."""

    ratios = np.asarray(STATA["opg"]) / np.asarray(STATA["robust"])
    assert not np.allclose(ratios, ratios[0], rtol=1e-3)
    # And a single small-sample factor cannot explain them either.
    assert abs(float(np.std(ratios)) / float(np.mean(ratios))) > 0.1


def test_an_unknown_cov_type_is_rejected() -> None:
    """`bootstrap` WAS THE STAND-IN HERE AND IS NOW IMPLEMENTED, so the subject moved to a value that
    is genuinely unknown. Keeping the old spelling would have made the refusal test pass by checking
    a capability that now exists -- the fourth time in this session a "must refuse" test has had to
    move as the package grew.
    """

    with pytest.raises(ValueError, match="cov_type"):
        _fit("nonsense")


def test_cluster_needs_groups() -> None:
    with pytest.raises(Exception, match="groups|cluster"):
        ws.TruncatedRegress.from_formula("y ~ x1 + x2", _frame(), lower=0.5).fit(
            cov_type="cluster"
        )


def test_cluster_needs_at_least_two_groups() -> None:
    frame = _frame()
    with pytest.raises(Exception, match="two clusters"):
        ws.TruncatedRegress.from_formula("y ~ x1 + x2", frame, lower=0.5).fit(
            cov_type="cluster", cov_kwds={"groups": np.zeros(len(frame))}
        )


def test_the_weighted_robust_path_still_works() -> None:
    """The same routine backs the pweight route, which must not regress."""

    frame = _frame()
    frame["w"] = (np.arange(len(frame)) % 4 + 1).astype(float)
    result = ws.TruncatedRegress.from_formula(
        "y ~ x1 + x2", frame, lower=0.5, pweight="w"
    ).fit()
    assert result.e["vce"] == "robust"
    assert result.e["wtype"] == "pweight"
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
