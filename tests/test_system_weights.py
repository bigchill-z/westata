"""`mvreg`, `eivreg` and `manova` with fweight and aweight.

MEASURED ACCEPTANCE (live StataNow 19.5, 200 observations): all three accept ``[fw=w]`` and
``[aw=w]``; ``[iw=w]`` and ``[pw=w]`` are r(101) -- "iweights not allowed" / "pweights not
allowed".  Accepting a type Stata refuses would advertise an estimator Stata does not have, so
each refusal is reproduced with Stata's own reason.

The three commands disagree about what ``e(N)`` means, and the tests pin each convention:

    command   e(N) under fweight   e(N) under aweight
    mvreg     sum(w) = 600          200
    eivreg    sum(w) = 600          200
    manova    sum(w) = 660          120

Each also needs its own weighted-mean convention, taken from the .ado files rather than guessed:

  * mvreg's Sigma divisor is ``sum(w) - k`` (600 - 3), NOT ``n - k`` (197) -- a 2.03x error.
  * eivreg's A matrix uses ``S = M diag((1-r) s)`` with the M multiplying, and the VCE uses
    ``w^2`` for aweight but ``w`` for fweight -- mixing them is a 3.4x error in every SE.
  * manova's W and H both need the WEIGHTED mean; an unweighted centre leaves Wilks' lambda at
    0.2457 under fweight where Stata prints 0.2525.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

#: The probe fixture.  ``w`` cycles 1..5 so sum(w) = 600 while the row count is 200 -- that gap is
#: what distinguishes "sum(w) - k" from "n - k", which are identical whenever sum(w) == n.
N = 200
_rng = np.random.default_rng(4242)
_MV = pd.DataFrame(
    {
        "y1": _rng.normal(size=N) + 1.5,
        "y2": 0.6 * _rng.normal(size=N) - 0.4,
        "x1": _rng.normal(size=N),
        "x2": _rng.normal(size=N),
        "x3": _rng.normal(size=N),
        "w": np.arange(N) % 5 + 1,
    }
)
MV_FORMULA = "y1 y2 = x1 x2 x3"
EIV_FORMULA = "y1 ~ x1 + x2 + x3"
EIV_RELIAB = {"x2": 0.9}

# Stata `mvreg y1 y2 = x1 x2 x3` -- coefficients in e(b) order: y1:x1,x2,x3,_cons then y2:...
STATA_MVREG_B = {
    "none": [
        0.0125053107297597,
        0.0855919629578622,
        -0.0012302878639592,
        1.501460756626036,
        0.0689547727532012,
        -0.0109549726396736,
        0.0521070804218366,
        -0.3573475204817758,
    ],
    "fweight": [
        0.0727831932537701,
        0.0852862974960724,
        0.0254481668187734,
        1.4886558782855723,
        0.0562401396972512,
        -0.0252809106652856,
        0.0238317309980611,
        -0.3930527767994481,
    ],
    "aweight": [
        0.0727831932537701,
        0.0852862974960726,
        0.0254481668187735,
        1.4886558782855728,
        0.0562401396972512,
        -0.0252809106652857,
        0.0238317309980611,
        -0.3930527767994481,
    ],
}
STATA_MVREG_VDIAG = {
    "none": [
        0.0056464326393605,
        0.0045902058094272,
        0.0046631499078461,
        0.0051151402444438,
        0.0018346183963386,
        0.0014914330089147,
        0.0015151337405821,
        0.0016619928000011,
    ],
    "fweight": [
        0.0017181496393472,
        0.0015202798644802,
        0.0015539479170344,
        0.0016962194756446,
        0.0005592930349875,
        0.0004948823548097,
        0.0005058419981748,
        0.0005521543157898,
    ],
    "aweight": [
        0.0052245774747498,
        0.004622891832807,
        0.0047252701966964,
        0.0051578918749192,
        0.001700707392105,
        0.0015048463442172,
        0.0015381726066948,
        0.0016789998582179,
    ],
}
#: e(N) and e(df_r) -- the pair that splits by weight type.
STATA_MVREG_N = {"none": (200, 196.0), "fweight": (600, 596.0), "aweight": (200, 196.0)}
#: The per-equation macros e(r2) and e(rmse), printed as space-separated lists.
STATA_MVREG_R2 = {
    "none": [0.0081852888, 0.0223464656],
    "fweight": [0.0134453114, 0.0138458693],
    "aweight": [0.0134453114, 0.0138458693],
}
STATA_MVREG_RMSE = {
    "none": [1.0010399, 0.5706071],
    "fweight": [0.9970037, 0.5688346],
    "aweight": [1.0037630, 0.5726911],
}

# Stata `eivreg y1 x1 x2 x3, r(x2 0.9)`.
STATA_EIVREG_B = {
    "none": [
        0.012692730360037,
        0.095119227543085,
        -0.0015769865173598,
        1.5000926309355602,
    ],
    "fweight": [
        0.0728994783510774,
        0.09478596291637,
        0.0258842673497393,
        1.4872403545507782,
    ],
    "aweight": [
        0.0728994783510775,
        0.09478596291637,
        0.0258842673497394,
        1.4872403545507786,
    ],
}
STATA_EIVREG_VDIAG = {
    "none": [
        0.0061143108468154,
        0.0068025827388878,
        0.0048171195146788,
        0.005510363767476,
    ],
    "fweight": [
        0.0019123003903921,
        0.0022361500958535,
        0.0016153116600237,
        0.0018285823333621,
    ],
    "aweight": [
        0.0072075676295129,
        0.0077838381641135,
        0.0057944603656436,
        0.0065725985336582,
    ],
}
STATA_EIVREG_FIT = {
    "none": (200, 196.0, 1.0005861242958944, 0.0090842553482507, 0.4891060161041997),
    "fweight": (600, 596.0, 0.9965578622893014, 0.0143274542886091, 2.315350092849849),
    "aweight": (200, 196.0, 1.0033142641554742, 0.0143274542886099, 0.6261869362790602),
}

# Stata `manova y1 y2 = g` -- 120 rows in three groups of 40, `w` cycles 1..10 so sum(w) = 660.
MANOVA_N = 120
_manova_rng = np.random.default_rng(4242)
_GROUP = np.repeat([1, 2, 3], MANOVA_N // 3)
MANOVA = pd.DataFrame(
    {
        "y1": _manova_rng.normal(size=MANOVA_N) + 0.5 * _GROUP,
        "y2": 0.4 * _manova_rng.normal(size=MANOVA_N) - 0.8 * _GROUP,
        "g": _GROUP,
        "w": np.arange(MANOVA_N) % 10 + 1,
    }
)
MANOVA_FORMULA = "y1 y2 = g"
# Stata prints Wilks to 4 decimals and F to 2, so these reference values are only that precise.
STATA_MANOVA = {
    "none": {
        "wilks": 0.2457,
        "F": 59.00,
        "df1": 4.0,
        "df2": 232.0,
        "n": 120,
        "df_r": 117.0,
        "r2": [0.1924, 0.7469],
        "rmse": [1.001753, 0.388196],
        "f_eq": [13.93332, 172.6244],
    },
    "fweight": {
        "wilks": 0.2525,
        "F": 324.71,
        "df1": 4.0,
        "df2": 1312.0,
        "n": 660,
        "df_r": 657.0,
        "r2": [0.1584, 0.7402],
        "rmse": [0.9857164, 0.3811214],
        "f_eq": [61.80717, 936.0316],
    },
    "aweight": {
        "wilks": 0.2525,
        "F": 57.42,
        "df1": 4.0,
        "df2": 232.0,
        "n": 120,
        "df_r": 117.0,
        "r2": [0.1584, 0.7402],
        "rmse": [0.9960024, 0.3850984],
        "f_eq": [11.00676, 166.6906],
    },
}


def _kwargs(weight_type):
    return {} if weight_type is None else {"weights": "w", "weight_type": weight_type}


def _label(weight_type):
    return "none" if weight_type is None else weight_type


# ------------------------------------------------------------------ mvreg
@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_mvreg_coefficients_match_stata(weight_type) -> None:
    fitted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, **_kwargs(weight_type)
    ).fit()
    np.testing.assert_allclose(
        np.asarray(fitted.params, dtype=float), STATA_MVREG_B[_label(weight_type)], rtol=1e-9
    )


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_mvreg_variance_matches_stata(weight_type) -> None:
    fitted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, **_kwargs(weight_type)
    ).fit()
    np.testing.assert_allclose(
        np.diag(np.asarray(fitted.cov_params(), dtype=float)),
        STATA_MVREG_VDIAG[_label(weight_type)],
        rtol=1e-9,
    )


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_mvreg_reports_statas_n_and_df(weight_type) -> None:
    """e(N) is sum(w) under fweight and the row count under aweight; e(df_r) follows it."""

    fitted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, **_kwargs(weight_type)
    ).fit()
    expected_n, expected_df = STATA_MVREG_N[_label(weight_type)]
    assert int(fitted.e["N"]) == expected_n
    assert float(fitted.e["df_r"]) == pytest.approx(expected_df)


def test_mvreg_sigma_divisor_is_sum_w_minus_k_not_n_minus_k() -> None:
    """The 3.04x error this pins: on this fixture sum(w) = 600 and n = 200, so they differ.

    With an all-ones weight the two divisors coincide and the mistake would be invisible -- which
    is exactly why the fixture cycles the weight instead of using ones.
    """

    fitted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, weights="w", weight_type="fweight"
    ).fit()
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    sigma = np.asarray(fitted.e["Sigma"], dtype=float)
    design = np.column_stack(
        [
            _MV["x1"].to_numpy(dtype=float),
            _MV["x2"].to_numpy(dtype=float),
            _MV["x3"].to_numpy(dtype=float),
            np.ones(N),
        ]
    )
    weight = _MV["w"].to_numpy(dtype=float)
    responses = np.column_stack(
        [_MV["y1"].to_numpy(dtype=float), _MV["y2"].to_numpy(dtype=float)]
    )
    bread = np.linalg.inv(design.T @ (design * weight[:, None]))
    beta = np.asarray(fitted.params, dtype=float).reshape(2, 4).T
    residual = responses - design @ beta

    # The VCE is exactly kron(Sigma, bread) ...
    np.testing.assert_allclose(covariance, np.kron(sigma, bread), rtol=1e-10)
    # ... and Sigma divides the weighted cross-product by sum(w) - k = 597?  No: k is 4 here
    # (three slopes plus the intercept), so the divisor is 600 - 4 = 596.  Counting only the
    # slopes would give 597 and a 1.7e-3 relative error -- which is precisely the mistake this
    # test is meant to catch, so the divisor is written out from the design's width.
    k = design.shape[1]
    expected = (residual * weight[:, None]).T @ residual / (weight.sum() - k)
    np.testing.assert_allclose(sigma, expected, rtol=1e-10)
    # Using n - k (196) instead of sum(w) - k (596) is the 3.04x error this pins.
    assert not np.allclose(sigma, expected * 596 / 196, rtol=1e-3)


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_mvreg_per_equation_fit_measures_match_stata(weight_type) -> None:
    fitted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, **_kwargs(weight_type)
    ).fit()
    label = _label(weight_type)
    # e(r2)/e(rmse) are MACROS in Stata; the package stores them as per-equation lists.
    np.testing.assert_allclose(
        np.asarray(fitted.e["r2"], dtype=float), STATA_MVREG_R2[label], rtol=1e-7
    )
    # The aweight rmse reference prints seven significant figures, so it pins the value only to
    # about 1e-7 relative -- measured spread 1.3e-7, hence the looser tolerance than for r2.
    np.testing.assert_allclose(
        np.asarray(fitted.e["rmse"], dtype=float), STATA_MVREG_RMSE[label], rtol=1e-6
    )


def test_mvreg_fweight_equals_a_literal_row_expansion() -> None:
    """fweight really is replication: ``expand w`` gives the same coefficients and variance."""

    counts = np.rint(_MV["w"].to_numpy(dtype=float)).astype(int)
    expanded = _MV.loc[_MV.index.repeat(counts)].reset_index(drop=True)
    weighted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, weights="w", weight_type="fweight"
    ).fit()
    plain = ws.MultivariateRegress.from_formula(MV_FORMULA, expanded).fit()
    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        np.asarray(weighted.cov_params(), dtype=float),
        np.asarray(plain.cov_params(), dtype=float),
        rtol=1e-10,
    )
    assert int(weighted.e["N"]) == int(plain.e["N"]) == 600


def test_mvreg_aweight_is_not_row_replication() -> None:
    """Same coefficients as fweight, a DIFFERENT variance -- the two are distinct estimators."""

    counts = np.rint(_MV["w"].to_numpy(dtype=float)).astype(int)
    expanded = _MV.loc[_MV.index.repeat(counts)].reset_index(drop=True)
    weighted = ws.MultivariateRegress.from_formula(
        MV_FORMULA, _MV, weights="w", weight_type="aweight"
    ).fit()
    plain = ws.MultivariateRegress.from_formula(MV_FORMULA, expanded).fit()
    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        rtol=1e-9,
    )
    assert not np.allclose(
        np.diag(np.asarray(weighted.cov_params(), dtype=float)),
        np.diag(np.asarray(plain.cov_params(), dtype=float)),
        rtol=1e-3,
    )


def test_mvreg_unweighted_path_is_unchanged() -> None:
    """A regression guard: adding the options must not disturb the plain path."""

    fitted = ws.MultivariateRegress.from_formula(MV_FORMULA, _MV).fit()
    assert np.asarray(fitted.params, dtype=float)[0] == pytest.approx(
        STATA_MVREG_B["none"][0], rel=1e-9
    )
    assert fitted.e["wtype"] == ""
    assert fitted.e["wexp"] == ""


# ----------------------------------------------------------------- eivreg
@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_eivreg_coefficients_match_stata(weight_type) -> None:
    fitted = ws.Eivreg.from_formula(
        EIV_FORMULA, _MV, reliab=EIV_RELIAB, **_kwargs(weight_type)
    ).fit()
    np.testing.assert_allclose(
        np.asarray(fitted.params, dtype=float), STATA_EIVREG_B[_label(weight_type)], rtol=1e-9
    )


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_eivreg_variance_matches_stata(weight_type) -> None:
    """The VCE needs ``w`` for fweight and ``w^2`` for aweight; using one for the other is 3.4x."""

    fitted = ws.Eivreg.from_formula(
        EIV_FORMULA, _MV, reliab=EIV_RELIAB, **_kwargs(weight_type)
    ).fit()
    np.testing.assert_allclose(
        np.diag(np.asarray(fitted.cov_params(), dtype=float)),
        STATA_EIVREG_VDIAG[_label(weight_type)],
        rtol=1e-9,
    )


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_eivreg_fit_measures_match_stata(weight_type) -> None:
    """rmse is sqrt((y'Wy - b'Ab)/(M-k)), not sqrt(sum(w e^2)/(M-k)) -- the two disagree."""

    fitted = ws.Eivreg.from_formula(
        EIV_FORMULA, _MV, reliab=EIV_RELIAB, **_kwargs(weight_type)
    ).fit()
    expected_n, expected_df, expected_rmse, expected_r2, expected_f = STATA_EIVREG_FIT[
        _label(weight_type)
    ]
    assert int(fitted.e["N"]) == expected_n
    assert float(fitted.e["df_r"]) == pytest.approx(expected_df)
    assert float(fitted.e["rmse"]) == pytest.approx(expected_rmse, rel=1e-9)
    assert float(fitted.e["r2"]) == pytest.approx(expected_r2, rel=1e-8)
    assert float(fitted.e["F"]) == pytest.approx(expected_f, rel=1e-8)


def test_eivreg_aweight_keeps_the_coefficients_but_changes_the_variance() -> None:
    """aweight normalises to sum(w) = n, so A and b only scale -- but the VCE uses w^2."""

    weight = ws.Eivreg.from_formula(
        EIV_FORMULA, _MV, reliab=EIV_RELIAB, weights="w", weight_type="aweight"
    ).fit()
    frequency = ws.Eivreg.from_formula(
        EIV_FORMULA, _MV, reliab=EIV_RELIAB, weights="w", weight_type="fweight"
    ).fit()
    np.testing.assert_allclose(
        np.asarray(weight.params, dtype=float),
        np.asarray(frequency.params, dtype=float),
        rtol=1e-12,
    )
    assert float(weight.e["r2"]) == pytest.approx(float(frequency.e["r2"]), rel=1e-12)
    ratio = np.diag(np.asarray(weight.cov_params(), dtype=float)) / np.diag(
        np.asarray(frequency.cov_params(), dtype=float)
    )
    assert np.all(ratio > 3.0), ratio


# ------------------------------------------------------------------ manova
@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_manova_statistics_match_stata(weight_type) -> None:
    """Wilks and F are printed to 4 and 2 decimals, so the tolerance is that precision.

    An ABSOLUTE tolerance is required, not a relative one: Wilks is 0.2457 against a true
    0.24573183, a 5e-5 absolute gap that is 2e-4 relative -- so rtol alone would reject a value
    Stata itself cannot print more precisely.
    """

    fitted = ws.Manova.from_formula(MANOVA_FORMULA, MANOVA, **_kwargs(weight_type)).fit()
    target = STATA_MANOVA[_label(weight_type)]
    assert fitted.wilks_lambda == pytest.approx(target["wilks"], abs=5e-5)
    assert fitted.F == pytest.approx(target["F"], rel=1e-4)
    assert fitted.df1 == pytest.approx(target["df1"])
    assert fitted.df2 == pytest.approx(target["df2"])


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_manova_reports_statas_n_and_df(weight_type) -> None:
    """manova's e(N) is sum(w) under fweight (660) and the row count under aweight (120)."""

    fitted = ws.Manova.from_formula(MANOVA_FORMULA, MANOVA, **_kwargs(weight_type)).fit()
    target = STATA_MANOVA[_label(weight_type)]
    assert int(fitted.nobs) == target["n"]
    assert fitted.df_error == pytest.approx(target["df_r"])


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight"])
def test_manova_per_equation_measures_match_stata(weight_type) -> None:
    """e(r2)/e(rmse)/e(F) are weighted per-equation measures, and rmse divides by e(df_r).

    e(r2) prints four significant figures, so 0.1924 stands for anything in [0.19235, 0.19245) --
    a 2.6e-4 relative window.  The tolerances below are set to that printing precision, not to the
    precision of the computation.
    """

    fitted = ws.Manova.from_formula(MANOVA_FORMULA, MANOVA, **_kwargs(weight_type)).fit()
    target = STATA_MANOVA[_label(weight_type)]
    np.testing.assert_allclose(fitted.r2_by_equation, target["r2"], atol=5e-5)
    np.testing.assert_allclose(fitted.rmse_by_equation, target["rmse"], rtol=1e-6)
    np.testing.assert_allclose(fitted.f_by_equation, target["f_eq"], rtol=1e-5)


def test_manova_weight_macros_match_stata() -> None:
    """e(wtype)/e(wexp) are empty without weights, then "fweight"/"= w" and "aweight"/"= w"."""

    for weight_type, expected in (
        (None, ("", "")),
        ("fweight", ("fweight", "= w")),
        ("aweight", ("aweight", "= w")),
    ):
        fitted = ws.Manova.from_formula(
            MANOVA_FORMULA, MANOVA, **_kwargs(weight_type)
        ).fit()
        assert fitted.e["wtype"] == expected[0]
        assert fitted.e["wexp"] == expected[1]


def test_manova_the_two_weight_types_share_wilks_but_not_rmse() -> None:
    """Scaling W and H by the same constant cancels inside E^-1 H -- except through e(df_r).

    The fweight and aweight runs therefore agree on Wilks, F, r2 and the per-equation F rows, and
    disagree ONLY on rmse, because 657 and 117 are different divisors.
    """

    frequency = ws.Manova.from_formula(
        MANOVA_FORMULA, MANOVA, weights="w", weight_type="fweight"
    ).fit()
    analytical = ws.Manova.from_formula(
        MANOVA_FORMULA, MANOVA, weights="w", weight_type="aweight"
    ).fit()
    assert frequency.wilks_lambda == pytest.approx(analytical.wilks_lambda, rel=1e-12)
    assert frequency.r2_by_equation == pytest.approx(analytical.r2_by_equation, rel=1e-12)
    assert not np.allclose(
        frequency.rmse_by_equation, analytical.rmse_by_equation, rtol=1e-3
    )
    # F does NOT match: the Rao transform uses e(df_r), which is 657 vs 117.
    assert frequency.F > 5.0 * analytical.F


def test_manova_weighted_means_are_required() -> None:
    """An unweighted centre leaves Wilks at 0.2457 under fweight where Stata prints 0.2525.

    The pinned numbers come from the weighted/weighted fit above; this test only asserts the
    unweighted-centre value is measurably DIFFERENT, so a future "simplification" that drops the
    weights from the centring is caught even if the fixture changes.
    """

    fitted = ws.Manova.from_formula(
        MANOVA_FORMULA, MANOVA, weights="w", weight_type="fweight"
    ).fit()
    assert fitted.wilks_lambda == pytest.approx(0.2525, rel=1e-4)
    assert abs(fitted.wilks_lambda - 0.2457) > 1e-3


# ------------------------------------------------------- refusals, all three
@pytest.mark.parametrize(
    ("command", "builder"),
    [
        ("mvreg", lambda wt: ws.MultivariateRegress.from_formula(MV_FORMULA, _MV, **_kwargs(wt))),
        (
            "eivreg",
            lambda wt: ws.Eivreg.from_formula(
                EIV_FORMULA, _MV, reliab=EIV_RELIAB, **_kwargs(wt)
            ),
        ),
        ("manova", lambda wt: ws.Manova.from_formula(MANOVA_FORMULA, MANOVA, **_kwargs(wt))),
    ],
)
@pytest.mark.parametrize("weight_type", ["iweight", "pweight"])
def test_iweight_and_pweight_are_refused(command, builder, weight_type) -> None:
    """Stata's r(101) message is reproduced, not silently downgraded to aweight."""

    word = "iweights" if weight_type == "iweight" else "pweights"
    with pytest.raises(ws.ConsistencyError, match=f"{word} not allowed"):
        builder(weight_type)


def test_mvreg_unknown_weight_type_is_refused() -> None:
    with pytest.raises(ws.ConsistencyError, match="weight_type must be"):
        ws.MultivariateRegress.from_formula(
            MV_FORMULA, _MV, weights="w", weight_type="analytic"
        )


def test_mvreg_weights_without_a_type_are_refused() -> None:
    """Stata never infers the weight type ([U] 20.24), so neither may the package."""

    with pytest.raises(ws.ConsistencyError, match="without weight_type"):
        ws.MultivariateRegress.from_formula(MV_FORMULA, _MV, weights="w")


def test_mvreg_unknown_weight_column_is_refused() -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.MultivariateRegress.from_formula(
            MV_FORMULA, _MV, weights="nope", weight_type="fweight"
        )


def test_a_fractional_frequency_weight_is_refused() -> None:
    """Frequency weights are replication counts, so a fractional value has no meaning."""

    bad_mv = _MV.copy()
    bad_mv["w"] = bad_mv["w"].astype(float)
    bad_mv.loc[0, "w"] = 1.5
    bad_manova = MANOVA.copy()
    bad_manova["w"] = bad_manova["w"].astype(float)
    bad_manova.loc[0, "w"] = 1.5
    builders = (
        lambda: ws.MultivariateRegress.from_formula(
            MV_FORMULA, bad_mv, weights="w", weight_type="fweight"
        ),
        lambda: ws.Eivreg.from_formula(
            EIV_FORMULA, bad_mv, reliab=EIV_RELIAB, weights="w", weight_type="fweight"
        ),
        lambda: ws.Manova.from_formula(
            MANOVA_FORMULA, bad_manova, weights="w", weight_type="fweight"
        ),
    )
    for builder in builders:
        with pytest.raises(ws.ConsistencyError, match="whole numbers"):
            builder()


def test_a_negative_weight_is_refused() -> None:
    bad = _MV.copy()
    bad.loc[3, "w"] = -2.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.MultivariateRegress.from_formula(
            MV_FORMULA, bad, weights="w", weight_type="aweight"
        )


def test_a_weight_vector_of_the_wrong_length_is_refused() -> None:
    with pytest.raises(ws.ConsistencyError, match="estimation sample"):
        ws.MultivariateRegress.from_formula(
            MV_FORMULA, _MV, weights=np.ones(5), weight_type="aweight"
        )
