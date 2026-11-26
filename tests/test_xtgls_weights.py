"""``xtgls`` takes ANALTIC weights and nothing else.

The mirror image of ``xtreg, mle`` (iweight only) and of ``xtpcse`` (aweight or iweight).

MEASURED (StataNow 19.5) on 20 entities x 6 periods: ``[fw=]``, ``[iw=]`` and ``[pw=]`` all
raise r(101) "weights not allowed"; ``[aw=]`` is accepted.  Unlike ``xtreg``, the weight does
NOT have to be constant within a panel -- a row-varying weight is accepted and moves the
estimates.

``xtgls.ado:121-152`` shows what aweight does: standardise to mean 1, multiply every column
(including the constant, whose replacement is ``cons = sqrt(www)``) by ``sqrt(www)``, then
``replace www = 1`` so that every later step -- the Sigma estimate included -- is effectively
unweighted.  Nothing is rescaled at the end, which is why e(N) stays at the row count.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError
from westata.estimators.panel_iv import PanelGls

#: Full-precision Stata output for every case below.  ``b`` and ``var`` are in Stata's own
#: parameter order (``x`` then ``_cons``); the package puts ``Intercept`` first, so the tests
#: below map by NAME and never by position.
STATA = {
    "none": {
        "b": (0.5485053169993901, 0.5327893065176071),
        "var": (0.0030570159377349164, 0.002401068688054128),
        "N": 120.0,
        "chi2": 98.41560819585422,
        "df_pear": 98.0,
        "n_cv": 20.0,
        "n_cr": 0.0,
        "wtype": "",
        "wexp": "",
    },
    "cw": {
        "b": (0.5131434014680929, 0.6138270946917875),
        "var": (0.0017495958168288485, 0.0013280996945231119),
        "N": 120.0,
        "chi2": 150.50113171138364,
        "df_pear": 98.0,
        "n_cv": 20.0,
        "n_cr": 0.0,
        "wtype": "aweight",
        "wexp": "= cw",
    },
    "vw": {
        "b": (0.4980403901968816, 0.5230233658334045),
        "var": (0.0029985602042682264, 0.002191957675606515),
        "N": 120.0,
        "chi2": 82.72111058980563,
        "df_pear": 98.0,
        "n_cv": 20.0,
        "n_cr": 0.0,
        "wtype": "aweight",
        "wexp": "= vw",
    },
    "cw_double": {
        "b": (0.5131434014680929, 0.6138270946917875),
        "var": (0.0017495958168288485, 0.0013280996945231119),
        "N": 120.0,
        "chi2": 150.50113171138364,
        "df_pear": 98.0,
        "n_cv": 20.0,
        "n_cr": 0.0,
        "wtype": "aweight",
        "wexp": "= cw_double",
    },
    "cw_iid": {
        "b": (0.557243582490458, 0.5081031758898766),
        "var": (0.00827659220062597, 0.007889669759474898),
        "N": 120.0,
        "chi2": 37.51790624688683,
        "df_pear": 117.0,
        "n_cv": 1.0,
        "n_cr": 0.0,
        "wtype": "aweight",
        "wexp": "= cw",
    },
    "cw_ar1": {
        "b": (0.5383827935434214, 0.6044728281115851),
        "var": (0.00043728789224784924, 0.005551734016137387),
        "N": 120.0,
        "chi2": 662.8494351710328,
        "df_pear": 97.0,
        "n_cv": 20.0,
        "n_cr": 1.0,
        "wtype": "aweight",
        "wexp": "= cw",
    },
}

#: ``cw`` doubled.  Stata normalises aweights to mean 1, so the two fits ARE the same fit --
#: e(wexp) is the only thing that differs.  This is a free check on the standardisation.
DOUBLE_TARGETS = STATA["cw"]


def panel() -> pd.DataFrame:
    rng = np.random.default_rng(11)
    n_entities, n_periods = 20, 6
    entity = np.repeat(np.arange(n_entities), n_periods)
    period = np.tile(np.arange(1, n_periods + 1), n_entities)
    n = entity.size
    x = rng.normal(size=n)
    y = 0.5 * x + 0.3 * rng.normal(size=n) + np.repeat(rng.normal(size=n_entities), n_periods)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "entity_": entity,
            "period_": period,
            "cw": np.repeat((np.arange(n_entities) % 4 + 1).astype(float), n_periods),
            "cw_double": np.repeat(
                (np.arange(n_entities) % 4 + 1).astype(float) * 2, n_periods
            ),
            "vw": (np.arange(n) % 4 + 1).astype(float),
        }
    )


def _fit(frame: pd.DataFrame, column: str | None, **kwargs) -> ws.StataResults:
    """Fit with the panel assumption EXPLICIT.

    The reference values in ``STATA`` were measured under ``panels(heteroskedastic)``, which used to be this
    package's default. It no longer is: Stata's ``xtgls`` defaults to ``panels(iid)``. MEASURED on StataNow 19.5:

        xtgls y x                      b .63416867   se .07051082
        xtgls y x, panels(iid)         b .63416867   se .07051082   (the SAME -- iid is the default)
        xtgls y x, panels(heterosk.)   b .62868744   se .05911299

    So every call here names the assumption, and the stored numbers keep the meaning they were measured with.
    """

    kwargs.setdefault("panels", "heteroskedastic")
    call = {"weights": frame[column], "weight_type": "aweight"} if column else {}
    return PanelGls.from_formula(
        "y ~ x", frame, entity="entity_", time="period_", **call, **kwargs
    ).fit()


@pytest.mark.parametrize(
    ("label", "column", "kwargs"),
    [
        ("none", None, {}),
        ("cw", "cw", {}),
        ("vw", "vw", {}),
        ("cw_double", "cw_double", {}),
        ("cw_iid", "cw", {"panels": "iid"}),
        ("cw_ar1", "cw", {"corr": "ar1"}),
    ],
)
def test_coefficients_and_covariance_match_stata(
    label: str, column: str | None, kwargs: dict
) -> None:
    """The aweight transform must reproduce Stata's numbers exactly, not approximately."""

    frame = panel()
    result = _fit(frame, column, **kwargs)
    target = STATA[label]

    stata_x, stata_cons = target["b"]
    assert float(result.params["x"]) == pytest.approx(stata_x, rel=1e-12, abs=0.0)
    assert float(result.params["Intercept"]) == pytest.approx(stata_cons, rel=1e-12, abs=0.0)

    stata_vx, stata_vcons = target["var"]
    assert float(result.bse["x"]) ** 2 == pytest.approx(stata_vx, rel=1e-10, abs=0.0)
    assert float(result.bse["Intercept"]) ** 2 == pytest.approx(
        stata_vcons, rel=1e-10, abs=0.0
    )


@pytest.mark.parametrize(
    ("label", "column", "kwargs"),
    [
        ("none", None, {}),
        ("cw", "cw", {}),
        ("cw_iid", "cw", {"panels": "iid"}),
        ("cw_ar1", "cw", {"corr": "ar1"}),
    ],
)
def test_scalars_match_stata(label: str, column: str | None, kwargs: dict) -> None:
    frame = panel()
    result = _fit(frame, column, **kwargs)
    target = STATA[label]

    for key in ("N", "chi2", "df_pear", "n_cv", "n_cr"):
        assert float(result.e[key]) == pytest.approx(target[key], rel=1e-10, abs=1e-9), key


def test_e_n_stays_at_the_row_count_under_aweight() -> None:
    """aweight is normalised to mean 1, so it never inflates the sample size.

    The opposite of ``xtreg, fe``, whose fweight reports the weight sum.  A doubled aweight
    column gives the SAME e(N) as the original, and the same estimates.
    """

    frame = panel()
    single = _fit(frame, "cw")
    doubled = _fit(frame, "cw_double")

    assert float(single.e["N"]) == 120.0
    assert float(doubled.e["N"]) == 120.0

    np.testing.assert_allclose(
        doubled.params[["Intercept", "x"]].to_numpy(),
        single.params[["Intercept", "x"]].to_numpy(),
        rtol=1e-13,
        atol=0.0,
    )
    np.testing.assert_allclose(
        doubled.bse[["Intercept", "x"]].to_numpy(),
        single.bse[["Intercept", "x"]].to_numpy(),
        rtol=1e-12,
        atol=0.0,
    )
    # ... and only the recorded expression differs.
    assert doubled.e["wexp"] != single.e["wexp"]


def test_a_row_varying_weight_is_accepted() -> None:
    """``vw`` changes within every panel.  ``xtreg`` would raise r(199) here; ``xtgls`` does not.

    Verified against Stata, which accepts the same column and reports different estimates.
    """

    frame = panel()
    varying = _fit(frame, "vw")
    constant = _fit(frame, "cw")
    plain = _fit(frame, None)

    assert float(varying.e["N"]) == 120.0
    assert varying.e["wtype"] == "aweight"
    # The fit really moved -- a silently-ignored weight would leave these identical.
    assert abs(float(varying.params["x"]) - float(plain.params["x"])) > 0.02
    assert abs(float(varying.params["x"]) - float(constant.params["x"])) > 0.01


def test_aweight_is_the_data_transform_not_a_sandwich() -> None:
    """A constant weight column must reproduce the unweighted fit EXACTLY.

    Standardising a constant column gives 1 everywhere, so every transformation Stata
    performs is the identity.  A robust/sandwich reading of aweight would not have this
    property -- and would also change the standard errors on a non-constant column, which
    the Stata comparison above already rules out.
    """

    frame = panel()
    frame["ones"] = 1.0
    weighted = _fit(frame, "ones")
    plain = _fit(frame, None)

    np.testing.assert_allclose(
        weighted.params[["Intercept", "x"]].to_numpy(),
        plain.params[["Intercept", "x"]].to_numpy(),
        rtol=1e-13,
        atol=0.0,
    )
    np.testing.assert_allclose(
        weighted.bse[["Intercept", "x"]].to_numpy(),
        plain.bse[["Intercept", "x"]].to_numpy(),
        rtol=1e-13,
        atol=0.0,
    )


def test_df_pear_charges_for_the_estimated_covariances() -> None:
    """``xtgls.ado:612``: ``df_pear = N - n_cv - n_cr - n_cf``.

    The estimated covariance elements are not free observations, and Stata charges for them:
    panels(iid) costs 1, panels(heteroskedastic) costs G=20, and panels(correlated) costs
    G(G+1)/2.  The old ``N - k`` printed 118 against Stata's 98 (and under panels(correlated)
    it would have been off by 208, since Stata's own answer there is NEGATIVE).
    """

    frame = panel()

    iid = _fit(frame, None, panels="iid")
    assert float(iid.e["df_pear"]) == 120.0 - 1 - 0 - 2

    hetero = _fit(frame, None)
    assert float(hetero.e["df_pear"]) == 120.0 - 20 - 0 - 2

    # corr(ar1) additionally estimates one common rho: n_cr = 1, one more degree charged.
    ar1 = _fit(frame, None, corr="ar1")
    assert float(ar1.e["n_cr"]) == 1.0
    assert float(ar1.e["df_pear"]) == 120.0 - 20 - 1 - 2


def test_the_weight_keys_are_absent_when_unweighted() -> None:
    """Measured: Stata does not post e(wtype)/e(wexp) at all without a weight.

    Not empty strings -- the keys are missing.  ``xtreg, mle`` behaves the same way, while
    ``mvreg``/``manova`` post empty strings; the convention is per command family.
    """

    frame = panel()
    plain = _fit(frame, None)
    assert "wtype" not in plain.e
    assert "wexp" not in plain.e

    weighted = _fit(frame, "cw")
    assert weighted.e["wtype"] == "aweight"
    assert weighted.e["wexp"] == "= cw"


def test_a_bare_array_has_no_column_name() -> None:
    """``e(wexp)`` is reconstructed from the Series name; a bare array has none."""

    frame = panel()
    result = PanelGls.from_formula(
        "y ~ x",
        frame,
        entity="entity_",
        time="period_",
        weights=frame["cw"].to_numpy(),
        weight_type="aweight",
    ).fit()

    assert result.e["wtype"] == "aweight"
    assert result.e["wexp"] == ""


@pytest.mark.parametrize(
    ("weight_type", "expected"),
    [
        ("fweight", "fweight"),
        ("fw", "fweight"),
        ("iweight", "iweight"),
        ("iw", "iweight"),
        ("pweight", "pweight"),
        ("pw", "pweight"),
    ],
)
def test_only_aweight_is_accepted(weight_type: str, expected: str) -> None:
    """Stata raises r(101) "weights not allowed" for every other type."""

    frame = panel()
    with pytest.raises(ConsistencyError, match=r"r\(101\)"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=frame["cw"],
            weight_type=weight_type,
        ).fit()


def test_a_weight_without_a_type_is_refused() -> None:
    """Stata never infers the weight type ([U] 20.24)."""

    frame = panel()
    with pytest.raises(ConsistencyError, match="weight_type"):
        PanelGls.from_formula(
            "y ~ x", frame, entity="entity_", time="period_", weights=frame["cw"]
        ).fit()


def test_an_unknown_weight_type_names_the_allowed_ones() -> None:
    frame = panel()
    with pytest.raises(ConsistencyError, match="fweight"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=frame["cw"],
            weight_type="nonsense",
        ).fit()


def test_a_weight_of_the_wrong_length_is_refused() -> None:
    frame = panel()
    with pytest.raises(ConsistencyError, match="weights have"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=np.ones(5),
            weight_type="aweight",
        ).fit()


def test_negative_and_non_finite_weights_are_refused() -> None:
    frame = panel()

    negative = frame["cw"].to_numpy().copy()
    negative[0] = -1.0
    with pytest.raises(ConsistencyError, match="non-negative"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=negative,
            weight_type="aweight",
        ).fit()

    not_finite = frame["cw"].to_numpy().copy()
    not_finite[0] = np.nan
    with pytest.raises(ConsistencyError, match="missing or infinite"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=not_finite,
            weight_type="aweight",
        ).fit()


def test_an_all_zero_weight_column_is_refused() -> None:
    """Standardising divides by the mean, so an all-zero column cannot be transformed."""

    frame = panel()
    frame["zero"] = 0.0
    with pytest.raises(ConsistencyError, match="average to zero"):
        PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="entity_",
            time="period_",
            weights=frame["zero"],
            weight_type="aweight",
        ).fit()


def test_the_weight_survives_the_entity_sort() -> None:
    """``from_formula`` SORTS the frame by (entity, time) before estimating.

    A weight array carried over positionally would attach to the wrong rows, and on a balanced
    panel the length still matches, so nothing would raise.  Shuffling the input must not
    change the answer.
    """

    frame = panel()
    reference = _fit(frame, "cw")

    shuffled = frame.sample(frac=1.0, random_state=99).reset_index(drop=True)
    # A Series keyed by the new row labels: it must follow the rows, not the positions.
    alternative = shuffled.copy()
    alternative["cw_keyed"] = shuffled["cw"]
    moved = PanelGls.from_formula(
        "y ~ x",
        alternative,
        entity="entity_",
        time="period_",
        weights=alternative["cw_keyed"],
        panels="heteroskedastic",
        weight_type="aweight",
    ).fit()

    np.testing.assert_allclose(
        moved.params[["Intercept", "x"]].to_numpy(),
        reference.params[["Intercept", "x"]].to_numpy(),
        rtol=1e-12,
        atol=0.0,
    )
