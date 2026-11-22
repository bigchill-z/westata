"""xtreg, fe weights: fweight reports expanded counts, aweight does not, pweight is refused.

MEASURED on StataNow 19.5 with a 37-panel x 2-period balanced panel built from auto.dta and a weight that is
CONSTANT WITHIN PANEL (sum(w)=146, mean(w)=1.972973):

    weight   e(b)                    e(V) diag                 e(N)  e(df_r)  e(rmse)
    none     [-268.13203, 11875.744] [4986.6265, 2328925.8]      74    36      2228.6049
    fweight  [-231.97277, 11156.608] [1417.9061, 655970.9]      146   108      1692.1765
    aweight  [-231.97277, 11156.608] [4253.7184, 1967912.7]      74    36      2086.6314
    pweight  r(101) weights not allowed
    iweight  r(101) weights not allowed
    weight varying within panel -> r(199) weight must be constant within panel

The three variance elements satisfy V_aweight = 3 * V_fweight exactly, and 3 = 108/36 is the ratio of the
expanded to the unexpanded residual degrees of freedom. That is the relationship the tests pin.

TWO DEFECTS this round fixed, both pre-existing:
  1. `self._weight_type` was assigned in __init__ and NEVER READ, so every weight type -- including the
     pweight Stata rejects -- silently took the aweight path.
  2. `_stata_scalars` computed `rss = resid @ resid`, unweighted. Stata's e(rmse) uses the WEIGHTED rss with
     the aweight normalisation, so the aweight rmse was wrong too (2236.7060 against Stata's 2086.6314).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError


def _panel_frame() -> pd.DataFrame:
    """37 panels x 2 periods with a weight that is constant within panel."""

    frame = pd.read_csv("docs/data/auto.csv")
    frame = frame.head(74).copy()
    frame["panel"] = np.repeat(np.arange(37), 2)
    frame["period"] = np.tile([1, 2], 37)
    frame["w_con"] = np.repeat(((np.arange(37) % 3) + 1), 2).astype(float)
    frame["w_var"] = ((frame.index % 5) + 1).astype(float)
    return frame


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _panel_frame()


def _fit(frame: pd.DataFrame, weight_type: str | None, column: str = "w_con"):
    kwargs = {}
    if weight_type is not None:
        kwargs = {"weights": frame[column].to_numpy(dtype=float), "weight_type": weight_type}
    model = ws.PanelOLS.from_formula(
        "price ~ mpg", frame, entity="panel", time="period", **kwargs
    )
    return model.fit()


def _variance(fitted) -> np.ndarray:
    return np.diag(np.asarray(fitted.cov_params(), dtype=float))


def _by_name(fitted) -> dict[str, float]:
    """Coefficients keyed by name.

    The package orders its design [Intercept, mpg] while Stata's e(b) prints [mpg, _cons]. Comparing
    positionally fails on correct numbers, and trusting a remembered position produced two wrong conclusions
    in round 26, so read by name.
    """

    names = [str(name) for name in fitted.params.index]
    values = np.asarray(fitted.params, dtype=float)
    return {name: float(value) for name, value in zip(names, values)}


def _variance_by_name(fitted) -> dict[str, float]:
    names = [str(name) for name in fitted.params.index]
    diagonal = np.diag(np.asarray(fitted.cov_params(), dtype=float))
    return {name: float(value) for name, value in zip(names, diagonal)}


# --------------------------------------------------------------------------- measured targets


def test_unweighted_baseline_matches_stata(frame: pd.DataFrame) -> None:
    """Verified FIRST, because layering weights on an unverified baseline is how round 23 went wrong."""

    fitted = _fit(frame, None)
    params = _by_name(fitted)
    # Stata: e(b) mpg -268.13203, _cons 11875.744
    assert params["mpg"] == pytest.approx(-268.13203, rel=1e-7)
    assert params["Intercept"] == pytest.approx(11875.744, rel=1e-7)
    # Stata: e(V) diag mpg 4986.6265, _cons 2328925.8
    variances = _variance_by_name(fitted)
    assert variances["mpg"] == pytest.approx(4986.6265, rel=1e-6)
    assert variances["Intercept"] == pytest.approx(2328925.8, rel=1e-6)
    assert float(fitted.e["N"]) == 74
    assert float(fitted.e["df_r"]) == 36


def test_fweight_reports_expanded_counts(frame: pd.DataFrame) -> None:
    """fweight weights are replication counts, so e(N) and e(df_r) are the EXPANDED ones."""

    fitted = _fit(frame, "fweight")
    assert float(fitted.e["N"]) == 146, "e(N) must be sum(w), not the row count"
    assert float(fitted.e["df_r"]) == 108, "df_r must be the expanded N - G - K + 1"


def test_fweight_variance_matches_stata(frame: pd.DataFrame) -> None:
    fitted = _fit(frame, "fweight")
    # Stata: e(V) diag mpg 1417.9061, _cons 655970.9
    variances = _variance_by_name(fitted)
    assert variances["mpg"] == pytest.approx(1417.9061, rel=1e-6)
    assert variances["Intercept"] == pytest.approx(655970.9, rel=1e-6)


def test_aweight_variance_matches_stata(frame: pd.DataFrame) -> None:
    fitted = _fit(frame, "aweight")
    # Stata: e(V) diag mpg 4253.7184, _cons 1967912.7
    variances = _variance_by_name(fitted)
    assert variances["mpg"] == pytest.approx(4253.7184, rel=1e-6)
    assert variances["Intercept"] == pytest.approx(1967912.7, rel=1e-6)
    assert float(fitted.e["N"]) == 74, "aweight does NOT expand, unlike fweight"


def test_fweight_and_aweight_agree_on_coefficients(frame: pd.DataFrame) -> None:
    """Same panels up to replication, so the point estimates coincide -- only the scaling differs."""

    fweight = _by_name(_fit(frame, "fweight"))
    aweight = _by_name(_fit(frame, "aweight"))
    assert set(fweight) == set(aweight)
    for name in fweight:
        assert fweight[name] == pytest.approx(aweight[name], rel=1e-9), name


def test_variance_ratio_is_the_residual_df_ratio(frame: pd.DataFrame) -> None:
    """V_a / V_f = df_f / df_a exactly, on EVERY element including the off-diagonal.

    Pinning the ratio rather than only the diagonals is what catches a scaling that happens to be right on
    the intercept but wrong on the cross term.
    """

    fweight = np.asarray(_fit(frame, "fweight").cov_params(), dtype=float)
    aweight = np.asarray(_fit(frame, "aweight").cov_params(), dtype=float)
    ratio = aweight / fweight
    np.testing.assert_allclose(ratio, np.full_like(ratio, 3.0), rtol=1e-9)


def test_weighted_rmse_uses_the_weighted_rss(frame: pd.DataFrame) -> None:
    """e(rmse) is sqrt(WSS/df) with the aweight normalisation, NOT sqrt(sum(e^2)/df).

    The unweighted form gives 2236.7060 for aweight where Stata reports 2086.6314, so this assertion
    distinguishes the two and would have caught the pre-existing defect.
    """

    aweight = _fit(frame, "aweight")
    assert float(aweight.e["rmse"]) == pytest.approx(2086.6314, rel=1e-6)

    fweight = _fit(frame, "fweight")
    assert float(fweight.e["rmse"]) == pytest.approx(1692.1765, rel=1e-6)


def test_unweighted_rmse_is_unchanged(frame: pd.DataFrame) -> None:
    """The weighted-rss change must not move the unweighted path."""

    assert float(_fit(frame, None).e["rmse"]) == pytest.approx(2228.6049, rel=1e-6)


# --------------------------------------------------------------------------- refusals


@pytest.mark.parametrize("weight_type", ["pweight", "iweight", "pw", "iw"])
def test_refuses_the_weight_types_stata_refuses(frame: pd.DataFrame, weight_type: str) -> None:
    """Stata: r(101) weights not allowed for xtreg, fe pweight/iweight."""

    with pytest.raises(ConsistencyError, match=r"r\(101\)|not pweight|not iweight"):
        _fit(frame, weight_type)


def test_refuses_a_weight_varying_within_panel(frame: pd.DataFrame) -> None:
    """Stata: r(199) weight must be constant within panel."""

    with pytest.raises(ConsistencyError, match=r"constant within panel|r\(199\)"):
        _fit(frame, "fweight", column="w_var")


def test_refuses_an_unknown_weight_type(frame: pd.DataFrame) -> None:
    with pytest.raises(ConsistencyError, match="weight_type must be one of"):
        _fit(frame, "notaweight")


def test_refuses_weights_without_a_type(frame: pd.DataFrame) -> None:
    """Stata never guesses the weight type ([U] 20.24)."""

    # Raised as ValueError at construction time (from_formula validates before the model exists).
    with pytest.raises(ValueError, match="without weight_type"):
        ws.PanelOLS.from_formula(
            "price ~ mpg",
            frame,
            entity="panel",
            time="period",
            weights=frame["w_con"].to_numpy(dtype=float),
        )


# --------------------------------------------------------------------------- no side effects


def test_aweight_does_not_expand(frame: pd.DataFrame) -> None:
    """A guard against applying the fweight rescaling to aweight: their variances differ by exactly 3."""

    fweight = _fit(frame, "fweight")
    aweight = _fit(frame, "aweight")
    assert float(fweight.e["N"]) != float(aweight.e["N"])
    np.testing.assert_allclose(
        _variance(fweight) * 3.0, _variance(aweight), rtol=1e-8
    )
