"""Tests for ``xtpcse`` weighting (aweight and iweight).

MEASURED against StataNow 19.5 on the fixture this file builds (100 firms x 14 years, seed 7900,
w = firm % 5 + 1 so sum(w) = 4200). ``xtpcse.ado:25`` declares ``[iweight aweight]``: those two
weight types and nothing else, and neither requires the weight to be constant within a panel.

The mechanism was read straight out of ``xtpcse.ado`` rather than guessed:

* **aweight** (lines 105-140) standardises w to mean 1, multiplies y and every regressor -- the
  constant included, replacing it with ``sqrt(w)`` and passing ``noconstant tsscons`` -- then
  resets the weight variable to 1 so that regress / getSigma / glsaccum all run UNWEIGHTED on
  the transformed data.
* **iweight** transforms nothing: the weight stays in place and threads through the regression,
  getSigma (where numerator and denominator both carry w, so a constant-within-panel weight
  cancels and Sigma is effectively unweighted) and glsaccum.

Both end up needing the same two ingredients: ``sqrt(scale)*X`` for the bread and the meat, and
a reported ``e(N)`` that is the ROW COUNT for aweight but the weight SUM for iweight -- the
opposite of ``xtreg`` and ``xtlogit``, where iweight leaves e(N) at the unweighted row count.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.panel_iv import PanelPcse
from westata.errors import ConsistencyError

N_UNITS = 100
N_PERIODS = 14

#: Every scalar below was captured from StataNow 19.5 with ``session.capture()``.
STATA = {
    "none": {
        "b": [0.02382710716468218, 0.04303174583180369],
        "var": [6.354107560576217e-04, 2.24779203403484e-04],
        "N": 1400,
        "sum_w": 1400,
        "rmse": 0.9867736664099828,
        "rss": 1361.2637316708394,
        "mss": 0.7975289303765294,
        "r2": 0.0005855308813529359,
    },
    "aweight": {
        "b": [0.03038751590670022, 0.042769063071276946],
        "var": [7.477744302277888e-04, 3.888239763604874e-04],
        "N": 1400,
        "sum_w": 1400,
        "rmse": 1.001760864859158,
        "rss": 1402.9277128479887,
        "mss": 1.4053637939852197,
        "r2": 0.0009194765970192975,
    },
    "iweight": {
        "b": [0.030387515906700215, 0.04276906307127695],
        "var": [2.077526647240139e-04, 8.655145007262653e-05],
        "N": 4200,
        "sum_w": 4200,
        "rmse": 1.0012834948702405,
        "rss": 4208.783138543966,
        "mss": 3.8734391344551113,
        "r2": 0.0009194765970194085,
    },
}


def panel_frame() -> pd.DataFrame:
    """The exact fixture the Stata reference numbers were measured on.

    Earlier in this round the check script rebuilt "the same" data with a different generator and
    every number disagreed; the panel here is byte-identical to the probe's, so any drift in the
    numbers below means the implementation changed, not the data.
    """

    rng = np.random.default_rng(7900)
    total = N_UNITS * N_PERIODS
    frame = pd.DataFrame(
        {
            "y": rng.normal(size=total),
            "x1": rng.normal(size=total),
            "firm": np.repeat(np.arange(N_UNITS), N_PERIODS),
            "year": np.tile(np.arange(1, N_PERIODS + 1), N_UNITS),
        }
    )
    frame["w"] = (frame["firm"] % 5 + 1).astype(float)
    return frame


FRAME = panel_frame()


def fit_case(case: str):
    frame = FRAME
    if case == "none":
        return PanelPcse.from_formula("y ~ x1", frame, entity="firm", time="year").fit()
    return PanelPcse.from_formula(
        "y ~ x1",
        frame,
        entity="firm",
        time="year",
        weights=frame["w"].to_numpy(dtype=float),
        weight_type=case,
    ).fit()


def by_name(result) -> dict[str, float]:
    """Read by NAME, never by position.

    The package orders this design as [Intercept, x1] while Stata prints [x1, _cons] -- reading by
    column position has already produced wrong conclusions twice in this project.
    """

    return dict(zip(result.param_names, result.params))


def variance_by_name(result, name: str) -> float:
    position = list(result.param_names).index(name)
    return float(result.cov[position, position])


@pytest.mark.parametrize("case", ["none", "aweight", "iweight"])
def test_coefficients_match_stata(case: str) -> None:
    """Both weighted fits reach Stata's point estimates to machine precision."""

    result = fit_case(case)
    params = by_name(result)
    for name, expected in zip(["x1", "Intercept"], STATA[case]["b"]):
        assert params[name] == pytest.approx(expected, rel=1e-10), f"{case} {name}"


@pytest.mark.parametrize("case", ["none", "aweight", "iweight"])
def test_standard_errors_match_stata(case: str) -> None:
    """The PCSE meat has to carry the weight too, or the iweight errors fall 5x short."""

    result = fit_case(case)
    for name, expected in zip(["x1", "Intercept"], STATA[case]["var"]):
        assert variance_by_name(result, name) == pytest.approx(expected, rel=1e-9), f"{case} {name}"


@pytest.mark.parametrize("case", ["none", "aweight", "iweight"])
def test_reported_n_follows_the_command(case: str) -> None:
    """e(N) is the row count for aweight and the weight SUM for iweight.

    This is the opposite of xtreg/xtlogit, where iweight leaves e(N) unweighted; the split is a
    property of the command, so it is asserted rather than derived.
    """

    result = fit_case(case)
    assert result.e["N"] == STATA[case]["N"]
    assert result.e["sum_w"] == pytest.approx(STATA[case]["sum_w"], rel=1e-12)


@pytest.mark.parametrize("case", ["none", "aweight", "iweight"])
def test_fit_statistics_match_stata(case: str) -> None:
    """rmse, rss, mss and r2 all reproduce, each from its own formula.

    mss is deliberately NOT checked as ``tss - rss``: for aweight Stata centres the TRANSFORMED
    response while for iweight it centres on the original scale with the weighted mean, and the
    two produce different mss from the same r2.
    """

    result = fit_case(case)
    expected = STATA[case]
    assert result.e["rmse"] == pytest.approx(expected["rmse"], rel=1e-9)
    assert result.e["rss"] == pytest.approx(expected["rss"], rel=1e-9)
    assert result.e["mss"] == pytest.approx(expected["mss"], rel=1e-9)
    assert result.e["r2"] == pytest.approx(expected["r2"], rel=1e-9)


def test_both_weight_types_share_one_r2_but_not_one_mss() -> None:
    """The measured oddity this round had to explain rather than assume away.

    Stata stores the same e(r2) for aweight and iweight (they agree to 1e-13) while e(mss) and
    e(rss) differ by the weight scale. Deriving r2 from mss/rss, or deriving mss from tss - rss,
    silently breaks one of the two cases.

    Note what is deliberately NOT asserted: that mss scales with mean(w). Both of mss's
    ingredients (the centred tss and rss) scale by exactly 3.0 here, but their DIFFERENCE does
    not -- 3 * 1.40536 = 4.216, while the measured iweight mss is 3.87344. A first version of
    this test asserted the ratio and failed for that reason; the numbers are pinned against
    Stata per case instead.
    """

    aweight = fit_case("aweight")
    iweight = fit_case("iweight")
    assert aweight.e["r2"] == pytest.approx(iweight.e["r2"], rel=1e-9)
    assert aweight.e["mss"] != pytest.approx(iweight.e["mss"], rel=1e-3)
    assert aweight.e["rss"] != pytest.approx(iweight.e["rss"], rel=1e-3)
    # Both component sums DO scale by mean(w)=3, which is where the intuition came from.
    assert iweight.e["rss"] == pytest.approx(FRAME["w"].mean() * aweight.e["rss"], rel=1e-9)


def test_weight_type_is_required_with_weights() -> None:
    """Stata never infers the weight type ([U] 20.24), so neither does this."""

    with pytest.raises(ConsistencyError, match="weight_type is required"):
        PanelPcse.from_formula(
            "y ~ x1", FRAME, entity="firm", time="year", weights=FRAME["w"].to_numpy()
        )


@pytest.mark.parametrize("weight_type", ["fweight", "pweight"])
def test_refused_weight_types_quote_r101(weight_type: str) -> None:
    """xtpcse.ado:25 declares [iweight aweight]; fweight and pweight raise r(101)."""

    with pytest.raises(ConsistencyError, match=r"r\(101\)"):
        PanelPcse.from_formula(
            "y ~ x1",
            FRAME,
            entity="firm",
            time="year",
            weights=FRAME["w"].to_numpy(),
            weight_type=weight_type,
        )


def test_unknown_weight_type_names_the_alternatives() -> None:
    with pytest.raises(ConsistencyError, match="weight_type must be one of"):
        PanelPcse.from_formula(
            "y ~ x1",
            FRAME,
            entity="firm",
            time="year",
            weights=FRAME["w"].to_numpy(),
            weight_type="not-a-weight",
        )


def test_weight_count_must_match_the_sample() -> None:
    with pytest.raises(ConsistencyError, match="entries but the sample has"):
        PanelPcse.from_formula(
            "y ~ x1",
            FRAME,
            entity="firm",
            time="year",
            weights=np.ones(7),
            weight_type="aweight",
        )


def test_negative_weights_are_refused() -> None:
    bad = FRAME["w"].to_numpy(dtype=float).copy()
    bad[0] = -1.0
    with pytest.raises(ConsistencyError, match="non-negative"):
        PanelPcse.from_formula(
            "y ~ x1", FRAME, entity="firm", time="year", weights=bad, weight_type="aweight"
        )


def test_weights_need_not_be_constant_within_panel() -> None:
    """Unlike xtreg/xtlogit, xtpcse accepts a weight that varies inside a panel.

    ``xtpcse.ado`` contains no constant-within-panel assertion (the only such assertions are in
    the deleted block for correlation(ar1)); the fit runs normally with a row-varying weight.
    """

    varying = (np.arange(len(FRAME)) % 4 + 1).astype(float)
    result = PanelPcse.from_formula(
        "y ~ x1", FRAME, entity="firm", time="year", weights=varying, weight_type="iweight"
    ).fit()
    assert np.all(np.isfinite(result.params))
    assert result.e["N"] == int(round(varying.sum()))


def test_constant_weights_of_one_reproduce_the_unweighted_fit() -> None:
    """A weight of 1 everywhere must leave every number untouched.

    For aweight mean(w)=1 so the transform is the identity; for iweight the reported N becomes the
    row count again. Anything that differs means the weighted branch is not neutral at w=1.
    """

    ones = np.ones(len(FRAME))
    base = fit_case("none")
    for case in ("aweight", "iweight"):
        weighted = PanelPcse.from_formula(
            "y ~ x1", FRAME, entity="firm", time="year", weights=ones, weight_type=case
        ).fit()
        assert by_name(weighted)["x1"] == pytest.approx(by_name(base)["x1"], rel=1e-12)
        assert variance_by_name(weighted, "x1") == pytest.approx(
            variance_by_name(base, "x1"), rel=1e-12
        )
        assert weighted.e["N"] == base.e["N"]
        assert weighted.e["r2"] == pytest.approx(base.e["r2"], rel=1e-12)


def test_weighted_fit_records_the_prefix_in_e() -> None:
    """e(wtype)/e(wexp) carry the prefix Stata stores, and stay absent when unweighted."""

    weighted = fit_case("iweight")
    assert weighted.e["wtype"] == "iweight"
    assert weighted.e["wexp"] == "= w"
    unweighted = fit_case("none")
    assert "wtype" not in unweighted.e
    assert "wexp" not in unweighted.e


def test_residuals_stay_on_the_original_scale() -> None:
    """``resid`` and ``fittedvalues`` must be the original-scale ones, and nobs the row count.

    StataResults validates the residual length against ``nobs``; handing it the weight sum for an
    iweight fit raises "resid has 1400 entries but nobs is 4200". The reported e(N) is the weight
    sum and lives in ``e`` instead.
    """

    result = fit_case("iweight")
    assert result.resid.shape[0] == len(FRAME)
    assert result.e["N"] == 4200
    assert result.resid == pytest.approx(FRAME["y"].to_numpy() - result.fittedvalues, abs=1e-12)
