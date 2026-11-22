"""Weight support for ``didregress`` / ``xtdidregress``.

Stata's accept/reject set was measured, not guessed.  On a 40-unit x 6-period
panel::

    didregress (y) (tw) [fw=w], group(entity) time(period)     accepted
    didregress (y) (tw) [aw=w], group(entity) time(period)     accepted
    didregress (y) (tw) [pw=w], group(entity) time(period)     accepted
    didregress (y) (tw) [iw=w], group(entity) time(period)     r(101)

and the panel spelling adds one more rule, again measured rather than inferred
from the ``.ado``::

    xtdidregress (y) (tw) [aw=vw], ...   -> r(199) weight must be constant
                                            within variable entity

Note that the *pooled* command accepts exactly the same varying weights, so the
constancy rule belongs to ``xtdidregress`` alone.  ``fweight`` must be integral
(``r(401)``) and negative weights are refused by all three types (``r(402)``).

Two behaviours here are easy to get wrong and are pinned explicitly:

* ``e(N)`` splits the way the command reports it -- ``fweight`` counts the
  weights, ``aweight``/``pweight`` count rows.  The coefficient is *identical*
  under all three, so a test that only compared ``b`` would pass while ``e(N)``
  was wrong by a factor of 2.5.
* a zero weight means "drop the observation".  PyFixest refuses zero weights
  outright, so the estimator must remove those rows itself; measured, the result
  then equals the unweighted fit on the surviving rows exactly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.errors import ConsistencyError
from westata.estimators.did import DIDRegress, PanelDIDRegress

# --------------------------------------------------------------------- references
#: Stata, ``didregress (y) (tw) [w=cw], group(entity) time(period)``.
STATA = {
    None: {
        "N": 240.0,
        "df_r": 39.0,
        "G": 40.0,
        "b": 1.2173106926520414,
        "V": 0.01821643215415516,
    },
    "fweight": {
        "N": 600.0,
        "df_r": 39.0,
        "G": 40.0,
        "b": 1.1862157066839794,
        "V": 0.01684139176419773,
    },
    "aweight": {
        "N": 240.0,
        "df_r": 39.0,
        "G": 40.0,
        "b": 1.1862157066839791,
        "V": 0.019189209833660577,
    },
    "pweight": {
        "N": 240.0,
        "df_r": 39.0,
        "G": 40.0,
        "b": 1.1862157066839791,
        "V": 0.019189209833660577,
    },
}

#: Stata, ``xtdidregress (y) (tw) [w=cw], group(entity) time(period)``.
STATA_PANEL = {
    None: {"N": 240.0, "df_r": 39.0, "G": 40.0, "b": 1.2173106926520414, "V": 0.015167329776421034},
    "fweight": {"N": 600.0, "df_r": 39.0, "G": 40.0, "b": 1.1862157066839794, "V": 0.015733779152387082},
    "aweight": {"N": 240.0, "df_r": 39.0, "G": 40.0, "b": 1.1862157066839791, "V": 0.015977282007425535},
    "pweight": {"N": 240.0, "df_r": 39.0, "G": 40.0, "b": 1.1862157066839791, "V": 0.015977282007425535},
}

#: Stata, zero weights for the first ten rows: those rows are *dropped*.
STATA_ZERO = {
    "N": 230.0,
    "df_r": 38.0,
    "G": 39.0,
    "b": 1.2168259049409451,
    "V": 0.018604961664515227,
}


# --------------------------------------------------------------------------- data
def did_frame() -> pd.DataFrame:
    """40 units x 6 periods, half treated from period 4 (the probe fixture)."""

    rng = np.random.default_rng(2024)
    n_units, n_periods = 40, 6
    entity = np.repeat(np.arange(n_units), n_periods)
    period = np.tile(np.arange(1, n_periods + 1), n_units)
    rows = entity.size
    treated = np.repeat((np.arange(n_units) % 2 == 1).astype(float), n_periods)
    post = (period >= 4).astype(float)
    x = rng.normal(size=rows)
    y = (
        1.0
        + 0.4 * x
        + 0.6 * treated
        + 0.5 * post
        + 1.2 * treated * post
        + 0.3 * rng.normal(size=rows)
        + np.repeat(rng.normal(size=n_units), n_periods)
    )
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "entity": entity,
            "period": period,
            "tw": treated * post,
            # constant within a panel, integral: the only shape xtdidregress takes
            "cw": np.repeat((np.arange(n_units) % 4 + 1).astype(float), n_periods),
            # varies inside a panel: refused by xtdidregress, fine for didregress
            "vw": (np.arange(rows) % 4 + 1).astype(float),
        }
    )


def _fit(frame, weights=None, weight_type=None, *, panel=False):
    cls = PanelDIDRegress if panel else DIDRegress
    kwargs = {} if weights is None else dict(weights=weights, weight_type=weight_type)
    return cls.from_variables(
        "y", "tw", frame, group="entity", time="period", **kwargs
    ).fit()


def _tw(result):
    index = list(result.param_names).index("tw")
    return float(np.asarray(result.params)[index]), float(
        np.asarray(result.cov_params())[index, index]
    )


# ------------------------------------------------------------------ Stata agreement
@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight", "pweight"])
def test_didregress_matches_stata_for_every_accepted_weight(weight_type):
    frame = did_frame()
    kwargs = {} if weight_type is None else dict(weights=frame["cw"], weight_type=weight_type)
    result = DIDRegress.from_variables(
        "y", "tw", frame, group="entity", time="period", **kwargs
    ).fit()

    target = STATA[weight_type]
    b, var = _tw(result)
    assert b == pytest.approx(target["b"], abs=1e-12)
    assert var == pytest.approx(target["V"], rel=1e-11)
    assert float(result.e["N"]) == target["N"]
    assert float(result.e["df_r"]) == target["df_r"]
    assert float(result.e["N_clust"]) == target["G"]


@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight", "pweight"])
def test_xtdidregress_matches_stata_for_every_accepted_weight(weight_type):
    frame = did_frame()
    kwargs = {} if weight_type is None else dict(weights=frame["cw"], weight_type=weight_type)
    result = PanelDIDRegress.from_variables(
        "y", "tw", frame, group="entity", time="period", **kwargs
    ).fit()

    target = STATA_PANEL[weight_type]
    b, var = _tw(result)
    assert b == pytest.approx(target["b"], abs=1e-12)
    assert var == pytest.approx(target["V"], rel=1e-11)
    assert float(result.e["N"]) == target["N"]
    assert float(result.e["df_r"]) == target["df_r"]


# ------------------------------------------------------------- structural wiring
def test_the_point_estimate_is_identical_under_all_three_weight_types():
    """A weight test that only compared ``b`` would not distinguish them."""

    frame = did_frame()
    base = _fit(frame, frame["cw"], "fweight")
    base_b, _ = _tw(base)
    for weight_type in ("aweight", "pweight"):
        b, _ = _tw(_fit(frame, frame["cw"], weight_type))
        assert b == pytest.approx(base_b, abs=1e-12)

    # ... and all three still differ from the UNWEIGHTED fit, so the weights do
    # reach the estimator rather than being silently dropped.
    unweighted_b, _ = _tw(_fit(frame))
    assert abs(base_b - unweighted_b) > 0.02


def test_e_n_counts_weights_only_for_fweight():
    """``fweight`` reports 600, ``aweight``/``pweight`` report 240 rows."""

    frame = did_frame()
    assert float(_fit(frame, frame["cw"], "fweight").e["N"]) == 600.0
    assert float(_fit(frame, frame["cw"], "aweight").e["N"]) == 240.0
    assert float(_fit(frame, frame["cw"], "pweight").e["N"]) == 240.0
    assert float(_fit(frame).e["N"]) == 240.0


def test_aweight_and_pweight_carry_the_same_variance_here():
    """Measured: on this fixture Stata cannot tell them apart, and neither can we."""

    frame = did_frame()
    _, var_aw = _tw(_fit(frame, frame["cw"], "aweight"))
    _, var_pw = _tw(_fit(frame, frame["cw"], "pweight"))
    assert var_aw == pytest.approx(var_pw, rel=1e-12)
    # fweight, by contrast, changes the variance and the N in the scale factor.
    _, var_fw = _tw(_fit(frame, frame["cw"], "fweight"))
    assert abs(var_fw - var_aw) / var_aw > 0.05


def test_constant_one_weights_reproduce_the_unweighted_fit():
    frame = did_frame()
    plain = _fit(frame)
    ones = _fit(frame, np.ones(len(frame)), "aweight")
    assert _tw(ones)[0] == pytest.approx(_tw(plain)[0], rel=1e-10)
    assert _tw(ones)[1] == pytest.approx(_tw(plain)[1], rel=1e-9)
    assert float(ones.e["N"]) == float(plain.e["N"])


def test_scaling_every_weight_leaves_the_aweight_fit_unchanged():
    """``aweight`` is scale-free: only the ratios matter."""

    frame = did_frame()
    base_b, base_v = _tw(_fit(frame, frame["cw"], "aweight"))
    scaled_b, scaled_v = _tw(_fit(frame, frame["cw"] * 7.0, "aweight"))
    assert scaled_b == pytest.approx(base_b, abs=1e-12)
    assert scaled_v == pytest.approx(base_v, rel=1e-10)


def test_a_zero_weight_drops_the_row_like_stata_does():
    """Measured: ``[aw=zw]`` with ten zeros equals the unweighted 230-row fit."""

    frame = did_frame()
    weights = np.ones(len(frame))
    weights[:10] = 0.0

    result = _fit(frame, weights, "aweight")
    b, var = _tw(result)
    assert b == pytest.approx(STATA_ZERO["b"], abs=1e-12)
    # rel=1e-9, not 1e-10: pyfixest's within-transform and its cluster meat are re-derived per run, so
    # the same fit varies at the 3e-10 level between invocations. This test was measured failing on
    # nobody's change -- running the file twice in a row passed once and failed once -- so the tighter
    # tolerance was pinning optimiser noise rather than the formula.
    assert var == pytest.approx(STATA_ZERO["V"], rel=1e-9)
    assert float(result.e["N"]) == STATA_ZERO["N"]
    assert float(result.e["df_r"]) == STATA_ZERO["df_r"]
    assert float(result.e["N_clust"]) == STATA_ZERO["G"]
    # The retained sample really is the survivors, not the full frame.
    assert result.model_data.shape[0] == 230


def test_varying_weights_survive_in_the_pooled_command_but_not_the_panel_one():
    """``didregress`` takes them; ``xtdidregress`` raises Stata's r(199)."""

    frame = did_frame()
    _fit(frame, frame["vw"], "aweight")  # must not raise
    with pytest.raises(ConsistencyError, match=r"weight must be constant within"):
        _fit(frame, frame["vw"], "aweight", panel=True)


def test_weight_expression_reports_the_column_name():
    frame = did_frame()
    weighted = _fit(frame, frame["cw"], "aweight")
    assert weighted.e["wtype"] == "aweight"
    assert weighted.e["wexp"] == "= cw"

    bare = _fit(frame, np.asarray(frame["cw"]), "aweight")
    assert bare.e["wtype"] == "aweight"
    assert bare.e["wexp"] == ""


def test_unweighted_fits_do_not_post_wtype_or_wexp():
    """Stata makes these keys absent, not empty -- measured on the bare fit."""

    result = _fit(did_frame())
    assert "wtype" not in result.e
    assert "wexp" not in result.e


def test_weights_follow_the_rows_through_subsetting():
    """``subset=`` restricts the frame; the weights must follow it."""

    frame = did_frame()
    keep = frame["entity"] < 20
    subset = frame.loc[keep].reset_index(drop=True)

    direct = _fit(subset, subset["cw"], "aweight")
    via_subset = DIDRegress.from_variables(
        "y",
        "tw",
        frame,
        group="entity",
        time="period",
        subset=keep.to_numpy(),
        weights=frame["cw"],
        weight_type="aweight",
    ).fit()
    assert _tw(via_subset)[0] == pytest.approx(_tw(direct)[0], abs=1e-12)
    assert _tw(via_subset)[1] == pytest.approx(_tw(direct)[1], rel=1e-11)


def test_weights_stay_aligned_when_rows_are_dropped_for_missingness():
    frame = did_frame()
    frame.loc[[3, 17, 44], "y"] = np.nan
    result = _fit(frame, frame["cw"], "aweight")
    # The three incomplete rows are gone from the retained sample.
    assert result.model_data.shape[0] == len(frame) - 3
    # ... and the weights that survived are those of the surviving rows, so the
    # fit equals the one on the already-clean frame (weighted, like-for-like).
    clean = frame.dropna().reset_index(drop=True)
    reference = _fit(clean, clean["cw"], "aweight")
    assert _tw(result)[0] == pytest.approx(_tw(reference)[0], abs=1e-12)
    assert _tw(result)[1] == pytest.approx(_tw(reference)[1], rel=1e-11)


# ------------------------------------------------------------------- refusals
def test_iweight_is_refused_with_statas_rcode():
    frame = did_frame()
    with pytest.raises(ConsistencyError, match=r"r\(101\).*iweights not allowed"):
        DIDRegress.from_variables(
            "y",
            "tw",
            frame,
            group="entity",
            time="period",
            weights=frame["cw"],
            weight_type="iweight",
        )


def test_the_panel_constancy_rule_applies_to_every_accepted_weight():
    """Measured: even ``fweight`` raises r(199) under ``xtdidregress``."""

    frame = did_frame()
    for weight_type in ("fweight", "aweight", "pweight"):
        with pytest.raises(ConsistencyError, match=r"weight must be constant"):
            _fit(frame, frame["vw"], weight_type, panel=True)


def test_fractional_frequency_weights_are_refused():
    frame = did_frame()
    with pytest.raises(ConsistencyError, match=r"noninteger frequency weights"):
        DIDRegress.from_variables(
            "y",
            "tw",
            frame,
            group="entity",
            time="period",
            weights=frame["cw"] + 0.5,
            weight_type="fweight",
        )


def test_negative_weights_are_refused_for_every_type():
    frame = did_frame()
    weights = np.asarray(frame["cw"], dtype=float).copy()
    weights[0] = -1.0
    for weight_type in ("fweight", "aweight", "pweight"):
        with pytest.raises(ConsistencyError, match=r"negative weights"):
            DIDRegress.from_variables(
                "y",
                "tw",
                frame,
                group="entity",
                time="period",
                weights=weights,
                weight_type=weight_type,
            )


def test_weights_without_a_weight_type_are_refused():
    frame = did_frame()
    with pytest.raises(ValueError, match=r"without weight_type"):
        DIDRegress.from_variables(
            "y", "tw", frame, group="entity", time="period", weights=frame["cw"]
        )


def test_an_unknown_weight_type_is_refused():
    frame = did_frame()
    with pytest.raises(ValueError, match=r"unknown weight_type"):
        DIDRegress.from_variables(
            "y",
            "tw",
            frame,
            group="entity",
            time="period",
            weights=frame["cw"],
            weight_type="not-a-weight",
        )


def test_a_weight_type_without_weights_is_refused():
    frame = did_frame()
    with pytest.raises(ValueError, match=r"without weights"):
        DIDRegress.from_variables(
            "y", "tw", frame, group="entity", time="period", weight_type="aweight"
        )


def test_a_positional_array_of_the_wrong_length_is_refused():
    frame = did_frame()
    with pytest.raises(ConsistencyError, match=r"entries but the data have"):
        DIDRegress.from_variables(
            "y",
            "tw",
            frame,
            group="entity",
            time="period",
            weights=np.ones(10),
            weight_type="aweight",
        )


def test_a_series_that_does_not_cover_the_rows_is_refused():
    frame = did_frame()
    with pytest.raises(ConsistencyError, match=r"does not cover every row"):
        DIDRegress.from_variables(
            "y",
            "tw",
            frame,
            group="entity",
            time="period",
            weights=pd.Series(np.ones(10), index=np.arange(10)),
            weight_type="aweight",
        )
