"""``xtpcse [iw=w]``: Sigma is a WEIGHT-AVERAGED cross-product, not a plain mean.

options.md 之二十七 carried this as a 1.3% gap through several rounds. Two separate errors kept it
open; both are recorded here because either one alone would have hidden the answer.

ERROR 1 -- THE FIXTURE. `xtpcse.ado:159-170` refuses, with r(459), an iweight that is not constant
within a time period when panels are correlated (the default):

    capture assert `wtvar' == `wtvar'[_n-1] if `timevar'==`timevar'[_n-1] & `touse' & `touse'[_n-1]
    if _rc { di in red "weights must be constant within time period ..." ; exit 459 }

Every earlier probe used per-observation weights, so it was measuring a path Stata itself rejects.

ERROR 2 -- THE DECODING. `xtpcse.ado:747` re-tssets BACKWARDS (`tsset timevar ivar`, commented
"yes! backwards"), so inside getSigma `L.delta.e` steps across PANELS within one period. With that
reading the element is a weight-averaged cross-product:

    Sigma_ij = sum_t w_t e_it e_jt / sum_t w_t

not `sum_t e_it e_jt / T`.

MEASURED on StataNow 19.5 (40 panels x 8 periods, period-constant iweight):

    [iw=w]  .05773171, .05082955, .02088127      (x1, x2, _cons)
    [aw=w]  .06311011, .05556493, .02282661

Both now reproduce to every digit; aweight had already worked because the ado resets wtvar to 1
after its sqrt transform, so the asymmetry never appeared there.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

# This package stores the intercept as "Intercept"; Stata prints "_cons". Looked up by name, not position --
# this package order is (Intercept, x1, x2) and Stata's is (x1, x2, _cons).
STATA_AW = {"x1": 0.06311011, "x2": 0.05556493, "Intercept": 0.02282661}
STATA_IW = {"x1": 0.05773171, "x2": 0.05082955, "Intercept": 0.02088127}


def _frame(seed: int = 4401, panels: int = 40, periods: int = 8) -> pd.DataFrame:
    """Weights vary BY PERIOD only -- the shape Stata accepts for a correlated-panel fit."""

    rng = np.random.default_rng(seed)
    period_weight = np.abs(rng.normal(loc=1.0, scale=0.4, size=periods)) + 0.2
    rows = []
    for gi in range(panels):
        effect = rng.normal() * 0.5
        for ti in range(periods):
            rows.append((gi + 1, ti + 1, effect, rng.normal(), rng.normal()))
    d = pd.DataFrame(rows, columns=["g", "t", "ge", "e", "u"])
    d["x1"] = rng.normal(size=len(d))
    d["x2"] = rng.normal(size=len(d))
    d["y"] = 1.0 + 0.6 * d["x1"] - 0.3 * d["x2"] + d["ge"] + d["u"]
    d["w"] = period_weight[d["t"].to_numpy() - 1]
    return d


def _errors(weight_type: str) -> dict[str, float]:
    frame = _frame()
    model = ws.PanelPcse.from_formula(
        "y ~ x1 + x2",
        frame,
        entity="g",
        time="t",
        weights=frame["w"].to_numpy(),
        weight_type=weight_type,
    )
    fitted = model.fit()
    names = [str(name) for name in fitted.param_names]
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return dict(zip(names, [float(v) for v in values]))


def test_iweight_standard_errors_match_stata() -> None:
    """THE FIX: this was 0.7%-6.7% off with a plain-mean Sigma."""

    produced = _errors("iweight")
    for name, expected in STATA_IW.items():
        assert produced[name] == pytest.approx(expected, abs=5e-9), name


def test_aweight_standard_errors_still_match_stata() -> None:
    """aweight was already exact and must not have moved; it never reaches the weighted branch."""

    produced = _errors("aweight")
    for name, expected in STATA_AW.items():
        assert produced[name] == pytest.approx(expected, abs=5e-9), name


def test_the_two_weights_give_different_answers() -> None:
    """If they agreed, the period weights would be doing nothing and the test above would be vacuous."""

    iterated = _errors("iweight")
    analytic = _errors("aweight")
    assert iterated["x1"] != pytest.approx(analytic["x1"], rel=1e-4)


def test_the_fixture_weight_is_constant_within_each_period() -> None:
    """THE PRECONDITION Stata enforces with r(459). Asserted so the fixture cannot drift into one the
    command would reject -- which is what invalidated every earlier measurement."""

    frame = _frame()
    spread = frame.groupby("t")["w"].agg(lambda s: float(s.max() - s.min()))
    assert float(spread.max()) == pytest.approx(0.0, abs=1e-12)


def test_the_weight_does_vary_across_periods() -> None:
    """... and it must not be constant overall, or again nothing is being measured."""

    frame = _frame()
    per_period = sorted(frame.groupby("t")["w"].first().to_numpy())
    assert per_period[-1] / per_period[0] > 1.5


def test_the_coefficients_are_unaffected_by_the_weight_type_choice() -> None:
    """Both VCEs sit on the same point estimate; only the variance moves."""

    frame = _frame()
    params = {}
    for weight_type in ("iweight", "aweight"):
        model = ws.PanelPcse.from_formula(
            "y ~ x1 + x2",
            frame,
            entity="g",
            time="t",
            weights=frame["w"].to_numpy(),
            weight_type=weight_type,
        )
        params[weight_type] = np.asarray(model.fit().params, dtype=float)
    np.testing.assert_allclose(params["iweight"], params["aweight"], rtol=1e-12)
