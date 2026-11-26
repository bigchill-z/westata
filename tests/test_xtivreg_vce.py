"""``xtivreg ..., vce(...)``: three forms, all exact against Stata.

Audit 6.9 recorded ``vce(conventional/robust/cluster/bootstrap/jackknife)`` as missing. The first three are
implemented and exact.

MEASURED on StataNow 19.5 (50 units x 8 periods, ``xtivreg y w (x = z), fe``):

    plain                 b .34220011   se .10103758
    vce(robust)           b .34220011   se .09804086
    vce(cluster id)       b .34220011   se .09804086

Ours reproduces all three to every digit, INCLUDING that cluster-equals-robust -- the cluster variable here IS the
panel, so the two coincide by construction, the same relationship measured for xtlogit in round 128.

A NOTE ON GETTING THE CALL RIGHT, per error.md 471: my first attempt used ``[x ~ z]`` (the ``IVGMM`` spelling) and was
correctly refused with a message naming ``(endog = z)``. The syntax differs BETWEEN this package's own estimators, so
"the option is missing" was not even reachable until the formula loaded.

STILL ABSENT: ``vce(bootstrap)`` and ``vce(jackknife)``. Stata supports both; they are recorded rather than
approximated.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.10103758, "robust": 0.09804086, "cluster": 0.09804086}


def _frame(seed: int = 4401, units: int = 50, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal() + effects[unit]
            z = rng.normal() + 0.8 * effects[unit] + 0.5 * x
            w = rng.normal()
            y = 1.0 + 0.5 * x + 0.3 * w + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, z, w, y))
    return pd.DataFrame(rows, columns=["id", "t", "x", "z", "w", "y"])


def _fit(**kwargs):
    model = ws.PanelIVRegress.from_formula(
        "y ~ w + (x = z)", _frame(), entity="id", time="t", method="fe"
    )
    return model.fit(**kwargs)


def _x_stats(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    position = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[position]),
        float(np.asarray(fitted.bse, dtype=float)[position]),
    )


def test_the_plain_estimate_matches_stata() -> None:
    slope, error = _x_stats(_fit())
    assert slope == pytest.approx(0.34220011, abs=1e-8)
    assert error == pytest.approx(STATA["plain"], abs=1e-8)


def test_robust_is_accepted_and_matches_stata() -> None:
    slope, error = _x_stats(_fit(cov_type="robust"))
    assert slope == pytest.approx(0.34220011, abs=1e-8)
    assert error == pytest.approx(STATA["robust"], abs=1e-8)


def test_cluster_matches_stata() -> None:
    frame = _frame()
    _, error = _x_stats(_fit(cov_type="cluster", cov_kwds={"groups": frame["id"]}))
    assert error == pytest.approx(STATA["cluster"], abs=1e-8)


def test_cluster_by_the_panel_equals_robust() -> None:
    """MEASURED: both .09804086. Clustering on the panel IS the panel-robust form, so equality is the correct answer
    rather than a sign the option was ignored."""

    frame = _frame()
    _, clustered = _x_stats(
        _fit(cov_type="cluster", cov_kwds={"groups": frame["id"]})
    )
    _, robust = _x_stats(_fit(cov_type="robust"))
    assert clustered == pytest.approx(robust, abs=1e-12)


def test_robust_differs_from_the_model_based_error() -> None:
    """The assertion that catches an accepted-but-ignored option: .09804086 against .10103758."""

    assert abs(STATA["robust"] - STATA["plain"]) > 1e-4
    assert _x_stats(_fit(cov_type="robust"))[1] != _x_stats(_fit())[1]


def test_the_point_estimate_does_not_move() -> None:
    """A VCE option estimates a variance, and the instrumented slope must be identical across all three."""

    assert _x_stats(_fit(cov_type="robust"))[0] == _x_stats(_fit())[0]


def test_bootstrap_and_jackknife_remain_absent() -> None:
    """Stata supports both here; this package does not. Asserted so the gap stays visible as a REFUSAL rather than
    surfacing later as an unexplained TypeError."""

    for kind in ("bootstrap", "jackknife"):
        with pytest.raises(Exception):
            _fit(cov_type=kind)


def test_the_bracket_formula_spelling_is_refused_with_guidance() -> None:
    """PER error.md 471: this package's OWN estimators disagree on the instrument syntax -- IVGMM takes `[x ~ z]` and
    xtivreg takes `(x = z)`. The refusal names the right one, which is why the mistake costs a minute rather than a
    round."""

    with pytest.raises(Exception, match="instrument block|endog"):
        ws.PanelIVRegress.from_formula(
            "y ~ w + [x ~ z]", _frame(), entity="id", time="t", method="fe"
        )
