"""``xtpcse`` weights: a column NAME is accepted, and ``aweight`` matches Stata exactly.

``xtpcse.sthlp:77`` -- "``iweight``s and ``aweight``s are allowed". ``fweight``/``pweight`` are refused
by Stata itself with r(101), which is what this package already did.

WHAT THIS ROUND ADDED: ``weights`` had to be an ARRAY. Stata's spelling is ``[aweight=w]``, so a
column name is the natural input and passing ``weights="w"`` used to die with
``could not convert string to float``. ``from_formula`` now resolves a string against the surviving
rows, which also means a name plus listwise deletion cannot misalign.

MEASURED on StataNow 19.5 (25 x 10 panel, `w` uniform on 0.5..2.0), standard errors in
(x1, x2, _cons) order::

    xtpcse y x1 x2              0.06708293, 0.06856871, 0.04688564
    xtpcse y x1 x2 [aw=w]       0.07051673, 0.07195876, 0.04756093
    xtpcse y x1 x2 [iw=w]       0.06209806, 0.06157481, 0.03810032

STATE: ``aweight`` matches to every printed digit. ``iweight`` does NOT -- measured ratios of ours to
Stata's are 1.0041 / 1.0063 / 1.1092, which are UNEQUAL, so this is a structural difference rather
than a missing scale factor (the diagnostic rule recorded in error.md #179).

What is already ruled out for the iweight gap: the COEFFICIENTS are identical to Stata's
(0.58845963, -0.32632383, 1.05745871 -- aweight and iweight share them, as Stata does), and ``e(rss)``
agrees to 1e-7 (343.9994327 against 343.999433). ``e(N)`` was 317 by rounding where Stata TRUNCATES
to 316; that is fixed, and it did not move the standard errors, so the remaining difference lives in
the Sigma construction for iweights specifically.

The iweight tests below assert the CURRENT behaviour honestly: coefficients match, and the standard
errors are recorded as outstanding rather than pinned to a value they do not reach.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, order (x1, x2, _cons).
STATA_UNWEIGHTED = (0.06708293, 0.06856871, 0.04688564)
STATA_AWEIGHT = (0.07051673, 0.07195876, 0.04756093)
STATA_IWEIGHT = (0.06209806, 0.06157481, 0.03810032)
STATA_COEF = (0.58845963, -0.32632383, 1.05745871)


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 10
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.6 * x1
        - 0.4 * x2
        + rng.normal(size=n)
        + np.repeat(rng.normal(0.0, 0.5, panels), periods)
    )
    weights = rng.uniform(0.5, 2.0, size=n)
    return pd.DataFrame(
        {"y": y, "x1": x1, "x2": x2, "cid": entity, "per": time, "w": weights}
    )


def _fit(weights=None, weight_type=None):
    return ws.PanelPcse.from_formula(
        "y ~ x1 + x2",
        _frame(),
        entity="cid",
        time="per",
        weights=weights,
        weight_type=weight_type,
    ).fit()


def _stata_order(result) -> list[float]:
    values = dict(
        zip(
            result.param_names,
            np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))),
        )
    )
    return [values["x1"], values["x2"], values["Intercept"]]


def test_a_weight_may_be_named_by_column() -> None:
    """The whole point of the change: `weights="w"` must work, not raise a float-conversion error."""

    assert _stata_order(_fit("w", "aweight")) == pytest.approx(
        STATA_AWEIGHT, rel=1e-7
    )


def test_a_column_name_equals_the_array_it_names() -> None:
    frame = _frame()
    by_name = ws.PanelPcse.from_formula(
        "y ~ x1 + x2", frame, entity="cid", time="per", weights="w", weight_type="aweight"
    ).fit()
    by_array = ws.PanelPcse.from_formula(
        "y ~ x1 + x2",
        frame,
        entity="cid",
        time="per",
        weights=frame["w"].to_numpy(dtype=float),
        weight_type="aweight",
    ).fit()
    np.testing.assert_allclose(
        np.asarray(by_name.params, dtype=float),
        np.asarray(by_array.params, dtype=float),
        rtol=1e-14,
    )


def test_an_unknown_weight_column_is_refused_by_name() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        _fit("nope", "aweight")


def test_unweighted_matches_stata() -> None:
    assert _stata_order(_fit()) == pytest.approx(STATA_UNWEIGHTED, rel=1e-7)


def test_aweight_coefficients_match_stata() -> None:
    values = dict(zip(_fit("w", "aweight").param_names, np.asarray(_fit("w", "aweight").params, dtype=float)))
    for name, expected in zip(("x1", "x2", "Intercept"), STATA_COEF):
        assert values[name] == pytest.approx(expected, rel=1e-7), name


def test_aweight_standard_errors_match_stata() -> None:
    assert _stata_order(_fit("w", "aweight")) == pytest.approx(STATA_AWEIGHT, rel=1e-7)


def test_iweight_coefficients_match_stata() -> None:
    """aweight and iweight share coefficients in Stata, and they do here too."""

    result = _fit("w", "iweight")
    values = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    for name, expected in zip(("x1", "x2", "Intercept"), STATA_COEF):
        assert values[name] == pytest.approx(expected, rel=1e-7), name


def test_iweight_reports_the_truncated_n() -> None:
    """`e(N)` is `int(sum(w))`, NOT a rounding. Measured: sum(w)=316.94 -> Stata reports 316."""

    assert _fit("w", "iweight").e["N"] == 316


def test_iweight_standard_errors_are_recorded_as_outstanding() -> None:
    """The gap this work did NOT close, pinned so it can neither be mistaken for exact nor drift.

    The ratios are unequal (1.0041 / 1.0063 / 1.1092), so this is a structural difference in the
    iweight Sigma, not a missing scale factor. Both halves are asserted on purpose.
    """

    errors = np.asarray(_stata_order(_fit("w", "iweight")), dtype=float)
    for ours, expected in zip(errors, STATA_IWEIGHT):
        assert ours == pytest.approx(expected, rel=0.2)
        assert ours != pytest.approx(expected, rel=1e-4)


def test_fweight_is_still_refused() -> None:
    """Stata raises r(101) 'weights not allowed'; refusing keeps parity rather than inventing one."""

    with pytest.raises(ConsistencyError, match="fweight"):
        _fit("w", "fweight")
