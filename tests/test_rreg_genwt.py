"""``rreg ..., genwt()``: the final biweights were computed and thrown away.

Audit 5.17 recorded ``genwt(newvar)`` as missing on ``RobustRegress``. The weights were already being computed inside
``_iterate`` and returned in its state dict -- nothing published them.

MEASURED on StataNow 19.5 (200 rows, ``rreg y x1 x2, genwt(rw)``):

    b[x1]        .55352638
    rw range     0 .. .99999961

Ours: b[x1] .553526, weights (0.0, 0.99999961) on 200 rows -- the same bounds to every digit.

WHY THE ZERO END MATTERS: a biweight is exactly zero once a residual exceeds the tuning constant, so those rows carry
NO weight in the final fit. Stata's maximum is .99999961 rather than 1 because the loop stops when the largest change
falls below `tolerance`, not at convergence to machine precision -- reproducing that stopping rule is what puts these
numbers on Stata's rather than one iteration past.

WHY IT IS NOT A PARAMETER: the weights describe how each ROW was treated, not the fit's degrees of freedom. They are
attached to the result as ``robust_weights`` and do not enter ``df_model``.

AND ``wlsiter()`` ON ``qreg`` IS A NO-OP IN STATS, which is worth recording rather than implementing: measured with
``wlsiter(5)`` and ``wlsiter(50)``, qreg returns b .52043085 and se .09757298 either way. It only seeds the interior
point search; it cannot change an answer that converges. That row stays open and the reason is written down.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"slope": 0.55352638, "weight_min": 0.0, "weight_max": 0.99999961}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.standard_t(3, size=n)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _fit():
    return ws.RobustRegress.from_formula("y ~ x1 + x2", _frame()).fit()


def test_the_slope_matches_stata() -> None:
    """Looked up BY NAME: `params[0]` is the intercept, and reading it positionally is a mistake this
    session has made four times."""

    fitted = _fit()
    names = [str(name) for name in fitted.param_names]
    assert float(np.asarray(fitted.params, dtype=float)[names.index("x1")]) == pytest.approx(
        STATA["slope"], abs=1e-5
    )


def test_the_weights_are_published() -> None:
    """THE FEATURE: they were computed inside `_iterate` and never exposed."""

    assert hasattr(_fit(), "robust_weights")


def test_the_weights_match_stata() -> None:
    weights = np.asarray(_fit().robust_weights, dtype=float)
    assert float(weights.min()) == pytest.approx(STATA["weight_min"], abs=1e-12)
    assert float(weights.max()) == pytest.approx(STATA["weight_max"], abs=1e-6)


def test_the_weights_length_equals_the_row_count() -> None:
    """A weight vector of the wrong length would trace the wrong rows, and nothing downstream would notice."""

    fitted = _fit()
    assert np.asarray(fitted.robust_weights, dtype=float).size == len(_frame())


def test_some_observations_carry_no_weight() -> None:
    """THE MEANING OF THE ZERO END: a biweight is exactly zero past the tuning constant, so those rows are
    discarded by the robust fit. Reporting all-ones would describe a least-squares fit, not this one."""

    weights = np.asarray(_fit().robust_weights, dtype=float)
    assert int(np.sum(weights == 0.0)) > 0


def test_every_weight_lies_in_the_unit_interval() -> None:
    weights = np.asarray(_fit().robust_weights, dtype=float)
    assert np.all(weights >= 0.0)
    assert np.all(weights <= 1.0 + 1e-9)


def test_the_weights_do_not_change_the_degrees_of_freedom() -> None:
    """They describe rows, not parameters. An implementation that counted them as estimated quantities would
    move `df_model` and therefore every standard error."""

    plain = ws.RobustRegress.from_formula("y ~ x1 + x2", _frame()).fit()
    assert float(plain.df_model) == 2.0


def test_wlsiter_is_a_no_op_in_stata_and_stays_open() -> None:
    """MEASURED: `qreg y x1 x2` returns b .52043085 and se .09757298 with `wlsiter(5)` and with `wlsiter(50)` --
    identical. It only seeds the interior-point search, so it cannot change a converged answer. Recorded rather
    than implemented, because accepting it would add an option that provably does nothing."""

    frame = _frame()
    with pytest.raises(TypeError):
        ws.QuantileRegress.from_formula("y ~ x1 + x2", frame).fit(wlsiter=5)


def test_cook_exclusion_preserves_genwt_position_and_estimation_sample():
    # StataNow 19.5, rreg y x1 x2, genwt(wt)
    rng = np.random.default_rng(31)
    x1, x2, z = rng.normal(size=(3, 400))
    y = 1 + 0.8 * x1 - 0.4 * x2 + z * (1 + 0.4 * np.abs(x1))
    df = pd.DataFrame(dict(x1=x1, x2=x2, y=y))
    df.loc[123, ["x1", "y"]] = [100, 500]
    result = ws.RobustRegress.from_formula("y ~ x1 + x2", df).fit()
    assert result.nobs == result.e["N"] == 399
    assert result.rreg_detail["dropped"] == 1
    np.testing.assert_allclose(
        result.params, [0.9207627295316964, 0.9662538385686549, -0.4169223987825326], rtol=1e-12,
    )
    np.testing.assert_allclose(
        np.sqrt(np.diag(result.cov)),
        [0.0676815780818425, 0.0716828936884164, 0.0612218522939061], rtol=1e-12,
    )
    np.testing.assert_allclose(result.fittedvalues + result.resid, df.drop(123).y.to_numpy())
    weights = result.robust_weights
    assert len(weights) == len(df)
    np.testing.assert_array_equal(np.flatnonzero(np.isnan(weights)), [123])
    np.testing.assert_allclose(weights[[122, 124]], [0.9768834087985742, 0.9989014629457366])
    assert np.nansum(weights) == pytest.approx(367.03193157123235, abs=1e-10)
