"""``truncreg``/``intreg`` (and ``tobit``) ``eform``: exponentiate the regression rows, keep the scale row raw.

MEASURED on StataNow 19.5 with ``truncreg y x, ll(0) eform``::

    y       |     exp(b)   Std. err.      z    P>|z|     [95% conf. interval]
    x       |   1.717561   .1037835     8.95   0.000     1.525732    1.933508
    _cons   |   3.906253   .2403014    22.15   0.000     3.462557    4.406805
    /sigma  |   .9066021   .0458531    19.77   0.000     .8167317    .9964725

    Note: Estimates are transformed only in the first equation.

THREE FACTS, each pinned:

1. the regression rows become ``exp(b)`` with ``|exp(b)| * se`` and an exp-transformed interval;
2. ``/sigma`` keeps its RAW VALUE and its RAW STANDARD ERROR;
3. ``/sigma`` ALSO keeps its RAW INTERVAL -- ``[.8167317, .9964725]``, the ordinary confidence interval around
   the untransformed estimate. The first version of the helper wrote the point value into both bounds, turning a
   real interval into a degenerate one; that is the mistake this file now guards against for every model.

``intreg`` follows the same rule and additionally reports ``sigma`` alongside ``/lnsigma``, neither transformed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `truncreg y x, ll(0) eform`.
STATA_TRUNCREG = {
    "x": (1.717561, 0.1037835, 1.525732, 1.933508),
    "_cons": (3.906253, 0.2403014, 3.462557, 4.406805),
}
#: The scale row: value, standard error, and the interval Stata prints around the RAW estimate.
STATA_TRUNCREG_SIGMA = (0.9066021, 0.0458531, 0.8167317, 0.9964725)
SPELLING = {"_cons": "Intercept"}


def _frame(seed: int = 6601, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.abs(1.0 + 0.6 * x + rng.normal(size=n)) + 0.2
    return pd.DataFrame({"y": y, "x": x, "lo": y - 0.2, "hi": y + 0.2})


def _truncreg(**kwargs):
    return ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.0).fit(**kwargs)


def _intreg(**kwargs):
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame()).fit(**kwargs)


def _by_name(result) -> dict[str, int]:
    return {str(name): index for index, name in enumerate(result.param_names)}


def test_truncreg_exponentiated_coefficients_match_stata() -> None:
    result = _truncreg(eform=True)
    positions = _by_name(result)
    for stata_name, (value, error, low, high) in STATA_TRUNCREG.items():
        index = positions[SPELLING.get(stata_name, stata_name)]
        assert float(result.eform_b[index]) == pytest.approx(value, rel=1e-6)
        assert float(result.eform_se[index]) == pytest.approx(error, rel=1e-5)
        assert float(result.eform_ci[0][index]) == pytest.approx(low, rel=1e-5)
        assert float(result.eform_ci[1][index]) == pytest.approx(high, rel=1e-5)


def test_truncreg_scale_row_keeps_its_raw_value_and_interval() -> None:
    """THE GUARD FOR THE BUG THIS ROUND FIXED: the interval must NOT collapse to the point value."""

    result = _truncreg(eform=True)
    positions = _by_name(result)
    value, error, low, high = STATA_TRUNCREG_SIGMA
    index = positions["/sigma"]
    assert float(result.eform_b[index]) == pytest.approx(value, rel=1e-6)
    assert float(result.eform_se[index]) == pytest.approx(error, rel=1e-5)
    assert float(result.eform_ci[0][index]) == pytest.approx(low, rel=1e-5)
    assert float(result.eform_ci[1][index]) == pytest.approx(high, rel=1e-5)
    # And explicitly: the two bounds are NOT the same number.
    assert float(result.eform_ci[0][index]) != pytest.approx(
        float(result.eform_ci[1][index]), rel=1e-9
    )


def test_intreg_keeps_lnsigma_untransformed_with_a_real_interval() -> None:
    """`intreg` reports `/lnsigma`; it is a scale row, so value, error and interval all stay raw."""

    result = _intreg(eform=True)
    positions = _by_name(result)
    params = np.asarray(result.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    index = positions["/lnsigma"]
    assert float(result.eform_b[index]) == pytest.approx(float(params[index]), rel=1e-12)
    assert float(result.eform_se[index]) == pytest.approx(float(errors[index]), rel=1e-12)
    assert float(result.eform_ci[1][index]) > float(result.eform_ci[0][index])


def test_intreg_exponentiates_the_regression_rows() -> None:
    result = _intreg(eform=True)
    positions = _by_name(result)
    params = np.asarray(result.params, dtype=float)
    for name in ("x", "Intercept"):
        index = positions[name]
        assert float(result.eform_b[index]) == pytest.approx(
            float(np.exp(params[index])), rel=1e-12
        )


def test_tobit_also_keeps_its_scale_interval() -> None:
    """`tobit` has its own helper (`_apply_tobit_eform`) rather than sharing the limited one, so the same bug
    could reappear there independently. It is checked separately for that reason."""

    frame = _frame()
    result = ws.Tobit.from_formula("y ~ x", frame).fit(eform=True)
    names = [str(n) for n in result.param_names]
    scale = next(i for i, name in enumerate(names) if name.startswith("var("))
    assert float(result.eform_ci[1][scale]) > float(result.eform_ci[0][scale])


@pytest.mark.parametrize("builder", [_truncreg, _intreg], ids=["truncreg", "intreg"])
def test_e_b_is_unchanged_by_the_option(builder) -> None:
    plain = np.asarray(builder().params, dtype=float)
    transformed = np.asarray(builder(eform=True).params, dtype=float)
    np.testing.assert_allclose(plain, transformed, rtol=1e-12)


@pytest.mark.parametrize("builder", [_truncreg, _intreg], ids=["truncreg", "intreg"])
def test_the_view_is_not_attached_unless_requested(builder) -> None:
    assert not hasattr(builder(), "eform_b")


@pytest.mark.parametrize("builder", [_truncreg, _intreg], ids=["truncreg", "intreg"])
def test_the_scale_rows_are_classified(builder) -> None:
    result = builder(eform=True)
    assert result.eform_scale_rows
    assert result.eform_rows
    assert not set(result.eform_rows) & set(result.eform_scale_rows)
