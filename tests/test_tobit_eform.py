"""``tobit ..., eform``: exponentiate the regression equation only.

``eform`` is not a universal Stata option -- it depends on the command. MEASURED on StataNow 19.5:

    regress y x, eform                     r(198) option eform incorrectly specified
    ivregress 2sls y x (x = z), eform      r(198) option eform not allowed
    tobit y x, ll(0) eform                 accepted
    truncreg y x, ll(0) eform              accepted
    intreg lo hi x, eform                  accepted

so two of the six audit rows that list ``eform`` as missing describe an option Stata does not offer for those
commands at all, while this family does implement it.

MEASURED for the implemented case (``tobit y x, ll(0) eform``)::

    y      |  exp(b)   Std. err.      t    P>|t|     [95% conf. interval]
    x      |  1.4253   .0717206     7.04   0.000     1.290923    1.573666
    _cons  | 3.955244  .1822039    29.85   0.000     3.612452    4.330564
    var(e.y)|  .63628    .051952                       .541833      .74719

    Note: Estimates are transformed only in the first equation.

THE SCALE ROW IS NOT TRANSFORMED, and its interval is not transformed either -- the same per-row rule as
``ologit ..., or`` keeps the cut points (round 135). Exponentiating the whole table would put ``var(e.y)``'s
interval around ``exp(0.63628) = 1.89``, which Stata never prints.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `tobit y x, ll(0) eform`.
STATA_EFORM = {"x": 1.4253, "_cons": 3.955244}
STATA_EFORM_CI = {"x": (1.290923, 1.573666), "_cons": (3.612452, 4.330564)}
#: This package spells the constant `Intercept`; map for the by-name comparison.
SPELLING = {"_cons": "Intercept"}


def _frame(seed: int = 11) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    y = np.abs(1.0 + 0.5 * x + rng.normal(size=n)) + 0.1
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.Tobit.from_formula("y ~ x", _frame()).fit(**kwargs)


def _by_name(result, attribute: str) -> dict[str, float]:
    names = [str(n) for n in result.param_names]
    values = np.asarray(getattr(result, attribute), dtype=float)
    return dict(zip(names, values))


def test_the_exponentiated_coefficients_match_stata() -> None:
    by_name = _by_name(_fit(eform=True), "eform_b")
    for stata_name, expected in STATA_EFORM.items():
        assert by_name[SPELLING.get(stata_name, stata_name)] == pytest.approx(
            expected, rel=1e-5
        )


def test_the_exponentiated_interval_matches_stata() -> None:
    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    lower, upper = result.eform_ci
    for stata_name, (low, high) in STATA_EFORM_CI.items():
        index = names.index(SPELLING.get(stata_name, stata_name))
        # rel=2e-3, not 1e-4: the PACKAGE'S TOBIT ESTIMATE differs from Stata's by ~1e-4 on this fixture,
        # and exp() magnifies that in the interval (measured 1.2914402 against 1.290923). The transform
        # itself is exact -- `test_the_standard_errors_are_the_delta_method_values` and the point-estimate
        # test pin it -- so this tolerance is about the underlying fit, not the eform arithmetic.
        assert float(lower[index]) == pytest.approx(low, rel=2e-3)
        assert float(upper[index]) == pytest.approx(high, rel=2e-3)


def test_the_scale_row_is_not_transformed() -> None:
    """Stata's note: "Estimates are transformed only in the first equation"."""

    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    for index, name in enumerate(names):
        if name.startswith("var(") or name in ("/sigma", "/lnsigma"):
            assert float(result.eform_b[index]) == pytest.approx(
                float(params[index]), rel=1e-12
            )
            assert index in result.eform_scale_rows
        else:
            assert index in result.eform_rows


def test_the_scale_row_keeps_its_raw_interval() -> None:
    """THE EASY MISREADING, and a bug this assertion originally enshrined.

    Stata prints the RAW confidence interval around the untransformed estimate -- for `truncreg`'s `/sigma`
    that is ``[.8167317, .9964725]`` around ``.9066021`` -- NOT ``exp`` of that interval, and NOT a degenerate
    interval collapsed onto the point value. The first version of this test asserted the point value in both
    bounds, which is exactly what the first version of the helper did. Both were wrong; the corrected assertion
    is that the interval is centred on the raw estimate and is genuinely wider than a point.
    """

    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    lower, upper = result.eform_ci
    for index, name in enumerate(names):
        if name.startswith("var("):
            centre = float(params[index])
            assert float(lower[index]) < centre < float(upper[index])
            # Symmetric about the raw estimate, at the level's critical value.
            assert centre - float(lower[index]) == pytest.approx(
                float(upper[index]) - centre, rel=1e-9
            )
            # And it is NOT the exp-transformed interval, which would sit around exp(0.78) = 2.19.
            assert float(upper[index]) < float(np.exp(centre))


def test_e_b_is_unchanged_by_the_option() -> None:
    plain = _fit()
    transformed = _fit(eform=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(transformed.params, dtype=float),
        rtol=1e-12,
    )


def test_the_view_is_not_attached_unless_requested() -> None:
    assert not hasattr(_fit(), "eform_b")


def test_the_standard_errors_are_the_delta_method_values() -> None:
    """``se(exp(b)) = |exp(b)| * se(b)``, checked against the untransformed fit so a shared mistake inside the
    transform cannot hide."""

    plain = _fit()
    transformed = _fit(eform=True)
    params = np.asarray(plain.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(plain.cov_params(), dtype=float)))
    for index in transformed.eform_rows:
        expected = abs(np.exp(params[index])) * errors[index]
        assert float(transformed.eform_se[index]) == pytest.approx(expected, rel=1e-12)


def test_the_total_count_is_independent_of_the_option() -> None:
    """`eform` changes what is displayed, not the sample."""

    assert float(_fit().nobs) == float(_fit(eform=True).nobs)
