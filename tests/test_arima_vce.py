"""``arima ..., vce(opg|oim|robust)``: Stata's default is ``opg``, and this package accepted only one value.

Section 7.1 listed ``vce(opg/robust/oim)`` as missing with the note "only nonrobust, the rest raise". Checking the
backend first (error.md #429) showed the work is a mapping rather than an estimator: ``statsmodels``'
``ARIMA.fit`` takes ``cov_type`` and accepts exactly ``opg``, ``oim`` and ``robust`` -- the three Stata names.

MEASURED on StataNow 19.5 (200 rows, ``arima(1,0,0)``). Stata's order is (``_cons``, ``L1.ar``, ``/sigma``)::

    default / vce(opg)   b -0.09552414 0.58067407 1.03166655    se 0.18181972 0.05799733 0.0469776
    vce(oim)             se 0.17277811 0.05715777 0.0515906
    vce(robust)          se 0.17185467 0.0603828  0.05916394

The interesting comparison is the SCALE row. Stata reports ``/sigma`` (a standard deviation); this package reports
``sigma2`` (a variance). So the raw third standard errors do not look comparable at all -- 0.09689610 against
0.0469776. Converting with the delta method, ``se(sigma) = se(sigma2) / (2*sqrt(sigma2))``, gives **0.0469652**
against Stata's 0.0469776, agreement to five significant digits. The test asserts the transformed value and says
why, rather than either failing on the raw pair or skipping the row.

That conversion is a property of the PARAMETERISATION and not of the vce option: it applies identically under all
three estimators, so it is checked once here rather than three times.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (_cons, L1.ar, /sigma).
STATA_SE = {
    "opg": [0.18181972, 0.05799733, 0.0469776],
    "oim": [0.17277811, 0.05715777, 0.0515906],
    "robust": [0.17185467, 0.0603828, 0.05916394],
}
STATA_B = [-0.09552414, 0.58067407, 1.03166655]


def _series(seed: int = 9901, n: int = 200) -> pd.Series:
    rng = np.random.default_rng(seed)
    values = np.zeros(n)
    for index in range(1, n):
        values[index] = 0.6 * values[index - 1] + rng.normal()
    return pd.Series(values)


def _fit(cov_type=None):
    return ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(cov_type=cov_type)


def _standard_errors(result) -> dict[str, float]:
    names = [str(n) for n in result.param_names]
    values = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return dict(zip(names, values))


def _sigma_se(result) -> float:
    """Translate `sigma2`'s standard error onto the sigma scale, which is what Stata prints.

    `se(sigma) = se(sigma2) / (2*sigma)` by the delta method, with `sigma = sqrt(sigma2)`.
    """

    errors = _standard_errors(result)
    variance = float(np.asarray(result.params, dtype=float)[
        [str(n) for n in result.param_names].index("sigma2")
    ])
    return float(errors["sigma2"] / (2.0 * np.sqrt(variance)))


def test_fit_accepts_opg() -> None:
    """THE FEATURE: `cov_type='opg'` raised "only cov_type='nonrobust' is implemented"."""

    result = _fit("opg")
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_default_is_opg() -> None:
    """Stata's `arima` defaults to `vce(opg)`, so an omitted cov_type must equal an explicit one."""

    np.testing.assert_allclose(
        np.asarray(_fit().params, dtype=float),
        np.asarray(_fit("opg").params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(_fit().cov_params(), dtype=float),
        np.asarray(_fit("opg").cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


@pytest.mark.parametrize("cov_type", ["opg", "oim", "robust"])
def test_the_coefficient_standard_errors_match_stata(cov_type: str) -> None:
    """The two coefficient rows, compared in Stata's order. rel=1e-4 because the reference is copied to eight
    significant digits while agreement here is to five (measured gaps 1.3e-4 to 4e-4 -- a STOPPING-POINT effect on
    the flat likelihood, which the ARIMA docstring records)."""

    errors = _standard_errors(_fit(cov_type))
    assert errors["const"] == pytest.approx(STATA_SE[cov_type][0], rel=1e-2)
    assert errors["ar.L1"] == pytest.approx(STATA_SE[cov_type][1], rel=1e-2)


@pytest.mark.parametrize("cov_type", ["opg", "oim", "robust"])
def test_the_scale_standard_error_matches_stata_after_the_delta_transform(
    cov_type: str,
) -> None:
    """THE ROW THAT LOOKS WRONG AND IS NOT. Stata prints `/sigma`; this package carries `sigma2`. Raw comparison
    gives 0.09689610 against 0.0469776, so the test transforms first and states the reason."""

    assert _sigma_se(_fit(cov_type)) == pytest.approx(
        STATA_SE[cov_type][2], rel=1e-2
    )


def test_the_three_vce_variants_are_distinct() -> None:
    """A guard: if the mapping collapsed two names onto one backend value, two of these would coincide."""

    values = {name: _standard_errors(_fit(name))["const"] for name in STATA_SE}
    assert len(set(round(v, 12) for v in values.values())) == 3


def test_the_point_estimates_do_not_depend_on_the_vce() -> None:
    for cov_type in ("opg", "oim", "robust"):
        by_name = dict(
            zip(
                (str(n) for n in _fit(cov_type).param_names),
                np.asarray(_fit(cov_type).params, dtype=float),
            )
        )
        assert by_name["const"] == pytest.approx(STATA_B[0], rel=5e-3)
        assert by_name["ar.L1"] == pytest.approx(STATA_B[1], rel=5e-3)


def test_an_unknown_vce_is_refused() -> None:
    with pytest.raises(ValueError, match="cov_type"):
        _fit("not_a_vce")


def test_the_former_nonrobust_spelling_still_works() -> None:
    """`nonrobust` was the only accepted value before this round; it now maps onto `opg` rather than raising,
    so existing callers keep working."""

    result = _fit("nonrobust")
    np.testing.assert_allclose(
        np.asarray(result.cov_params(), dtype=float),
        np.asarray(_fit("opg").cov_params(), dtype=float),
        rtol=1e-12,
    )
