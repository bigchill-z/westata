"""``arima ..., constraints()``: pin a coefficient and re-maximise the rest.

``arima.sthlp`` documents ``constraints()``, and Stata accepts it. MEASURED on StataNow 19.5 (200 rows,
``arima y, arima(1,0,0)`` with ``constraint 1 [ARMA]L1.ar = 0.5``)::

    e(b) = [-0.0958458, 0.5, 1.036995]

with the AR coefficient exactly 0.5 and NO standard error -- the table prints "(constrained)".

The mechanism is statsmodels' ``fix_params`` context manager, which takes a ``{name: value}`` mapping and returns the
pinned coefficient with "(fixed)" appended to its name and a NaN standard error. That is the same concept as
Stata's "(constrained)" row, so no separate estimation code was needed; what WAS needed is a translation layer,
because the two packages spell the coefficients differently:

    Stata            [ARMA]L1.ar    [ARMA]L1.ma    [ARMA]L1.sar    /sigma    _cons
    statsmodels      ar.L1          ma.L1          sar.L1          sigma2    const

``_arima_fixed_parameters`` is that layer, and it lives in one place.

WHY ``trend="c"`` APPEARS IN EVERY TEST HERE: this package defaults to ``trend="n"`` (no constant), while Stata's
``arima`` includes one. So the unconstrained parameter vector is ``['ar.L1', 'sigma2']`` by default but
``['const', 'ar.L1', 'sigma2']`` with ``trend="c"``. My first run of this comparison looked like a bug -- the
constant had "disappeared" from the constrained fit -- when the real cause was a different default. Compare like
with like before concluding a parameter went missing.

KNOWN RESIDUAL, inherited from the unconstrained fit and NOT introduced by constraints: this package's ``const`` is
-0.09599497 against Stata's -0.0958458 (0.16% relative), because the two optimisers stop at different points on a
very flat surface. The ARIMA docstring records that measurement. The sigma values agree to five significant digits
(1.03700917 against 1.036995), so the test asserts the pinned coefficient exactly and the others loosely.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError, UnsupportedError

#: StataNow 19.5, `arima y, arima(1,0,0) constraints(1)` with `[ARMA]L1.ar = 0.5`.
STATA_CONSTRAINED_CONST = -0.0958458
STATA_CONSTRAINED_SIGMA = 1.036995


def _series(seed: int = 9901, n: int = 200) -> pd.Series:
    rng = np.random.default_rng(seed)
    values = np.zeros(n)
    for index in range(1, n):
        values[index] = 0.6 * values[index - 1] + rng.normal()
    return pd.Series(values)


def _fit(**kwargs):
    return ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(**kwargs)


def _by_name(result) -> dict[str, float]:
    return {
        str(name).replace(" (fixed)", ""): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_fit_accepts_constraints() -> None:
    """THE FEATURE: `fit(constraints=...)` raised TypeError before this round."""

    result = _fit(constraints=["ar.L1 = 0.5"])
    assert "ar.L1" in _by_name(result)


def test_the_pinned_coefficient_is_exactly_the_requested_value() -> None:
    by_name = _by_name(_fit(constraints=["ar.L1 = 0.5"]))
    assert by_name["ar.L1"] == pytest.approx(0.5, abs=1e-12)


def test_the_pinned_coefficient_has_no_standard_error() -> None:
    """Stata prints "(constrained)" with a blank standard error; statsmodels reports NaN, which is the same
    statement."""

    result = _fit(constraints=["ar.L1 = 0.5"])
    names = [str(n) for n in result.param_names]
    index = next(i for i, name in enumerate(names) if name.startswith("ar.L1"))
    standard_errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    assert np.isnan(standard_errors[index])


def test_the_other_parameters_match_stata() -> None:
    by_name = _by_name(_fit(constraints=["ar.L1 = 0.5"]))
    # `const` carries the known stopping-point difference; sigma agrees to five digits.
    assert by_name["const"] == pytest.approx(STATA_CONSTRAINED_CONST, rel=2e-3)
    # rel=1e-4: the Stata reference is copied to SEVEN significant digits (1.036995) and the measured gap is
    # 1.37e-5, i.e. agreement to five. A tighter tolerance would measure the transcription (error.md #414).
    assert float(np.sqrt(by_name["sigma2"])) == pytest.approx(
        STATA_CONSTRAINED_SIGMA, rel=1e-4
    )


def test_statas_spelling_is_accepted() -> None:
    """`[ARMA]L1.ar` is what `constraint 1 [ARMA]L1.ar = 0.5` writes, so it must resolve."""

    by_stata = _by_name(_fit(constraints=["[ARMA]L1.ar = 0.5"]))
    by_plain = _by_name(_fit(constraints=["ar.L1 = 0.5"]))
    assert by_stata["ar.L1"] == pytest.approx(by_plain["ar.L1"], abs=1e-12)


def test_the_constraint_actually_binds() -> None:
    """A guard: if the constraint were parsed and dropped, the two fits would be nearly identical."""

    free = _by_name(_fit())
    pinned = _by_name(_fit(constraints=["ar.L1 = 0.5"]))
    assert abs(free["ar.L1"] - pinned["ar.L1"]) > 1e-3


def test_a_constraint_on_sigma_is_accepted() -> None:
    """`/sigma` is Stata's name for the scale; it maps onto statsmodels' `sigma2`."""

    result = _fit(constraints=["sigma2 = 1.0"])
    by_name = _by_name(result)
    assert by_name["sigma2"] == pytest.approx(1.0, abs=1e-12)


def test_a_missing_equals_sign_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="equality"):
        _fit(constraints=["ar.L1"])


def test_a_constraint_on_an_unknown_name_is_refused() -> None:
    with pytest.raises((ConsistencyError, UnsupportedError)):
        _fit(constraints=["nonsense = 1"])


def test_a_constraint_referencing_another_coefficient_is_refused() -> None:
    """A linear combination needs the null-space route and Stata reports it differently, so it is refused by name
    rather than mishandled."""

    with pytest.raises(UnsupportedError, match="linear combination"):
        _fit(constraints=["ar.L1 = const"])


def test_the_default_trend_now_matches_stata_and_noconstant_is_opt_in() -> None:
    """THE DEFAULT CHANGED IN ROUND 158.

    It used to be trend="n", i.e. a plain `ARIMA(y, order=(1,0,0))` fitted the NOCONSTANT model while Stata's
    plain `arima y, arima(1,0,0)` reports _cons 1.0326612 / ar .3672292. Two name sets that looked like a
    missing constant were really this default.

    The trap it recorded is still worth recording: compare NAME SETS explicitly, because a test that reads only
    coefficients will line up the wrong rows.
    """

    default = ws.ARIMA(_series(), order=(1, 0, 0)).fit()
    assert "const" in [str(n) for n in default.param_names]
    without_constant = ws.ARIMA(_series(), order=(1, 0, 0), trend="n").fit()
    assert "const" not in [str(n) for n in without_constant.param_names]
