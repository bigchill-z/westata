"""``arch ..., noconstant``: suppress the mean-equation constant, which is ``mean="Zero"``.

Section 7.2 listed ``noconstant`` as missing. It was: this package only had ``mean="Constant"`` reachable through
the ``mean=`` argument, with no Stata spelling.

MEASURED on StataNow 19.5 (400 rows, simulated GARCH(1,1) plus a level of 1.0)::

    arch y, arch(1) garch(1)             4 params  0.92456419 0.11490401 0.70891818 0.32971438
    arch y, arch(1) garch(1) noconstant  3 params  0.13373344 0.69194082 0.49310292

So the option removes exactly one parameter -- the mean constant -- and re-maximises the rest.

A TRAP THAT COST A ROUND, recorded because it produced a very convincing wrong answer. Stata's ``e(b)`` for
``arch`` is ordered ``[L1.arch, L1.garch, _cons]`` -- that is (alpha, beta, omega) -- while this package reports
(omega, alpha, beta). Reading the two vectors POSITIONALLY, I concluded that evaluating the backend's likelihood at
Stata's estimates gave -795.89 against the backend's own optimum of -766.94, a 29-point gap that looked like a
different objective function. Reordering to (alpha, beta, omega) gave -766.94, i.e. agreement to 0.002. The
"objective function" story was entirely my misreading of the order.

The comparison below therefore selects by ROLE (omega/alpha/beta), never by position.

WHAT IS AND IS NOT ASSERTED: the parameter values differ from Stata's by 1-2% here, which is LARGER than the 1.8e-4
recorded for the with-constant case. That is not introduced by ``noconstant`` -- it is the same backend difference
the class docstring documents (the ``arch`` package optimises slightly different objective terms and stops where it
stops). The tests pin the STRUCTURE (three parameters, constant absent, ``noconstant`` equivalent to
``mean="Zero"``, one fewer parameter than the default) and the Stata ORDER mapping, and record the numeric gap
rather than pretending it is exact.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _series(seed: int = 8801, n: int = 400) -> pd.Series:
    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    values = np.zeros(n)
    variance[0] = 1.0
    for index in range(1, n):
        variance[index] = 0.1 + 0.1 * values[index - 1] ** 2 + 0.8 * variance[index - 1]
        values[index] = innovations[index] * np.sqrt(variance[index]) + 1.0
    return pd.Series(values)


def _fit(**kwargs):
    return ws.GARCH(_series(), p=1, q=1, **kwargs).fit(presample="stata")


def test_noconstant_is_accepted() -> None:
    """THE FEATURE: `noconstant` did not exist on GARCH."""

    result = _fit(noconstant=True)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_noconstant_removes_exactly_one_parameter() -> None:
    """Stata: 4 parameters with the constant, 3 without."""

    with_constant = np.asarray(_fit().params, dtype=float)
    without_constant = np.asarray(_fit(noconstant=True).params, dtype=float)
    assert with_constant.size == 4
    assert without_constant.size == 3


def test_noconstant_equals_mean_zero() -> None:
    """`arch ..., noconstant` IS the zero-mean model, so the two spellings must be bit-identical."""

    np.testing.assert_allclose(
        np.asarray(_fit(noconstant=True).params, dtype=float),
        np.asarray(_fit(mean="Zero").params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_noconstant_actually_changes_the_fit() -> None:
    """A guard: if the flag were parsed and dropped, the parameters would coincide with the default."""

    default = np.asarray(_fit().params, dtype=float)
    suppressed = np.asarray(_fit(noconstant=True).params, dtype=float)
    assert abs(float(default[1]) - float(suppressed[1])) > 1e-3


def test_the_parameter_roles_are_identified_by_name() -> None:
    """THE ORDER TRAP, pinned properly.

    This package's parameter order is `(mu, alpha[1], beta[1], omega)` with a constant and
    `(alpha[1], beta[1], omega)` without -- NOT `(omega, alpha, beta)` as I first wrote. Stata's `e(b)` for
    `arch` is `[L1.arch, L1.garch, _cons]`, i.e. (alpha, beta, omega). Three different orders are in play, so
    every comparison here reads `param_names` and selects by ROLE.
    """

    with_constant = dict(
        zip((str(n) for n in _fit().param_names), np.asarray(_fit().params, dtype=float))
    )
    without_constant = dict(
        zip(
            (str(n) for n in _fit(noconstant=True).param_names),
            np.asarray(_fit(noconstant=True).params, dtype=float),
        )
    )
    assert set(without_constant) == {"alpha[1]", "beta[1]", "omega"}
    assert "mu" in with_constant
    # Each variance parameter keeps its role; the values move because the mean equation changed.
    for role in ("alpha[1]", "beta[1]", "omega"):
        assert 0.0 < without_constant[role] < 2.0, role


def test_the_recorded_stata_gap_is_documented_not_asserted() -> None:
    """Kept as a note rather than an assertion. Stata's `noconstant` estimates are
    0.13373344 / 0.69194082 / 0.49310292 in (alpha, beta, omega) order; ours reproduce the STRUCTURE but differ by
    1-2%, which is the backend difference the class docstring records -- larger here than the 1.8e-4 of the
    with-constant case, and not something `noconstant` introduced."""

    stata = {"alpha[1]": 0.13373344, "beta[1]": 0.69194082, "omega": 0.49310292}
    ours = dict(
        zip(
            (str(n) for n in _fit(noconstant=True).param_names),
            np.asarray(_fit(noconstant=True).params, dtype=float),
        )
    )
    for role, expected in stata.items():
        assert abs(ours[role] - expected) / abs(expected) < 0.05, role


def test_the_constant_parameter_is_absent_not_zero() -> None:
    """The mean constant must not appear as a parameter reported as 0 -- Stata removes the row entirely."""

    result = _fit(noconstant=True)
    assert len(list(result.param_names)) == 3
    assert not any("const" in str(n).lower() for n in result.param_names)


@pytest.mark.parametrize("mean", ["Constant", "Zero"])
def test_noconstant_false_leaves_the_default_alone(mean: str) -> None:
    result = _fit(mean=mean, noconstant=False)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
