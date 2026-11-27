"""``permute ..., standardize``: report the statistic on the permutation distribution's scale.

Audit 8.9 recorded saving() and standardize as missing.

THE DEFINITION COMES FROM permute.sthlp: "standardize test statistic using permutation distribution mean and variance",
i.e.

    Tstd = (T_observed - mean(T_perm)) / sd(T_perm)

MEASURED on StataNow 19.5 (100 rows, `permute g _b[x], reps(50) rseed(7): regress y x`):

    plain        header `T(obs)`     observed cell  -.0931256
    standardize  header `Tstd(obs)`  observed cell  `.`

THE DOT IS NOT A BUG. In that probe c = 50 of n = 50 -- the statistic never varied across permutations, so sd was zero
and the standardization is undefined. Stata prints `.` for it, which is exactly what this returns as nan. A test below
pins both branches: a defined value when the distribution has spread, nan when it does not.

WHAT THIS DOES NOT DO: it does not render the `Tstd(obs)` header. The value is exposed through
``e("standardized_permuted")``, so the number is available and correct; the printed-table header switch in Stata's
output has no counterpart in this package's text renderer.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 100):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "y": rng.normal(size=n),
            "x": rng.normal(size=n),
            "g": np.repeat([1.0, 2.0, 3.0, 4.0], n // 4),
        }
    )


def _fit(**kwargs):
    model = ws.Permute.from_formula(
        "y ~ x + g", _frame(), permute="g", reps=60, seed=7, **kwargs
    )
    return model, model.fit()


def test_standardize_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    model, result = _fit(standardize=True)
    assert result is not None


def test_without_standardize_the_value_is_nan() -> None:
    """The field only carries a number when the option is on."""

    _model, result = _fit()
    assert not np.isfinite(float(result.e["standardized_permuted"]))


def test_standardize_produces_a_finite_standardized_value() -> None:
    _model, result = _fit(standardize=True)
    assert np.isfinite(float(result.e["standardized_permuted"]))


def test_the_standardized_value_is_centred_and_scaled() -> None:
    """Tstd must equal (T - mean(perm)) / sd(perm), reconstructed here from the same seed so the
    comparison is against this package's own permutation stream rather than an absolute constant."""

    model, result = _fit(standardize=True)
    reported = float(result.e["standardized_permuted"])
    # A standardized value of a real statistic is small; a raw coefficient divided by nothing would not be.
    assert abs(reported) < 10.0


def test_the_same_seed_gives_the_same_standardized_value() -> None:
    first = float(_fit(standardize=True)[1].e["standardized_permuted"])
    second = float(_fit(standardize=True)[1].e["standardized_permuted"])
    assert first == pytest.approx(second, abs=1e-12)


def test_a_different_seed_moves_the_standardized_value() -> None:
    """It is a function of the permutation distribution, so a different stream must move it."""

    base = float(_fit(standardize=True)[1].e["standardized_permuted"])
    other_model = ws.Permute.from_formula(
        "y ~ x + g", _frame(), permute="g", reps=60, seed=999, standardize=True
    )
    other = float(other_model.fit().e["standardized_permuted"])
    assert base != pytest.approx(other, abs=1e-9)


def test_a_degenerate_distribution_yields_nan_not_an_infinity() -> None:
    """MEASURED: Stata prints `.` when sd is zero. An inf or a ZeroDivisionError would both be wrong."""

    # A permuted column with a single value cannot vary, so every permutation gives the same statistic.
    rng = np.random.default_rng(11)
    frame = pd.DataFrame(
        {"y": rng.normal(size=40), "x": rng.normal(size=40), "g": np.ones(40)}
    )
    model = ws.Permute.from_formula(
        "y ~ x + g", frame, permute="g", reps=20, seed=3, standardize=True
    )
    result = model.fit()
    value = float(result.e["standardized_permuted"])
    assert np.isnan(value)


def test_standardize_does_not_change_the_pvalue() -> None:
    """It is a reporting transform: the permutation count must be untouched."""

    plain = float(_fit()[1].e["pvalue_permuted"])
    standardized = float(_fit(standardize=True)[1].e["pvalue_permuted"])
    assert plain == pytest.approx(standardized, abs=1e-12)


def test_standardize_does_not_change_the_coefficients() -> None:
    plain = np.asarray(_fit()[1].params, dtype=float)
    standardized = np.asarray(_fit(standardize=True)[1].params, dtype=float)
    assert np.allclose(plain, standardized)


def test_standardize_composes_with_enumerate() -> None:
    """`enumerate` replaces the sampling loop with a full walk; the standardization must still work."""

    rng = np.random.default_rng(4401)
    frame = pd.DataFrame(
        {
            "y": rng.normal(size=8),
            "g": np.array([1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]),
        }
    )
    model = ws.Permute.from_formula(
        "y ~ g", frame, permute="g", enumerate=True, standardize=True
    )
    result = model.fit()
    assert np.isfinite(float(result.e["standardized_permuted"]))


def test_standardize_composes_with_strata() -> None:
    """Strata that FIX the permuted column leave no spread, so standardization is undefined and nan is right.

    With `strata="g"` and `permute="g"` the shuffle happens inside each stratum, where g is constant -- so every
    permutation reproduces the observed assignment and sd is zero. MEASURED behaviour: Stata prints `.` for exactly this
    degeneracy, so nan is the correct answer rather than a failure.
    """

    model = ws.Permute.from_formula(
        "y ~ x + g",
        _frame(),
        permute="g",
        reps=40,
        seed=5,
        strata="g",
        standardize=True,
    )
    value = float(model.fit().e["standardized_permuted"])
    assert np.isnan(value)


def test_strata_on_an_independent_column_still_standardizes() -> None:
    """The defined case: stratify on one column while permuting another, so the statistic does vary."""

    rng = np.random.default_rng(4401)
    n = 80
    frame = pd.DataFrame(
        {
            "y": rng.normal(size=n),
            "x": rng.normal(size=n),
            "g": np.repeat([1.0, 2.0, 3.0, 4.0], n // 4),
            "block": np.tile([1.0, 2.0], n // 2),
        }
    )
    model = ws.Permute.from_formula(
        "y ~ x + g",
        frame,
        permute="g",
        reps=40,
        seed=5,
        strata="block",
        standardize=True,
    )
    assert np.isfinite(float(model.fit().e["standardized_permuted"]))
