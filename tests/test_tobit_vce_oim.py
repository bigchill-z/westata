"""``vce(oim)`` on the LIMITED-DEPENDENT ML commands: tobit and truncreg accept it, and this package did not.

Round 166 added ``oim`` for the discrete ML family. This round found the same defect on the censored/truncated
family, which is where it took a second pass to locate: ``Tobit`` is a standalone class with its own validation in
``tobit.py``, while ``TruncatedRegress`` and ``IntervalRegress`` inherit ``_MLLimitedBase`` in ``limited.py``. Two
files, two places, same defect.

MEASURED on StataNow 19.5 (300 rows)::

    tobit y x               se 0.04462819  0.04567086
    tobit y x, vce(oim)     se 0.04462819  0.04567086      <- identical
    tobit y x, vce(ols)     r(198) vcetype ols not allowed

    truncreg y x, ll(0), vce(oim)   se 0.0730745  0.09612941   <- identical to the bare command
    truncreg y x, ll(0), vce(ols)   r(198) vcetype ols not allowed

So the rule from round 166 holds across the whole likelihood family: a likelihood command names its default VCE
``oim``; a least-squares command names it ``ols``. ``tobit`` is a likelihood command, which is why round 165 was
right to leave its refusal of ``ols`` alone -- and why it was wrong to leave it refusing ``oim`` as well.

WHAT ``oim`` RESOLVES TO, AND WHY THE ECHO STILL SAYS ``oim``: it aliases ``nonrobust``, whose covariance is the
inverse Hessian -- the observed information matrix. ``result.e["vce"]`` reports ``oim`` (what the caller asked for,
and what Stata stores), while ``result.cov_type`` reports the canonical ``nonrobust``. Both are asserted, because
the round-166 lesson was that "accepted" and "canonical" are different things.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x, _cons).
STATA_TOBIT_OIM_SE = [0.04462819, 0.04567086]
STATA_TRUNCREG_OIM_SE = [0.07307450, 0.09612941]


def _frame(seed: int = 7701, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.abs(1.0 + 0.5 * x + rng.normal(size=n)) + 0.1
    return pd.DataFrame({"y": y, "x": x})


def _coefficient_se(result) -> list[float]:
    """Standard errors of the COEFFICIENT rows only, sorted.

    The censored models also carry a scale parameter (`/sigma`, `/lnsigma`). Dropping it AFTER sorting kept the
    smallest values, which silently selected the scale row's standard error over a coefficient's -- measured
    [0.0322, 0.0446] against the correct [0.0446, 0.0457]. Stata prints the scale in its own table, so the rows
    are selected BY NAME here, then sorted for positional comparison.
    """

    names = [str(n) for n in result.param_names]
    diagonal = np.diag(np.asarray(result.cov_params(), dtype=float))
    # The scale row's NAME is backend-specific: `tobit` labels it `var(e.y)` while the truncated/interval models
    # use `/sigma` or `/lnsigma`. Enumerating the labels was the wrong approach -- the first attempt filtered on
    # `/` alone, kept `var(e.y)`, and compared 2 coefficients against 3 numbers. Selecting the REGRESSOR rows by
    # excluding any name that is not a coefficient is the robust form.
    keep = [
        float(np.sqrt(value))
        for name, value in zip(names, diagonal)
        if not name.startswith("/")
        and not name.startswith("var(")
        and name not in ("sigma", "lnsigma")
    ]
    return sorted(keep)


def test_tobit_accepts_statas_oim_spelling() -> None:
    """THE FIX for tobit. `cov_type='oim'` raised ValueError before this round."""

    observed = _coefficient_se(
        ws.Tobit.from_formula("y ~ x", _frame()).fit(cov_type="oim")
    )
    assert observed == pytest.approx(sorted(STATA_TOBIT_OIM_SE), rel=1e-6)


def test_tobit_oim_and_default_are_identical() -> None:
    default = _coefficient_se(ws.Tobit.from_formula("y ~ x", _frame()).fit())
    by_alias = _coefficient_se(
        ws.Tobit.from_formula("y ~ x", _frame()).fit(cov_type="oim")
    )
    np.testing.assert_allclose(default, by_alias, rtol=0.0, atol=0.0)


def test_tobit_still_refuses_ols() -> None:
    """Stata refuses it too (r(198) vcetype ols not allowed), so the refusal is parity. Round 165 established
    this; the point here is that adding `oim` did not accidentally admit `ols` as well."""

    with pytest.raises(ValueError, match="tobit"):
        ws.Tobit.from_formula("y ~ x", _frame()).fit(cov_type="ols")


def test_truncreg_accepts_statas_oim_spelling() -> None:
    """THE FIX for truncreg, which reaches the validation through _MLLimitedBase in limited.py -- a DIFFERENT
    file from tobit.py, which is why the first pass missed it."""

    observed = _coefficient_se(
        ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.0).fit(
            cov_type="oim"
        )
    )
    assert observed == pytest.approx(sorted(STATA_TRUNCREG_OIM_SE), rel=1e-6)


def test_truncreg_oim_and_default_are_identical() -> None:
    default = _coefficient_se(
        ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.0).fit()
    )
    by_alias = _coefficient_se(
        ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.0).fit(
            cov_type="oim"
        )
    )
    np.testing.assert_allclose(default, by_alias, rtol=0.0, atol=0.0)


def test_truncreg_still_refuses_ols() -> None:
    with pytest.raises(ValueError, match="truncreg"):
        ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.0).fit(
            cov_type="ols"
        )


def test_the_echo_reports_oim_while_the_canonical_value_is_nonrobust() -> None:
    """Both facts matter: Stata stores e(vce)="oim", so the echo must say oim; and `cov_type` is the canonical
    name so the two cannot be confused downstream."""

    result = ws.Tobit.from_formula("y ~ x", _frame()).fit(cov_type="oim")
    assert str(result.e.get("vce", "")).lower() == "oim"
    assert str(getattr(result, "cov_type", "")).lower() == "nonrobust"


def test_the_two_families_are_validated_in_different_files() -> None:
    """STRUCTURAL NOTE, recorded because it cost a second pass. If these ever converge onto one validator this
    test fails, which is the cue to delete the duplication rather than update the assertion."""

    import inspect

    import westata.estimators.limited as limited
    import westata.estimators.tobit as tobit

    assert "cov_type must be" in inspect.getsource(tobit)
    assert "cov_type must be" in inspect.getsource(limited)


@pytest.mark.parametrize("cov_type", ["nonrobust", "robust"])
def test_the_other_legal_values_still_work(cov_type: str) -> None:
    """Guard: adding the alias must not disturb the paths that already worked."""

    result = ws.Tobit.from_formula("y ~ x", _frame()).fit(cov_type=cov_type)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
