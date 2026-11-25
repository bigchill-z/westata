"""``estat endogenous, forcenonrobust``: force the Durbin-Wu pair under a robust VCE.

Audit 9.6 listed `forcenonrobust` as missing. It works now, and what it actually does is narrower than the name
suggests.

MEASURED on StataNow 19.5 (`ivregress 2sls y (x1 = z) x2`):

    vce(default)  estat endogenous                     Durbin 5.36009   Wu-Hausman 5.37856
    vce(default)  estat endogenous, forcenonrobust     IDENTICAL -- a NO-OP
    vce(robust)   estat endogenous                     NOTHING printed
    vce(robust)   estat endogenous, forcenonrobust     Durbin .212343   Wu-Hausman .210331

So the option exists for exactly one situation: a robust or HAC VCE, where it substitutes the UNADJUSTED
Durbin-Wu statistics for the score test that would otherwise be reported. Under a nonrobust fit it changes
nothing.

THAT ASYMMETRY IS THE TESTING TRAP. Asserting only the nonrobust case would pass with the option completely
unimplemented, because the no-op and the unimplemented versions behave identically there. The robust case is
the one that proves the wiring, and it is the case pinned hardest below.

TWO PLACES NEEDED CHANGING, and missing either leaves the option accepted but inert:
  1. the robust/HAC dispatch has to be skipped when the flag is set, and
  2. the separate "the Durbin-Wu form assumes an unadjusted VCE" guard has to be skipped too -- it fires on
     `cov_type`, not on the flag, so the first change alone left it raising.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"durbin": 0.212343, "wu": 0.210331}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x2 = rng.normal(size=n)
    u = rng.normal(size=n)
    x1 = 0.6 * z + 0.8 * u
    y = 1.0 + 0.5 * x1 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "z": z})


def _fitted(cov_type=None):
    model = ws.IV2SLS.from_formula("y ~ [x1 ~ z] + x2", _frame())
    return model.fit(cov_type=cov_type)


def test_the_option_is_accepted() -> None:
    """THE FEATURE: `forcenonrobust` was not a parameter before."""

    assert _fitted().estat_endogenous(forcenonrobust=True) is not None


def test_a_robust_fit_reports_the_durbin_wu_pair_when_forced() -> None:
    """THE CASE THAT PROVES THE WIRING. Without the flag a robust fit reports nothing; with it, Stata's
    unadjusted numbers come back."""

    produced = _fitted("robust").estat_endogenous(forcenonrobust=True)
    assert float(produced.durbin) == pytest.approx(STATA["durbin"], abs=1e-5)
    assert float(produced.wu) == pytest.approx(STATA["wu"], abs=1e-5)


def test_a_robust_fit_still_refuses_without_the_flag() -> None:
    """The option must not make the refusal disappear for callers who did not ask."""

    produced = _fitted("robust").estat_endogenous()
    assert getattr(produced, "durbin", None) is None
    assert getattr(produced, "wu", None) is None


def test_a_nonrobust_fit_is_unchanged_by_the_flag() -> None:
    """MEASURED: Stata's two runs are identical under an unadjusted VCE. This is the no-op case -- asserted, but
    NOT as evidence the option works, since an unimplemented option would pass it too."""

    plain = _fitted().estat_endogenous()
    forced = _fitted().estat_endogenous(forcenonrobust=True)
    assert float(forced.durbin) == pytest.approx(float(plain.durbin), rel=1e-12)
    assert float(forced.wu) == pytest.approx(float(plain.wu), rel=1e-12)


def test_the_forced_value_is_the_same_one_the_unadjusted_fit_gives() -> None:
    """The robust fit's forced pair must equal what the UNROBUST fit reports on the same data -- that is what
    "force the nonrobust form" means, and it is a stronger check than comparing against Stata alone."""

    plain = _fitted().estat_endogenous()
    forced = _fitted("robust").estat_endogenous(forcenonrobust=True)
    assert float(forced.durbin) == pytest.approx(float(plain.durbin), rel=1e-10)
    assert float(forced.wu) == pytest.approx(float(plain.wu), rel=1e-10)


def test_the_guard_is_skipped_rather_than_merely_bypassed() -> None:
    """A regression guard for the second fix: the "Durbin-Wu assumes an unadjusted VCE" check fires on
    `cov_type`, so skipping only the dispatch left it raising. If that ever comes back this fails loudly."""

    try:
        _fitted("robust").estat_endogenous(forcenonrobust=True)
    except ValueError as exc:  # pragma: no cover - only on regression
        raise AssertionError(
            "forcenonrobust must skip the unadjusted-VCE guard, not only the score dispatch: "
            + str(exc)
        ) from exc
    assert True
