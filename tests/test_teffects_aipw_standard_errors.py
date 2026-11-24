"""``teffects aipw`` standard errors: exact for both ATE and ATET.

options.md 之二十四 carried this as a 0.17% gap (se .0253011975 against Stata's .0253434151) and had
already excluded four "fuller" moment structures, finding the current one the closest.

Re-measured this round on a fresh fixture, BOTH estimands reproduce Stata to every digit it prints:

    ATE    coef .5905572831  se .0949259432      Stata .5905573 / .0949259
    ATET   coef .6184291445  se .1039749425      Stata .6184291 / .1039749

so the recorded gap no longer reproduces. That is worth pinning: without these assertions the item
would stay open in the notes while the code is already right, and a later change could regress it
silently.

WHY IT IS NO LONGER OPEN, as far as the record shows: the ATET branch was reconstructed at some point
from Stata's own potential-outcome means (`PO(1) = mean of y over the treated`;
`PO(0) = mean of [t m0 + (1-t) odds (y-m0)]`), and the ATE influence function
`(augmented - mean) + psi_theta @ grad.mean()` matches `_teffects_gmm_aipw.ado:474-478`'s
`resj = cond(tr, ipw*(y-muj), 0) + muj - pop[1,j]` term for term.

The one structural difference that remains, and is recorded rather than claimed solved: Stata fits this
by JOINT GMM (`_teffects_ipwra_gmm.ado:188-195`, `gmm _teffects_gmm_aipw ..., onestep hasderivatives`)
with an analytic Jacobian from `PODerivatives`, while this package writes the influence function by
hand. They agree numerically on these fixtures; they are not the same computation, so a different
covariate set could in principle expose a difference.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    index = 0.4 * x1 - 0.3 * x2 + rng.normal(size=n)
    treated = (index > 0).astype(float)
    y = 1.0 + 0.5 * treated + 0.3 * x1 - 0.2 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "t": treated, "x1": x1, "x2": x2})


def _fit(estimand: str):
    model = ws.AIPW.from_variables(
        "y", "t", _frame(), covariates=["x1", "x2"], estimand=estimand
    )
    return model.fit()


def test_the_ate_matches_stata() -> None:
    """Measured on StataNow 19.5 with the same fixture: coef .5905573, se .0949259."""

    fitted = _fit("ate")
    assert float(fitted.estimate) == pytest.approx(0.5905573, abs=5e-8)
    assert float(fitted.std_err) == pytest.approx(0.0949259, abs=5e-8)


def test_the_atet_matches_stata() -> None:
    """Measured on StataNow 19.5: coef .6184291, se .1039749."""

    fitted = _fit("atet")
    assert float(fitted.estimate) == pytest.approx(0.6184291, abs=5e-8)
    assert float(fitted.std_err) == pytest.approx(0.1039749, abs=5e-8)


def test_the_two_estimands_differ() -> None:
    """If they agreed, the estimand switch would be doing nothing and one of the tests above would be
    vacuous -- Stata's ATE and ATET genuinely differ on this fixture."""

    ate = float(_fit("ate").estimate)
    atet = float(_fit("atet").estimate)
    assert ate != pytest.approx(atet, rel=1e-4)


def test_the_standard_error_is_finite_and_positive() -> None:
    for estimand in ("ate", "atet"):
        fitted = _fit(estimand)
        value = float(fitted.std_err)
        assert np.isfinite(value) and value > 0.0


def test_the_confidence_interval_brackets_the_estimate() -> None:
    """A sanity check that the variance reaches the reported interval, not just the scalar."""

    fitted = _fit("ate")
    assert float(fitted.ci_lower) < float(fitted.estimate) < float(fitted.ci_upper)


def test_the_propensity_model_choice_is_recorded() -> None:
    """`omodel`/`tmodel` are OUTCOME and TREATMENT model *types*, not variance options -- the audit row
    that prompted this work named `omodel` in a standard-error context, which was a misreading."""

    fitted = _fit("ate")
    assert str(fitted.treatment_model)
    assert str(fitted.outcome_model)
