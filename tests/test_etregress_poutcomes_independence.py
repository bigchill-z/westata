"""``poutcomes``: the independence test is WITHHELD, and that is the point of this file.

WHAT WAS FOUND. The two-arm model needs a TWO-degree-of-freedom test -- Stata reports

    etregress y x, treat(t = z) poutcomes
        LR test of indep. (rho0 = rho1 = 0):  chi2(2) = 1.84   Prob > chi2 = 0.3987
        e(chi2_c) 1.8390566   e(p_c) .39870707   df 2

-- but `_etregress_independence` hard-codes ``/athrho = 0`` with one degree of freedom, so it was reporting

    e(chi2_c) 0.08577985773   df 1   p .76961236

against a nine-parameter model. That is the SINGLE-ARM statistic carrying this model's name: a quietly wrong
number, not a crash, and the kind of failure this project has recorded more than once.

THE ATTEMPT TO GENERALISE IT FAILED, and the way it failed is worth recording. Pinning every ``athrho*`` name to
zero produced a KeyError -- ``coefficient '/athrho0' not found; available: [... '/athrho', '/lnsigma']`` -- meaning
the CONSTRAINED RE-FIT came back with the SEVEN-parameter single-arm schema even though the unconstrained fit had
nine. The re-fit path does not carry `poutcomes` through in the way that was assumed, and several attempts to
thread it through (an instance flag, an argument fallback inside `_fit_ml`) either did not take effect or broke
the plain fit outright.

SO THE TEST IS WITHHELD UNDER `poutcomes` RATHER THAN REPORTED WRONG. A missing number invites the next reader to
finish the job; 0.0858 on df 1 under a two-arm model invites them to believe it.

WHAT STILL WORKS AND IS PINNED HERE: the single-arm test is unchanged (measured, exact), and the `poutcomes`
estimates -- nine coefficients and e(ll) -- are untouched by this change.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

SINGLE_ARM = {"chi2_c": 0.08577986, "p_c": 0.76961236}
DOUBLE_ARM = {"chi2_c": 1.8390566, "p_c": 0.39870707}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    treated = ((0.6 + 0.7 * z + rng.normal(size=n)) > 0).astype(float)
    y = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z, "t": treated})


def _fit(**kwargs):
    return ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _frame()).fit(**kwargs)


def _e(fitted) -> dict:
    return dict(getattr(fitted, "e", {}) or {})


def test_the_single_arm_test_still_matches_stata() -> None:
    """The unchanged path, measured: Stata reports .08577986 with p .76961236 on one degree of freedom."""

    e = _e(_fit(method="ml"))
    assert float(e["chi2_c"]) == pytest.approx(SINGLE_ARM["chi2_c"], abs=1e-8)
    assert float(e["p_c"]) == pytest.approx(SINGLE_ARM["p_c"], abs=1e-8)
    assert float(e["df_c"]) == 1.0


def test_the_poutcomes_test_is_withheld_rather_than_reported_wrong() -> None:
    """THE FIX. Before it, this model reported the single-arm statistic -- 0.0858 on df 1 -- while Stata's answer
    for the same model is 1.8391 on df 2. Absent is honest; wrong is not."""

    e = _e(_fit(method="ml", poutcomes=True))
    assert "chi2_c" not in e
    assert "p_c" not in e


def test_the_poutcomes_statistic_that_would_have_been_reported_is_recorded() -> None:
    """Pins the distinction so the withheld value cannot drift into the output unnoticed: 0.08577985773 is the
    single-arm number, and it is NOT what Stata reports for this model."""

    single = float(_e(_fit(method="ml"))["chi2_c"])
    assert single == pytest.approx(SINGLE_ARM["chi2_c"], abs=1e-8)
    assert single != pytest.approx(DOUBLE_ARM["chi2_c"], rel=1e-3)


def test_the_poutcomes_estimates_are_unaffected() -> None:
    """The withholding must not touch what was already exact: nine coefficients and e(ll) -761.6487."""

    fitted = _fit(method="ml", poutcomes=True)
    params = dict(
        zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float))
    )
    assert len(params) == 9
    assert float(params["y:x"]) == pytest.approx(0.39363147, abs=1e-5)
    assert float(params["y:t"]) == pytest.approx(0.44640862, abs=1e-5)
    assert float((getattr(fitted, "e", {}) or {})["ll"]) == pytest.approx(-761.6487, abs=1e-5)


def test_the_poutcomes_standard_errors_are_unaffected() -> None:
    """The covariance closed last round; it must still be usable."""

    errors = np.asarray(_fit(method="ml", poutcomes=True).bse, dtype=float)
    assert np.all(np.isfinite(errors))
    assert np.all(errors > 0.0)


def test_the_two_degree_of_freedom_target_is_recorded() -> None:
    """The number a future implementation has to hit, kept next to the withholding so the two cannot separate."""

    assert DOUBLE_ARM["chi2_c"] == pytest.approx(1.8390566, abs=1e-7)
    assert DOUBLE_ARM["p_c"] == pytest.approx(0.39870707, abs=1e-8)
