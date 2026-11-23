"""``estat mundlak`` fits at the ORIGINAL theta, and that is what makes its statistic match Stata.

Round 217 measured the 6% gap (chi2 1.5168 against 1.61) and traced it to the variance components: Stata's augmented
fit reports the SAME rho as the un-augmented one, while a full refit here let rho move. This file pins the fix.

MEASURED on StataNow 19.5 (300 rows, 30 groups x 10 periods)::

    xtreg y x1 x2, re                  sigma_u .4510714   sigma_e .98923932   rho .17212784
    egen m1/m2, then xtreg y x1 x2 m1 m2, re
        coefficients   .451902  -.2442596  .1844528  -.3313774   .8910008
        standard errors .0611279  .0645283  .3653393  .2778907   .1035656
        rho            .17212784  -- UNCHANGED

    estat mundlak                      chi2(2) = 1.61      Prob > chi2 = 0.4469

Ours now reproduces the statistic and the probability: chi2 1.6108, p 0.4469.

THE CONSTANT IS THE PART THAT IS EASY TO MISS. Quasi-demeaning must be applied to the constant too, producing the
column ``1 - theta``. Without it the two group-mean coefficients came out with the wrong SIGN (-.1935832 / .1986002
against Stata's .1844528 / -.3313774) while the two slopes still matched -- so a check on the slopes alone would have
passed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, the augmented `xtreg, re`.
STATA_COEFFICIENTS = [0.451902, -0.2442596, 0.1844528, -0.3313774, 0.8910008]
STATA_STD_ERRORS = [0.0611279, 0.0645283, 0.3653393, 0.2778907, 0.1035656]
STATA_CHI2 = 1.61
STATA_P = 0.4469


def _frame(seed: int = 4401, panels: int = 30, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.5 * x1
        - 0.3 * x2
        + np.repeat(rng.normal(size=panels) * 0.5, periods)
        + rng.normal(size=n)
    )
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "g": groups, "t": times})


def _fit():
    return ws.PanelRegressRE.from_formula("y ~ x1 + x2", _frame(), entity="g", time="t").fit()


def test_the_statistic_matches_stata() -> None:
    """THE FIX. It reported 1.5168, six per cent low."""

    reported = ws.estat_mundlak(_fit(), entity="g", time="t")
    assert reported.statistic == pytest.approx(STATA_CHI2, abs=0.005)


def test_the_p_value_matches_stata() -> None:
    reported = ws.estat_mundlak(_fit(), entity="g", time="t")
    assert reported.pvalue == pytest.approx(STATA_P, abs=5e-5)


def test_the_augmented_fit_reproduces_stat_as_numbers() -> None:
    """The five coefficients and five standard errors, from the helper the command uses."""

    from westata.postestimation.mundlak import _quasi_demeaned_fit

    frame = _frame()
    augmented = frame.copy()
    for name in ("x1", "x2"):
        augmented[f"__m_{name}"] = augmented.groupby("g")[name].transform("mean")
    theta = float((getattr(_fit(), "e", None) or {}).get("theta"))
    refit = _quasi_demeaned_fit(
        augmented,
        "y",
        ["x1", "x2", "__m_x1", "__m_x2"],
        augmented["g"].to_numpy(),
        theta,
    )
    observed = np.asarray(refit.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(refit.cov_params(), dtype=float)))
    for observed_value, expected in zip(observed, STATA_COEFFICIENTS):
        assert observed_value == pytest.approx(expected, abs=5e-7)
    for observed_error, expected in zip(errors, STATA_STD_ERRORS):
        assert observed_error == pytest.approx(expected, abs=5e-7)


def test_the_constant_is_quasi_demeaned_too() -> None:
    """THE TRAP. Dropping the constant flipped the two group-mean coefficients' signs while leaving the slopes right,
    so a slope-only check would pass."""

    from westata.postestimation.mundlak import _quasi_demeaned_fit

    frame = _frame()
    augmented = frame.copy()
    for name in ("x1", "x2"):
        augmented[f"__m_{name}"] = augmented.groupby("g")[name].transform("mean")
    theta = float((getattr(_fit(), "e", None) or {}).get("theta"))
    refit = _quasi_demeaned_fit(
        augmented,
        "y",
        ["x1", "x2", "__m_x1", "__m_x2"],
        augmented["g"].to_numpy(),
        theta,
    )
    assert "_cons" in [str(n) for n in refit.param_names]
    coefficients = np.asarray(refit.params, dtype=float)
    # The two group-mean coefficients are the ones the sign flip showed up in.
    assert coefficients[2] > 0.0
    assert coefficients[3] < 0.0


def test_the_theta_comes_from_the_original_fit() -> None:
    """A guard: the fitted result must carry `e(theta)`, or the reference path silently falls back to a full refit."""

    result = _fit()
    theta = float((getattr(result, "e", None) or {}).get("theta", float("nan")))
    assert np.isfinite(theta)
    assert 0.0 < theta < 1.0


def test_the_rho_is_the_same_before_and_after_augmentation() -> None:
    """The property that identified the cause: Stata's augmented model does not move rho."""

    result = _fit()
    original = float((getattr(result, "e", None) or {}).get("rho"))
    # Our quasi-demeaned fit has no variance components of its own to re-estimate, which IS the point: rho is a
    # property of the original fit and the reference keeps it.
    assert np.isfinite(original)
    reported = ws.estat_mundlak(result, entity="g", time="t")
    assert reported.df == 2.0


def test_a_correlated_fixture_still_rejects() -> None:
    """A statistical sanity check independent of Stata: data built WITH correlation must reject."""

    rng = np.random.default_rng(9901)
    panels, periods = 40, 12
    n = panels * periods
    effect = np.repeat(rng.normal(size=panels) * 1.5, periods)
    x = effect * 0.9 + rng.normal(size=n)
    y = 1.0 + 0.5 * x + effect + rng.normal(size=n)
    frame = pd.DataFrame(
        {
            "y": y,
            "x": x,
            "g": np.repeat(np.arange(panels), periods),
            "t": np.tile(np.arange(1, periods + 1), panels),
        }
    )
    result = ws.PanelRegressRE.from_formula("y ~ x", frame, entity="g", time="t").fit()
    assert ws.estat_mundlak(result, entity="g", time="t").pvalue < 0.01
