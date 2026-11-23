"""``corrgram ..., yw``: partial autocorrelations from the Yule-Walker equations.

Section 9.5 records ``yw`` as missing. It is implemented this round.

``corrgram.sthlp:204-206``: "``yw`` specifies that the partial autocorrelations be calculated using the Yule-Walker
equations". It swaps ONLY the PAC estimator -- AC, Q and Prob>Q are untouched.

MEASURED on StataNow 19.5 (120-row series, ``corrgram y, noplot``)::

    default   PAC  .1381  .1390  .1922  .1832  -.0025
    yw        PAC  .1359  .1371  .1837  .1774   .0003

**THE EQUATIONS ARE SOLVED ON THE SAMPLE AUTOCOVARIANCES, NOT BY RECURSING ON THE AUTOCORRELATIONS.** That
distinction is the whole implementation. A Durbin-Levinson recursion on ``rho`` reproduces lags 1 and 2 -- which is
what makes the mistake attractive -- and then drifts:

    Durbin-Levinson on rho   .1359  .1371  .1833  .1685  -.0146
    Stata's yw               .1359  .1371  .1837  .1774   .0003

Solving ``Gamma phi = gamma`` per order reproduces every printed digit. The divisor N cancels between the two sides,
so the correlations give the same answer as the autocovariances -- which is how it is implemented here.

THE IDENTITY THAT DISTINGUISHES THE TWO ESTIMATORS: under ``yw``, PAC(1) EQUALS AC(1) exactly, because the
one-parameter Yule-Walker solution is ``gamma_1 / gamma_0``. Under the regression default it is merely close
(.1381 against .1359). A test asserts the equality, which no regression-based implementation can satisfy.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `corrgram y, lags(5)`: (AC, PAC_default, PAC_yw, Q, Prob>Q) per lag.
STATA = [
    (0.1359, 0.1381, 0.1359, 2.2731, 0.1316),
    (0.1530, 0.1390, 0.1371, 5.1783, 0.0751),
    (0.2135, 0.1922, 0.1837, 10.884, 0.0124),
    (0.2274, 0.1832, 0.1774, 17.412, 0.0016),
    (0.0838, -0.0025, 0.0003, 18.306, 0.0026),
]


def _frame(seed: int = 4401, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    time = np.arange(1, n + 1)
    y = 1.0 + 0.3 * np.sin(time / 5.0) + rng.normal(size=n) * 0.5
    return pd.DataFrame({"y": y, "t": time})


def _corrgram(**kwargs):
    result = ws.Regress.from_formula("y ~ 1", _frame()).fit()
    return ws.estat_corrgram(result, time="t", lags=5, **kwargs)


def test_yw_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert len(_corrgram(yw=True).rows) == 5


def test_the_partial_autocorrelations_match_stata() -> None:
    rows = _corrgram(yw=True).rows
    for row, expected in zip(rows, STATA):
        assert row.pac == pytest.approx(expected[2], abs=5e-5), row.lag


def test_the_default_is_a_different_estimator() -> None:
    """A guard: if `yw` were ignored, the two columns would coincide and nothing here would be testable."""

    default = [row.pac for row in _corrgram().rows]
    walker = [row.pac for row in _corrgram(yw=True).rows]
    assert any(abs(a - b) > 1e-4 for a, b in zip(default, walker))


def test_the_default_still_matches_stata() -> None:
    """`yw` must not have disturbed the regression-based default."""

    for row, expected in zip(_corrgram().rows, STATA):
        assert row.pac == pytest.approx(expected[1], abs=5e-5), row.lag


def test_the_autocorrelations_are_untouched() -> None:
    """`yw` swaps the PAC estimator only -- AC, Q and the probability are the same in both forms."""

    plain = _corrgram().rows
    walker = _corrgram(yw=True).rows
    for left, right, expected in zip(plain, walker, STATA):
        assert left.ac == right.ac == pytest.approx(expected[0], abs=5e-5)
        assert left.q == right.q == pytest.approx(expected[3], rel=1e-4)
        assert left.pvalue == right.pvalue == pytest.approx(expected[4], abs=5e-5)


def test_the_first_partial_autocorrelation_equals_the_first_autocorrelation() -> None:
    """THE IDENTITY. The one-parameter Yule-Walker solution is gamma_1/gamma_0, which IS the autocorrelation -- so
    this equality holds exactly here and can only hold approximately under the regression default."""

    walker = _corrgram(yw=True).rows[0]
    assert walker.pac == pytest.approx(walker.ac, rel=1e-12)
    default = _corrgram().rows[0]
    assert default.pac != pytest.approx(default.ac, rel=1e-6)


def test_it_does_not_use_the_durbin_levinson_recursion() -> None:
    """The plausible wrong implementation recurses on rho. It agrees at lags 1-2 and then drifts, so this pins the
    values that separate the two -- the recursion gives about .1833 / .1685 / -.0146."""

    rows = _corrgram(yw=True).rows
    assert rows[2].pac == pytest.approx(0.1837, abs=5e-5)
    assert rows[3].pac == pytest.approx(0.1774, abs=5e-5)
    assert rows[4].pac == pytest.approx(0.0003, abs=5e-5)


def test_it_composes_with_noplot() -> None:
    text = str(_corrgram(yw=True, noplot=True))
    assert "0.1359" in text
    assert "[Autocorrelation]" not in text
    assert max(len(line) for line in text.split("\n") if line and set(line) == {"-"}) == 41


def test_it_works_without_the_plots_column() -> None:
    """The default rendering (with charts) must also accept `yw` -- the flag is orthogonal to `noplot`."""

    assert "[Autocorrelation]" in str(_corrgram(yw=True))


def test_a_single_lag_gives_the_autocorrelation() -> None:
    """With one lag the system is 1x1 and the answer is rho_1 by construction -- an edge case a recursion would also
    get right, so it confirms rather than distinguishes."""

    result = ws.Regress.from_formula("y ~ 1", _frame()).fit()
    single = ws.estat_corrgram(result, time="t", lags=1, yw=True).rows[0]
    assert single.pac == pytest.approx(single.ac, rel=1e-12)


def test_the_estimates_are_not_required_to_be_pac_values_under_both(self=None) -> None:
    """A structural check: the two estimators must differ at SOME lag beyond the first, otherwise `yw` would be
    cosmetic. Measured: they differ at every lag from 3 on."""

    default = [row.pac for row in _corrgram().rows]
    walker = [row.pac for row in _corrgram(yw=True).rows]
    assert all(abs(default[k] - walker[k]) > 1e-4 for k in range(2, 5))
