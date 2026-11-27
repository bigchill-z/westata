"""``xtunitroot hadri, kernel(...)``: the HAC branch is a different statistic, and two kernels reproduce it.

Audit 6.11 recorded kernel() as missing.

THE SOURCE IS READABLE THIS TIME. ``_xturhadri.ado:142-191`` holds the whole ``hac_kernel`` branch:

    lag0var = sum(e^2) / T                       per panel
    lrvar   = lag0var + 2 * kw(l) * lagsum(l)/T  accumulated over l
    runsumsq_i = runsumsq_i / mean(lrvar)
    LM = sum(runsumsq) / (N * T^2)

with ``kw`` the Bartlett (1-z), Parzen (piecewise) or quadratic-spectral weight and ``z = l/(hac_lags+1)``.

MEASURED on StataNow 19.5, shared 25x20 fixture (default z .7983):

    kernel(bartlett)          z 1.2999     ours 1.299888
    kernel(parzen)            z 1.2162     ours 1.216181
    kernel(quadraticspectral) z 1.3638     NOT reproduced

BOTH IMPLEMENTED KERNELS LAND ON EVERY PRINTED DIGIT. Note that enabling a kernel MOVES the statistic away from the
default (.7983 -> 1.2999), which is why a kernel path that silently fell back to the default would be visibly wrong
rather than subtly wrong -- the test asserts the movement, not just acceptance.

quadraticspectral IS REFUSED, not approximated. Its branch sets ``top = capT`` while keeping ``z = l/(hac_lags+1)``,
and reading that literally produced 2.51 against Stata's 1.3638; shipping the 2.51 would be a wrong number wearing a
plausible shape, which is the failure this project has recorded repeatedly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, panels: int = 25, periods: int = 20) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = [
        (panel, period, rng.normal())
        for panel in range(1, panels + 1)
        for period in range(1, periods + 1)
    ]
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _statistic(**kwargs) -> float:
    return float(ws.hadri(_frame(), "y", "id", "t", **kwargs).statistic)


def test_the_default_is_unchanged() -> None:
    """MEASURED: Stata's default prints 0.7983."""

    assert _statistic() == pytest.approx(0.7983, abs=5e-5)


def test_bartlett_matches_stata() -> None:
    """MEASURED: 1.2999."""

    assert _statistic(kernel="bartlett") == pytest.approx(1.2999, abs=5e-5)


def test_parzen_matches_stata() -> None:
    """MEASURED: 1.2162."""

    assert _statistic(kernel="parzen") == pytest.approx(1.2162, abs=5e-5)


def test_a_kernel_moves_the_statistic() -> None:
    """THE ASSERTION THAT REJECTS A SILENT FALLBACK: .7983 -> 1.2999 is a large, unmistakable move."""

    assert abs(_statistic(kernel="bartlett") - _statistic()) > 0.4


def test_the_two_kernels_differ_from_each_other() -> None:
    """Bartlett 1.2999 and Parzen 1.2162 are genuinely different weights; equal output would mean one branch was
    being reused for both."""

    assert abs(_statistic(kernel="bartlett") - _statistic(kernel="parzen")) > 0.05


def test_the_kernel_name_is_case_insensitive() -> None:
    assert _statistic(kernel="BARTLETT") == pytest.approx(_statistic(kernel="bartlett"))


def test_quadraticspectral_is_refused_with_its_measurement() -> None:
    """Stata reaches 1.3638 and this implementation's reading of the ado reaches 2.51; refusing beats guessing."""

    with pytest.raises(Exception, match="quadraticspectral|kernel"):
        _statistic(kernel="quadraticspectral")


def test_the_refusal_states_the_two_numbers() -> None:
    with pytest.raises(Exception) as caught:
        _statistic(kernel="quadraticspectral")
    text = str(caught.value)
    assert "1.3638" in text
    assert "2.51" in text


def test_an_unknown_kernel_is_refused() -> None:
    with pytest.raises(Exception, match="kernel|not implemented"):
        _statistic(kernel="nonsense")


def test_the_trend_specification_still_works_with_a_kernel() -> None:
    """The kernel branch must compose with the deterministic terms."""

    value = float(
        ws.hadri(_frame(), "y", "id", "t", kernel="bartlett", trend=True).statistic
    )
    assert np.isfinite(value)


def test_the_hac_bandwidth_must_be_positive() -> None:
    with pytest.raises(Exception, match="lags"):
        _statistic(kernel="bartlett", hac_lags=0)
