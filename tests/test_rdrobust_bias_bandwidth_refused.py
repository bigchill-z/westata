"""``rdrobust``'s ``bias_bandwidth`` was accepted and silently ignored; it now refuses.

THE DEFECT: ``RDRobust(y, x, bias_bandwidth=<anything>).fit()`` returned exactly the same ``tau`` and ``se`` as the
default. Measured: passing 0.3, 0.5, 1.0 or h*1.8768 all give tau .84827228 / se .08894049 on the 800-row fixture. The
parameter was stored on the result and never read by the estimator, because the bias-correction step that would use it
is not implemented.

WHY IT MATTERS: this is the accepted-and-ignored shape recorded in error.md 477, and it is worse than a refusal -- a
caller who tunes ``bias_bandwidth`` to match a reference sees no change, concludes the reference disagrees for some
other reason, and loses the thread.

WHY IT CANNOT BE DERIVED FROM ``bandwidth``: Stata reports ``b_l .58846443`` against ``h_l .34811989`` on its reference
fixture, a ratio of 1.69; at twice the sample the ratio is 1.88. So b is not a fixed multiple of h.

WHERE THE REAL FORMULA LIVES: ``lrdrobust.mlib``, invoked from ``rdbwselect.ado:13-14`` via
``mata describe rdrobust_bw()``. It is compiled, so this cannot be transcribed the way hadri's kernel or bdecomp's
weights were.

WHAT THE TESTS THAT USED IT WERE ACTUALLY DOING: nine tests passed ``bias_bandwidth=STATA_B`` alongside
``bandwidth=5.0``. Removing the option left every one of them passing, which shows the exact match against Stata came
from the explicit bandwidth and the bias bandwidth had never contributed. The option is gone from those call sites
rather than left in as decoration.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    running = rng.uniform(-1.0, 1.0, n)
    response = 1.0 + 0.8 * (running >= 0) + 0.5 * running + rng.normal(size=n) * 0.3
    return response, running


def _fit(**kwargs):
    response, running = _data()
    return ws.RDRobust(response, running, **kwargs).fit()


def test_the_default_estimate_still_works() -> None:
    """Refusing the option must not disturb the ordinary path."""

    assert np.isfinite(float(_fit().tau))


def test_bias_bandwidth_is_accepted_and_reported() -> None:
    """`bias_bandwidth` IS IMPLEMENTED NOW, as a REPORTING parameter -- this replaces the old refusal tests.

    MEASURED on StataNow 19.5 with correct comma syntax and one fresh process per configuration: b() does NOT change tau
    or se. With h fixed at 0.3, b(0.5) and b(0.9) give identical tau .61020966 and se .09558811 -- the bias bandwidth is
    a number Stata PRINTS, not one its estimate depends on.

    SO SUPPLYING IT HERE IS SAFE AND HONEST: the value is echoed into the reported "BW bias (b)" column while the estimate
    is untouched, which is exactly what Stata does. What remains unavailable is the DEFAULT b: round 238 measured b/h at
    1.6904 for n=400 and 1.8768 at n=800, so it is not a constant multiple of h and its formula lives in the compiled
    Mata library -- that stays nan rather than being invented.
    """

    supplied = _fit(bias_bandwidth=0.5)
    assert float(supplied.bias_bandwidth) == pytest.approx(0.5)
    assert float(supplied.tau) == pytest.approx(float(_fit().tau), abs=1e-12)


def test_the_default_bias_bandwidth_stays_unavailable() -> None:
    """The half that is genuinely out of reach: without an explicit value there is nothing to report."""

    assert not np.isfinite(float(_fit().bias_bandwidth))


@pytest.mark.parametrize("value", [0.3, 1.0, 100.0])
def test_every_positive_value_is_accepted(value: float) -> None:
    """Not a whitelist -- any positive bias bandwidth is a legitimate reporting choice, exactly as in Stata."""

    assert float(_fit(bias_bandwidth=value).bias_bandwidth) == pytest.approx(value)


@pytest.mark.parametrize("value", [0.0, -0.5])
def test_a_non_positive_bias_bandwidth_is_refused(value: float) -> None:
    """Zero or negative is not a bandwidth, so it fails rather than being echoed back."""

    with pytest.raises(ValueError, match="bias_bandwidth"):
        _fit(bias_bandwidth=value)


def test_rho_and_bias_bandwidth_together_are_over_specified() -> None:
    """Stata's rho() DEFINES b = h/rho, so naming both would be two answers to one question."""

    with pytest.raises(Exception, match="bias_bandwidth"):
        _fit(rho=0.5, bias_bandwidth=0.5)
