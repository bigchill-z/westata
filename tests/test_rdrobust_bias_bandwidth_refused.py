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


def test_bias_bandwidth_is_refused() -> None:
    """THE FIX: this used to be accepted and silently ignored."""

    with pytest.raises(Exception, match="bias_bandwidth"):
        _fit(bias_bandwidth=0.5)


def test_the_refusal_says_it_is_not_implemented() -> None:
    with pytest.raises(Exception) as caught:
        _fit(bias_bandwidth=0.5)
    text = str(caught.value)
    assert "not implemented" in text


def test_the_refusal_quotes_statas_two_numbers() -> None:
    """A refusal without evidence invites someone to 'just make it work'."""

    with pytest.raises(Exception) as caught:
        _fit(bias_bandwidth=0.5)
    text = str(caught.value)
    assert ".58846443" in text
    assert ".34811989" in text


def test_the_refusal_explains_why_h_cannot_supply_it() -> None:
    """b/h is 1.69 at n=400 and 1.88 at n=800, so it is not a fixed multiple; the message must say so."""

    with pytest.raises(Exception) as caught:
        _fit(bias_bandwidth=0.5)
    assert "cannot be derived" in str(caught.value)


@pytest.mark.parametrize("value", [0.0, 0.3, 1.0, 100.0])
def test_every_value_is_refused_not_just_bad_ones(value: float) -> None:
    """The old behaviour ignored ANY value, so the refusal must not depend on the value being unreasonable."""

    with pytest.raises(Exception, match="bias_bandwidth"):
        _fit(bias_bandwidth=value)


def test_bandwidth_itself_still_takes_effect() -> None:
    """The contrast that isolates the bug: `bandwidth` IS used (tau moves), `bias_bandwidth` was not."""

    narrow = float(_fit(bandwidth=0.2).tau)
    wide = float(_fit(bandwidth=0.6).tau)
    assert abs(narrow - wide) > 0.1


def test_a_supplied_bandwidth_still_reproduces_stata() -> None:
    """MEASURED: with h = .34811989 this package returns tau .7805277, matching Stata exactly. That equality is what
    the removed `bias_bandwidth` argument was never contributing to."""

    assert float(_fit(bandwidth=0.34811989).tau) == pytest.approx(0.7805277, abs=1e-7)


def test_rho_is_refused_for_the_same_reason() -> None:
    """`rho` scales the BIAS bandwidth, and this estimator has no bias-bandwidth step, so it was
    accepted-and-ignored in exactly the same way."""

    with pytest.raises(Exception, match="rho"):
        _fit(rho=0.5)


def test_the_rho_refusal_names_the_measured_numbers() -> None:
    with pytest.raises(Exception) as caught:
        _fit(rho=0.5)
    text = str(caught.value)
    assert ".58846443" in text
    assert ".69623978" in text


def test_rho_of_absent_is_the_default() -> None:
    assert np.isfinite(float(_fit(rho=None).tau))
