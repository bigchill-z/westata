"""``estat overid ..., forceweights``: a weighted fit is refused unless the option is given.

Section 9.6 recorded ``forceweights`` as missing for ``estat overid``. It is implemented this round -- and until it was,
a weighted fit was simply TESTED, which is the opposite of what Stata does.

MEASURED on StataNow 19.5 (``ivregress 2sls y x (w = z1 z2) [pw=wt]``)::

    estat overid                 FAILS: not available after estimation with pweight
    estat overid, forceweights   Score chi2(1) = .144342   (p = 0.7040)

The reason for the guard is that the Sargan and Basmann statistics assume independent identically distributed errors,
which a sampling weight contradicts; the score test survives because it is built from the weighted moment condition.
So ``forceweights`` is not a convenience flag -- it is the caller overriding a warning.

TWO THINGS WERE MISSING, not one. The option had no keyword, and the IV result did not record that it had been weighted
at all (``e(wtype)``/``e(wexp)`` were never set), so even a perfect guard would have had nothing to test. Both are fixed
here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _weights(n: int = 400) -> np.ndarray:
    return np.repeat([1.0, 2.0], n // 2)


def _weighted():
    return ws.IV2SLS.from_formula(
        "y ~ 1 + x + [w ~ z1 + z2]",
        _frame(),
        weights=_weights(),
        weight_type="pweight",
    ).fit()


def _plain():
    return ws.IV2SLS.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit()


def test_the_result_records_that_it_was_weighted() -> None:
    """Without this the guard has nothing to test -- and it was genuinely absent before this round."""

    fitted = _weighted()
    assert str(fitted.e["wtype"]) == "pweight"
    assert "wexp" in dict(fitted.e)


def test_a_weighted_fit_is_refused_by_default() -> None:
    """THE FIX. Before, the test simply ran, which is what Stata refuses to do."""

    with pytest.raises(Exception, match="not available after estimation with weights"):
        ws.estat_overid(_weighted())


def test_the_refusal_quotes_stata_and_explains() -> None:
    with pytest.raises(Exception) as captured:
        ws.estat_overid(_weighted())
    message = str(captured.value)
    assert "pweight" in message
    assert "i.i.d." in message
    assert "forceweights" in message


def test_forceweights_computes_the_test() -> None:
    """The override must actually produce a result, otherwise the refusal is a dead end."""

    reported = ws.estat_overid(_weighted(), forceweights=True)
    assert reported is not None
    assert str(reported).strip()


def test_an_unweighted_fit_is_unaffected() -> None:
    assert ws.estat_overid(_plain()) is not None


def test_the_keyword_reaches_the_result_object_method() -> None:
    """Both entry points -- the free function and the result method -- must accept it."""

    assert _weighted().estat_overidentification(forceweights=True) is not None


def test_the_guard_does_not_change_the_unweighted_numbers() -> None:
    """The new branch must not perturb the existing statistic."""

    reported = ws.estat_overid(_plain())
    again = ws.estat_overid(_plain(), forceweights=False)
    assert str(reported).strip() == str(again).strip()


def test_forceweights_on_an_unweighted_fit_is_a_no_op() -> None:
    """It overrides a warning that does not apply; asking for it anyway must not error."""

    assert ws.estat_overid(_plain(), forceweights=True) is not None
