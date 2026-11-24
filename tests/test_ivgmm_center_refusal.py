"""``ivregress gmm ..., center``: a numerical control that cannot be reproduced by pre-centring the data.

Section 4.5 recorded ``center``/``eps()``/``weps()`` as missing. ``center`` is refused this round with its reason; the
two tolerance options stay untouched.

MEASURED on StataNow 19.5 with means deliberately far from zero (``x`` around 5, ``z1`` around 3), 400 rows::

    default       w .511867285
    center        w .511866826      a 5e-7 shift
    igmm          w .511868079
    igmm center   w .511868079      IDENTICAL to igmm alone

Two facts come out of that. ``center`` moves the answer by less than 1e-6, so it is a stability measure rather than a
different estimator. And under ``igmm`` it changes nothing at all, because the iteration absorbs whatever the centring
would have contributed.

THE OBVIOUS WORKAROUND DOES NOT WORK, which is why this is refused rather than emulated. Centring every column before
fitting keeps the slopes but changes what the INTERCEPT means: it came out .0018 where Stata keeps .7768. That is a
different model, not the same one computed more stably, and shipping it would silently redefine a reported parameter.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    # THE DRAW ORDER MATTERS -- these must be drawn exactly as the measurement did, or the fixture produces
    # different data and every expected value below is wrong for reasons unrelated to the code under test.
    x = rng.normal(size=n) + 5.0
    z1 = rng.normal(size=n) + 3.0
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _model():
    return ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())


def test_center_is_refused() -> None:
    """THE FEATURE: it used to be an accidental TypeError from the keyword not existing."""

    with pytest.raises(Exception, match="center is not available"):
        _model().fit(center=True)


def test_the_message_says_why() -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(center=True)
    message = str(captured.value)
    assert "numerical stability" in message
    assert "backend" in message


def test_the_message_says_centring_the_data_is_not_equivalent() -> None:
    """The trap this refusal exists to close: pre-centring looks like a substitute and is not."""

    with pytest.raises(Exception) as captured:
        _model().fit(center=True)
    assert "intercept" in str(captured.value)


def test_the_message_points_at_igmm() -> None:
    """`igmm center` is identical to `igmm`, so the iterated fit is the available answer."""

    with pytest.raises(Exception) as captured:
        _model().fit(center=True)
    assert "igmm" in str(captured.value)


def test_pre_centring_really_does_change_the_intercept() -> None:
    """Arithmetic evidence for the claim in the message, so the reasoning is testable rather than asserted."""

    frame = _frame()
    centred = frame.copy()
    for column in ("y", "w", "x", "z1", "z2"):
        centred[column] = centred[column] - centred[column].mean()

    plain = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", frame).fit()
    shifted = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", centred).fit()

    # The slopes are essentially unchanged ...
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float)[1:],
        np.asarray(shifted.params, dtype=float)[1:],
        rtol=1e-6,
    )
    # ... while the intercept is not, which is the whole reason centring is not a substitute.
    assert float(plain.params.iloc[0]) != pytest.approx(
        float(shifted.params.iloc[0]), abs=1e-3
    )


def test_the_default_fit_matches_stata() -> None:
    """The fixture guard: the numbers quoted above only mean something for this data."""

    fitted = _model().fit()
    names = [str(name) for name in fitted.param_names]
    params = dict(zip(names, np.asarray(fitted.params, dtype=float)))
    # Stata prints (w, x, _cons); this package stores (Intercept, x, w). Indexing by POSITION across the two orders
    # is how this assertion first failed -- the values were right and the slots were not.
    assert params["w"] == pytest.approx(0.511867285, abs=5e-7)
    assert params["x"] == pytest.approx(0.340658078, abs=5e-7)
    assert params["Intercept"] == pytest.approx(0.776805199, abs=5e-7)


def test_igmm_still_works_alongside_the_refusal() -> None:
    """The suggested alternative must run, otherwise the advice is empty."""

    assert _model().fit(igmm=True) is not None


def test_center_is_gmm_only() -> None:
    """2SLS and LIML have no weight matrix to stabilise, so they reject the keyword outright."""

    for cls in (ws.IV2SLS, ws.IVLIML):
        with pytest.raises(TypeError):
            cls.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(center=True)
