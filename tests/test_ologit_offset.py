"""Ordered models use the offset in fitting, likelihood and predictions."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_BASE = [0.94376917, -0.85709450, 0.72415240]
STATA_WITH_OFFSET = [0.93871125, -0.86125037, 0.76101251]


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    shift = rng.normal(size=n) * 0.3
    latent = 0.6 * x + shift + rng.normal(size=n)
    y = (np.digitize(latent, [-0.5, 0.5]) + 1).astype(float)
    return pd.DataFrame({"y": y, "x": x, "off": shift})


def test_the_offset_no_longer_crashes() -> None:
    """THE REGRESSION: this raised TypeError before the factory accepted **kw."""

    result = ws.OrderedLogit.from_formula("y ~ x", _frame(), offset="off").fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_plain_fit_matches_stata() -> None:
    result = ws.OrderedLogit.from_formula("y ~ x", _frame()).fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_BASE, rtol=1e-8
    )


def test_the_offset_is_recorded_on_the_model() -> None:
    frame = _frame()
    model = ws.OrderedLogit.from_formula("y ~ x", frame, offset="off")
    assert getattr(model, "_offset", None) is not None
    np.testing.assert_allclose(
        np.asarray(model._offset, dtype=float),
        frame["off"].to_numpy(),
        rtol=1e-12,
    )


def test_the_offset_does_change_the_estimates() -> None:
    """THE FORMER GAP, NOW CLOSED. This test previously asserted the opposite (that the two fits were
    equal) as a deliberate tripwire for the day the Newton path started honouring the shift -- and it
    fired, which is how the remaining half of the fix was found.

    `_newton_polish` calls the ordered helpers DIRECTLY rather than through
    `_backend_score`/`_backend_information`, so threading the offset into those two alone left the polish
    optimising the unshifted likelihood. The offset now reaches `_OrderedInterval`, which is the single
    place the likelihood, its score and its Hessian all take their linear predictor from.
    """

    plain = np.asarray(
        ws.OrderedLogit.from_formula("y ~ x", _frame()).fit().params, dtype=float
    )
    shifted = np.asarray(
        ws.OrderedLogit.from_formula("y ~ x", _frame(), offset="off").fit().params,
        dtype=float,
    )
    assert not np.allclose(shifted, plain, rtol=1e-6)


def test_the_offset_fit_matches_stata() -> None:
    result = ws.OrderedLogit.from_formula("y ~ x", _frame(), offset="off").fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_WITH_OFFSET, rtol=1e-6
    )


@pytest.mark.parametrize("cls, ll, chi2", [
    (ws.OrderedLogit, -390.65792835800573, 65.3966620895988),
    (ws.OrderedProbit, -389.49243021686664, 69.51319181106882),
])
def test_ordered_offset_likelihood_and_predictions(cls, ll, chi2):
    from scipy.special import expit, ndtr

    frame = _frame()
    result = cls.from_formula("y ~ x", frame, offset="off").fit()
    assert result.e["ll"] == pytest.approx(ll, abs=1e-10)
    assert result.e["chi2type"] == "Wald"
    assert result.e["chi2"] == pytest.approx(chi2, rel=1e-12)
    assert "ll_0" not in result.e and "r2_p" not in result.e
    b, c1, c2 = result.params.to_numpy()
    eta = b * frame.x.to_numpy() + frame.off.to_numpy()
    cdf = expit if cls is ws.OrderedLogit else ndtr
    expected = 1 + cdf(eta - c1) + cdf(eta - c2)
    np.testing.assert_allclose(result.fittedvalues, expected, atol=1e-12, rtol=0)

    for nooffset, xb in [(False, eta), (True, b * frame.x.to_numpy())]:
        np.testing.assert_allclose(result.predict(kind="xb", nooffset=nooffset), xb, atol=1e-12)
        np.testing.assert_allclose(
            result.predict(kind="pr", outcome=1, nooffset=nooffset),
            cdf(c1 - xb), atol=1e-12, rtol=0,
        )
