"""``ivregress gmm ..., wmatrix(unadjusted / robust)``: the weight matrix is independent of ``vce()``.

Section 4.5 recorded ``wmatrix(hac/unadjusted)`` as missing. ``unadjusted`` and ``robust`` are implemented this round;
``hac`` is refused with its reason, because using HAC as a weight matrix is a different construction from using it as a
variance estimator.

MEASURED on StataNow 19.5 (``ivregress gmm y x (w = z1 z2)`` on 400 rows)::

    default            w .5118673
    wmatrix(robust)    w .5118673     identical to the default
    wmatrix(unadjusted) w .5123169    a DIFFERENT ESTIMATE

So this option changes the point estimate, not merely its covariance -- which is what separates a weight-matrix option
from a VCE one. A test asserts the coefficients move, so an implementation that only relabelled the covariance would
fail.

All three coefficient vectors match Stata to every printed digit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, in this package's parameter order (Intercept, x, w).
STATA_DEFAULT = [1.0287515, 0.3406581, 0.5118673]
STATA_UNADJUSTED = [1.026884, 0.3424611, 0.5123169]


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _params(**kwargs) -> list[float]:
    model = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())
    return [float(value) for value in np.asarray(model.fit(**kwargs).params)]


def test_wmatrix_is_accepted() -> None:
    """THE FEATURE: the option did not exist."""

    assert _params(wmatrix="unadjusted") is not None


def test_the_default_matches_stata() -> None:
    """The fixture guard: without it the unadjusted comparison would have no anchor."""

    for produced, expected in zip(_params(), STATA_DEFAULT):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_robust_is_the_default() -> None:
    """Stata's `wmatrix(robust)` is what you get with no option at all, so the two must agree exactly."""

    np.testing.assert_allclose(_params(wmatrix="robust"), _params(), rtol=1e-12)


def test_unadjusted_matches_stata() -> None:
    for produced, expected in zip(_params(wmatrix="unadjusted"), STATA_UNADJUSTED):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_unadjusted_moves_the_coefficients() -> None:
    """The property that makes this a weight-matrix option rather than a covariance option."""

    plain = _params()
    adjusted = _params(wmatrix="unadjusted")
    assert plain != pytest.approx(adjusted, rel=1e-6)


def test_hac_is_refused_with_its_reason() -> None:
    """Stata supports wmatrix(hac), but as a weight-matrix construction it is not implemented here -- and a caller
    must be told that rather than silently handed the default weighting."""

    with pytest.raises(Exception) as captured:
        _params(wmatrix="hac")
    message = str(captured.value)
    assert "wmatrix(hac)" in message
    assert "robust" in message


def test_an_unknown_wmatrix_is_refused() -> None:
    with pytest.raises(Exception, match="unknown wmatrix"):
        _params(wmatrix="not_a_weighting")


def test_the_option_does_not_disturb_the_covariance_label() -> None:
    """`wmatrix` and `vce` are separate: asking for a different weighting must not change `cov_type`."""

    plain = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit()
    adjusted = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(
        wmatrix="unadjusted"
    )
    assert plain.cov_type == adjusted.cov_type


def test_the_default_standard_error_matches_stata() -> None:
    """The VCE path is exact for the default weighting -- which is the anchor for the gap recorded below."""

    expected = [0.0474072, 0.0557282, 0.0618136]
    produced = np.sqrt(
        np.diag(
            np.asarray(
                ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())
                .fit()
                .cov_params(),
                dtype=float,
            )
        )
    )
    for got, want in zip(produced, expected):
        assert got == pytest.approx(want, abs=5e-7)


def test_the_unadjusted_standard_error_is_a_KNOWN_GAP() -> None:
    """MEASURED: Stata's `wmatrix(unadjusted)` also changes the standard errors (.0473893 / .05468 / .0606058), while
    this package keeps the default ones. The COEFFICIENTS are right (asserted above), so this is a variance-path gap,
    not a wrong fit.

    Recorded as an assertion rather than a comment for the usual reason: it must stay visible, and it must not decay
    silently into either a false "fixed" or a regression. If the variance path is later taught to honour `wmatrix`,
    this test should fail and be replaced with the Stata values.
    """

    expected_stata = [0.0473893, 0.05468, 0.0606058]
    produced = np.sqrt(
        np.diag(
            np.asarray(
                ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())
                .fit(wmatrix="unadjusted")
                .cov_params(),
                dtype=float,
            )
        )
    )
    for got, want in zip(produced, expected_stata):
        assert got != pytest.approx(want, rel=1e-4)
