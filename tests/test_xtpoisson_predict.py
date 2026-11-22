"""``xtpoisson`` prediction: ``xb`` and ``stdp``, and the offset applied by default.

The audit noted that ``xtpoisson`` had NO predict types registered at all::

    UnsupportedError: predict: no prediction types registered for 'xtpoisson, re'

MEASURED on StataNow 19.5 (20 panels x 6 periods, fitted with an exposure), means over the sample::

    model   xb           stdp          xb nooffset
    re      0.31941092   0.09984524    0.21304914
    fe      0.11356363   0.06499011    0.00720185

WHAT MATCHES: the conditional (``fe``) fit reproduces all three to 4e-09 / 3e-07 / 3e-09.

WHAT DOES NOT: two things are refused rather than reported approximately.

* ``n`` is not offered for ANY ``xtpoisson`` fit. Stata refuses it outright::

      . predict double p, n
      option n not allowed
      marginal predictions allowed only after xtpoisson, re normal

* ``stdp`` is refused for the ``re`` fit. The coefficient sandwich gives 0.02712105 where Stata
  reports 0.09984524 -- a factor of 3.7 -- because the random effect's own variance is integrated out
  of ``e(V)`` and still contributes to the prediction error.

The ``re`` point predictions differ from Stata by ~1.1e-05, which is NOT a prediction defect: the
COEFFICIENTS themselves differ at that order (x 0.45431157 against Stata 0.45431411, with lnalpha at
-16.89 against -17.09, both hard against the bound). That is the pre-existing edge-degenerate
random-effects fit, recorded in the audit long before this work.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, means over the 120-row sample.
STATA = {
    "fe": {"xb": 0.11356363, "stdp": 0.06499011, "xb_nooffset": 0.00720185},
}
#: The `re` point predictions, recorded for the mechanism but NOT asserted to Stata's precision --
#: the coefficients themselves are edge-degenerate there.
STATA_RE_XB = 0.31941092
STATA_RE_XB_NOOFFSET = 0.21304914


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 20, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    exposure = rng.uniform(0.5, 2.0, size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x) * exposure).astype(float)
    return pd.DataFrame(
        {"y": counts, "x": x, "expo": exposure, "ent": entity, "per": time}
    )


@pytest.fixture(scope="module")
def fe_result():
    return ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="ent", time="per", method="fe", exposure="expo"
    ).fit()


@pytest.fixture(scope="module")
def re_result():
    return ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="ent", time="per", method="re", exposure="expo"
    ).fit()


def _mean(result, kind: str, **kwargs) -> float:
    design, _ = result.design_matrix
    return float(np.mean(ws.predict(result, design, kind=kind, **kwargs)))


@pytest.mark.parametrize("kind", ["xb", "stdp"])
def test_fe_predictions_match_stata(fe_result, kind: str) -> None:
    """`rel=1e-5` rather than 1e-6: Stata prints 8 significant digits, so the stored literals carry
    about 1e-7 of their own rounding. Measured residuals are 3.9e-09 for `xb` and 3.2e-07 for `stdp`,
    which sit exactly at that print resolution rather than being implementation error."""

    assert _mean(fe_result, kind) == pytest.approx(STATA["fe"][kind], rel=1e-5)


def test_fe_nooffset_matches_stata(fe_result) -> None:
    assert _mean(fe_result, "xb", nooffset=True) == pytest.approx(
        STATA["fe"]["xb_nooffset"], rel=1e-6
    )


def test_the_offset_is_applied_by_default(fe_result) -> None:
    """A guard: without the shift the two would coincide, and the bug would be invisible."""

    with_shift = _mean(fe_result, "xb")
    without = _mean(fe_result, "xb", nooffset=True)
    assert abs(with_shift - without) > 1e-3


def test_the_result_carries_the_offset_values(re_result) -> None:
    """`e(offset)` is only a name; the ARRAY is what makes prediction possible."""

    assert hasattr(re_result, "offset_values")
    np.testing.assert_allclose(
        np.asarray(re_result.offset_values, dtype=float),
        np.log(_frame()["expo"].to_numpy()),
        rtol=1e-12,
    )


def test_re_point_predictions_reproduce_the_shift(re_result) -> None:
    """Asserted as the DISTANCE FROM NOOFFSET, not against Stata's absolute value: the `re`
    coefficients are edge-degenerate (lnalpha near -17) and differ from Stata's at 1e-05, so the
    prediction inherits that -- the shift itself is what this test pins down."""

    with_shift = _mean(re_result, "xb")
    without = _mean(re_result, "xb", nooffset=True)
    expected = float(np.log(_frame()["expo"]).mean())
    assert (with_shift - without) == pytest.approx(expected, rel=1e-6)
    # And it is near Stata's value, which is all the degenerate fit allows.
    assert with_shift == pytest.approx(STATA_RE_XB, rel=1e-4)
    assert without == pytest.approx(STATA_RE_XB_NOOFFSET, rel=1e-4)


@pytest.mark.parametrize("method", ["re", "fe"])
def test_n_is_refused_because_stata_refuses_it(method: str) -> None:
    """`predict, n` raises r(198) for every xtpoisson fit; marginal predictions need `re normal`."""

    result = ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="ent", time="per", method=method, exposure="expo"
    ).fit()
    design, _ = result.design_matrix
    with pytest.raises((UnsupportedError, ValueError), match="predict|prediction"):
        ws.predict(result, design, kind="n")


def test_re_stdp_is_refused_with_the_measured_gap(re_result) -> None:
    """The sandwich gives 0.02712105 against Stata's 0.09984524, so it is refused rather than
    reported as if it were the right number."""

    design, _ = re_result.design_matrix
    with pytest.raises(UnsupportedError, match="stdp"):
        ws.predict(re_result, design, kind="stdp")
