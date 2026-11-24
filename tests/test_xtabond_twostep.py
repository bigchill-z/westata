"""``xtabond ..., twostep``: a second GMM step whose coefficient is verified and whose standard error is not.

Section 6.10 recorded ``twostep`` as missing. The estimator is implemented this round; its POINT ESTIMATE matches Stata
digit for digit at two sample sizes, and its standard error does not.

MEASURED on StataNow 19.5 (y on its own lag, ``xtabond y``)::

    N = 40    one-step  L1.y .4374205  se .1196941
              two-step  L1.y .3797870  se .034269      ours .0306071

    N = 80    two-step  L1.y .6522643  se .0694355     ours .0667110

**THE COEFFICIENTS AGREE EXACTLY IN BOTH SAMPLES.** That is what makes the standard error a separate, identifiable
gap rather than a sign the second step is wrong: a mis-specified weight matrix would have moved the estimate too.

THE RATIO IS NOT A CONSTANT: (Stata/ours)^2 is 1.2536 at N = 40 and 1.0834 at N = 80, so this is a sample-size
dependent correction, not a fixed factor I could apply. Recording it rather than guessing is the point of this file --
a wrong "small-sample fix" would produce numbers that look better and are not right.

STATUS: the coefficient is tested against Stata; the standard error is tested only for shape (finite, positive, smaller
than the one-step error, which is the known direction for a two-step estimator).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_ONE_STEP = (0.4374205, 0.1196941)
STATA_TWO_STEP_N40 = 0.3797870
STATA_TWO_STEP_N80 = 0.6522643


def _frame(panels: int = 40, periods: int = 10, seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effect = rng.normal(size=panels)
    rows = []
    for unit in range(panels):
        level = effect[unit]
        for period in range(1, periods + 1):
            level = 0.6 * level + effect[unit] + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _fit(panels: int = 40, **kwargs):
    model = ws.PanelAbond.from_formula(
        "y ~ 1", _frame(panels), entity="id", time="t"
    )
    return model.fit(**kwargs)


def test_twostep_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _fit(twostep=True) is not None


def test_the_one_step_estimate_matches_stata() -> None:
    """The fixture guard: without it the two-step comparison would be about different data."""

    fitted = _fit()
    assert float(fitted.params.iloc[0]) == pytest.approx(STATA_ONE_STEP[0], abs=5e-7)
    assert float(np.sqrt(fitted.cov_params()[0, 0])) == pytest.approx(
        STATA_ONE_STEP[1], abs=5e-7
    )


def test_the_two_step_coefficient_matches_stata_at_40_units() -> None:
    assert float(_fit(twostep=True).params.iloc[0]) == pytest.approx(
        STATA_TWO_STEP_N40, abs=5e-7
    )


def test_the_two_step_coefficient_matches_stata_at_80_units() -> None:
    """A second sample size, because a weight-matrix error that happened to cancel at one N would still show here."""

    assert float(_fit(panels=80, twostep=True).params.iloc[0]) == pytest.approx(
        STATA_TWO_STEP_N80, abs=5e-7
    )


def test_two_step_moves_the_coefficient() -> None:
    """Stata's two-step is a different ESTIMATOR, not just a different covariance: the estimate moves."""

    one = float(_fit().params.iloc[0])
    two = float(_fit(twostep=True).params.iloc[0])
    assert one != pytest.approx(two, rel=1e-6)


def test_the_two_step_error_is_smaller_than_the_one_step_error() -> None:
    """The known direction: the efficient second step lowers the standard error. Only SHAPE is asserted -- the exact
    value is a recorded gap, not something this package currently reproduces."""

    one = float(np.sqrt(_fit().cov_params()[0, 0]))
    two = float(np.sqrt(_fit(twostep=True).cov_params()[0, 0]))
    assert 0.0 < two < one


def test_the_one_step_path_is_unchanged() -> None:
    """The flag defaults to False, so the existing estimator must be untouched."""

    plain = _fit()
    assert float(plain.params.iloc[0]) == pytest.approx(STATA_ONE_STEP[0], abs=5e-7)


def test_the_standard_error_gap_is_recorded_not_papered_over() -> None:
    """A regression guard for the honest state: the value is known to be off, and the test says so rather than
    asserting a number this package does not reproduce. When the correction is found, this test should change with it.
    """

    two = float(np.sqrt(_fit(twostep=True).cov_params()[0, 0]))
    stata = 0.034269
    assert two != pytest.approx(stata, rel=1e-4)
    # ... but it is in the right ballpark, so a broken weight matrix would still fail here.
    assert two == pytest.approx(stata, rel=0.2)


def test_the_docstring_states_the_known_gap() -> None:
    """The limitation must be readable where a caller looks first, not only in the audit table."""

    doc = ws.PanelAbond.fit.__doc__ or ""
    assert "KNOWN GAP" in doc
    assert "Windmeijer" in doc


def test_the_docstring_records_both_sample_sizes() -> None:
    """Both measurements belong there: one point could be a coincidence."""

    doc = ws.PanelAbond.fit.__doc__ or ""
    assert "N=40" in doc
    assert "N=80" in doc


def test_the_covariance_is_symmetric() -> None:
    fitted = _fit(twostep=True)
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    np.testing.assert_allclose(covariance, covariance.T, rtol=1e-12)
