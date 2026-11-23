"""``nlcom ..., df(#)``: switches to t inference and supplies the denominator.

Section 9.4 recorded ``df()`` as missing on ``nlcom``. It is implemented this round.

MEASURED on StataNow 19.5 (300 rows, ``regress y x1 x2``, then ``nlcom _b[x1]+_b[x2]``)::

    plain    _nl_1 | .864997 .0849353 10.18  0.000   [.6985268, 1.031467]   header z / P>|z|
    df(1)    _nl_1 | .864997 .0849353 10.18  0.062   [-.2142086, 1.944203]  header t / P>|t|
    df(10)   _nl_1 | .864997 .0849353 10.18  0.000   [.6757493, 1.054245]   header t / P>|t|

THE ESTIMATE AND STANDARD ERROR NEVER MOVE. What moves is the CRITICAL VALUE -- 1.96 for z against 12.71 for t(1) --
which is why the interval for df(1) is enormous and still contains zero at the same 95% claim.

``nlcom`` DOES NOT FOLLOW THE MODEL'S OWN DISTRIBUTION BY DEFAULT, unlike ``lincom``: after a ``regress`` fit, whose
reference is t, plain ``nlcom`` still prints z. That is a documented difference (the code comment above the branch has
the fixture that proves it), and ``df(#)`` is how a caller asks for t instead.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation import nonlinear

#: StataNow 19.5.
STATA_ESTIMATE = 0.864997
STATA_STD_ERROR = 0.0849353
STATA_DF1_INTERVAL = (-0.2142086, 1.944203)
STATA_DF10_INTERVAL = (0.6757493, 1.054245)
STATA_Z_INTERVAL = (0.6985268, 1.031467)
STATA_DF1_P = 0.062


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})).fit()


def _nlcom(**kwargs):
    return nonlinear.nlcom(_result(), "_b[x1]+_b[x2]", **kwargs)


def test_df_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _nlcom(df=5) is not None


def test_the_estimate_and_standard_error_never_move() -> None:
    """The value and its precision are properties of the data, not of the reference distribution."""

    for override in (None, 1, 10, 50):
        reported = _nlcom(df=override)
        assert reported.estimate == pytest.approx(STATA_ESTIMATE, abs=5e-7)
        assert reported.std_err == pytest.approx(STATA_STD_ERROR, abs=5e-7)


def test_the_default_stays_z() -> None:
    reported = _nlcom()
    assert reported.distribution == "z"
    assert reported.df is None
    assert reported.ci_lower == pytest.approx(STATA_Z_INTERVAL[0], abs=5e-7)
    assert reported.ci_upper == pytest.approx(STATA_Z_INTERVAL[1], abs=5e-7)


def test_df_switches_to_t() -> None:
    reported = _nlcom(df=10)
    assert reported.distribution == "t"
    assert reported.df == 10.0


def test_the_intervals_match_stata() -> None:
    one = _nlcom(df=1)
    assert one.ci_lower == pytest.approx(STATA_DF1_INTERVAL[0], abs=5e-7)
    assert one.ci_upper == pytest.approx(STATA_DF1_INTERVAL[1], abs=5e-7)

    ten = _nlcom(df=10)
    assert ten.ci_lower == pytest.approx(STATA_DF10_INTERVAL[0], abs=5e-7)
    assert ten.ci_upper == pytest.approx(STATA_DF10_INTERVAL[1], abs=5e-7)


def test_the_p_value_matches_stata() -> None:
    """Stata prints `0.062`, which is three-decimal rounding of 0.0623, so the tolerance is half a unit in the last
    printed place -- tighter than that would fail against a correct implementation."""

    assert _nlcom(df=1).pvalue == pytest.approx(STATA_DF1_P, abs=5e-4)


def test_the_printed_header_names_the_distribution() -> None:
    assert "P>|t|" in str(_nlcom(df=10))
    assert "P>|z|" in str(_nlcom())


def test_a_small_denominator_widens_the_interval_a_lot() -> None:
    """The critical value, not the standard error, is what moves: t(1) is 12.71 against z's 1.96."""

    one = _nlcom(df=1)
    z_form = _nlcom()
    assert (one.ci_upper - one.ci_lower) > 5.0 * (z_form.ci_upper - z_form.ci_lower)


def test_the_interval_stays_symmetric_about_the_estimate() -> None:
    for override in (1, 10):
        reported = _nlcom(df=override)
        midpoint = (reported.ci_lower + reported.ci_upper) / 2.0
        assert midpoint == pytest.approx(reported.estimate, abs=1e-9)


def test_the_critical_value_is_the_t_quantile() -> None:
    """Arithmetic rather than transcription: the half-width over the standard error must equal t(0.975, df)."""

    from scipy import stats as _stats

    for override in (1, 10, 30):
        reported = _nlcom(df=override)
        half_width = (reported.ci_upper - reported.ci_lower) / 2.0
        assert half_width / reported.std_err == pytest.approx(
            float(_stats.t.ppf(0.975, override)), rel=1e-6
        )


def test_df_composes_with_eform() -> None:
    """Both options act on different parts -- `df` on the critical value, `eform` on the scale -- so together they
    must apply both."""

    plain = _nlcom(df=10)
    transformed = _nlcom(df=10, eform=True)
    assert transformed.estimate == pytest.approx(float(np.exp(plain.estimate)), rel=1e-12)
    assert transformed.std_err == pytest.approx(
        float(np.exp(plain.estimate)) * plain.std_err, rel=1e-12
    )
