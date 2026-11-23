"""``margins ..., df(#)``: supplies the denominator degrees of freedom for the t reference.

Section 9.1 recorded ``margins``'s ``df()`` as unimplemented. It is implemented this round.

MEASURED on StataNow 19.5 (``margins, dydx(x)`` after a 300-row regression)::

    base     x |  .4821662  .0570185  8.46  0.000   [ .3699562,  .5943761]
    df(1)    x |  .4821662  .0570185  8.46  0.075   [-.2423225, 1.20665  ]
    df(10)   x |  .4821662  .0570185  8.46  0.000   [ .355121,   .609211 ]

THE ESTIMATE, STANDARD ERROR AND STATISTIC NEVER MOVE. What moves is the critical value: t(1) is 12.71 against t(296)'s
1.97, so the df(1) interval is five times wider and still contains zero at the same 95% claim.

Unlike ``nlcom``, ``margins`` ALREADY follows a t-based model's distribution by default -- the reference here is t(296),
not z. So ``df()`` does not switch distributions the way it does in ``nlcom``; it replaces the denominator the model
supplied.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5: df -> (p, lower, upper); None means the model's own df.
STATA = {
    None: (0.000, 0.3699562, 0.5943761),
    1.0: (0.075, -0.2423225, 1.20665),
    10.0: (0.000, 0.355121, 0.609211),
}


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()


def _numbers(df: float | None = None) -> list[float]:
    kwargs = {} if df is None else {"df": df}
    text = str(ws.margins(_result(), dydx="x", **kwargs))
    row = next(line for line in text.split("\n") if line.strip().startswith("x |"))
    return [float(value) for value in row.split("|", 1)[1].split()]


def test_df_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _numbers(df=10) is not None


def test_the_p_value_and_bounds_match_stata() -> None:
    # Tolerances follow Stata's PRINTED precision: p to 3 decimals, bounds to 7 significant figures. The df(1) upper
    # bound is printed "1.20665" against a true 1.206655, so anything tighter than 5e-6 rejects a correct number.
    for df, (pvalue, lower, upper) in STATA.items():
        numbers = _numbers(df)
        assert numbers[3] == pytest.approx(pvalue, abs=5e-4), df
        assert numbers[4] == pytest.approx(lower, abs=5e-6), df
        assert numbers[5] == pytest.approx(upper, abs=2e-5), df


def test_the_estimate_and_error_never_move() -> None:
    baseline = _numbers()
    for df in (1.0, 10.0, 50.0):
        numbers = _numbers(df)
        assert numbers[:3] == pytest.approx(baseline[:3], rel=1e-12)


def test_a_small_denominator_widens_the_interval_a_lot() -> None:
    """t(1) = 12.71 against t(296) = 1.97, so the interval grows more than fivefold."""

    one = _numbers(1.0)
    plain = _numbers()
    assert (one[5] - one[4]) > 5.0 * (plain[5] - plain[4])


def test_the_critical_value_is_the_t_quantile() -> None:
    """Arithmetic rather than transcription: the half-width over the standard error is t(0.975, df)."""

    from scipy import stats as _stats

    for df in (1.0, 10.0, 50.0):
        numbers = _numbers(df)
        half_width = (numbers[5] - numbers[4]) / 2.0
        assert half_width / numbers[1] == pytest.approx(
            float(_stats.t.ppf(0.975, df)), rel=1e-5
        )


def test_the_default_uses_the_model_degrees_of_freedom() -> None:
    """No `df` keeps the fit's own df_resid, whose t quantile reproduces Stata's default interval."""

    from scipy import stats as _stats

    numbers = _numbers()
    half_width = (numbers[5] - numbers[4]) / 2.0
    assert half_width / numbers[1] == pytest.approx(
        float(_stats.t.ppf(0.975, float(_result().df_resid))), rel=1e-5
    )


def test_the_interval_stays_symmetric_about_the_estimate() -> None:
    for df in (1.0, 10.0, 50.0):
        numbers = _numbers(df)
        # The rendered bounds carry 7 significant figures, so the midpoint recovers the estimate only to that
        # precision -- 1e-9 rejected a correct table.
        assert (numbers[4] + numbers[5]) / 2.0 == pytest.approx(numbers[0], abs=1e-6)


def test_the_header_still_names_the_model_distribution() -> None:
    """`df()` does not change the LABEL -- the reference is t either way, only the denominator moves."""

    text = str(ws.margins(_result(), dydx="x", df=10))
    assert "P>|t|" in text


def test_df_composes_with_level() -> None:
    """Both act on the critical value, so together they must apply both: a 90% interval at df(1)."""

    wide = _numbers(1.0)
    narrow_text = str(ws.margins(_result(), dydx="x", df=1, level=0.90))
    narrow = [float(v) for v in next(
        line for line in narrow_text.split("\n") if line.strip().startswith("x |")
    ).split("|", 1)[1].split()]
    assert (narrow[5] - narrow[4]) < (wide[5] - wide[4])
    assert narrow[4] > wide[4]
