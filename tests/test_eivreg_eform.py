"""``eivreg ..., eform``: print ``exp(b)`` under an ``exp(b)`` header -- not "Odds ratio".

Section 4.6 recorded ``eform`` as missing for ``ErrorsInVariablesRegress`` (``level`` was already there, under a mixed
mark). MEASURED on StataNow 19.5 with ``eivreg y x, r(x 0.9) eform``::

    y      |     exp(b)   Std. err.      t    P>|t|     [95% conf. interval]
    x      |   1.844341   .1458316     7.74   0.000     1.578058    2.155556
    _cons  |   2.754906   .1964293    14.21   0.000     2.393544    3.170823

Ours reproduces both rows exactly.

THE LABEL IS THE INTERESTING PART. The arithmetic is identical to ``logit ..., or`` -- exponentiate the estimate, its
standard error and both endpoints; leave t/z and p alone -- but Stata's header differs: ``exp(b)`` here, ``Odds
ratio`` there. Stata never writes "Odds ratio" outside the odds models, so reusing that flag would have printed the
wrong word on a linear regression. A separate ``_eform_label`` drives the header while sharing the transform.

``t`` PROVES THE TRANSFORM IS THE SAME ONE: 1.844341 / .1458316 = 12.65, but Stata prints 7.74 -- the untransformed
t. That is asserted, because an implementation that exponentiated and then recomputed the statistic would look
plausible and be wrong.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x, _cons): (estimate, std. err., t, p, lo, hi).
STATA_EFORM = {
    "x": (1.844341, 0.1458316, 7.74, 0.000, 1.578058, 2.155556),
    "_cons": (2.754906, 0.1964293, 14.21, 0.000, 2.393544, 3.170823),
}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.Eivreg.from_formula("y ~ x", _frame(), reliab={"x": 0.9}).fit(**kwargs)


def test_eform_is_accepted() -> None:
    """THE FEATURE: `fit(eform=True)` raised TypeError before this round."""

    result = _fit(eform=True)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_header_is_exp_b_not_odds_ratio() -> None:
    """Stata reserves "Odds ratio" for the odds models; a linear regression must say "exp(b)"."""

    text = str(_fit(eform=True).summary())
    assert "exp(b)" in text
    assert "Odds ratio" not in text


def test_without_the_option_the_header_stays_coefficient() -> None:
    text = str(_fit().summary())
    assert "Coefficient" in text
    assert "exp(b)" not in text


def test_the_transformed_rows_match_stata() -> None:
    text = str(_fit(eform=True).summary())
    rows = {}
    for line in text.split("\n"):
        if "|" not in line:
            continue
        name, rest = line.split("|", 1)
        pieces = rest.split()
        if len(pieces) < 5:
            continue
        key = name.strip()
        if key in ("x", "_cons"):
            rows[key] = tuple(float(piece) for piece in pieces[:5])
    assert set(rows) == {"x", "_cons"}
    for name, expected in STATA_EFORM.items():
        observed = rows[name]
        assert observed[0] == pytest.approx(expected[0], rel=1e-6), name
        assert observed[1] == pytest.approx(expected[1], rel=1e-5), name
        assert observed[2] == pytest.approx(expected[2], abs=0.02), name


def test_the_statistic_is_not_the_ratio_over_its_standard_error() -> None:
    """A tempting wrong implementation recomputes t on the transformed scale: 1.844341/.1458316 = 12.65. Stata prints
    the UNTRANSFORMED 7.74."""

    text = str(_fit(eform=True).summary())
    assert "7.74" in text
    assert "12.65" not in text


def test_the_option_does_not_move_the_estimates() -> None:
    """Presentation only: params, covariance and interval identical with and without it."""

    plain = _fit()
    viewed = _fit(eform=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(viewed.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(viewed.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(plain.conf_int(), dtype=float),
        np.asarray(viewed.conf_int(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_first_column_is_exp_of_the_coefficient() -> None:
    plain = _fit()
    by_name = dict(
        zip((str(n) for n in plain.param_names), np.asarray(plain.params, dtype=float))
    )
    text = str(_fit(eform=True).summary())
    for line in text.split("\n"):
        if line.strip().startswith("x |"):
            printed = float(line.split("|", 1)[1].split()[0])
            assert printed == pytest.approx(float(np.exp(by_name["x"])), rel=1e-6)


def test_there_is_no_baseline_odds_note() -> None:
    """That note belongs to the odds-ratio models only -- a linear regression must not acquire it just because it
    shares the transform."""

    text = str(_fit(eform=True).summary())
    assert "baseline odds" not in text
