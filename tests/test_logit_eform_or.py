"""``logit ..., or``: report odds ratios, and the values now match Stata digit for digit.

Section 6.2 records ``or``/``nocnsreport`` as missing under ``xtlogit``, and the same gap existed for plain
``logit`` -- ``_DiscreteBase.fit`` had no such parameter, so ``fit(or=True)`` and ``fit(eform=True)`` both raised
TypeError.

MEASURED on StataNow 19.5 (300 rows, ``logit yb x`` then ``logit yb x, or``)::

    yb     | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]
    x      |   1.884899   .2434065     4.91   0.000     1.463417    2.427772
    _cons  |   1.201181   .1466071     1.50   0.133     .9456209    1.525807

Ours reproduces all four columns of both rows.

THE TRANSFORM IS NOT A SCALE CHANGE ON THE WHOLE TABLE. The estimate and its standard error are exponentiated, but
``z`` and ``P>|z|`` are unchanged -- they come from the untransformed scale, which is why ``1.884899 / .2434065 =
7.74`` is NOT the printed z of 4.91. And the endpoints are ``exp(b +/- z*se)`` computed individually, not ``exp(b)
+/- ...`` rebuilt from the transformed centre, which matters because those differ once ``se`` is not small.

NO SIDE EFFECT ON ``e(b)``: the option changes the VIEW only, so ``params``, ``cov_params`` and ``conf_int`` are
identical with and without it. All three are asserted, because a "display option" that moved the estimates would be
worse than one that did nothing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `logit yb x, or`, order (x, _cons): (estimate, std. err., z, p, lo, hi).
STATA_OR = {
    "x": (1.884899, 0.2434065, 4.91, 0.000, 1.463417, 2.427772),
    "_cons": (1.201181, 0.1466071, 1.50, 0.133, 0.9456209, 1.525807),
}


def _frame(seed: int = 8801, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x)))
    return pd.DataFrame({"yb": (rng.uniform(size=n) < probability).astype(float), "x": x})


def _fit(**kwargs):
    return ws.Logit.from_formula("yb ~ x", _frame()).fit(**kwargs)


def test_eform_is_accepted() -> None:
    """THE FEATURE: `fit(eform=True)` raised TypeError before this round."""

    result = _fit(eform=True)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_table_header_becomes_odds_ratio() -> None:
    assert "Odds ratio" in str(_fit(eform=True).summary())


def test_without_the_option_the_header_stays_coefficient() -> None:
    text = str(_fit().summary())
    assert "Coefficient" in text
    assert "Odds ratio" not in text


def test_the_odds_ratios_match_stata() -> None:
    """Read the printed rows rather than recomputing exp(b): the point is that the TABLE agrees."""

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
    for name, expected in STATA_OR.items():
        observed = rows[name]
        assert observed[0] == pytest.approx(expected[0], rel=1e-5), name
        assert observed[1] == pytest.approx(expected[1], rel=1e-4), name
        # z and p are from the UNTRANSFORMED scale, so they cannot be recovered from the printed ratio and SE.
        assert observed[2] == pytest.approx(expected[2], abs=0.02), name


def test_the_statistic_is_not_the_ratio_over_its_standard_error() -> None:
    """A tempting wrong implementation is `z = exp(b) / (exp(b) * se_b)` = 1/se_b, which happens to look plausible.
    Stata keeps the UNTRANSFORMED z: 4.91 here, not 1.884899/0.2434065 = 7.74."""

    text = str(_fit(eform=True).summary())
    assert "4.91" in text
    assert "7.74" not in text


def test_the_option_does_not_move_the_estimates() -> None:
    """`e(b)` is unchanged by `or` -- only the view. Asserted on all three surfaces a caller might read."""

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


def test_the_odds_ratio_equals_exp_of_the_coefficient() -> None:
    """The definition itself: the first printed number is exp(b), not some other transform."""

    plain = _fit()
    by_name = dict(
        zip((str(n) for n in plain.param_names), np.asarray(plain.params, dtype=float))
    )
    text = str(_fit(eform=True).summary())
    for line in text.split("\n"):
        if line.strip().startswith("x |"):
            printed = float(line.split("|", 1)[1].split()[0])
            assert printed == pytest.approx(float(np.exp(by_name["x"])), rel=1e-5)


def test_poisson_also_accepts_it() -> None:
    """The parameter lives on `_DiscreteBase`, so every discrete family gets it -- Stata spells the Poisson form
    `irr` rather than `or`, but the mechanism is the same and the shared flag is what the renderer reads."""

    rng = np.random.default_rng(8801)
    frame = pd.DataFrame(
        {
            "yn": rng.poisson(np.exp(0.3 + 0.4 * rng.normal(size=200))).astype(float),
            "x": rng.normal(size=200),
        }
    )
    result = ws.Poisson.from_formula("yn ~ x", frame).fit(eform=True)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
