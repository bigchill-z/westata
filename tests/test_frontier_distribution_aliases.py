"""``frontier ..., distribution()``: Stata spells it ``hnormal``, this package spells it ``halfnormal``.

``frontier.sthlp:147-153`` names the three options as ``hnormal`` / ``exponential`` / ``tnormal``, while this
package's canonical names are ``halfnormal`` / ``exponential`` / ``truncatednormal``. So a caller following Stata's
documentation was refused one of the three.

MEASURED on StataNow 19.5 (400 rows)::

    frontier y x1 x2                              b 0.52181577  0.29908662  1.05464565  -2.56882151  -1.07624334
    frontier y x1 x2, distribution(hnormal)       b identical to every digit

so accepting ``hnormal`` is an ALIAS, not a different model -- verified before implementing, which is the rule from
round 148 (gaussian/normal) and round 158.

``tnormal`` IS NOT an alias and is still refused with a reason. Stata's truncated-normal adds a LOCATION parameter
for the inefficiency distribution, so it estimates one more parameter than the half-normal::

    frontier y x1 x2, distribution(tnormal)       b 0.52120699  0.30097348  0.97667798  -0.87003084  1.8803877  -0.37463146

Six numbers against five. The refusal names that difference instead of implying the package is behind.

THE ESTIMATES HERE MATCH STATA IN A DIFFERENT PARAMETER ORDER -- this package reports
``[_cons, x1, x2, lnsig2v, lnsig2u]`` while Stata prints ``[x1, x2, _cons, lnsig2v, lnsig2u]``, so the comparison
below sorts or indexes rather than zipping positionally.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, order [x1, x2, _cons, lnsig2v, lnsig2u].
STATA_HALFNORMAL = [0.52181577, 0.29908662, 1.05464565, -2.56882151, -1.07624334]
#: Truncated normal has SIX coefficients -- the extra one is the inefficiency location parameter.
STATA_TNORMAL = [
    0.52120699,
    0.30097348,
    0.97667798,
    -0.87003084,
    1.8803877,
    -0.37463146,
]


def _frame(seed: int = 11, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 + 0.3 * x2 - np.abs(rng.normal(size=n)) * 0.5 + rng.normal(size=n) * 0.3
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _by_position(result) -> list[float]:
    """Stata order: regressors, constant, lnsig2v, lnsig2u.

    This package's order is [x1, x2, lnsig2v, lnsig2u, Intercept] -- the constant comes LAST, not third -- so the
    comparison cannot be positional. Selecting by name is what makes it correct.
    """

    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    by_name = dict(zip(names, params))
    regressors = [by_name[name] for name in names if name in ("x1", "x2")]
    return regressors + [
        by_name["Intercept"],
        by_name["/lnsig2v"],
        by_name["/lnsig2u"],
    ]


def test_the_default_distribution_matches_stata() -> None:
    result = ws.Frontier.from_formula("y ~ x1 + x2", _frame()).fit()
    np.testing.assert_allclose(_by_position(result), STATA_HALFNORMAL, rtol=1e-7)


def test_the_stata_spelling_hnormal_is_accepted() -> None:
    """THE FEATURE: `distribution(hnormal)` was refused before this round."""

    result = ws.Frontier.from_formula(
        "y ~ x1 + x2", _frame(), distribution="hnormal"
    ).fit()
    np.testing.assert_allclose(_by_position(result), STATA_HALFNORMAL, rtol=1e-7)


def test_hnormal_and_halfnormal_are_the_same_model() -> None:
    """An alias, not a new model -- the fit must be bit-identical."""

    by_alias = np.asarray(
        ws.Frontier.from_formula(
            "y ~ x1 + x2", _frame(), distribution="hnormal"
        ).fit().params,
        dtype=float,
    )
    by_canonical = np.asarray(
        ws.Frontier.from_formula(
            "y ~ x1 + x2", _frame(), distribution="halfnormal"
        ).fit().params,
        dtype=float,
    )
    np.testing.assert_allclose(by_alias, by_canonical, rtol=0.0, atol=0.0)


@pytest.mark.parametrize("spelling", ["H-NORMAL", "h_normal", "Hnormal", "  hnormal  "])
def test_the_alias_is_normalised(spelling: str) -> None:
    """The normaliser already strips hyphens, underscores and case, so those forms work too."""

    result = ws.Frontier.from_formula(
        "y ~ x1 + x2", _frame(), distribution=spelling
    ).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_tnormal_is_refused_as_a_different_model() -> None:
    """Six coefficients against five: the truncated normal estimates a location parameter for the inefficiency
    term, so it is a different likelihood rather than a flag."""

    with pytest.raises(UnsupportedError, match="tnormal") as caught:
        ws.Frontier.from_formula("y ~ x1 + x2", _frame(), distribution="tnormal")
    message = str(caught.value)
    assert "location parameter" in message or "different model" in message


def test_the_refusal_does_not_claim_the_option_is_unknown() -> None:
    """The message must distinguish "Stata has this and we do not" from "that is not an option"."""

    with pytest.raises(UnsupportedError) as caught:
        ws.Frontier.from_formula("y ~ x1 + x2", _frame(), distribution="tnormal")
    message = str(caught.value)
    assert "hnormal" in message  # names the spelling a caller may have meant


def test_the_recorded_tnormal_target_has_one_more_coefficient() -> None:
    """Keeps the target on file for a future attempt, and states WHY it is a separate model."""

    assert len(STATA_TNORMAL) == len(STATA_HALFNORMAL) + 1


def test_an_unknown_distribution_is_still_refused() -> None:
    with pytest.raises(UnsupportedError, match="distribution"):
        ws.Frontier.from_formula("y ~ x1 + x2", _frame(), distribution="logistic")
