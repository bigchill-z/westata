"""``ivregress hascons``: the coefficients match ``noconstant``, but ``e(df_m)`` does not.

``ivregress.sthlp:73,211`` lists ``hascons``; this adapter had no such argument, so
``from_formula(..., hascons=True)`` raised ``TypeError: unexpected keyword argument(s): hascons``.

MEASURED on StataNow 19.5 (400 rows, one endogenous regressor, one instrument)::

    ivregress 2sls y x2 (x = z)              b = 0.731091, -0.296599, 0.994466   e(df_m) = 2
    ivregress 2sls y x2 (x = z), hascons     b = 0.792969, -0.301024             e(df_m) = 1
    ivregress 2sls y x2 (x = z), noconstant  b = 0.792969, -0.301024             e(df_m) = 2

So ``hascons`` and ``noconstant`` produce the SAME COEFFICIENT VECTOR and differ only in ``e(df_m)``.
The meaning is exactly Stata's: "the model already carries a constant, do not add one" -- but the
declared constant still counts as one term outside the explained set, which is why the explained
count is one lower than the bare fit's.

``absorb()`` / ``dfabsorb()`` are refused with an explicit message rather than silently ignored.
They ARE Stata features (``absorb(g)`` moves the coefficients from 0.747534, -0.263313, 1.172884 to
0.73185, -0.290349, 1.172471 and keeps ``e(rank)`` at 3 -- the absorbed dimensions do not count), but
reaching them needs a within transform before the 2SLS fit, which the backend does not offer.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, in Stata's order (x2, x, _cons).
STATA_PLAIN_B = [0.731091, -0.296599, 0.994466]
#: ``hascons`` / ``noconstant``: two coefficients, no constant.
STATA_HASCONS_B = [0.792969, -0.301024]

_FORMULA = "y ~ x2 + [x ~ z]"


def _frame(seed: int = 1301) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    z = rng.normal(size=n)
    x2 = rng.normal(size=n)
    u = rng.normal(size=n)
    x = 0.8 * z + 0.6 * u + rng.normal(size=n)
    y = 1.0 + 0.7 * x - 0.3 * x2 + u
    return pd.DataFrame({"y": y, "x": x, "x2": x2, "z": z,
                         "group": np.repeat(np.arange(20), 20).astype(float)})


def _fit(**kwargs):
    return ws.IV2SLS.from_formula(_FORMULA, _frame(), **kwargs).fit()


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_the_plain_fit_matches_stata() -> None:
    values = _by_name(_fit())
    # Stata lists the rows as (x2, x, _cons) but its printed ORDER is by the design matrix, so the
    # value that belongs to `x` is 0.731091 and the one belonging to `x2` is -0.296599. Comparing by
    # name is the only safe way -- the two vectors are the same numbers in a different sequence.
    expected = {"x2": -0.296599, "x": 0.731091, "Intercept": 0.994466}
    for name, target in expected.items():
        assert values[name] == pytest.approx(target, rel=1e-6), name
    assert _fit().e["df_m"] == 2


def test_hascons_coefficients_match_stata() -> None:
    """Two coefficients and no constant, exactly like ``noconstant``."""

    values = _by_name(_fit(hascons=True))
    assert "Intercept" not in values
    expected = {"x2": -0.301024, "x": 0.792969}
    for name, target in expected.items():
        assert values[name] == pytest.approx(target, abs=1e-6), name


def test_hascons_suppresses_the_automatic_constant() -> None:
    """A guard: without the option the model would carry a constant the caller did not ask for."""

    plain = _by_name(_fit())
    no_constant = _by_name(_fit(hascons=True))
    assert "Intercept" in plain
    assert "Intercept" not in no_constant


def test_hascons_and_the_plain_fit_differ() -> None:
    plain = _by_name(_fit())
    hascons = _by_name(_fit(hascons=True))
    assert abs(plain["x"] - hascons["x"]) > 1e-3


def test_hascons_lowers_df_m_by_one() -> None:
    """THE decisive detail: same coefficients as `noconstant`, but `e(df_m)` is one LOWER.

    MEASURED: the bare fit stores 2 and the `hascons` fit stores 1, while `noconstant` stores 2 with
    the same coefficients. The declared-but-unestimated constant is what leaves the explained count.
    """

    assert _fit(hascons=False).e["df_m"] == 2
    assert _fit(hascons=True).e["df_m"] == 1


def test_hascons_with_the_default_value_is_the_same_as_omitting_it() -> None:
    default = np.asarray(_fit().params, dtype=float)
    explicit = np.asarray(_fit(hascons=False).params, dtype=float)
    np.testing.assert_allclose(explicit, default, rtol=1e-14)


def test_hascons_composes_with_a_cov_type() -> None:
    result = ws.IV2SLS.from_formula(_FORMULA, _frame(), hascons=True).fit(cov_type="robust")
    values = _by_name(result)
    expected = {"x2": -0.301024, "x": 0.792969}
    for name, target in expected.items():
        # ABSOLUTE 1e-6: Stata prints these to six decimals, and the package differs in the SEVENTH.
        assert values[name] == pytest.approx(target, abs=1e-6), name
    assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))


def test_hascons_composes_with_level() -> None:
    """`level` reaches this family already; the two options must not interfere."""

    narrow = np.asarray(_fit(hascons=True).conf_int(), dtype=float)
    wide = np.asarray(
        ws.IV2SLS.from_formula(_FORMULA, _frame(), hascons=True).fit(level=0.99).conf_int(),
        dtype=float,
    )
    assert np.all(wide[:, 0] <= narrow[:, 0])
    assert np.all(wide[:, 1] >= narrow[:, 1])


# ------------------------------------------------------------------ refusals
def test_absorb_is_refused_with_an_explicit_message() -> None:
    """Stata absorbs categorical variables by de-meaning; the backend has no such option."""

    with pytest.raises(UnsupportedError, match="absorb"):
        ws.IV2SLS.from_formula(_FORMULA, _frame(), absorb=["group"])


def test_dfabsorb_is_refused_with_an_explicit_message() -> None:
    with pytest.raises(UnsupportedError, match="dfabsorb"):
        ws.IV2SLS.from_formula(_FORMULA, _frame(), dfabsorb=True)


def test_the_absorb_refusal_names_the_way_forward() -> None:
    """The message has to say what DOES work, not merely that the option does not."""

    with pytest.raises(UnsupportedError) as info:
        ws.IV2SLS.from_formula(_FORMULA, _frame(), absorb=["group"])
    assert "within-transformed" in str(info.value)
