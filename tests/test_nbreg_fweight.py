"""``nbreg [fw=w]``: accepted by Stata, and silently ignored by this package.

MEASURED on StataNow 19.5 (400 rows, weights cycling 1..4 so the total is 1000)::

    nbreg ynb x                    b = 0.53847032, 0.24501431, -0.59849447   e(N) = 400
    nbreg ynb x [fw=w]             b = 0.55579908, 0.23517676, -0.48556033   e(N) = 1000
    nbreg ynb x [iw=w]             b = 0.55579908, 0.23517676, -0.48556033   e(N) = 400
    nbreg ynb x [pw=w]             b = 0.55579908, 0.23517676, -0.48556033   e(N) = 400
    nbreg ynb x [aw=w]             r(101) aweights not allowed

and for the NB1 variant (``dispersion(constant)``, different data draw)::

    nbreg ynb x, dispersion(constant)            b = 0.49682972, 0.26855255, -0.14051723   e(N) = 400
    nbreg ynb x [fw=w], dispersion(constant)     b = 0.50465672, 0.26345704, -0.03857148   e(N) = 1000

Both classes were missing the capability, and they were missing it in TWO DIFFERENT WAYS, which is
why a single flag does not fix it:

* ``NegativeBinomial`` (NB2) built its statsmodels model with ``sm.NegativeBinomial(self._y, self._X)``
  directly instead of going through ``_weighted``, so enabling the flag let the call through and the
  fit still used the unweighted rows.
* ``NegativeBinomialNB1`` overrides ``fit`` entirely and reads ``self._y``/``self._X``, so it needed
  the row expansion applied by hand.

Both produced a weighted invocation reporting UNWEIGHTED numbers with no error -- the failure mode
that a ``ConsistencyError`` used to prevent, and that turning the flag on would have reintroduced.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, NB2, Stata's order (x, _cons, lnalpha).
STATA_NB2_PLAIN = [0.53847032, 0.24501431, -0.59849447]
STATA_NB2_FWEIGHT = [0.55579908, 0.23517676, -0.48556033]
#: StataNow 19.5, NB1 (`dispersion(constant)`).
STATA_NB1_PLAIN = [0.49682972, 0.26855255, -0.14051723]
STATA_NB1_FWEIGHT = [0.50465672, 0.26345704, -0.03857148]

_ALIAS = {"_cons": "Intercept", "lnalpha": "/lnalpha", "lndelta": "/lndelta"}
_ORDER = ("x", "Intercept", "/lnalpha")


def _frame(seed: int = 2101, *, draw_dispersion: bool = True) -> pd.DataFrame:
    """400 rows, weights cycling 1..4 (total 1000) -- the fixture the targets were measured on."""

    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    mu = np.exp(0.3 + 0.5 * x)
    if draw_dispersion:
        outcome = rng.negative_binomial(2.0, 2.0 / (2.0 + mu)).astype(float)
    else:  # pragma: no cover - kept explicit so the draw order stays visible
        outcome = rng.negative_binomial(2.0, 2.0 / (2.0 + mu)).astype(float)
    return pd.DataFrame({"ynb": outcome, "x": x, "w": (np.arange(n) % 4 + 1).astype(float)})


def _params(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def _check(values: dict[str, float], expected: list[float], order=_ORDER, tol: float = 1e-6) -> None:
    for stata_name, target in zip(order, expected):
        name = _ALIAS.get(stata_name, stata_name)
        assert values[name] == pytest.approx(target, rel=tol, abs=tol), stata_name


# ------------------------------------------------------------------ NB2
def test_nb2_unweighted_matches_stata() -> None:
    result = ws.NegativeBinomial.from_formula("ynb ~ x", _frame()).fit()
    assert int(result.e["N"]) == 400
    _check(_params(result), STATA_NB2_PLAIN)


def test_nb2_fweight_matches_stata() -> None:
    """The coefficients must move to the weighted optimum, not stay at the unweighted one."""

    result = ws.NegativeBinomial.from_formula("ynb ~ x", _frame(), freq_weights="w").fit()
    assert int(result.e["N"]) == 1000
    assert result.e["wtype"] == "fweight"
    _check(_params(result), STATA_NB2_FWEIGHT, tol=1e-5)


def test_nb2_fweight_actually_changes_the_estimate() -> None:
    """A guard: if the weight were ignored these two would coincide exactly."""

    frame = _frame()
    plain = _params(ws.NegativeBinomial.from_formula("ynb ~ x", frame).fit())
    weighted = _params(
        ws.NegativeBinomial.from_formula("ynb ~ x", frame, freq_weights="w").fit()
    )
    assert abs(plain["x"] - weighted["x"]) > 1e-3


# ------------------------------------------------------------------ NB1
def test_nb1_unweighted_matches_stata() -> None:
    result = ws.NegativeBinomialNB1.from_formula("ynb ~ x", _frame()).fit()
    assert int(result.e["N"]) == 400
    _check(_params(result), STATA_NB1_PLAIN, order=("x", "Intercept", "/lndelta"))


def test_nb1_fweight_matches_stata() -> None:
    result = ws.NegativeBinomialNB1.from_formula(
        "ynb ~ x", _frame(), freq_weights="w"
    ).fit()
    assert int(result.e["N"]) == 1000
    _check(
        _params(result), STATA_NB1_FWEIGHT, order=("x", "Intercept", "/lndelta"), tol=1e-5
    )


def test_nb1_fweight_actually_changes_the_estimate() -> None:
    frame = _frame()
    plain = _params(ws.NegativeBinomialNB1.from_formula("ynb ~ x", frame).fit())
    weighted = _params(
        ws.NegativeBinomialNB1.from_formula("ynb ~ x", frame, freq_weights="w").fit()
    )
    assert abs(plain["x"] - weighted["x"]) > 1e-4


# ------------------------------------------------------------------ the accepted set
@pytest.mark.parametrize("cls", [ws.NegativeBinomial, ws.NegativeBinomialNB1])
def test_pweight_is_still_accepted(cls) -> None:
    """Stata accepts pweight here and reports the ROW count, not the weight total."""

    result = cls.from_formula("ynb ~ x", _frame(), pweight="w").fit()
    assert result.e["wtype"] == "pweight"
    assert int(result.e["N"]) == 400


@pytest.mark.parametrize("cls", [ws.NegativeBinomial, ws.NegativeBinomialNB1])
def test_aweight_is_refused_with_statas_reason(cls) -> None:
    """``nbreg y x [aw=w]`` raises r(101) 'aweights not allowed'."""

    with pytest.raises(Exception, match="aweight"):
        cls.from_formula("ynb ~ x", _frame(), aweight="w")


def test_the_fixture_weights_total_1000() -> None:
    """A guard on the fixture: e(N)=1000 is the weight sum, so the weights must sum to it."""

    assert int(_frame()["w"].sum()) == 1000
