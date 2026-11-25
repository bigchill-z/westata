"""``intreg, het()``: the log-scale as an equation, exact against Stata.

Audit 5.11 listed `het()` as refused, with the note that it makes Stata fit a DIFFERENT MODEL rather than a
display variant. That note was right, and this round implements it.

MEASURED on StataNow 19.5 (400 rows, a DGP with exp(.3 z) noise):

    intreg lo hi x                 model: x .4568082  _cons .887099      /lnsigma .04219
                                   e(ll) -599.12301
    intreg lo hi x, het(z)         model:   x .479621   _cons .9072202
                                   lnsigma: z .2900305  _cons -.032185
                                   e(ll) -577.08574

Ours reproduces both, the heteroskedastic one to every printed digit, and `e(ll)` exactly.

WHAT THE LIKELIHOOD GAINS. `sigma` stops being a scalar and becomes ``exp(z_i @ gamma)`` per observation, so the
interval mass is evaluated against a scale that varies by row. The exact-point branch divides by ``log_sigma``
too, and that is the branch a scalar-only implementation would silently keep wrong for the uncensored rows.

THE ANALYTIC SCORE IS DISABLED ON THIS PATH, deliberately: it transcribes the SCALAR-sigma model's derivative, so
with a vector scale block it would be wrong in a way that is hard to see -- the optimiser would converge to a point
that satisfies the wrong equations. Numeric differencing is used instead.

TWO SPLICING BUGS OF MY OWN, both caught by running rather than reasoning:

1. `k` sliced the parameter vector using a DESIGN width. `_null_loglike` passes a column of ones with a SHORTER
   theta, so the scale block started inside `beta` and the matmul failed on length. It now comes from
   ``theta.size - scale_width``, and `beta` separately takes ``exog``'s width -- the two differ in the null model.

2. `extra_names` still said `[self._scale_name]` after the parameter vector grew, so statsmodels sized the model
   to four parameters while the likelihood expected five.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

PLAIN = {"x": 0.4568082, "cons": 0.887099, "lnsigma": 0.04219, "ll": -599.12301}
HET = {
    "x": 0.479621,
    "cons": 0.9072202,
    "lnsigma_cons": -0.032185,
    "lnsigma_z": 0.2900305,
    "ll": -577.08574,
}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = 1.0 + 0.5 * x + np.exp(0.3 * z) * rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z, "lo": y - 0.5, "hi": y + 0.5})


def _fit(**kwargs):
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame()).fit(**kwargs)


def _by_name(fitted) -> dict:
    return dict(zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float)))


def test_the_homoskedastic_fit_is_unchanged() -> None:
    """The change must not disturb the model that already worked -- coefficients, scale AND log-likelihood."""

    fitted = _fit()
    params = _by_name(fitted)
    assert float(params["x"]) == pytest.approx(PLAIN["x"], abs=1e-6)
    assert float(params["Intercept"]) == pytest.approx(PLAIN["cons"], abs=1e-6)
    assert float(params["/lnsigma"]) == pytest.approx(PLAIN["lnsigma"], abs=1e-6)
    assert float((getattr(fitted, "e", {}) or {})["ll"]) == pytest.approx(PLAIN["ll"], abs=1e-5)


def test_het_is_accepted() -> None:
    """THE FEATURE: this raised UnsupportedError before."""

    assert _fit(het=["z"]) is not None


def test_the_het_coefficients_match_stata() -> None:
    params = _by_name(_fit(het=["z"]))
    assert float(params["x"]) == pytest.approx(HET["x"], abs=1e-5)
    assert float(params["Intercept"]) == pytest.approx(HET["cons"], abs=1e-5)


def test_the_log_scale_equation_matches_stata() -> None:
    """The `lnsigma` block is the whole point: a constant AND a slope on the het variable."""

    params = _by_name(_fit(het=["z"]))
    values = list(params.values())
    # the scale block is the last two entries, in the order the design lays them out
    assert values[-2] == pytest.approx(HET["lnsigma_cons"], abs=1e-5)
    assert values[-1] == pytest.approx(HET["lnsigma_z"], abs=1e-5)


def test_the_loglikelihood_matches_stata() -> None:
    """e(ll) is the strictest single check: -577.08574 against -599.12301 for the homoskedastic fit."""

    assert float((getattr(_fit(het=["z"]), "e", {}) or {})["ll"]) == pytest.approx(HET["ll"], abs=1e-5)


def test_het_adds_exactly_one_parameter_per_covariate() -> None:
    """The scale block replaces the single `lnsigma` with a constant plus one slope for `z`."""

    plain = len(list(_fit().param_names))
    hetero = len(list(_fit(het=["z"]).param_names))
    assert hetero == plain + 1


def test_the_het_fit_improves_the_likelihood() -> None:
    """A guard against the option being accepted without effect: if the heteroskedastic model did not fit better
    on data generated WITH heteroskedasticity, the likelihood is not using the new design."""

    plain = float((getattr(_fit(), "e", {}) or {})["ll"])
    hetero = float((getattr(_fit(het=["z"]), "e", {}) or {})["ll"])
    assert hetero > plain


def test_an_unknown_het_column_is_refused_by_name() -> None:
    with pytest.raises(ValueError, match="het"):
        _fit(het=["nonexistent"])


def test_the_parameter_names_include_the_covariate() -> None:
    """A caller porting from Stata reads the `lnsigma` block by its variable names."""

    names = [str(name) for name in _fit(het=["z"]).param_names]
    assert "z" in names
    assert "/lnsigma" in names
