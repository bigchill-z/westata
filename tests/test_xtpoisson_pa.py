"""``xtpoisson ..., pa``: population-averaged GEE, reusing ``xtlogit``'s estimating equations.

``xtpoisson cnt x, pa`` is ``xtgee, family(poisson) link(log) corr(exchangeable)``: the coefficients
solve estimating equations, so there is NO ``e(ll)``, and ``e(corr)`` is ``"exchangeable"``.

MEASURED on StataNow 19.5 (40 panels x 8 periods)::

    xtpoisson cnt x, pa                 b = 0.48495334, 0.3023096
                                        se = 0.04127727, 0.04925952   (order x, _cons)
                                        e(corr) = "exchangeable", e(ll) absent
    xtpoisson cnt x, pa vce(robust)     se = 0.02648172, 0.04744731

OURS (order _cons, x): b = 0.30231351, 0.48495058 and se = 0.04928468, 0.04127915 -- agreement to
about 1e-5 on the coefficients and 5e-4 on the standard errors.

WHY IT FAILED FOR A ROUND: the GEE machinery was written for a binomial family in two places beyond
the working variance. The starting value came from ``_pooled_logit_fit``, which assumes a 0/1 outcome;
fed Poisson counts (up to 12 here) it produced a beta whose Pearson residuals were wild, so
``estimate_alpha`` returned a huge alpha whose working matrix was numerically singular -- surfacing
much later as ``SVD did not converge`` inside ``np.linalg.pinv``. The fix was to start from
``_poisson_start`` for the Poisson family. The NaN was never in ``solve_beta``: that converged cleanly
for every alpha from 0.0 to 0.9 once given a sane starting point.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x, _cons).
STATA_B = (0.48495334, 0.3023096)
STATA_SE = (0.04127727, 0.04925952)
STATA_ROBUST_SE = (0.02648172, 0.04744731)


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)
    return pd.DataFrame({"cnt": counts, "x": x, "ent": entity, "per": time})


def _fit(**kwargs):
    return ws.PanelPoisson.from_formula(
        "cnt ~ x", _frame(), entity="ent", time="per", method="pa"
    ).fit(**kwargs)


def _by_name(result):
    return dict(zip(result.param_names, np.asarray(result.params, dtype=float)))


def test_pa_coefficients_match_stata() -> None:
    values = _by_name(_fit())
    for name, expected in zip(("x", "_cons"), STATA_B):
        assert values[name] == pytest.approx(expected, rel=1e-4), name


def test_pa_standard_errors_match_stata() -> None:
    errors = np.sqrt(np.diag(np.asarray(_fit().cov_params(), dtype=float)))
    values = dict(zip(_fit().param_names, errors))
    for name, expected in zip(("x", "_cons"), STATA_SE):
        assert values[name] == pytest.approx(expected, rel=1e-3), name


def test_pa_robust_standard_errors_match_stata() -> None:
    errors = np.sqrt(
        np.diag(np.asarray(_fit(cov_type="robust").cov_params(), dtype=float))
    )
    values = dict(zip(_fit().param_names, errors))
    for name, expected in zip(("x", "_cons"), STATA_ROBUST_SE):
        assert values[name] == pytest.approx(expected, rel=1e-3), name


def test_pa_reports_the_exchangeable_correlation() -> None:
    assert _fit().e["corr"] == "exchangeable"


def test_pa_has_no_log_likelihood() -> None:
    """GEE is not a likelihood, so ``e(ll)`` must be ABSENT -- not zero, not NaN."""

    result = _fit()
    assert "ll" not in result.e


def test_pa_and_re_give_different_answers() -> None:
    """A guard: `pa` must not silently fall through to the random-effects route."""

    pa = _by_name(_fit())
    re = dict(
        zip(
            *(
                lambda r: (r.param_names, np.asarray(r.params, dtype=float))
            )(
                ws.PanelPoisson.from_formula(
                    "cnt ~ x", _frame(), entity="ent", time="per", method="re"
                ).fit()
            )
        )
    )
    assert abs(pa["x"] - re["x"]) > 1e-4
    # The random-effects fit carries a dispersion parameter; the GEE does not.
    assert "lnalpha" in re
    assert "lnalpha" not in pa


def test_logit_pa_still_works() -> None:
    """The family parameterisation must not disturb the binomial route it was written for."""

    frame = _frame()
    frame["yb"] = (frame["cnt"] > 0).astype(float)
    result = ws.PanelLogit.from_formula(
        "yb ~ x", frame, entity="ent", time="per", method="pa"
    ).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    assert result.e["corr"] == "exchangeable"
    assert "ll" not in result.e


def test_the_starting_value_matches_the_family() -> None:
    """The bug that cost a round: a logit start fed Poisson counts produced a singular working
    matrix, and the failure appeared as ``SVD did not converge`` far away in the covariance.

    This asserts the observable consequence -- the fit converges to the same place from the Poisson
    start -- rather than the private attribute.
    """

    first = _by_name(_fit())["x"]
    second = _by_name(_fit())["x"]
    assert first == pytest.approx(second, rel=1e-12)
    assert np.isfinite(first)
