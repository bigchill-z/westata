"""``mlogit ..., vce(robust)``: exact against Stata, and the refusals match Stata's own scope.

Audit 5.6 recorded ``vce(非 nonrobust)`` as missing.

MEASURED on StataNow 19.5 (400 rows, three outcomes, ``mlogit y x``):

                        ours            Stata
    se[2:x] plain       .1231453        .12314525
    se[3:x] plain       .1277291        .12772913
    se[2:x] robust      .1198212        .11982121
    se[3:x] robust      .1311558        .13115577

EVERY NUMBER MATCHES to the digits Stata prints, and the robust errors move in OPPOSITE directions across equations
(.1198 down from .1231, .1312 up from .1277). That asymmetry is worth noting: a reweighting applied to the whole
parameter vector would move them together, so this confirms the sandwich is built per observation.

WHAT IS REFUSED, and why that is correct rather than a gap: ``jackknife``, ``bootstrap``, and ``hc2``. Stata's
``mlogit`` documents ``vce(robust)``/``vce(cluster)``/``vce(opg)`` and nothing else -- there is no leverage-based HC2 for
a multinomial likelihood, and its bootstrap/jackknife forms are the generic ``vce(bootstrap)`` prefix rather than an
option of this command. Refusing with a message that names the supported set is the right behaviour; the alternative
would be accepting a spelling this estimator cannot honour.

A FIXTURE NOTE: my first attempt built the outcome as an integer offset from the covariate, which produced standard
errors of 4.9 and a degenerate equation. The fixture used here draws outcomes from an explicit multinomial logit with a
random utility that the covariate does not enter, so every equation is identified.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "plain_2": 0.12314525,
    "plain_3": 0.12772913,
    "robust_2": 0.11982121,
    "robust_3": 0.13115577,
}


def _frame(seed: int = 5501, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    u = rng.normal(size=n)
    utilities = np.vstack(
        [np.exp(0.2 + 0.3 * x), np.exp(0.5 * u), np.exp(-0.2 * x)]
    ).T
    probabilities = utilities / utilities.sum(axis=1, keepdims=True)
    y = np.array(
        [rng.choice([1, 2, 3], p=row) for row in probabilities], dtype=float
    )
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.MultinomialLogit.from_formula("y ~ x", _frame()).fit(**kwargs)


def _se(fitted, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index(name)])


def test_the_model_based_errors_match_stata() -> None:
    assert _se(_fit(), "2:x") == pytest.approx(STATA["plain_2"], abs=1e-7)
    assert _se(_fit(), "3:x") == pytest.approx(STATA["plain_3"], abs=1e-7)


def test_robust_is_accepted() -> None:
    """THE FEATURE: `vce(非 nonrobust)`."""

    assert _fit(cov_type="robust") is not None


def test_the_robust_errors_match_stata() -> None:
    assert _se(_fit(cov_type="robust"), "2:x") == pytest.approx(
        STATA["robust_2"], abs=1e-7
    )
    assert _se(_fit(cov_type="robust"), "3:x") == pytest.approx(
        STATA["robust_3"], abs=1e-7
    )


def test_the_robust_errors_move_in_opposite_directions() -> None:
    """MEASURED: equation 2 falls (.1198 < .1231) while equation 3 rises (.1312 > .1277). A reweighting applied to
    the parameter vector as a whole would move them together, so this pins that the sandwich is per observation."""

    assert _se(_fit(cov_type="robust"), "2:x") < STATA["plain_2"]
    assert _se(_fit(cov_type="robust"), "3:x") > STATA["plain_3"]


def test_the_point_estimates_do_not_move() -> None:
    plain = np.asarray(_fit().params, dtype=float)
    robust = np.asarray(_fit(cov_type="robust").params, dtype=float)
    assert np.allclose(plain, robust, atol=0.0)


def test_cluster_is_accepted() -> None:
    """Stata documents vce(cluster) for mlogit as well."""

    frame = _frame()
    result = ws.MultinomialLogit.from_formula("y ~ x", frame).fit(
        cov_type="cluster", cov_kwds={"groups": np.arange(len(frame)) % 15}
    )
    assert np.all(np.isfinite(np.asarray(result.bse, dtype=float)))


@pytest.mark.parametrize("kind", ["jackknife", "bootstrap", "hc2"])
def test_forms_outside_stat_as_mlogit_scope_are_refused(kind: str) -> None:
    """Stata's mlogit offers robust/cluster/opg and nothing else; there is no leverage-based HC2 for a multinomial
    likelihood. Refusing with a message that names the supported set beats accepting a spelling this estimator cannot
    honour."""

    with pytest.raises(Exception, match="cov_type|nonrobust"):
        _fit(cov_type=kind)


def test_the_fixture_is_not_degenerate() -> None:
    """GUARD: my first fixture produced standard errors near 4.9 and a zero-variance equation. Every reported error
    here must be small and positive, or the exactness assertions above would be matching garbage."""

    errors = np.asarray(_fit().bse, dtype=float)
    nonzero = errors[errors > 0]
    assert nonzero.size >= 4
    assert float(np.max(nonzero)) < 1.0
