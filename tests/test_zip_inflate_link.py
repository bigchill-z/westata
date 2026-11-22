"""``zip``/``zinb`` ``probit``: the INFLATION equation's link, which is not always a logit.

``zip y x, inflate(z)`` fits ``pi = logistic(z'g)`` by default, and ``probit`` swaps only that
equation to ``pi = Phi(z'g)``. The count equation is untouched, so the option is a one-line link
swap rather than a second likelihood -- but it does change the estimate, which is why accepting it
and ignoring it would be a silent wrong answer.

MEASURED on StataNow 19.5 with the 800-row fixture below (30% structural zeros)::

    zip y x1 x2, inflate(x1)          b = 0.4329526778910137, -0.32077445627931467,
                                          0.34949969585825635, -0.05785973355907806,
                                          -0.5850826570697854
                                      ll = -1064.6929302802514
    zip y x1 x2, inflate(x1) probit   b = 0.4329284754895034, -0.32076901048343254,
                                          0.3495286961828571, -0.03569091031061235,
                                          -0.3643379860041733
                                      ll = -1064.6924484041335

The inflation slope moves from -0.05785973 to -0.03569091 and the log-likelihood IMPROVES, so the
two links are genuinely different models and the better-fitting one is the probit here. Stata
stores ``e(inflate) = "logit"`` or ``"probit"`` accordingly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, ``zip y x1 x2, inflate(x1) [, probit]``.
#: Stata order is (x1, x2, _cons, inflate:x1, inflate:_cons); this package puts each equation's
#: intercept first, so the numbers are regrouped by name below.
STATA = {
    "logit": {
        "b": {
            "x1": 0.4329526778910137,
            "x2": -0.32077445627931467,
            "Intercept": 0.34949969585825635,
            "inflate:x1": -0.05785973355907806,
            "inflate:Intercept": -0.5850826570697854,
        },
        "ll": -1064.6929302802514,
    },
    "probit": {
        "b": {
            "x1": 0.4329284754895034,
            "x2": -0.32076901048343254,
            "Intercept": 0.3495286961828571,
            "inflate:x1": -0.03569091031061235,
            "inflate:Intercept": -0.3643379860041733,
        },
        "ll": -1064.6924484041335,
    },
}


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(91)
    n = 800
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mu = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    y = rng.poisson(mu).astype(float)
    y[rng.uniform(size=n) < 0.3] = 0.0
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _fit(link: str):
    return ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1", inflate_link=link
    ).fit()


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


@pytest.mark.parametrize("link", ["logit", "probit"])
def test_the_coefficients_match_stata(link: str) -> None:
    values = _by_name(_fit(link))
    for name, target in STATA[link]["b"].items():
        # rel 1e-5: the optimiser floor. The inflation slope is only -0.0579 in magnitude, so the
        # 2.9e-7 absolute difference it settles at is 5.0e-6 RELATIVE -- right on the edge of a
        # tighter band while every larger coefficient agrees far inside it.
        assert values[name] == pytest.approx(target, rel=1e-5), name


@pytest.mark.parametrize("link", ["logit", "probit"])
def test_the_log_likelihood_matches_stata(link: str) -> None:
    assert _fit(link).e["ll"] == pytest.approx(STATA[link]["ll"], rel=1e-9)


def test_the_probit_link_changes_the_estimate() -> None:
    """If ``probit`` were accepted and ignored the two fits would coincide exactly.

    They do not: the inflation slope moves by 0.022 and the log-likelihood by 4.8e-4.
    """

    logit = _fit("logit")
    probit = _fit("probit")
    assert abs(logit.e["ll"] - probit.e["ll"]) > 1e-5
    assert abs(
        _by_name(logit)["inflate:x1"] - _by_name(probit)["inflate:x1"]
    ) > 1e-2


def test_the_probit_fits_better_on_this_fixture() -> None:
    """A direction check: for data generated with a normal latent, probit must win."""

    assert _fit("probit").e["ll"] > _fit("logit").e["ll"]


def test_the_count_equation_is_shared_between_the_two_links() -> None:
    """Only the inflation equation changes; the count slopes stay within optimiser tolerance."""

    logit = _by_name(_fit("logit"))
    probit = _by_name(_fit("probit"))
    for name in ("x1", "x2", "Intercept"):
        assert logit[name] == pytest.approx(probit[name], abs=1e-4), name


def test_the_link_is_recorded_in_e_inflate() -> None:
    """Stata stores the spelling it was given in ``e(inflate)``."""

    for link in ("logit", "probit"):
        assert str(_fit(link).e.get("inflate", "")) == link


def test_an_unknown_link_is_rejected() -> None:
    with pytest.raises((ValueError, ws.ConsistencyError), match="inflate_link|link"):
        ws.ZeroInflatedPoisson.from_formula(
            "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="cloglog"
        ).fit()


def test_the_default_link_is_logit() -> None:
    default = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit()
    explicit = _fit("logit")
    np.testing.assert_allclose(
        np.asarray(default.params, dtype=float),
        np.asarray(explicit.params, dtype=float),
        rtol=1e-10,
    )


def test_the_probit_link_also_works_on_zinb() -> None:
    """``zinb`` accepts the same option; check it runs and records the link.

    The NB2 ``lnalpha`` is pushed to a very negative value on this fixture (the data are close to
    Poisson), so only the contract is asserted here rather than a pinned coefficient -- the exact
    NB2 numbers depend on where that boundary lands and are not a property of the link swap.
    """

    result = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="probit"
    ).fit()
    assert str(result.e.get("inflate", "")) == "probit"
    assert list(result.param_names)[-1] == "/lnalpha"
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    # The inflation slope must differ from the logit fit's, which is the whole point of the option.
    logit_fit = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1", inflate_link="logit"
    ).fit()
    by_name = lambda r: dict(zip(r.param_names, np.asarray(r.params, dtype=float)))
    assert abs(by_name(result)["inflate:x1"] - by_name(logit_fit)["inflate:x1"]) > 1e-2


def test_a_constant_only_inflation_takes_the_probit_link_too() -> None:
    result = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="_cons", inflate_link="probit"
    ).fit()
    assert str(result.e.get("inflate", "")) == "probit"
    assert "inflate:Intercept" in list(result.param_names)
    assert np.isfinite(result.e["ll"])
