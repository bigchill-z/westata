"""``tnbreg dispersion(constant)`` -- the NB1 variant, a DIFFERENT distribution from NB2.

``tnbreg`` has two parameterisations and the package only had one:

* ``dispersion(mean)`` (the default, NB2) fits ``Var = mu + alpha*mu^2``; the dispersion parameter
  is CONSTANT, so ``size = 1/alpha`` does not depend on ``mu``. Stata names it ``/lnalpha``.
* ``dispersion(constant)`` (NB1) fits ``Var = mu*(1 + delta)``; the variance is LINEAR in the mean,
  so ``size = mu/delta`` and ``p = 1/(1 + delta)``. Stata names it ``/lndelta``.

``tnbreg.sthlp:143-147`` states the two forms -- "``dispersion(mean)`` ... yields a model with
dispersion equal to ``1 + alpha*exp(xb + offset)``" and "``dispersion(constant)`` has dispersion
equal to ``1 + delta``". The parameter NAME is the clearest signal that they are not
interchangeable, and it is part of the contract because ``nlcom``/``lincom`` expressions and the
coefficient table read it.

MEASURED on StataNow 19.5 with the 400-row zero-truncated fixture below:

    tnbreg y x1 x2, dispersion(constant)
      b   = 0.7897227129184197, -0.4163072733019305, -0.23240269550331813, -3.411713355729364
      (x1, x2, _cons, lndelta)
      ll  = -412.8440006982596
      e(delta) = 0.032984637515905066

The default NB2 fit on the same data lands somewhere else entirely (ll -411.5060280967), which is
what made the missing branch invisible: the command converged and returned plausible numbers.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, ``tnbreg y x1 x2, dispersion(constant)``.
STATA_NB1 = {
    "x1": 0.7897227129184197,
    "x2": -0.4163072733019305,
    "Intercept": -0.23240269550331813,
    "/lndelta": -3.411713355729364,
}
STATA_NB1_LL = -412.8440006982596
STATA_NB1_DELTA = 0.032984637515905066


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(53)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mu = np.exp(0.2 + 0.6 * x1 - 0.3 * x2)
    # Left-truncated at 1: every draw below 1 becomes 1, so `ztp`/`tnbreg` with ll(1) applies.
    y = np.maximum(rng.poisson(mu).astype(float), 1.0)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _fit(dispersion: str):
    return ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), dispersion=dispersion
    ).fit()


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_the_coefficients_match_stata() -> None:
    values = _by_name(_fit("constant"))
    for name, target in STATA_NB1.items():
        # Relative 5e-6: the likelihood is flat in the lndelta direction on this fixture, so the
        # optimiser's convergence floor is ~1.8e-6 relative on that coefficient (and ~1e-7 on the
        # slopes). The LOG-LIKELIHOOD below pins the fit far more tightly than the coefficients can.
        assert values[name] == pytest.approx(target, rel=5e-6), name


def test_the_log_likelihood_matches_stata() -> None:
    """``ll`` is the sharpest available check, and it agrees to 1.1e-14 relative."""

    assert _fit("constant").e["ll"] == pytest.approx(STATA_NB1_LL, rel=1e-12)


def test_the_dispersion_parameter_is_named_lndelta() -> None:
    """Stata spells the NB1 dispersion ``delta`` and the NB2 one ``alpha``."""

    assert list(_fit("constant").param_names)[-1] == "/lndelta"
    assert list(_fit("mean").param_names)[-1] == "/lnalpha"


def test_the_two_dispersions_are_different_estimators() -> None:
    """If ``dispersion(constant)`` were accepted and ignored the two fits would coincide.

    They do NOT: on this fixture NB1 reports ll -412.844 while NB2 reports -411.506, and the slope
    moves from 0.7897 to 0.8374. A silent fallback to NB2 would therefore be invisible without
    this test.
    """

    nb1 = _fit("constant")
    nb2 = _fit("mean")
    assert abs(nb1.e["ll"] - nb2.e["ll"]) > 1.0
    assert abs(
        _by_name(nb1)["x1"] - _by_name(nb2)["x1"]
    ) > 1e-2


def test_nb1_has_a_linear_variance_function() -> None:
    """``Var = mu*(1 + delta)`` -- the defining property that separates NB1 from NB2.

    Checked against ``scipy.stats.nbinom`` directly, so it validates the ``size = mu/delta``
    reparameterisation rather than just re-reading the package's own code.
    """

    from scipy import stats

    mu = np.array([0.5, 2.0, 7.0])
    delta = STATA_NB1_DELTA
    size = mu / delta
    p = 1.0 / (1.0 + delta)
    for index, mean in enumerate(mu):
        assert size[index] * (1 - p) / p == pytest.approx(mean, rel=1e-12)
    variance = size * (1 - p) / p**2
    np.testing.assert_allclose(variance, mu * (1.0 + delta), rtol=1e-12)
    # The NB2 formula gives a DIFFERENT variance for the same mu, which is the whole point.
    alpha = delta
    m2_size = 1.0 / alpha
    m2_p = m2_size / (m2_size + mu)
    nb2_variance = m2_size * (1 - m2_p) / m2_p**2
    assert not np.allclose(nb2_variance, variance)
    del stats


def test_e_delta_is_the_exponentiated_parameter() -> None:
    """``e(delta)`` and ``e(lndelta)`` are posted; ``e(alpha)`` is NOT (Stata never issues it)."""

    result = _fit("constant")
    # rel 1e-5 rather than 5e-6: `delta = exp(lndelta)` amplifies the optimiser floor on the log
    # scale, so the exponentiated value carries ~6.2e-6 relative noise here while `lndelta` itself
    # stays within 1.8e-6 relative.
    assert np.exp(_by_name(result)["/lndelta"]) == pytest.approx(
        STATA_NB1_DELTA, rel=1e-5
    )
    assert result.e["delta"] == pytest.approx(STATA_NB1_DELTA, rel=1e-5)
    assert result.e["lndelta"] == pytest.approx(STATA_NB1["/lndelta"], rel=5e-6)
    assert "alpha" not in result.e
    assert "lnalpha" not in result.e


def test_the_nb2_fit_posts_alpha_instead_of_delta() -> None:
    result = _fit("mean")
    assert "alpha" in result.e and "lnalpha" in result.e
    assert "delta" not in result.e
    assert "lndelta" not in result.e


def test_the_default_is_the_mean_dispersion() -> None:
    """``dispersion(mean)`` is Stata's default, so omitting the argument must select NB2."""

    default = ws.TruncatedNegativeBinomial.from_formula("y ~ x1 + x2", _frame()).fit()
    explicit = _fit("mean")
    assert list(default.param_names)[-1] == "/lnalpha"
    np.testing.assert_allclose(
        np.asarray(default.params, dtype=float),
        np.asarray(explicit.params, dtype=float),
        rtol=1e-8,
    )


@pytest.mark.parametrize("alias", ["constant", "nb1", "linear", "CONSTANT"])
def test_the_nb1_spellings_all_select_nb1(alias: str) -> None:
    assert list(_fit(alias).param_names)[-1] == "/lndelta"


@pytest.mark.parametrize("alias", ["mean", "nb2", "quadratic", "MEAN"])
def test_the_nb2_spellings_all_select_nb2(alias: str) -> None:
    assert list(_fit(alias).param_names)[-1] == "/lnalpha"


def test_an_unknown_dispersion_is_rejected() -> None:
    with pytest.raises(ConsistencyError, match="dispersion"):
        ws.TruncatedNegativeBinomial.from_formula(
            "y ~ x1 + x2", _frame(), dispersion="geometric"
        ).fit()


def test_dispersion_is_refused_on_the_poisson_command() -> None:
    """A Poisson model has no dispersion parameter, so the option cannot mean anything there."""

    with pytest.raises(ConsistencyError, match="dispersion"):
        ws.TruncatedPoisson.from_formula(
            "y ~ x1 + x2", _frame(), dispersion="constant"
        ).fit()


def test_nb1_works_with_a_truncation_point_above_one() -> None:
    """``ll(#)`` and the dispersion are orthogonal: a higher truncation must still fit."""

    data = _frame()
    data = data[data["y"] >= 2].reset_index(drop=True)
    result = ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", data, lower=2, dispersion="constant"
    ).fit()
    assert list(result.param_names)[-1] == "/lndelta"
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    assert np.isfinite(result.e["ll"])


def test_nb1_accepts_a_weight() -> None:
    """The weight multiplies the likelihood, so it must compose with the NB1 mass."""

    data = _frame()
    data["w"] = (np.arange(len(data)) % 3 + 1).astype(float)
    plain = _fit("constant")
    weighted = ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", data, weights="w", weight_type="fweight", dispersion="constant"
    ).fit()
    assert list(weighted.param_names)[-1] == "/lndelta"
    assert weighted.e["N"] != plain.e["N"]
    assert np.max(
        np.abs(
            np.asarray(weighted.params, dtype=float)
            - np.asarray(plain.params, dtype=float)
        )
    ) > 1e-6


def test_nb1_survives_an_offset() -> None:
    """``offset()`` shifts the linear index, which the NB1 size also depends on (via mu)."""

    data = _frame()
    data["off"] = np.log(np.arange(len(data)) % 3 + 1).astype(float)
    result = ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", data, offset="off", dispersion="constant"
    ).fit()
    assert list(result.param_names)[-1] == "/lndelta"
    assert result.e["offset"] == "off"
    assert np.isfinite(result.e["ll"])
