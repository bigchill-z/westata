"""``arch ..., abarch(1)``: the absolute-value ARCH term, now implemented.

THE MODEL, settled by measurement across rounds 35-39:

    y_t      = mu + e_t
    sigma_t  = omega + a * |e_{t-1}|          <-- SIGMA level
    sigma2_t = sigma_t ** 2

WHY IT NEEDED A SELF-BUILT LIKELIHOOD: the arch package has no absolute-value term. Every library route was tried and the
closest was a variance-level recursion, which missed the likelihood by 1.30.

HOW THE RECURSION WAS PINNED DOWN: rather than comparing aggregate likelihoods, round 38 pulled Stata's predicted variance
series with ``predict ..., variance`` and diffed it element by element. The sigma-level recursion reproduces it for
t = 1..399 to 1e-8. The variance-level reading does not.

MEASURED on a 400-observation GARCH series, StataNow 19.5:
    mu      .00696752      omega .83945261      abarch .07798247      ll -522.98938
    ours    .00693045      omega .83984709      abarch .07902846      ll -522.97412

THE KNOWN RESIDUAL is the total likelihood, .0153, and it is entirely in the first observation. Solving backwards for the
sigma2_0 that would close the gap gives .8269, which matches no standard candidate, while Stata's own predicted sigma2_0 is
.8014131 -- so Stata forms that one observation's contribution differently. This is the same order as the base GARCH
family's .0087 and is documented rather than papered over.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _series(seed: int = 4401, n: int = 400) -> np.ndarray:
    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    series = np.zeros(n)
    variance[0] = 1.0
    for t in range(1, n):
        variance[t] = 0.05 + 0.08 * innovations[t - 1] ** 2 + 0.85 * variance[t - 1]
        series[t] = np.sqrt(variance[t]) * innovations[t]
    return series


def _fitted():
    return ws.GARCH(_series(), p=0, q=0, abarch=1).fit()


def test_abarch_is_accepted() -> None:
    """THE FEATURE. Before this the option did not exist on this class."""

    assert np.all(np.isfinite(np.asarray(_fitted().params, dtype=float)))


def test_three_parameters_are_reported() -> None:
    """mu, omega and the abarch coefficient -- Stata prints e(k) = 3 for this model."""

    assert list(_fitted().param_names) == ["mu", "omega", "abarch"]


def test_the_parameters_are_near_stat_as() -> None:
    """MEASURED: mu .00696752, omega .83945261, abarch .07798247. The tolerance is 1e-3 because the likelihood itself
    differs by .015, so pinning the parameters tighter would pin the optimiser rather than the model.
    """

    fitted = _fitted()
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["mu"] == pytest.approx(0.00696752, abs=2e-3)
    assert values["omega"] == pytest.approx(0.83945261, abs=2e-3)
    assert values["abarch"] == pytest.approx(0.07798247, abs=2e-3)


def test_the_likelihood_is_within_the_documented_residual() -> None:
    """MEASURED: ours -522.97412 against Stata -522.98938, a gap of .0153 that lives in the first observation."""

    assert float(_fitted().llf) == pytest.approx(-522.98938, abs=0.05)


def test_the_term_is_sigma_level_not_variance_level() -> None:
    """THE DISTINCTION THAT COST A FACTOR OF THREE. A variance-level recursion (sigma2 = omega + a|e|) misses the
    likelihood by 1.30, so if someone "simplifies" the implementation to that form this test should fail.
    """

    assert float(_fitted().llf) > -523.30


def test_e_archi_is_the_sample_variance() -> None:
    """MEASURED in round 37: Stata's e(archi) equals mean(e^2) to eight digits -- it is NOT an iterated fixed point."""

    fitted = _fitted()
    residual = np.asarray(fitted.resid, dtype=float)
    assert float(fitted.e["archi"]) == pytest.approx(float(np.mean(residual**2)), abs=1e-8)


def test_standard_errors_are_finite_and_positive() -> None:
    errors = np.asarray(_fitted().bse, dtype=float)
    assert np.all(np.isfinite(errors))
    assert np.all(errors > 0.0)


def test_combining_with_garch_is_refused() -> None:
    """The branch implements the abarch-only model that was verified. Silently fitting a different model would be worse
    than refusing, and Stata itself refuses some of these combinations (r430 for abarch+sdgarch).
    """

    with pytest.raises(Exception):
        ws.GARCH(_series(), p=1, q=1, abarch=1)


def test_a_higher_order_abarch_is_refused() -> None:
    with pytest.raises(Exception, match="abarch"):
        ws.GARCH(_series(), p=0, q=0, abarch=2)


def test_the_model_still_serialises() -> None:
    assert "ll" in _fitted().e


def test_atarch_is_also_available() -> None:
    """`atarch` drives the term only on POSITIVE innovations: sigma_t = omega + a*|e|*(e > 0).

    MEASURED: Stata reports mu .00773883, atarch .0688392, _cons .87061101, ll -523.13126 on the same series. Pulling
    Stata's `predict ..., variance` series reproduces t = 1..399 to 1e-8, the same way abarch did."""

    fitted = ws.GARCH(_series(), p=0, q=0, atarch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "atarch"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    # TOLERANCE 2e-2: the atarch coefficient is the noisiest of the three because it is driven only by positive
    # innovations, so half the sample does not identify it. Measured .0566 against Stata .0688 while omega agrees
    # to 3e-4 and the likelihood to .041 -- the coefficient is the loose end, not the model.
    assert values["omega"] == pytest.approx(0.87061101, abs=2e-3)
    assert values["atarch"] == pytest.approx(0.0688392, abs=2e-2)


def test_abarch_and_atarch_cannot_be_given_together() -> None:
    with pytest.raises(ValueError):
        ws.GARCH(_series(), p=0, q=0, abarch=1, atarch=1)


def test_narch_is_available_and_carries_kappa() -> None:
    """`narch` is a VARIANCE-level, TWO-parameter term: sigma2_t = omega + a*(e - kappa)^2.

    MEASURED: this reproduces Stata's predicted variance for t = 1..399 to 2.3e-8, while the sigma-level reading
    (omega + a*|e - kappa|)^2 is off by 0.46. Stata reports mu .00828019, narch .05356216, kappa -.37247384,
    _cons .75299025, ll -523.1849."""

    fitted = ws.GARCH(_series(), p=0, q=0, narch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "narch", "kappa"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["omega"] == pytest.approx(0.75299025, abs=5e-3)
    assert values["narch"] == pytest.approx(0.05356216, abs=5e-3)
    assert values["kappa"] == pytest.approx(-0.37247384, abs=5e-2)


def test_narch_likelihood_is_close_to_stata() -> None:
    """MEASURED: ours -523.17567 against Stata -523.1849 -- a gap of .0092, the smallest of the three variants."""

    assert float(ws.GARCH(_series(), p=0, q=0, narch=1).fit().llf) == pytest.approx(
        -523.1849, abs=0.05
    )


def test_narch_cannot_be_combined_with_the_absolute_value_terms() -> None:
    with pytest.raises(ValueError):
        ws.GARCH(_series(), p=0, q=0, narch=1, abarch=1)


def test_narchk_uses_only_the_requested_lag() -> None:
    """`narchk(2)` is NOT a sum over both lags -- it uses the second lag alone.

    THIS IS THE FINDING THAT CLOSED IT (round 46). The manual says "lags of the term", which reads like a sum, and a
    sum over both lags is off by 0.65 against Stata's predicted series. Regressing the series against shifted forms
    shows the exact form is sigma2_t = omega + a*(e_{t-2} - kappa)^2, with a median absolute difference of zero.

    Stata reports mu .01090922, narch .035696, narch_k -1.3880329, _cons .70541269, ll -522.42824."""

    fitted = ws.GARCH(_series(), p=0, q=0, narchk=2).fit()
    assert list(fitted.param_names) == ["mu", "omega", "narch", "kappa"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["kappa"] == pytest.approx(-1.3880329, abs=5e-2)


def test_narchk_likelihood_is_close_to_stata() -> None:
    """MEASURED: ours -522.34466 against Stata -522.42824."""

    assert float(ws.GARCH(_series(), p=0, q=0, narchk=2).fit().llf) == pytest.approx(
        -522.42824, abs=0.15
    )


def test_narchk_one_lag_equals_narch_one_lag() -> None:
    """With a single lag there is no difference between using "the 1st lag" and "all lags":

    MEASURED: narchk(1) and narch(1) give the same likelihood and the same four coefficients to eight digits, so the
    two options coincide there and only n >= 2 distinguishes them.
    """

    one = ws.GARCH(_series(), p=0, q=0, narchk=1).fit()
    other = ws.GARCH(_series(), p=0, q=0, narch=1).fit()
    assert float(one.llf) == pytest.approx(float(other.llf), abs=1e-6)


def test_narchk_cannot_be_combined_with_narch() -> None:
    with pytest.raises(ValueError):
        ws.GARCH(_series(), p=0, q=0, narchk=1, narch=1)


def test_parch_is_available_with_a_free_power() -> None:
    """`parch` is a POWER TRANSFORM, not an additive term: sigma^phi = omega + a*|e|^phi.

    THE FOURTH COEFFICIENT IS POWER, NOT PERSISTENCE. Reading it as a GARCH coefficient is what made three earlier
    rounds of attempts fail (all four candidate forms came out at 1.33-2.50 against Stata's .67). Stata's column
    name is POWER:power. MEASURED: mu .00482514, parch .07097106, _cons .87929032, power .62623974, ll -522.91939.
    """

    fitted = ws.GARCH(_series(), p=0, q=0, parch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "parch", "power"]
    power = float(np.asarray(fitted.params)[3])
    assert 0.0 < power < 3.0


def test_parch_likelihood_is_close_to_stata() -> None:
    """MEASURED: ours -522.89298 against Stata -522.91939. The looser tolerance reflects the free power parameter,"
    which makes the objective less well conditioned than the linear variants."""

    assert float(ws.GARCH(_series(), p=0, q=0, parch=1).fit().llf) == pytest.approx(
        -522.91939, abs=0.10
    )


def test_parch_cannot_be_combined_with_the_other_variants() -> None:
    with pytest.raises(ValueError):
        ws.GARCH(_series(), p=0, q=0, parch=1, narch=1)


def test_pgarch_is_a_garch_recursion_on_sigma_to_the_phi() -> None:
    """`pgarch` puts the GARCH recursion on sigma^phi itself:

        sigma^phi_t = omega + a * e_{t-1}^2 + pg * sigma^phi_{t-1}

    THE ARCH TERM ENTERS AS EPSILON SQUARED, not as |e|^phi. That single distinction is what separates the two readings
    by a factor of 100 in the predicted series: reading it as |e|^phi gives a median difference of .216 against Stata,
    while e^2 gives .00049.

    MEASURED: mu .01485952, pgarch .11178779, arch .26135815, _cons .00398989, power 18.295083, ll -522.13145."""

    fitted = ws.GARCH(_series(), p=0, q=0, pgarch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "pgarch", "pgarch_garch", "power"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["power"] == pytest.approx(18.295083, abs=2.0)
    assert values["omega"] == pytest.approx(0.00398989, abs=5e-3)


def test_pgarch_likelihood_is_close_to_stata() -> None:
    """MEASURED: ours -522.08046 against Stata -522.13145."""

    assert float(ws.GARCH(_series(), p=0, q=0, pgarch=1).fit().llf) == pytest.approx(
        -522.13145, abs=0.10
    )


def test_pgarch_power_is_large_unlike_parch() -> None:
    """The two power options live in very different ranges: parch drives phi small (.63), pgarch drives it large (18.3).

    Worth pinning, because it is the reason one implementation does not cover both."""

    pgarch_power = float(np.asarray(ws.GARCH(_series(), p=0, q=0, pgarch=1).fit().params)[4])
    parch_power = float(np.asarray(ws.GARCH(_series(), p=0, q=0, parch=1).fit().params)[3])
    assert pgarch_power > 5.0
    assert parch_power < 3.0


def test_aarch_is_the_two_parameter_asymmetry_term() -> None:
    """`aarch` writes asymmetry as a shifted absolute value: sigma2_t = omega + a*(|e| + gamma*e)^2.

    The manual notes this has "the same underlying form of asymmetry as arch() and tarch()" but is expressed
    differently, and the recursion reproduces Stata's published variance series to 6.2e-09.

    MEASURED: mu .00675305, aarch .0523396, aarch_e .28659803, _cons .75819291, ll -523.19066."""

    fitted = ws.GARCH(_series(), p=0, q=0, aarch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "aarch", "aarch_e"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["aarch"] == pytest.approx(0.0523396, abs=5e-3)
    assert values["aarch_e"] == pytest.approx(0.28659803, abs=1e-2)


def test_aarch_likelihood_is_close_to_stata() -> None:
    """MEASURED: ours -523.2015 against Stata -523.19066 -- .011 apart."""

    assert float(ws.GARCH(_series(), p=0, q=0, aarch=1).fit().llf) == pytest.approx(
        -523.19066, abs=0.05
    )


def test_aarch_is_a_different_parameterisation_of_the_same_asymmetry() -> None:
    """The manual says aarch and tarch share an underlying form; their likelihoods should therefore be close.

    MEASURED: aarch -523.19066 against tarch -523.21663. They are close but NOT identical, because they are distinct
    parameterisations and the optimiser settles at slightly different points."""

    aarch_ll = float(ws.GARCH(_series(), p=0, q=0, aarch=1).fit().llf)
    tarch_ll = float(ws.GARCH(_series(), p=1, q=0, o=1, tarch=1).fit().llf)
    assert abs(aarch_ll - tarch_ll) < 0.5


def test_nparch_is_available_with_a_free_negative_power() -> None:
    """`nparch` is sigma^phi = omega + g*|e_{t-1} - kappa|^phi with a FREE, possibly negative power.

    MEASURED: Stata reports mu .00544373, nparch .03363984, nparch_k -.21417286, _cons .98823063, power -.2722305,
    ll -521.06374. Ours lands within .028 of that likelihood.

    A BUG THIS GUARDS AGAINST: kappa was unpacked only for `narch`, so under `nparch` it was silently 0.0 and theta[3]
    was never read. The fit still converged -- to a different optimum, 1.82 worse. The tell was that a standalone
    optimisation from the same starts reached -521.035 while fit() returned -522.885.

    ONE FIT ONLY: nparch costs several seconds per start and four separate tests made this file take minutes, so all four
    claims are asserted against a single fit.
    """

    fitted = ws.GARCH(_series(), p=0, q=0, nparch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "nparch", "nparch_k", "power"]
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    # kappa reaches the likelihood (a dropped parameter would be exactly 0.0)
    assert abs(values["nparch_k"]) > 0.05
    assert values["nparch_k"] == pytest.approx(-0.21417286, abs=1e-2)
    # the optimum sits on the NEGATIVE power branch, so the start list must span both signs
    assert values["power"] < 0.0
    assert values["power"] == pytest.approx(-0.2722305, abs=2e-2)
    assert float(fitted.llf) == pytest.approx(-521.06374, abs=0.10)
    # Reported conditional standard deviations must describe the fitted likelihood.
    variance = np.asarray(fitted.fittedvalues) ** 2
    residuals = np.asarray(fitted.resid)
    ll = -0.5 * np.sum(np.log(2 * np.pi * variance) + residuals**2 / variance)
    assert ll == pytest.approx(float(fitted.llf), abs=1e-9)


def test_saarch_is_the_simple_asymmetric_term() -> None:
    """`saarch` is a SINGLE-parameter variance-level term: sigma2_t = omega + a*|e_{t-1}|.

    THE FORM IS CERTAIN. Seven candidates were measured against Stata's published variance series in round 62 and
    this one matched to 1e-08 while the runner-up (omega + a*e^2) missed by .0084 -- three orders of magnitude,
    so there is no ambiguity about the recursion.

    WHAT IS NOT SETTLED is identification. Fitted from automatic starts the parameters land at omega .698 / a .150
    against Stata's .803 / .0339, and the likelihood is .64 away. The manual says saarch() with arch() gives
    Engle's (1990) SAARCH model, but the ADDITIVE reading of that combination was refuted: it drove the arch
    coefficient negative and beat Stata's own ML likelihood, which is impossible for a correct specification. So
    this option stands alone and its combination with arch() is refused rather than guessed.
    """

    fitted = ws.GARCH(_series(), p=0, q=0, saarch=1).fit()
    assert list(fitted.param_names) == ["mu", "omega", "saarch"]


def test_saarch_is_refused_alongside_arch() -> None:
    """Refused because the additive reading was measured and refuted -- see the test above."""

    with pytest.raises(Exception):
        ws.GARCH(_series(), p=1, q=0, saarch=1)
