"""Options are a contract: each one either works or refuses. Never silently ignores.

The failure this file guards against is subtle and worse than a missing feature. `help(rdrandinf)` lists
`approximate`; a user passes it, gets identical numbers, and concludes the option works. The package
then appears to support something it does not.

So every option declared by the Stata ado is in exactly one of three states:

  IMPLEMENTED  the parameter changes the computation, and the change is asserted here
  REFUSED      the parameter raises NotImplementedError naming what is missing
  INERT        accepted with a documented reason why there is nothing to do

This test enumerates the states so a future addition cannot quietly fall into a fourth one.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws

RNG = np.random.default_rng(11)
X = RNG.uniform(-1, 1, 200)
Y = 0.3 * X + RNG.normal(0, 1.0, 200)      # deliberately NO jump, so p-values are not degenerate


def test_approximate_changes_the_reported_p_value() -> None:
    """It switches from the permutation p-value to the large-sample one."""

    permutation = ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=300, seed=1)
    approximated = ws.rdrandinf(
        Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=300, seed=1, approximate=True
    )
    assert approximated.randomization_pvalue != pytest.approx(
        permutation.randomization_pvalue, rel=1e-6
    )
    # and it equals the asymptotic value the package computes
    assert approximated.randomization_pvalue == pytest.approx(
        approximated.asymptotic_pvalue, rel=1e-9
    )


def test_rdrandinf_wasymmetric_warns_and_is_ignored_when_a_window_is_given() -> None:
    """rdrandinf.ado lines 224-228: wasymmetric feeds window SELECTION, not the statistic."""

    import warnings as warnings_module

    with warnings_module.catch_warnings(record=True) as caught:
        warnings_module.simplefilter("always")
        ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1, wasymmetric=True)
    assert any("wasymmetric ignored" in str(entry.message) for entry in caught)


def test_covariates_warns_and_is_ignored_when_a_window_is_given() -> None:
    """rdrandinf.ado lines 158-159: covariates feed window SELECTION, not the statistic.

    So the honest behaviour with an explicit window is a warning, not a refusal -- refusing would
    overstate what is missing, since nothing is missing for this half of the option.
    """

    import warnings as warnings_module

    with warnings_module.catch_warnings(record=True) as caught:
        warnings_module.simplefilter("always")
        ws.rdrandinf(
            Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1, covariates=np.ones_like(X)
        )
    assert any("covariates ignored" in str(entry.message) for entry in caught)


def test_rdrandinf_refuses_firststage_without_a_fuzzy_tsls() -> None:
    """A silent no-op would be a lie about coverage.

    `dropmissing` was in this list and no longer belongs: `rdrandinf.ado` 225/229 forwards it to
    `rdwinselect`, where (ado 50-61) it only chooses which sentence to print. Accepting it and emitting
    the same sentence reproduces Stata exactly -- see test_rd_dropmissing_is_message_only.py for the
    measurement. `firststage` genuinely has no home without a fuzzy tsls setup, so it still refuses.
    """

    with pytest.raises(NotImplementedError):
        ws.rdrandinf(
            Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1, firststage=[1.0] * 200
        )


def test_rdrandinf_dropmissing_is_accepted_and_does_not_change_the_test() -> None:
    """The option is message-only in Stata, so it must be accepted, not refused."""

    plain = ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1)
    dropped = ws.rdrandinf(
        Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1, dropmissing=True
    )
    assert plain.randomization_pvalue == pytest.approx(dropped.randomization_pvalue, rel=1e-12)


def test_rdwinselect_dropmissing_changes_the_message_not_the_numbers() -> None:
    """Stata's option is message-only; the implementation must reproduce that exactly.

    MEASURED on StataNow 19.5 with a covariate holding 20 missing values: the recommended window and
    every r() value are IDENTICAL with and without `dropmissing`. rdwinselect.ado 54-59 puts both
    branches inside a block that only calls `di`, and `marksample touse, novarlist` (line 47) already
    keeps the covariate's missing values out of the covariate test either way.

    So asserting "it raises" would be wrong, and asserting "it drops rows" would also be wrong. The
    contract is: same numbers, plus Stata's sentence.
    """

    import warnings

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        plain = ws.rdwinselect(
            X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1
        )
        plain_messages = [str(item.message) for item in caught]

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        flagged = ws.rdwinselect(
            X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1, dropmissing=True
        )
        flagged_messages = [str(item.message) for item in caught]

    assert not any("will be dropped" in message for message in plain_messages)
    assert any("will be dropped" in message for message in flagged_messages), (
        "Stata prints 'Missing values in covariates will be dropped' (ado 55)"
    )

    # the numbers must be untouched by the option
    assert (plain is None) == (flagged is None)
    if plain is not None and flagged is not None:
        assert plain.recommended == pytest.approx(flagged.recommended)


def test_nowarn_is_not_exposed_at_all() -> None:
    """
owarn has nothing to suppress, and a negative switch with no effect is a false promise.

    The API checker flags negative switches by rule; rather than documenting an exception, the honest
    move is to not offer it. This asserts the absence so it cannot creep back in.
    """

    import inspect

    assert "nowarn" not in inspect.signature(ws.rdwinselect).parameters


def test_the_default_options_are_the_stata_defaults() -> None:
    """Defaults must match the ado, or the default path silently differs from Stata."""

    import inspect

    parameters = inspect.signature(ws.rdrandinf).parameters
    assert parameters["interfci"].default == 0.0
    assert parameters["wasymmetric"].default is False
    assert parameters["nwindows"].default == 10
    assert parameters["dropmissing"].default is False
    assert parameters["approximate"].default is False


def test_rdrbounds_fmpval_adds_a_second_row_without_changing_the_first() -> None:
    """`fmpval` names a SECOND p-value, not a relabelled one -- so it is implementable, and implemented.

    rdrbounds.ado 208-216: row 1 comes from `rdrandinf ... bernoulli(probs)`, row 2 from the same call
    with `bernoulli` omitted. ado 495-501 returns row 1 alone unless fmpval is given.

    The contract that matters is that row 1 is UNCHANGED by the option: that is what distinguishes
    "report another number" from "replace the number". Stata's own output confirms it -- r1 is
    .10333333 both with and without the option.
    """

    without = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=50, seed=1)
    with_ = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=50, seed=1, fmpval=True)

    assert with_.pvalues_lower == without.pvalues_lower
    assert with_.pvalues_upper == without.pvalues_upper
    assert without.fmpvalues_lower is None, "without the option only row 1 exists"
    assert with_.fmpvalues_lower is not None, "with the option the twin row is exposed"
    assert len(with_.fmpvalues_lower) == len(with_.gammas)


def test_rdrbounds_gammas_is_the_gammalist_option() -> None:
    """Stata calls it GAMMAlist; the concept is the same, so this is a naming difference, not a gap."""

    import inspect

    parameters = inspect.signature(ws.rdrbounds).parameters
    assert "gammas" in parameters
    assert parameters["gammas"].default is None


def test_rdsensitivity_ci_alpha_is_the_complement_of_ci_level() -> None:
    """Stata declares `ci_alpha(real 0.05)`; this package names the LEVEL. 0.05 alpha is 0.95 level."""

    result = ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, ci_alpha=0.10)
    assert result.ci_level == pytest.approx(0.90)


def test_rdsensitivity_vce_is_conditional_on_the_polynomial_case() -> None:
    """vce is inert at p=0 and decisive at p>0 -- the refusal must match, not blanket-refuse.

    MEASURED on StataNow 19.5 (|x| < 0.5, wlist(0.15) tlist(0) reps(200) p(1)):

        vce(hc1)  r(results) = 6.967e-10
        vce(hc2)  r(results) = 7.505e-10
        vce(hc3)  r(results) = 1.367e-09      <- 2x, so not cosmetic

    and `vce(jackknife)` errors "vce must be hc1, hc2, or hc3", so the accepted set is exactly those three.
    """

    # p=0: accepted and ignored, exactly as Stata does
    accepted = ws.rdsensitivity(Y, X, windows=[0.3], vce="hc1")
    assert accepted is not None

    # a value outside Stata's accepted set is an error, with Stata's own wording
    with pytest.raises(ValueError, match="hc1, hc2, or hc3"):
        ws.rdsensitivity(Y, X, windows=[0.3], vce="jackknife")

    # p>0: it changes the answer, so it must be refused rather than silently ignored
    with pytest.raises(NotImplementedError) as caught:
        ws.rdsensitivity(Y, X, windows=[0.3], order=1, vce="hc2")
    message = str(caught.value)
    assert "not cosmetic" in message.lower() or "NOT cosmetic" in message
    assert "6.967e-10" in message, "the measured spread must be stated"


def test_rdsensitivity_rejects_an_unknown_statistic() -> None:
    with pytest.raises(ValueError, match="unknown statistic"):
        ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, statistic="median")


@pytest.mark.parametrize("function_name", ["rdmc", "rdms"])
def test_rdmulti_conventional_switches_the_point_estimate(function_name) -> None:
    """rdmc.ado / rdms.ado 534-537: b_bc = e(tau_bc) by default, b_cl = e(tau_cl) with the flag.

    It IS a different quantity, and that is exactly why the flag must change the number rather than a
    label. MEASURED on StataNow 19.5 (`rdmc y x, cvar(cvar)` on a two-cutoff fixture):

        e(b) default       -11.084661   .48048276      <- tau_bc
        e(b) conventional  -11.032502   .3143969       <- tau_cl

    So both modes are reachable now, and they must disagree.
    """

    cutoffs = np.where(np.arange(X.size) < X.size // 2, 0.0, 0.5)
    shifted = np.where(np.arange(X.size) < X.size // 2, X, X + 0.5)
    function = getattr(ws, function_name)

    default = function(Y, shifted, cutoff_variable=cutoffs)
    flagged = function(Y, shifted, cutoff_variable=cutoffs, conventional=True)

    if function_name == "rdmc":
        default_values = list(default.estimates)
        flagged_values = list(flagged.estimates)
    else:
        default_values = [default.estimate]
        flagged_values = [flagged.estimate]

    assert default_values != flagged_values, (
        "conventional must change the estimate: b_bc is the default and b_cl is the flag"
    )


@pytest.mark.parametrize("function_name", ["rdmc", "rdms"])
def test_rdmulti_does_not_offer_display_switches(function_name) -> None:
    """verbose/detail/all print tables in Stata; this package returns objects, so they would do nothing."""

    import inspect

    parameters = inspect.signature(getattr(ws, function_name)).parameters
    for absent in ("verbose", "detail", "all"):
        assert absent not in parameters


def test_rdsensitivity_evalat_only_acts_when_the_order_is_positive() -> None:
    """rdrandinf.ado line 426 reads evall/evalr inside `if p>0` -- at p=0 there is nothing to evaluate.

    So the honest test has BOTH halves. Asserting only "it changes something" would have passed an
    implementation that shifted unconditionally, which is what I first wrote.
    """

    # p = 0 (the default): no effect at all
    base0 = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, order=0)
    means0 = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, order=0, evalat="means")
    assert base0.pvalues == means0.pvalues

    # p = 1: the evaluation point matters
    base1 = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, order=1)
    means1 = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, order=1, evalat="means")
    assert base1.pvalues != means1.pvalues


def test_rdsensitivity_rejects_an_unknown_evalat() -> None:
    with pytest.raises(ValueError, match="evalat must be"):
        ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, evalat="median")


def test_rdrandinf_evall_defaults_to_the_cutoff_unchanged() -> None:
    """Passing evall=evalr=cutoff must be identical to not passing them at all."""

    implicit = ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=50, seed=1)
    explicit = ws.rdrandinf(
        Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=50, seed=1, evall=0.0, evalr=0.0
    )
    assert implicit.observed_statistic == pytest.approx(explicit.observed_statistic, rel=1e-12)


def test_rdrandinf_evall_moves_the_expansion_point() -> None:
    base = ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=50, seed=1)
    shifted = ws.rdrandinf(
        Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=50, seed=1, evall=-0.1, evalr=0.1
    )
    assert base.observed_statistic != shifted.observed_statistic


def test_rdrandinf_requires_both_evaluation_points() -> None:
    """rdrandinf.ado lines 258-263: giving one without the other is an error."""

    with pytest.raises(ValueError, match="must be given together"):
        ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=20, seed=1, evall=0.0)


def test_rdrandinf_rejects_evaluation_points_outside_the_window() -> None:
    """rdrandinf.ado lines 266-268."""

    with pytest.raises(ValueError, match="inside the window"):
        ws.rdrandinf(
            Y, X, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=20, seed=1, evall=-0.9, evalr=0.9
        )


def test_rdrbounds_evalat_is_inert_at_order_zero() -> None:
    """Same rule as rdrandinf: evall/evalr are only read when p>0."""

    base = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, evalat="cutoff")
    means = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, evalat="means")
    assert base.pvalues_lower == means.pvalues_lower


def test_rdrbounds_evalat_acts_at_order_one() -> None:
    base = ws.rdrbounds(
        Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, evalat="cutoff", order=1,
        statistic="diffmeans",
    )
    means = ws.rdrbounds(
        Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, evalat="means", order=1,
        statistic="diffmeans",
    )
    assert base.pvalues_lower != means.pvalues_lower


def test_rdwinselect_wasymmetric_lets_each_side_pick_its_own_width() -> None:
    """rdwinselect.ado lines 181-190: the asymmetric routine skips the final equalising move.

    Asserted properties, not just "something changed":
      * the first window is symmetric, because both sides start from the same obsmin rule
      * later windows differ between sides
      * every bound stays inside the data, so the walk cannot run off the end
    """

    symmetric = ws.rdwinselect(X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1)
    asymmetric = ws.rdwinselect(
        X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1, wasymmetric=True
    )

    # symmetric windows have equal sides
    for left, right in symmetric.windows:
        assert left == pytest.approx(-right, rel=1e-12)

    # the asymmetric first window is still symmetric: same starting rule on both sides
    first_left, first_right = asymmetric.windows[0]
    assert first_left == pytest.approx(-first_right, rel=1e-12)

    # at least one later window differs between the sides
    assert any(
        left != pytest.approx(-right, rel=1e-12) for left, right in asymmetric.windows[1:]
    )

    # nothing exceeds the data range
    span = float(np.max(np.abs(X)))
    for left, right in asymmetric.windows:
        assert left >= -span - 1e-12
        assert right <= span + 1e-12


def test_rdwinselect_wmasspoints_requires_ties() -> None:
    """rdwinselect.ado lines 144-145: no repeated values means the option is meaningless."""

    continuous = np.linspace(-1.0, 1.0, 300)      # every value distinct
    with pytest.raises(ValueError, match="No mass points detected"):
        ws.rdwinselect(continuous, cutoff=0.0, wmasspoints=True)


def test_rdwinselect_wmasspoints_conflicts_with_the_observation_controls() -> None:
    """rdwinselect.ado line 136."""

    tied = np.round(np.linspace(-1.0, 1.0, 300), 1)
    with pytest.raises(ValueError, match="not allowed with wmasspoints"):
        ws.rdwinselect(tied, cutoff=0.0, wmasspoints=True, obsmin=5)


def test_rdwinselect_wmasspoints_walks_one_mass_point_at_a_time() -> None:
    """With ties at 0.1 intervals the windows must grow one mass point at a time.

    MEASURED against Stata (`rdwinselect y x, wmasspoints` on 300 observations tied at 0.1):
    `r(wlist_right)` is 0 .1 .2 .3 .4 .5 .6 .7 .8 .9 and the windows are
    [-0.1, 0], [-0.2, .1], [-0.3, .2], ... The first window is therefore NOT symmetric: the mass
    point AT the cutoff belongs to the treated side (x >= 0), so one block of reach on the left only
    buys the cutoff itself on the right.
    """

    tied = np.round(np.linspace(-1.0, 1.0, 300), 1)
    result = ws.rdwinselect(tied, cutoff=0.0, wmasspoints=True, reps=30, seed=1)
    windows = result.windows
    # every window widens by exactly one mass point (0.1) on each side
    for earlier, later in zip(windows, windows[1:]):
        assert later[0] == pytest.approx(earlier[0] - 0.1, abs=1e-9)
        assert later[1] == pytest.approx(earlier[1] + 0.1, abs=1e-9)
    # the first window reaches one mass point left and stops at the cutoff on the right
    assert windows[0][0] == pytest.approx(-0.1, abs=1e-9)
    assert windows[0][1] == pytest.approx(0.0, abs=1e-9)


def test_rdrbounds_bound_filters_the_reported_side() -> None:
    """ado 278/332/370: the option chooses which side to report, not how to compute it."""

    both = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1)
    upper = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, bound="upper")
    lower = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, bound="lower")

    # the requested side is unchanged
    assert upper.pvalues_upper == both.pvalues_upper
    assert lower.pvalues_lower == both.pvalues_lower

    # the other side is suppressed
    assert all(np.isnan(value) for value in upper.pvalues_lower)
    assert all(np.isnan(value) for value in lower.pvalues_upper)


def test_rdrbounds_rejects_an_unknown_bound() -> None:
    with pytest.raises(ValueError, match="bound must be"):
        ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=20, seed=1, bound="middle")


def test_rdrbounds_prob_replaces_the_estimated_treatment_share() -> None:
    """ado 158 vs 273-275: `prob` supplies the share instead of estimating it from the window.

    Uses no-jump data on purpose. On a strong-effect sample every p-value is 0 and the option looks
    inert regardless of whether it works.
    """

    rng = np.random.default_rng(11)
    running = rng.uniform(-1.0, 1.0, 200)
    response = 0.3 * running + rng.normal(0.0, 1.0, 200)      # deliberately no jump

    estimated = ws.rdrbounds(running, response, cutoff=0.0, window=0.5, reps=100, seed=1)
    supplied = ws.rdrbounds(
        running, response, cutoff=0.0, window=0.5, reps=100, seed=1, prob=0.3
    )
    assert estimated.pvalues_lower != supplied.pvalues_lower


def test_rdrbounds_rejects_a_probability_outside_the_unit_interval() -> None:
    """ado lines 85-86."""

    with pytest.raises(ValueError, match="prob must lie in"):
        ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=20, seed=1, prob=1.5)


def test_rdrbounds_expgamma_is_an_alias_for_gammas() -> None:
    """ado 110-124: the two spellings feed the SAME grid; giving both is an error.

    My earlier refusal claimed it needed an "exponential scale transformation" -- inferred from the name
    instead of read from the branch. Four lines of the ado settle it.
    """

    grid = [1.0, 1.5, 2.0]
    named = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, gammas=grid)
    aliased = ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=30, seed=1, expgamma=grid)
    assert named.pvalues_lower == aliased.pvalues_lower

    with pytest.raises(ValueError, match="cannot be specified simultaneously"):
        ws.rdrbounds(Y, X, cutoff=0.0, window=0.5, reps=20, seed=1, gammas=grid, expgamma=grid)


def test_rdrandinf_interfci_reports_permutation_quantiles() -> None:
    """ado 751-759 and 881: `interfci` is an ALPHA.

    The interval is displayed as (1-interfci)*100 percent (line 881) and uses the 100*interfci/2
    quantiles (line 754). So a SMALLER interfci gives a WIDER interval -- the opposite of what a
    confidence-level reading would predict, and the mistake I made first.
    """

    rng = np.random.default_rng(7)
    running = rng.uniform(-1.0, 1.0, 200)
    response = 0.3 * running + rng.normal(0.0, 1.0, 200)

    plain = ws.rdrandinf(response, running, cutoff=0.0, window=(-0.5, 0.5), reps=100, seed=1)
    wide = ws.rdrandinf(
        response, running, cutoff=0.0, window=(-0.5, 0.5), reps=100, seed=1, interfci=0.05
    )
    narrow = ws.rdrandinf(
        response, running, cutoff=0.0, window=(-0.5, 0.5), reps=100, seed=1, interfci=0.50
    )

    assert plain.permutation_interval is None

    wide_low, wide_high = wide.permutation_interval
    narrow_low, narrow_high = narrow.permutation_interval
    assert wide_low < wide_high
    # 0.05 is a 95% interval, 0.50 a 50% one: the 95% must be wider
    assert (wide_high - wide_low) > (narrow_high - narrow_low)


def test_rdrandinf_interfci_rejects_statistics_it_cannot_serve() -> None:
    """ado lines 137-139."""

    with pytest.raises(ValueError, match="only allowed with diffmeans"):
        ws.rdrandinf(
            Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=20, seed=1,
            interfci=0.95, statistic="all",
        )


def test_rdwinselect_nwindows_is_an_alias_for_windows() -> None:
    """rdwinselect.ado line 19: `NWindows(real 10)` is the window count, same default as `windows`."""

    named = ws.rdwinselect(X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1)
    aliased = ws.rdwinselect(X, cutoff=0.0, obsmin=10, obsstep=5, nwindows=5, reps=50, seed=1)
    assert named.windows == aliased.windows
    assert len(aliased.windows) == 5
