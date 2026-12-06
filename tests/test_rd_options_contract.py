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


@pytest.mark.parametrize(
    "option, value",
    [
        ("wasymmetric", True),
        ("interfci", 0.95),
        ("firststage", [1.0] * 200),
        ("dropmissing", True),
        ("nwindows", 5),
    ],
)
def test_rdrandinf_refuses_what_it_cannot_honour(option, value) -> None:
    """A silent no-op would be a lie about coverage."""

    with pytest.raises(NotImplementedError):
        ws.rdrandinf(Y, X, cutoff=0.0, window=(-0.5, 0.5), reps=50, seed=1, **{option: value})


@pytest.mark.parametrize(
    "option, value",
    [
        ("wasymmetric", True),
        ("wmasspoints", True),
        ("dropmissing", True),
        ("nwindows", 5),
    ],
)
def test_rdwinselect_refuses_what_it_cannot_honour(option, value) -> None:
    with pytest.raises(NotImplementedError):
        ws.rdwinselect(
            X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1, **{option: value}
        )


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


@pytest.mark.parametrize(
    "option, value",
    [
        ("fmpval", True),
        ("bound", "upper"),
        ("expgamma", [1.1]),
        ("evalat", "means"),
        ("prob", 0.5),
    ],
)
def test_rdrbounds_refuses_what_it_cannot_honour(option, value) -> None:
    """`fmpval` names a DIFFERENT quantity (the Fogarty-Minck corrected p-value).

    An option that changes only presentation can be honoured by exposing it. An option that names
    another quantity cannot be honoured by re-labelling the one we have.
    """

    with pytest.raises(NotImplementedError):
        ws.rdrbounds(
            Y, X, cutoff=0.0, window=0.5, reps=50, seed=1, **{option: value}
        )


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


def test_rdsensitivity_refuses_vce() -> None:
    """Randomization inference has no variance estimator to select."""

    with pytest.raises(NotImplementedError):
        ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, vce="hc0")


def test_rdsensitivity_rejects_an_unknown_statistic() -> None:
    with pytest.raises(ValueError, match="unknown statistic"):
        ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, statistic="median")


@pytest.mark.parametrize("function_name", ["rdmc", "rdms"])
def test_rdmulti_conventional_refuses(function_name) -> None:
    """`conventional` names the UNCORRECTED estimator -- a different quantity, not a display switch."""

    cutoffs = np.where(np.arange(X.size) < X.size // 2, 0.0, 0.5)
    shifted = np.where(np.arange(X.size) < X.size // 2, X, X + 0.5)
    function = getattr(ws, function_name)
    with pytest.raises(NotImplementedError):
        function(Y, shifted, cutoff_variable=cutoffs, conventional=True)


@pytest.mark.parametrize("function_name", ["rdmc", "rdms"])
def test_rdmulti_does_not_offer_display_switches(function_name) -> None:
    """verbose/detail/all print tables in Stata; this package returns objects, so they would do nothing."""

    import inspect

    parameters = inspect.signature(getattr(ws, function_name)).parameters
    for absent in ("verbose", "detail", "all"):
        assert absent not in parameters


def test_rdsensitivity_evalat_changes_the_pvalue_grid() -> None:
    """`evalat(means)` evaluates at the within-window means instead of the cutoff (ado 240-245)."""

    at_cutoff = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, evalat="cutoff")
    at_means = ws.rdsensitivity(Y, X, cutoff=0.0, reps=30, seed=1, evalat="means")
    assert at_cutoff.pvalues != at_means.pvalues


def test_rdsensitivity_rejects_an_unknown_evalat() -> None:
    with pytest.raises(ValueError, match="evalat must be"):
        ws.rdsensitivity(Y, X, cutoff=0.0, reps=20, seed=1, evalat="median")
