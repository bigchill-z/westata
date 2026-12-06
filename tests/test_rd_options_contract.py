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


def test_nowarn_is_inert_by_construction() -> None:
    """Accepted because there is no warning to suppress -- and it must not change the result."""

    plain = ws.rdwinselect(X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1)
    quiet = ws.rdwinselect(
        X, cutoff=0.0, obsmin=10, obsstep=5, windows=5, reps=50, seed=1, nowarn=True
    )
    assert quiet.windows[0][1] == pytest.approx(plain.windows[0][1], rel=1e-12)


def test_the_default_options_are_the_stata_defaults() -> None:
    """Defaults must match the ado, or the default path silently differs from Stata."""

    import inspect

    parameters = inspect.signature(ws.rdrandinf).parameters
    assert parameters["interfci"].default == 0.0
    assert parameters["wasymmetric"].default is False
    assert parameters["nwindows"].default == 10
    assert parameters["dropmissing"].default is False
    assert parameters["approximate"].default is False
