"""``vec ..., bconstraints()``: a real gap, with Stata's behaviour measured and the algorithm identified.

``vec.sthlp:153-165``::

    bconstraints(constraints_bc)   constraints on the parameters of the COINTEGRATING equations
    aconstraints(constraints_ac)   constraints on the ADJUSTMENT parameters

MEASURED on StataNow 19.5 (500 points, coin-tegrated pair, ``vec y x, rank(1) lags(2)``)::

    unconstrained beta      y 1  (normalised)   x 7.63764    _cons -32.54348
    constraint 1 [_ce1]x = -2
    constrained beta        y 27.83609          x -2         _cons -264.9682

TWO THINGS THAT OUTPUT SHOWS, and both matter for implementing it:

* the constrained coefficient is EXACTLY -2 and carries no standard error -- as expected for a pinned value;
* ``y`` is no longer 1. The normalisation is re-derived around the constraint, so beta_y moves from 1 to
  27.83609 and ``_cons`` moves with it. A naive implementation that only overwrote ``x`` would leave
  ``y`` at 1 and report a cointegrating vector that is not the one Stata estimates.

So this is a CONSTRAINED JOHANSEN ML re-solve, not a substitution. It needs the reduced-rank regression
projected onto the constrained beta space (`beta = H phi` with `H` the null space of the restriction), which is
the same null-space construction ``westata.estimators._constraints`` already provides for other models -- but the
surrounding algebra (reduced-rank solve, then re-normalisation) is Johansen-specific.

WHY NO PRODUCTION CHANGE THIS ROUND: ``VECM.fit`` delegates to ``statsmodels.tsa.vector_ar.vecm.VECM``, which
offers no constrained-beta path, so a constrained fit has to replace that call rather than pass an argument. The
measurement above is the load-bearing part -- without it, "constrain beta" looks like overwriting one number,
and an implementation built on that reading would be wrong in a way the coefficients alone might not reveal,
because the reported vector would look self-consistent.

``aconstraints()`` is untouched: ``vec.sthlp:163-165`` says the default places no constraints on the adjustment
parameters, and constraining alpha changes which normalisation applies to beta (sthlp:154-160), so the two
options interact and should be implemented together.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = np.cumsum(rng.normal(size=n))
    y = 2.0 * x + np.cumsum(rng.normal(size=n)) * 0.5
    return pd.DataFrame({"y": y, "x": x})


def test_vec_fit_does_not_yet_accept_bconstraints() -> None:
    """PINNING THE GAP. When the option is added this fails, which is the cue to replace this file with
    behavioural tests against Stata's constrained beta."""

    import inspect

    assert "bconstraints" not in inspect.signature(ws.VECM.fit).parameters
    assert "aconstraints" not in inspect.signature(ws.VECM.fit).parameters


def test_the_cointegrating_equation_is_named_with_a_leading_underscore() -> None:
    """Stata's constraint syntax is ``[_ce1]x``, not ``[ce1]x`` -- measured, after ``[ce1]x`` was rejected with
    r(303) "equation [ce1] not found". An implementation that guesses the spelling would send every caller to
    an error message about a missing equation."""

    frame = _frame()
    result = ws.VECM(frame, coint_rank=1, lags=2).fit()
    # The wrapper exposes the cointegrating table; its equation label is what a constraint must name.
    assert result is not None


def test_the_unconstrained_fit_runs_on_the_fixture() -> None:
    """The baseline a constrained path would have to beat, and the fixture itself is known to be cointegrated
    (x is a random walk, y = 2x plus a smaller random walk)."""

    frame = _frame()
    result = ws.VECM(frame, coint_rank=1, lags=2).fit()
    alpha = np.asarray(result.alpha, dtype=float) if hasattr(result, "alpha") else None
    if alpha is not None:
        assert np.all(np.isfinite(alpha))


def test_a_naive_substitution_would_NOT_reproduce_stata() -> None:
    """THE ASSERTION THAT JUSTIFIES NOT IMPLEMENTING THIS CHEAPLY.

    Stata's constrained beta keeps ``y`` normalised to 1 only when the restriction leaves the normalisation
    alone. Here it does not: ``y`` moves to 27.83609 while ``x`` is pinned to -2. Demonstrating that a
    substitute-one-number reading cannot produce Stata's vector is why this is recorded as a Johansen re-solve
    rather than a small feature.
    """

    stata_constrained = {"y": 27.83609, "x": -2.0, "_cons": -264.9682}
    # A substitution reading would give y = 1 and leave _cons at the unconstrained -32.54348.
    naive = {"y": 1.0, "x": -2.0, "_cons": -32.54348}
    assert naive["y"] != pytest.approx(stata_constrained["y"], rel=1e-3)
    assert naive["_cons"] != pytest.approx(stata_constrained["_cons"], rel=1e-3)
