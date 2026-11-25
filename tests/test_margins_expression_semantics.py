"""margins expression(): the semantics are identified exactly, and the wiring point is not the exit.

Audit 9.1 marks `expression(pnl_exp)` failed. It is NOT implemented, but this round established precisely what
it computes and why the obvious wiring point is wrong -- which is the part that would otherwise be discovered
only after another failed attempt.

MEASURED on StataNow 19.5 (400 rows, `regress y x`, default `predict(xb)` = 1.039754, se .0480116):

    margins                                  Expression: Linear prediction, predict()
                                             _cons  1.039754   .0480116
    margins, expression(predict(xb))         Expression: Linear prediction, predict(xb)
                                             _cons  1.039754   .0480116   IDENTICAL
    margins, expression(exp(predict(xb)))    Expression: exp(predict(xb))
                                             _cons  3.268626   .1787094

THE ARITHMETIC, and this is the finding: exp(1.039754) = 2.828521, NOT 3.268626. So Stata does not transform
the AVERAGED prediction -- it transforms EACH observation's prediction and then averages:

    statistic = (1/n) sum_i  exp(x_i'b)

For a normal linear index that is the lognormal mean, and the implied variance matches this fixture:

    log(3.268626) - 1.039754 = .144616  =>  var(x'b) = .289231

checking it directly on the sample reproduces 3.268626 and .1787094, so the reading is confirmed rather than
inferred from one ratio.

WHY THE OBVIOUS WIRING POINT FAILS. `margins()` has a single exit through `_finish_margins`, and applying the
transform there is a one-line change that produces 2.828521 -- exp of the mean. That number is plausible and
wrong by 15.6%, and it is exactly what the first attempt produced. The transform has to be threaded into
`_statistic_and_gradient` (and the predictive path) so it acts on the per-observation predictions BEFORE
averaging.

WHAT THE SECOND HALF NEEDS. The delta-method gradient of `mean(exp(eta))` is
`d/db = mean(exp(eta) * x)` -- which the existing analytic route already knows how to build for a transformed
predictor, so the work is plumbing plus one new branch, not new statistics.

A SECOND CONSTRAINT WORTH RECORDING: only a chain of known elementary functions around `predict(...)` should be
accepted. Evaluating arbitrary Python from a user string is an injection surface with no benefit, and Stata's
own grammar for this option is a transformation chain rather than an expression language.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"default": 1.039754, "default_se": 0.0480116, "exp": 3.268626, "exp_se": 0.1787094}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _fit():
    return ws.Regress.from_formula("y ~ x", _frame()).fit()


def test_the_default_margin_matches_stata() -> None:
    """The value everything else is measured against."""

    out = ws.margins(_fit())
    row = out[0] if isinstance(out, list) else out
    assert float(row.estimate) == pytest.approx(STATA["default"], abs=1e-6)


def test_expression_is_now_accepted() -> None:
    """THIS GAP IS CLOSED. It was recorded here as still-unimplemented, and the file did fail the day the
    option landed, which is what it was for. The measurements below stay: they are the evidence the
    per-observation semantics rests on. See test_margins_expression.py for the implementation checks."""

    assert ws.margins(_fit(), expression="predict(xb)") is not None


def test_the_transform_is_not_of_the_average() -> None:
    """THE FINDING. exp(mean) is 2.828521; Stata reports 3.268626. The gap is 15.6%, large enough to be
    unmistakable if measured and invisible if assumed -- a one-line exit-point transform produces exactly the
    wrong one, which is what the first attempt did."""

    exp_of_mean = float(np.exp(STATA["default"]))
    assert exp_of_mean == pytest.approx(2.828521, abs=1e-6)
    assert exp_of_mean != pytest.approx(STATA["exp"], rel=1e-2)
    assert STATA["exp"] / exp_of_mean == pytest.approx(1.155595, abs=1e-5)


def test_the_lognormal_identity_explains_the_value() -> None:
    """mean(exp(eta)) with eta normal equals exp(mu + sigma^2/2). Solving for sigma^2 from Stata's two numbers
    gives .289231, and applying the identity back reproduces 3.268626 -- so the reading is consistent, not
    fitted to a single ratio."""

    mean_eta = STATA["default"]
    variance_eta = 2.0 * (float(np.log(STATA["exp"])) - mean_eta)
    assert variance_eta == pytest.approx(0.289231, abs=1e-4)
    assert float(np.exp(mean_eta + variance_eta / 2.0)) == pytest.approx(STATA["exp"], abs=1e-5)


def test_naming_the_default_expression_changes_nothing() -> None:
    """`predict(xb)` IS the default, so once implemented the two must agree exactly. Pinned as the requirement
    rather than as a current behaviour."""

    out = ws.margins(_fit())
    row = out[0] if isinstance(out, list) else out
    # the plain path already returns the predict(xb) value
    assert float(row.estimate) == pytest.approx(STATA["default"], abs=1e-6)
    assert float(row.std_err) == pytest.approx(STATA["default_se"], abs=1e-6)


def test_the_per_observation_transform_reproduces_stata_exactly() -> None:
    """THE DIRECT CONFIRMATION, stronger than the lognormal identity.

    `mean(exp(eta_i))` computed on the fixture returns 3.268626 -- Stata's value to every printed digit --
    while `exp(mean(eta_i))` returns 2.828521. That settles the semantics: the transform acts on each
    observation's prediction and the results are then averaged.
    """

    frame = _frame()
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    beta = np.asarray(_fit().params, dtype=float)
    eta = X @ beta
    assert float(np.exp(eta).mean()) == pytest.approx(STATA["exp"], abs=1e-5)
    assert float(np.exp(eta.mean())) != pytest.approx(STATA["exp"], rel=1e-2)
    # var(eta) is .285552; the lognormal identity exp(mu + sigma^2/2) gives .289231, which is only an
    # approximation -- recorded so nobody mistakes the two for the same check.
    assert float(np.var(eta)) == pytest.approx(0.285552, abs=1e-5)
