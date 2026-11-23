"""``margins ..., post``: measured, and blocked by an infrastructure it needs rather than by the option itself.

Section 9.1 lists ``post`` among the missing ``margins`` options. Measuring it showed what it does and why it is not a
flag on this function.

WHAT IT DOES, MEASURED on StataNow 19.5 (``regress y x`` then ``margins, dydx(x)``)::

    margins, dydx(x)          e(b) = 0.5661581  1.04741135      (the model's slope and constant)
    margins, dydx(x) post     e(b) = 0.5661581                  (the marginal effect ONLY)

``post`` REPLACES the active estimation results with the margins table. After it, ``e(b)`` holds one entry and the
original regression is no longer the current estimate -- which is why Stata documents ``estimates restore`` as the way
back, and why ``margins`` without ``post`` is the default: it computes and prints without disturbing what was fitted.

WHY THIS IS NOT A PARAMETER ON ``margins()``: this package's ``MarginsResults``
(``postestimation/margins.py``) is a standalone result object -- ``estimate``, ``std_err``, ``pvalue``, ``ci_lower``,
``ci_upper``, ``label`` -- with no ``params``/``e`` and no participation in the ``StataResults`` protocol. ``post``
means "make this the current estimate", which needs that protocol: ``estimates table``, ``estimates restore``, and
every postestimation command that reads ``e(b)`` must find the margins table there.

Measured on this package: there is ``render_estimates_table`` but no estimate STORE. So ``post`` requires:

1. giving ``MarginsResults`` a ``params``/``cov``/``param_names``/``e`` surface, and
2. the store itself, so a caller can restore the previous fit.

That is infrastructure, not an option -- the same distinction round 176 drew for ``coeflegend`` (column set) and round
172 for ``archm`` (missing model).

WHAT IS RECORDED for a future attempt: the target behaviour above (``e(b)`` collapses to the marginal effect), and
that the option's whole meaning is RESTORABILITY -- a ``post`` that cannot be undone would be worse than none, because
the caller's fitted model would be silently gone.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `regress y x` on 300 rows.
STATA_MODEL_B = [0.5661581, 1.04741135]
STATA_POSTED_B = [0.5661581]


def _frame(seed: int = 4242, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def test_margins_does_not_offer_post() -> None:
    """PINNING THE GAP. When post lands this fails, which is the cue to replace this file."""

    assert "post" not in inspect.signature(ws.margins).parameters


def test_the_model_keeps_its_own_parameters_without_post() -> None:
    """The contrast: without `post` the fit is untouched, which is Stata's default and the reason the option exists."""

    frame = _frame()
    result = ws.Regress.from_formula("y ~ x", frame).fit()
    before = np.asarray(result.params, dtype=float)
    ws.margins(result, dydx=["x"])
    after = np.asarray(result.params, dtype=float)
    np.testing.assert_allclose(before, after, rtol=0.0, atol=0.0)


def test_the_model_parameters_match_stata() -> None:
    """The numbers `post` would replace, verified so the target is not in doubt."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    by_name = dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )
    assert by_name["x"] == pytest.approx(STATA_MODEL_B[0], rel=1e-6)
    assert by_name["Intercept"] == pytest.approx(STATA_MODEL_B[1], rel=1e-6)


def test_the_marginal_effect_matches_statas_posted_value() -> None:
    """`margins, dydx(x) post` reports 0.5661581; this package already computes that marginal effect, so the value is
    not what is missing -- the publishing is."""

    frame = _frame()
    result = ws.Regress.from_formula("y ~ x", frame).fit()
    margins = ws.margins(result, dydx=["x"])
    assert float(margins.estimate) == pytest.approx(STATA_POSTED_B[0], rel=1e-6)


def test_margins_results_is_a_standalone_object() -> None:
    """The structural reason `post` is infrastructure: this object carries its own fields and none of the
    StataResults surface that a "current estimate" must expose."""

    frame = _frame()
    result = ws.Regress.from_formula("y ~ x", frame).fit()
    margins = ws.margins(result, dydx=["x"])
    assert hasattr(margins, "estimate")
    assert not hasattr(margins, "params")
    assert not hasattr(margins, "cov_params")


def test_there_is_no_estimate_store_to_post_into() -> None:
    """A `post` without a store cannot be undone, which would be worse than not having it: the caller's fitted model
    would be silently gone. Recorded so a future implementation starts with the store, not the flag."""

    # `render_estimates_table` exists; there is no estimates name/store API.
    assert hasattr(ws, "render_estimates_table")
    for absent in ("estimates_store", "estimates_restore", "estimates_table"):
        assert not hasattr(ws, absent), absent
