"""``areg ..., vce(jackknife/bootstrap)``: a real gap on our side, now refused with its reason.

Stata supports both, so these are NOT "options the reference refuses" -- they are backend gaps, and the audit had 15
rows carrying them as one family. This file covers the ``areg``/``reghdfe`` members and pins the reason the caller is
given.

MEASURED on StataNow 19.5 (``areg y x, absorb(g)`` on a 30-group balanced panel)::

    analytic              se .0567201
    vce(jackknife)        se .0524554
    vce(bootstrap, reps(200) seed(1))   se .0498311

BOTH ARE ACCEPTED BY STATS. The blocking reason is on this side: the PyFixest backend used for fixed-effect models
exposes neither a delete-one refit nor repeated resampling.

BEFORE THIS ROUND the request fell through to the generic "Unknown cov_type 'jackknife' for Areg" message, which is
wrong twice: it calls a real Stata option "unknown", and it suggests nothing. The two entries in
``_UNSUPPORTED_COV_TYPES`` now say what is missing and what to use instead.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups = np.repeat(np.arange(30), 10)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + np.repeat(rng.normal(size=30), 10) + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


def _fit(**kwargs):
    return ws.Areg.from_formula("y ~ x", _frame(), absorb="g", **kwargs)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_request_is_refused_rather_than_ignored(cov_type: str) -> None:
    with pytest.raises(ValueError, match="not supported"):
        _fit().fit(cov_type=cov_type)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_says_what_is_missing(cov_type: str) -> None:
    """It used to say "Unknown cov_type", which calls a real Stata option unknown and explains nothing."""

    with pytest.raises(ValueError) as captured:
        _fit().fit(cov_type=cov_type)
    message = str(captured.value)
    assert "PyFixest" in message or "backend" in message
    assert "Unknown cov_type" not in message


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_offers_an_alternative(cov_type: str) -> None:
    with pytest.raises(ValueError) as captured:
        _fit().fit(cov_type=cov_type)
    message = str(captured.value)
    assert "cluster" in message
    assert "regress" in message


def test_the_alternative_actually_works() -> None:
    """The suggestion is only useful if it runs. `regress` without absorption does support resampling."""

    frame = _frame()
    plain = ws.Regress.from_formula("y ~ x", frame).fit(cov_type="jackknife")
    errors = np.sqrt(np.diag(np.asarray(plain.cov_params(), dtype=float)))
    assert all(np.isfinite(errors))
    assert all(value > 0.0 for value in errors)


def test_cluster_on_the_absorbed_variable_works_on_areg() -> None:
    """The other suggestion: clustering at the absorbed level is available and finite."""

    fitted = _fit().fit(cov_type="cluster", cov_kwds={"groups": _frame()["g"]})
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert all(np.isfinite(errors))


def test_the_supported_cov_types_are_unaffected() -> None:
    """The refusal is confined to the two resampling types."""

    for cov_type in ("nonrobust", "HC1"):
        fitted = _fit().fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.asarray(fitted.cov_params(), dtype=float)))


def test_the_analytic_error_matches_stata() -> None:
    """The fixture guard: without this, the assertions above could be about the wrong data."""

    fitted = _fit().fit()
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert errors[0] == pytest.approx(0.0567201, abs=5e-7)
