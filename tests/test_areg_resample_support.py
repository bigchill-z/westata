"""``areg ..., vce(jackknife/bootstrap)``: the gap is CLOSED, and this file records the closure.

THE HISTORY. Audit 4.3 carried both as a refusal. It was a real gap on OUR side -- Stata supports both -- and the
reason was that the PyFixest backend used for fixed-effect models exposes neither a delete-one refit nor repeated
resampling. For several rounds the request raised, with a message that named the gap and offered
``cluster``-on-the-absorbed-variable or ``regress``-without-absorption as substitutes.

WHAT CHANGED. Resampling does not need the backend: the model can be REBUILT from ``from_formula`` on resampled
frames, the same route ``discrete.py`` uses for the same two options. ``Areg.from_formula`` now keeps the frame
and the constructor arguments for that purpose, and both VCEs compute.

MEASURED on StataNow 19.5 (600 rows, 20 absorbed groups, ``areg y x, absorb(g)``)::

    default         b .509424   se .0419203
    vce(jackknife)  b .509424   se .0455197
    vce(bootstrap)  b .509424   se .0496488

Jackknife is DETERMINISTIC, so ours matches Stata's .0455197 exactly. Bootstrap cannot: it draws resamples from a
seeded generator and Stata seeds from its own RNG state, so there is no single number to reproduce -- ours is
seeded internally for reproducibility, and the test checks magnitude against the jackknife rather than equality
with Stata.

THE FIXTURE HERE IS THE OLD ONE (30 groups x 10, 300 rows) because its analytic standard error .0567201 is the
measured Stata value the file was built around; it still guards that the assertions describe the intended data.
The resampling numbers in this file are therefore NOT compared to the .0524554/.0498311 above -- those are Stata's
for THIS fixture, and the exact-match assertions live in ``test_areg_resampling_vce.py`` against the 600-row
fixture where they were measured.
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
def test_the_request_is_now_honoured(cov_type: str) -> None:
    """THIS USED TO ASSERT A REFUSAL. Both VCEs compute now, and the standard errors are finite and positive."""

    fitted = _fit().fit(cov_type=cov_type)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert all(np.isfinite(errors))
    assert all(value > 0.0 for value in errors)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_point_estimate_is_unchanged(cov_type: str) -> None:
    """These are VARIANCE options: the coefficients must be identical to the default fit. A resampling
    implementation that moved them would be a worse bug than a differing standard error."""

    plain = np.asarray(_fit().fit().params, dtype=float)
    resampled = np.asarray(_fit().fit(cov_type=cov_type).params, dtype=float)
    np.testing.assert_allclose(resampled, plain, rtol=1e-12)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_cov_type_label_reports_what_was_computed(cov_type: str) -> None:
    """The result object is rebuilt rather than mutated, so the label is a separate thing to get right -- and a
    table labelled with the wrong VCE is the kind of misreport this project has met before."""

    assert str(_fit().fit(cov_type=cov_type).cov_type).strip().upper() == cov_type.upper()


def test_the_resampling_covariance_differs_from_the_analytic_one() -> None:
    """A guard against a no-op: if the resampling were silently ignored every one of these would be equal, and the
    finiteness assertions above would still pass."""

    analytic = np.sqrt(np.diag(np.asarray(_fit().fit().cov_params(), dtype=float)))
    jackknife = np.sqrt(
        np.diag(np.asarray(_fit().fit(cov_type="jackknife").cov_params(), dtype=float))
    )
    assert not np.allclose(analytic, jackknife, rtol=1e-6)


def test_cluster_on_the_absorbed_variable_still_works() -> None:
    """The substitute that the old refusal recommended must keep working -- it is still the right answer for a
    caller who wants large-sample inference at the absorbed level rather than a delete-one refit."""

    fitted = _fit().fit(cov_type="cluster", cov_kwds={"groups": _frame()["g"]})
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert all(np.isfinite(errors))


def test_the_supported_cov_types_are_unaffected() -> None:
    for cov_type in ("nonrobust", "HC1"):
        fitted = _fit().fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.asarray(fitted.cov_params(), dtype=float)))


def test_the_analytic_error_matches_stata() -> None:
    """The fixture guard: without this, the assertions above could be about the wrong data."""

    fitted = _fit().fit()
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert errors[0] == pytest.approx(0.0567201, abs=5e-7)


def test_hc2_and_hc3_still_work_through_their_own_path() -> None:
    """The OTHER two entries in ``_UNSUPPORTED_COV_TYPES`` are untouched, and ``Areg.fit`` has a dedicated branch
    for both: it fits with HC1 as a placeholder and replaces the covariance once the full dummy design is in hand
    (see the `_leverage_cov_type` comments in hdfe.py). So they are NOT refused at the Areg level even though the
    generic FEOLS path names them unsupported -- a distinction worth pinning, because a future reader of that
    dict would expect a ValueError here."""

    for cov_type in ("HC2", "HC3"):
        fitted = _fit().fit(cov_type=cov_type)
        errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
        assert all(np.isfinite(errors))
        assert str(fitted.cov_type).strip().upper() == cov_type
