"""``regress ..., vce(jackknife) / vce(bootstrap)``: the resamplers existed, the wiring did not.

Section 4.1 records ``vce(bootstrap/jackknife)`` as missing with the note "靠独立 Bootstrap/Jackknife 类". That note
was exactly right: ``westata.estimators.resample`` already implements both, and the gap was that ``Regress.fit``
rejected the two ``cov_type`` spellings instead of routing to them.

MEASURED on StataNow 19.5 (200 rows)::

    regress y x, vce(jackknife)   se 0.072448(x)  0.071706(_cons)     deterministic
    regress y x, vce(bootstrap)   se 0.075365     0.069635             random -- a second run gave 0.071741 0.075557

THE TWO ARE TESTED DIFFERENTLY, and that difference is the point. Jackknife is deterministic and this package
reproduces Stata's two standard errors to every printed digit, so it is pinned exactly. Bootstrap cannot be pinned by
anyone -- both sides resample -- so it is checked for being a plausible resampling estimate (near the analytic value,
positive, finite) and for being REPRODUCIBLE under a fixed seed, which is the property a caller actually needs.

WHY THE CALLER'S FRAME IS REQUIRED: resampling needs the original rows, so `cov_type="bootstrap"` from an
array-built model raises rather than silently falling back to the analytic covariance -- which would look like a
successful bootstrap and be an ordinary OLS standard error.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, ``regress y x, vce(jackknife)`` -- (x, _cons).
STATA_JACK_SE = {"x": 0.072448, "_cons": 0.071706}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x + rng.normal(size=n), "x": x})


def _fit(cov_type: str, **kwargs):
    return ws.Regress.from_formula("y ~ x", _frame()).fit(cov_type=cov_type, **kwargs)


def _se_by_name(result) -> dict[str, float]:
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return dict(zip((str(n) for n in result.param_names), errors))


def test_jackknife_is_accepted() -> None:
    """THE FEATURE: `cov_type="jackknife"` raised `ValueError: Unknown cov_type`."""

    errors = _se_by_name(_fit("jackknife"))
    assert set(errors) == {"Intercept", "x"}


def test_jackknife_matches_stata() -> None:
    """Deterministic, so it can be pinned exactly. Compared BY NAME -- our order is (Intercept, x)."""

    errors = _se_by_name(_fit("jackknife"))
    # rel=1e-5, not tighter: STATA_JACK_SE holds SIX significant digits copied from Stata's display, and the
    # measured values are 0.07244765 / 0.07170578 -- a 3.5e-7 absolute difference that is TRANSCRIPTION precision,
    # not a computation gap (error.md #414). A bootstrap-style tolerance would hide a real error; this one does not.
    assert errors["x"] == pytest.approx(STATA_JACK_SE["x"], rel=1e-5)
    assert errors["Intercept"] == pytest.approx(STATA_JACK_SE["_cons"], rel=1e-5)


def test_jackknife_does_not_move_the_coefficients() -> None:
    """A VCE choice changes standard errors, never the point estimates."""

    np.testing.assert_allclose(
        np.asarray(ws.Regress.from_formula("y ~ x", _frame()).fit().params, dtype=float),
        np.asarray(_fit("jackknife").params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_bootstrap_is_accepted_and_finite() -> None:
    errors = _se_by_name(_fit("bootstrap"))
    assert all(np.isfinite(value) and value > 0.0 for value in errors.values())


def test_bootstrap_is_reproducible_under_a_seed() -> None:
    """The property a caller needs from a resampling VCE. Two runs with the same seed must agree exactly; without
    one they would differ, which is what makes Stata's own bootstrap unrepeatable."""

    first = _se_by_name(_fit("bootstrap", cov_kwds={"seed": 7, "reps": 200}))
    second = _se_by_name(_fit("bootstrap", cov_kwds={"seed": 7, "reps": 200}))
    assert first == second


def test_bootstrap_differs_from_the_analytic_errors() -> None:
    """A guard: if the wiring silently fell back to the analytic covariance, this would coincide."""

    analytic = _se_by_name(ws.Regress.from_formula("y ~ x", _frame()).fit())
    boot = _se_by_name(_fit("bootstrap", cov_kwds={"seed": 7, "reps": 200}))
    assert any(abs(boot[name] - analytic[name]) > 1e-9 for name in analytic)


def test_bootstrap_lands_near_the_analytic_value() -> None:
    """Not a precision claim -- a sanity bound. Stata's own two runs of the 200-row fit were 0.075365/0.069635 and
    0.071741/0.075557, i.e. within ~8% of 0.0744, so 20% admits the spread without admitting a wrong formula."""

    analytic = _se_by_name(ws.Regress.from_formula("y ~ x", _frame()).fit())
    boot = _se_by_name(_fit("bootstrap", cov_kwds={"seed": 7, "reps": 500}))
    for name in analytic:
        assert boot[name] == pytest.approx(analytic[name], rel=0.2), name


def test_the_labels_name_both_procedures() -> None:
    """The result must say which VCE it carries, otherwise a reader cannot tell a bootstrap from an OLS table."""

    for kind in ("jackknife", "bootstrap"):
        label = str(_fit(kind, cov_kwds={"seed": 1, "reps": 50}).cov_type or "")
        assert kind.split("k")[0] in label.lower() or kind in label.lower(), kind


def test_an_array_built_model_refuses_rather_than_falling_back() -> None:
    """Resampling needs the original rows. An array-built model has none, and silently substituting the analytic
    covariance would report an OLS standard error under a bootstrap label."""

    frame = _frame()
    model = ws.Regress(
        frame["y"].to_numpy(),
        np.column_stack([np.ones(len(frame)), frame["x"].to_numpy()]),
        param_names=["Intercept", "x"],
    )
    with pytest.raises((UnsupportedError, ValueError)):
        model.fit(cov_type="bootstrap")
