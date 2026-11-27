"""``estat bootstrap, all``: the four interval types Stata prints for a bootstrap result.

Audit 8.7 listed bca/ties/mse/reject()/nodrop/force as missing. This file covers bca, which is the one that produces a
number Stata only shows through ``estat bootstrap``.

WHY `bca` LOOKS LIKE A NO-OP IN THE ESTIMATION TABLE: MEASURED on StataNow 19.5 (200 rows, 50 reps, seed 1,
``bootstrap: regress y x``), plain and ``bca`` both report

    se .06314203    interval [.4271537, .6746659]      -- the NORMAL interval

and the difference appears only under ``estat bootstrap, all``, which adds

    BCa [.4332325, .6533967]

So `bca` selects an INTERVAL TYPE, not a variance. `ties`, `nodrop` and `force` likewise left the standard error at
.06314203 and are about resample bookkeeping rather than the estimate.

THE FOUR INTERVALS, and what this implementation computes:

    normal       theta_hat +/- z_alpha * se                       exact and matches Stata to 1e-7
    percentile   the empirical alpha and 1-alpha quantiles of the replicates
    bias-corrected  quantiles at Phi(2 z0 -/+ z_alpha), z0 = Phi^-1(share of replicates below theta_hat)
    BCa          the same with the acceleration term a from a delete-one jackknife

NUMERIC AGREEMENT IS LIMITED BY THE RANDOM STREAM, which the module already documents: this package reproduces Stata's
MT19937-64 index draws but the replicates themselves are the ones our estimator produced, so the percentile-family
intervals land within a few thousandths (.4346542 against .4332325 for BCa) rather than exactly. The NORMAL interval is
exact because it depends only on the covariance, which is bit-identical.

bca IS OPT-IN because the acceleration needs one refit per observation: 200 rows means 200 extra fits.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.resample import estat_bootstrap_interval_table


def _model(seed: int = 4401, n: int = 200, reps: int = 50):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    model = ws.Bootstrap.from_formula("y ~ x", frame, reps=reps, seed=1)
    return model, model.fit()


def test_the_replicates_are_stored() -> None:
    """Without them only the normal interval is computable, which is why this was a gap."""

    model, _ = _model()
    assert getattr(model, "_replicate_matrix", None) is not None
    assert model._replicate_matrix.shape == (50, 2)


def test_the_normal_interval_matches_stata() -> None:
    """MEASURED: [.4271537, .6746659] for the slope, and exact because it uses the covariance alone."""

    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted)["rows"][1]
    assert row["std_err"] == pytest.approx(0.06314203, abs=1e-8)
    assert row["normal_lower"] == pytest.approx(0.4271537, abs=1e-7)
    assert row["normal_upper"] == pytest.approx(0.6746659, abs=1e-7)


def test_all_four_interval_types_are_reported() -> None:
    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted, include_bca=True)["rows"][1]
    for key in (
        "normal_lower",
        "percentile_lower",
        "bc_lower",
        "bca_lower",
        "acceleration",
        "z0",
    ):
        assert key in row


def test_the_intervals_are_ordered() -> None:
    """Every interval must bracket the estimate; a swapped quantile would violate this, which is how the first
    version of this function failed (bc_lower came out ABOVE bc_upper)."""

    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted, include_bca=True)["rows"][1]
    observed = row["observed"]
    for prefix in ("normal", "percentile", "bc", "bca"):
        assert row[f"{prefix}_lower"] < observed < row[f"{prefix}_upper"], prefix


def test_the_bca_interval_is_close_to_stata() -> None:
    """MEASURED: Stata's BCa is [.4332325, .6533967]. Ours lands within a few thousandths because the replicate
    distribution depends on the estimator's own draws, not Stata's -- a documented limitation, not a tolerance chosen
    to pass."""

    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted, include_bca=True)["rows"][1]
    assert row["bca_lower"] == pytest.approx(0.4332325, abs=0.01)
    assert row["bca_upper"] == pytest.approx(0.6533967, abs=0.01)


def test_the_acceleration_is_small_and_finite() -> None:
    """A delete-one acceleration on a well-behaved regression is a small number; a sign or scaling error usually
    produces something order one or infinite."""

    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted, include_bca=True)["rows"][1]
    assert np.isfinite(row["acceleration"])
    assert abs(row["acceleration"]) < 0.5


def test_bca_is_opt_in() -> None:
    """The acceleration costs one refit per observation, so it must not be computed by default."""

    model, fitted = _model()
    row = estat_bootstrap_interval_table(model, fitted)["rows"][1]
    assert "bca_lower" not in row
    assert "acceleration" not in row


def test_every_coefficient_gets_a_row() -> None:
    model, fitted = _model()
    result = estat_bootstrap_interval_table(model, fitted)
    assert len(result["rows"]) == len(np.asarray(fitted.params, dtype=float))
    assert [row["name"] for row in result["rows"]] == ["Intercept", "x"]


def test_the_level_widens_the_normal_interval() -> None:
    model, fitted = _model()
    narrow = estat_bootstrap_interval_table(model, fitted, level=0.90)["rows"][1]
    wide = estat_bootstrap_interval_table(model, fitted, level=0.99)["rows"][1]
    assert (wide["normal_upper"] - wide["normal_lower"]) > (
        narrow["normal_upper"] - narrow["normal_lower"]
    )


def test_the_replicate_count_is_reported() -> None:
    model, fitted = _model()
    assert estat_bootstrap_interval_table(model, fitted)["reps"] == 50
