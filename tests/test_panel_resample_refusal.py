"""``xtreg ... vce(jackknife/bootstrap)``: Stata offers both; this adapter cannot refit per resample.

Third round on the ``vce(bootstrap/jackknife)`` family. The panel commands had them falling through to the generic
"Unknown cov_type" branch, which reads as a spelling mistake for a real Stata option.

MEASURED on StataNow 19.5 (``xtreg y x, re`` on a 30-group x 10-period balanced panel)::

    analytic                    se (.0564829, .1983015)
    vce(jackknife)              se (.0424611, .1967006)
    vce(bootstrap, reps(100))   se (.0446811, .1934327)

Both are honoured by Stata and give genuinely different numbers, so these stay marked as gaps on our side.

TWO THINGS MAKE THIS HARDER THAN THE ``areg`` CASE, and the message names both: the linearmodels backend takes a
finished panel object rather than an estimator it can re-run, and jackknife for panel data deletes ENTITIES rather than
rows -- so the panel structure has to survive the resampling.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, panels: int = 30, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=n)
    y = (
        1.0
        + 0.5 * x
        + np.repeat(rng.normal(size=panels), periods)
        + rng.normal(size=n)
    )
    return pd.DataFrame({"y": y, "x": x, "g": groups, "t": times})


def _fit(**kwargs):
    return ws.PanelRegressRE.from_formula("y ~ x", _frame(), entity="g", time="t", **kwargs)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_request_is_refused(cov_type: str) -> None:
    with pytest.raises(Exception, match="not available"):
        _fit().fit(cov_type=cov_type)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_says_stata_offers_it(cov_type: str) -> None:
    """It used to say "Unknown cov_type", which reads as a spelling mistake for a real option."""

    with pytest.raises(Exception) as captured:
        _fit().fit(cov_type=cov_type)
    message = str(captured.value)
    assert "DOES offer" in message
    assert "Unknown cov_type" not in message


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_names_the_backend(cov_type: str) -> None:
    with pytest.raises(Exception) as captured:
        _fit().fit(cov_type=cov_type)
    assert "linearmodels" in str(captured.value)


def test_the_jackknife_message_names_the_entity_deletion() -> None:
    """The panel-specific subtlety: deleting a ROW would break the panel structure, so the deletion unit matters."""

    with pytest.raises(Exception) as captured:
        _fit().fit(cov_type="jackknife")
    assert "ENTITY" in str(captured.value)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_offers_an_alternative(cov_type: str) -> None:
    with pytest.raises(Exception) as captured:
        _fit().fit(cov_type=cov_type)
    assert "cluster" in str(captured.value)


def test_clustering_works_and_is_finite() -> None:
    """The suggested alternative must actually run."""

    fitted = _fit().fit(
        cov_type="cluster", cov_kwds={"clusters": _frame()["g"]}
    )
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert all(np.isfinite(errors))
    assert all(value > 0.0 for value in errors)


def test_the_analytic_error_matches_stata() -> None:
    """The fixture guard: without this the assertions above could be about different data."""

    fitted = _fit().fit()
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    # This package puts the CONSTANT first (Stata puts `_cons` last), so the slope is errors[1]. The values agree
    # exactly; only the position differs.
    assert errors[1] == pytest.approx(0.0564829, abs=5e-7)
    assert errors[0] == pytest.approx(0.1983015, abs=5e-7)


def test_a_genuinely_unknown_cov_type_uses_the_generic_message() -> None:
    """The two branches must stay distinct."""

    with pytest.raises(Exception) as captured:
        _fit().fit(cov_type="not_a_real_vce")
    message = str(captured.value)
    assert "Unknown cov_type" in message
    assert "DOES offer" not in message


def test_the_fe_estimator_gives_the_same_explanation() -> None:
    """`_UNSUPPORTED_COV_TYPES` is shared by the whole xtreg family, so the FE fit must agree."""

    fitted = ws.PanelRegressFE.from_formula(
        "y ~ x", _frame(), entity="g", time="t"
    )
    with pytest.raises(Exception) as captured:
        fitted.fit(cov_type="jackknife")
    assert "DOES offer" in str(captured.value)
