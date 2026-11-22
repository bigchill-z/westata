"""``lroc y, beta(b)``: score with SUPPLIED coefficients instead of the fitted ones.

``lroc.sthlp:118-123`` -- "``beta(matname)`` specifies a row vector containing model coefficients. The
columns of the row vector must be labeled with the corresponding names of the independent variables in
the data. The dependent variable must be specified immediately after the command name. See *Models
other than the last fitted model*."

That last sentence is the purpose: it lets ``lroc`` evaluate a coefficient set that is not the fitted
one, so this package takes a mapping from term name to value (the "labelled" form Stata requires) and,
optionally, the response to use.

MEASURED on StataNow 19.5 (300 rows)::

    lroc, nograph              0.71339286
    lroc y, beta(e(b))         0.71339286     identical, as it must be
    lroc y, beta(b2))          0.70866071     with b2[x1] = 0.4

All three match to every printed digit here. The middle one is the important control: handing back the
fitted coefficients must reproduce the fitted answer exactly, which proves the supplied vector is
applied to the SAME covariates in the SAME order rather than merely being accepted.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_DEFAULT = 0.71339286
STATA_ALTERED = 0.70866071


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    index = -0.3 + 0.8 * x1 - 0.4 * x2
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def logit_result():
    return ws.Logit.from_formula("y ~ x1 + x2", _frame()).fit()


def _fitted_map(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_the_default_area_matches_stata(logit_result) -> None:
    assert float(ws.estat_auc(logit_result).area) == pytest.approx(
        STATA_DEFAULT, rel=1e-7
    )


def test_passing_the_fitted_coefficients_reproduces_the_fitted_area(logit_result) -> None:
    """THE CONTROL: `beta(e(b))` must equal the default exactly.

    If the supplied vector were applied to the wrong columns, this would still be a plausible number --
    so it is the assertion that proves the alignment.
    """

    supplied = ws.estat_auc(logit_result, beta=_fitted_map(logit_result))
    assert float(supplied.area) == pytest.approx(
        float(ws.estat_auc(logit_result).area), rel=1e-12
    )
    assert float(supplied.area) == pytest.approx(STATA_DEFAULT, rel=1e-7)


def test_altered_coefficients_match_stata(logit_result) -> None:
    altered = _fitted_map(logit_result)
    altered["x1"] = 0.4
    assert float(ws.estat_auc(logit_result, beta=altered).area) == pytest.approx(
        STATA_ALTERED, rel=1e-7
    )


def test_altered_coefficients_actually_change_the_area(logit_result) -> None:
    """A guard: if `beta` were parsed and dropped the two would coincide."""

    altered = _fitted_map(logit_result)
    altered["x1"] = 0.4
    default = float(ws.estat_auc(logit_result).area)
    changed = float(ws.estat_auc(logit_result, beta=altered).area)
    assert abs(default - changed) > 1e-4


def test_a_sequence_is_accepted_in_param_order(logit_result) -> None:
    """Stata wants labelled columns; a sequence is the unlabelled spelling and must align positionally."""

    values = np.asarray(logit_result.params, dtype=float)
    by_sequence = ws.estat_auc(logit_result, beta=values)
    by_mapping = ws.estat_auc(logit_result, beta=_fitted_map(logit_result))
    assert float(by_sequence.area) == pytest.approx(float(by_mapping.area), rel=1e-12)


def test_an_unknown_term_name_is_refused(logit_result) -> None:
    """Silently treating an unknown name as zero would produce a plausible, wrong curve."""

    bad = _fitted_map(logit_result)
    bad["nonexistent"] = 1.0
    with pytest.raises(ConsistencyError, match="not terms of the fitted model"):
        ws.estat_auc(logit_result, beta=bad)


def test_a_wrong_length_sequence_is_refused(logit_result) -> None:
    with pytest.raises(ConsistencyError, match="entries but the model has"):
        ws.estat_auc(logit_result, beta=np.ones(2))


def test_beta_composes_with_all(logit_result) -> None:
    """`all` and `beta` are independent: the former picks rows, the latter picks coefficients."""

    frame = _frame()
    restricted = ws.Logit.from_formula(
        "y ~ x1 + x2", frame, subset=frame["x2"] > -2
    ).fit()
    altered = _fitted_map(restricted)
    altered["x1"] = 0.4
    plain = float(ws.estat_auc(restricted, all=True).area)
    both = float(ws.estat_auc(restricted, all=True, beta=altered).area)
    assert abs(plain - both) > 1e-4
    assert np.isfinite(both)
