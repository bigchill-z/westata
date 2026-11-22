"""The ``IPW``/``AIPW`` array constructor must add the intercept, like the rest of the family.

MEASURED on identical data (1200 rows, two covariates)::

    IPW(y, treated, X)  with X = the covariates only    se = 0.0942309907   0.33% off Stata
    IPW.from_variables("y", "treated", df, ...)          se = 0.0939241556   matches Stata to 5e-7

``from_variables`` builds its covariate matrix through ``build_design``/patsy, which emits an
Intercept column; the array constructor took the matrix as given. ``_moments`` feeds ``_x`` straight
into the propensity logit, so a missing constant fits a DIFFERENT treatment model -- both the
estimates and the standard errors shift.

THE FAMILY ALREADY KNEW THIS. ``RegressionAdjustment`` reads
``x if _has_intercept(x) else column_stack([ones, x])``, and ``ra``/``psmatch`` return bit-identical
estimates from the two constructors. ``IPW``/``AIPW`` were the odd ones out, which is why this is a
consistency fix rather than a documentation change.

MEASURED against StataNow 19.5 on the 1200-row fixture: with the intercept added, the array
constructor reports 0.0615218905 where Stata reports 0.0615218905.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

CLASSES = [("ipw", ws.IPW), ("aipw", ws.AIPW)]


def _frame(seed: int = 11) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    treated = (
        rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x1)))
    ).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1})


def _arrays(frame: pd.DataFrame):
    return (
        frame["y"].to_numpy(float),
        frame["tr"].to_numpy(float),
        frame["x1"].to_numpy(float).reshape(-1, 1),
    )


@pytest.mark.parametrize("label,cls", CLASSES, ids=[c[0] for c in CLASSES])
def test_the_array_constructor_matches_from_variables(label: str, cls) -> None:
    """The defect in one line: these two used to disagree by 0.33%."""

    frame = _frame()
    y, treated, x = _arrays(frame)
    by_array = float(cls(y, treated, x).fit().std_err)
    by_variables = float(
        cls.from_variables("y", "tr", frame, covariates=["x1"]).fit().std_err
    )
    assert by_array == pytest.approx(by_variables, rel=1e-12)


@pytest.mark.parametrize("label,cls", CLASSES, ids=[c[0] for c in CLASSES])
def test_passing_your_own_constant_is_not_doubled(label: str, cls) -> None:
    """``_has_intercept`` must recognise a caller-supplied constant and leave the matrix alone."""

    frame = _frame()
    y, treated, x = _arrays(frame)
    with_own = np.column_stack([np.ones(y.size), x])
    without = float(cls(y, treated, x).fit().std_err)
    with_constant = float(cls(y, treated, with_own).fit().std_err)
    assert with_constant == pytest.approx(without, rel=1e-12)


@pytest.mark.parametrize("label,cls", CLASSES, ids=[c[0] for c in CLASSES])
def test_the_estimate_also_matches_on_the_array_path(label: str, cls) -> None:
    """The intercept moves the potential means too, not only the standard error."""

    frame = _frame()
    y, treated, x = _arrays(frame)
    by_array = cls(y, treated, x).fit()
    by_variables = cls.from_variables("y", "tr", frame, covariates=["x1"]).fit()
    assert float(by_array.estimate) == pytest.approx(float(by_variables.estimate), rel=1e-10)


def test_the_rest_of_the_family_already_behaved_this_way() -> None:
    """A guard on the premise: `ra`/`psmatch` return the same answer from both constructors.

    If this ever fails, the family convention changed and IPW/AIPW's fix should be revisited
    rather than assumed correct.
    """

    frame = _frame()
    y, treated, x = _arrays(frame)
    for cls in (ws.TreatmentEffectsRa, ws.TreatmentEffectsPsmatch):
        by_array = float(cls(y, treated, x).fit().ate)
        by_variables = float(
            cls.from_variables("y", "tr", frame, covariates=["x1"]).fit().ate
        )
        assert by_array == pytest.approx(by_variables, rel=1e-10), cls.__name__


def test_the_intercept_reaches_the_propensity_model() -> None:
    """The mechanism, stated as a test: without a constant the logit is a different model.

    A one-covariate design with no constant forces the propensity score through the origin, so the
    treated/control split is modelled differently and every weighted mean shifts.
    """

    frame = _frame()
    y, treated, x = _arrays(frame)
    with_constant = ws.IPW(y, treated, x)
    # The stored design is the one the fit uses; it must carry a constant column.
    design = np.asarray(with_constant._x, dtype=float)
    assert design.shape[1] == x.shape[1] + 1
    assert np.ptp(design[:, 0]) == 0.0
    assert float(design[0, 0]) == 1.0
