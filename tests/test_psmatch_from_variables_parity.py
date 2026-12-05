"""Extend the class-parity tests to cover `from_variables`, the documented entry point."""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame,
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


def test_from_variables_exposes_every_constructor_parameter() -> None:
    """R3.2 makes from_variables the documented entry point; it must not be a subset either."""
    from_constructor = set(
        __import__("inspect").signature(ws.TreatmentEffectsPsmatch.__init__).parameters
    ) - {"self"}
    from_factory = set(
        __import__("inspect").signature(ws.TreatmentEffectsPsmatch.from_variables).parameters
    )
    # Constructor positionals become frame columns in the factory.
    replaced = {"response", "treatment", "covariates"}
    missing = {name for name in from_constructor - replaced if name not in from_factory}
    assert not missing, f"from_variables cannot express {sorted(missing)}"


def test_from_variables_exposes_every_function_parameter() -> None:
    from_function = set(
        __import__("inspect").signature(ws.teffects_psmatch).parameters
    )
    from_factory = set(
        __import__("inspect").signature(ws.TreatmentEffectsPsmatch.from_variables).parameters
    )
    # R3.2 renames: the factory takes the dependent variable as `outcome`.
    renamed = {
        "tmodel": "treatment_model",
        "fweights": "fweight",
        "response": "outcome",
    }
    missing = {
        name
        for name in from_function
        if renamed.get(name, name) not in from_factory
    }
    assert not missing, f"from_variables cannot express {sorted(missing)}"


@needs_nsw
def test_from_variables_reproduces_gen_match(nsw) -> None:
    """The Stata command `atet nn(4) gen(match)` through the documented entry point."""
    frame, y, d, x = nsw
    via_factory = ws.TreatmentEffectsPsmatch.from_variables(
        "re78", "treat", frame, covariates=COV, estimand="atet", nneighbor=4,
        generate="match",
    ).fit()
    via_function = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, generate="match"
    )
    assert float(via_factory.atet) == pytest.approx(float(via_function.atet), rel=1e-12)
    assert np.array_equal(
        np.asarray(via_factory.matched_ids), np.asarray(via_function.matched_ids)
    )
    ids = np.asarray(via_factory.matched_ids)
    assert ids.shape == (445, 11)
    assert [int(v) for v in ids[0] if v > 0] == [208, 272, 395, 209]


@needs_nsw
@pytest.mark.parametrize(
    "kwargs",
    [
        {"vce": "iid"},
        {"level": 0.90},
        {"noci": True},
        {"nopvalues": True},
        {"pstolerance": 1e-3},
        {"nn_variance": 3},
        {"psm_adjustment": False},
        {"treatment_model": "probit"},
        {"variance": False},
    ],
)
def test_from_variables_forwards_each_option(nsw, kwargs) -> None:
    frame, y, d, x = nsw
    via_factory = ws.TreatmentEffectsPsmatch.from_variables(
        "re78", "treat", frame, covariates=COV, estimand="atet", **kwargs
    ).fit()
    via_constructor = ws.TreatmentEffectsPsmatch(
        y, d, x, estimand="atet", **kwargs
    ).fit()

    a, b = float(via_factory.se), float(via_constructor.se)
    if np.isnan(a) or np.isnan(b):
        assert np.isnan(a) and np.isnan(b)
    else:
        assert a == pytest.approx(b, rel=1e-12)
