"""The class form must reproduce the function, including `generate`.

R2.7 requires the class to be a replacement for the function, not a subset. `generate`, `vce` and
`level` were missing, so `TreatmentEffectsPsmatch(...)` could not produce `gen(match)` at all.
"""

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
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_class_reproduces_gen_with_nn4(nsw) -> None:
    """Stata: `atet nn(4) gen(match)` gives 2330.107739 / 680.051469."""
    y, d, x = nsw
    result = ws.TreatmentEffectsPsmatch(
        y, d, x, estimand="atet", nneighbor=4, generate="match"
    ).fit()
    assert float(result.atet) == pytest.approx(2330.1077394606, rel=1e-9)
    assert float(result.se) == pytest.approx(680.0514691171, rel=1e-8)

    ids = np.asarray(result.matched_ids)
    assert ids.shape[0] == y.size
    assert [int(v) for v in ids[0][:4]] == [208, 272, 395, 209]
    assert [int(v) for v in ids[1][:4]] == [231, 319, 223, 355]


@needs_nsw
def test_class_and_function_agree_on_every_shared_option(nsw) -> None:
    y, d, x = nsw
    kwargs = dict(
        estimand="atet",
        nneighbor=3,
        vce="iid",
        level=0.90,
        pstolerance=1e-6,
        generate="m",
    )
    via_function = ws.teffects_psmatch(y, d, x, **kwargs)
    via_class = ws.TreatmentEffectsPsmatch(y, d, x, **kwargs).fit()

    for name in ("atet", "se", "z", "pvalue", "ci_lower", "ci_upper", "level"):
        assert float(getattr(via_class, name)) == pytest.approx(
            float(getattr(via_function, name)), rel=1e-12
        ), name
    assert np.array_equal(
        np.asarray(via_class.matched_ids), np.asarray(via_function.matched_ids)
    )


def test_class_exposes_pstolerance_and_generate() -> None:
    """A tripwire: the signature must not silently lose parameters again."""
    import inspect

    from_function = set(inspect.signature(ws.treatment_effects_psmatch).parameters)
    from_class = set(
        inspect.signature(ws.TreatmentEffectsPsmatch.__init__).parameters
    )
    # `tmodel` is named `treatment_model` in the class, `fweights` is `fweight`.
    renamed = {"tmodel": "treatment_model", "fweights": "fweight"}
    missing = {
        name for name in from_function - {"self"}
        if renamed.get(name, name) not in from_class
    }
    assert not missing, f"class is missing {sorted(missing)}"
