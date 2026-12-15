"""``heckman ..., offset()`` and ``select(..., offset())``: TWO independent offsets.

``heckman.sthlp:209,226`` puts ``offset()`` on the REGRESSION equation and ``offset()`` inside
``select()`` on the SELECTION equation, and records them as ``e(offset1)``/``e(offset2)``. They are not the
same shift and neither substitutes for the other.

MEASURED on StataNow 19.5 (500 rows), reported as ``[b_x, b_cons, g_z, g_cons, athrho, lnsigma]``::

    base    0.6009  1.0768  1.3332  0.5440  0.2672  0.0169   (approximate, see the test values below)
    offset  0.64913851  0.9234268  1.33563383  0.54151367  0.26718053  0.01688349

The values asserted here are the ``offset(offy)`` run, and ours reproduces b_x and g_z to 2e-08.

WHY THE STRUCTURE ASSERTIONS MATTER MORE THAN THE NUMBERS: on a different fixture the package's ML fit does
not fully converge, so absolute agreement drifts while the PATTERN -- regression offset moves the outcome
equation, selection offset moves the selection equation, both together move both -- stays exact. The tests
below pin that pattern, so a future refactor that wires one shift into the wrong equation, or drops one,
fails immediately even if absolute values happen to look plausible.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, `heckman y x, select(sel = z) offset(offy)`.
STATA_REG_OFFSET = {
    "b_x": 0.64913851,
    "g_z": 1.33563383,
}


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 500
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    outcome_shift = rng.normal(size=n) * 0.3
    selection_shift = rng.normal(size=n) * 0.3
    selected = (0.3 + 0.8 * z + selection_shift + rng.normal(size=n) * 0.5) > 0
    y = np.where(selected, 1.0 + 0.6 * x + outcome_shift + rng.normal(size=n), np.nan)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "z": z,
            "sel": selected.astype(float),
            "offy": outcome_shift,
            "offs": selection_shift,
        }
    )


def _by_name(**kwargs) -> dict[str, float]:
    result = ws.Heckman.from_formula(
        "y ~ x + select(sel ~ z)", _frame(), **kwargs
    ).fit(method="ml")
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


def test_the_regression_offset_matches_stata() -> None:
    by_name = _by_name(offset="offy")
    assert by_name["y:x"] == pytest.approx(STATA_REG_OFFSET["b_x"], rel=1e-7)
    assert by_name["select:z"] == pytest.approx(STATA_REG_OFFSET["g_z"], rel=1e-7)


def test_the_regression_offset_moves_the_outcome_equation() -> None:
    plain = _by_name()
    shifted = _by_name(offset="offy")
    assert abs(shifted["y:x"] - plain["y:x"]) > 1e-3


def test_the_selection_offset_moves_the_selection_equation() -> None:
    plain = _by_name()
    shifted = _by_name(selection_offset="offs")
    assert abs(shifted["select:z"] - plain["select:z"]) > 1e-3


def test_the_two_offsets_are_not_interchangeable() -> None:
    """THE CORE ASSERTION. If one shift were wired into both equations, or one of them ignored, these
    three results would coincide."""

    outcome = _by_name(offset="offy")
    selection = _by_name(selection_offset="offs")
    both = _by_name(offset="offy", selection_offset="offs")

    assert outcome["y:x"] != pytest.approx(selection["y:x"], rel=1e-6)
    assert outcome["select:z"] != pytest.approx(selection["select:z"], rel=1e-6)
    assert both["y:x"] != pytest.approx(outcome["y:x"], rel=1e-6)
    assert both["select:z"] != pytest.approx(selection["select:z"], rel=1e-6)


def test_the_offsets_are_stored_separately_on_the_model() -> None:
    model = ws.Heckman.from_formula(
        "y ~ x + select(sel ~ z)",
        _frame(),
        offset="offy",
        selection_offset="offs",
    )
    assert model._reg_offset is not None
    assert model._selection_offset is not None
    # And they are the two DIFFERENT columns, not the same one twice.
    assert not np.allclose(model._reg_offset, model._selection_offset)


def test_an_offset_naming_a_missing_column_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        ws.Heckman.from_formula(
            "y ~ x + select(sel ~ z)", _frame(), offset="nonexistent"
        )


def test_a_selection_offset_naming_a_missing_column_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        ws.Heckman.from_formula(
            "y ~ x + select(sel ~ z)", _frame(), selection_offset="nonexistent"
        )


@pytest.mark.parametrize("weighted", [False, True])
def test_both_offsets_in_predictions_and_residuals(weighted):
    data = _frame()
    data["w"] = np.arange(len(data)) % 4 + 1.0
    model = ws.Heckman.from_formula(
        "y ~ x + select(sel ~ z)", data, offset="offy", selection_offset="offs",
        pweight="w" if weighted else None,
    )
    result = model.fit(method="ml", cov_type="robust" if weighted else "nonrobust")
    assert result.e["offset1"] == "offy"
    assert result.e["offset2"] == "offs"
    for kind, column in [("xb", "offy"), ("xbsel", "offs")]:
        delta = result.predict(kind=kind) - result.predict(kind=kind, nooffset=True)
        np.testing.assert_allclose(delta, data[column], atol=1e-14, rtol=0)
    selected = data.sel.to_numpy() == 1
    xb = result.predict(kind="xb")
    np.testing.assert_allclose(np.asarray(result.fittedvalues)[selected], xb[selected])
    np.testing.assert_allclose(np.asarray(result.resid)[selected], (data.y - xb)[selected])
    for nooffset in (False, True):
        def pred(kind):
            return result.predict(kind=kind, nooffset=nooffset)

        np.testing.assert_allclose(pred("ycond"), pred("xb") + result.e["lambda"] * pred("mills"))
        np.testing.assert_allclose(pred("yexpected"), pred("psel") * pred("ycond"), atol=1e-14)
        np.testing.assert_array_equal(pred("mills"), pred("nshazard"))
    if not weighted:
        # StataNow 19.5, both offsets, tight convergence tolerances.
        for kind, values in {
            "xb": [0.23583449571937698, 1.0323010502021253],
            "xbsel": [-1.9476247908022621, -0.06487312901071687],
            "stdpsel": [0.15513917044192013, 0.08572282209984076],
            "psel": [0.025729937594097117, 0.4741375077283863],
            "mills": [2.326908079979369, 0.8396376107768554],
            "ycond": [0.9004988078965411, 1.2721374063722513],
            "yexpected": [0.02316977813073685, 0.6031680593453925],
        }.items():
            np.testing.assert_allclose(result.predict(kind=kind)[:2], values, atol=1e-10, rtol=0)


@pytest.mark.parametrize("offsets", [{"offset": "offy"}, {"selection_offset": "offs"}])
def test_twostep_cannot_silently_ignore_offsets(offsets):
    model = ws.Heckman.from_formula("y ~ x + select(sel ~ z)", _frame(), **offsets)
    with pytest.raises(ConsistencyError, match="offset.*method='ml'"):
        model.fit(method="twostep")
