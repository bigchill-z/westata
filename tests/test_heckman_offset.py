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
