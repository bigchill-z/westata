"""The ``Endogenous:``/``Exogenous:`` footer must name the caller's variables, not positional placeholders.

``ivregress`` prints the variable roles under the coefficient table::

    Endogenous: w
    Exogenous:  x z

Those two lines exist only to name the variables, so placeholders defeat their entire purpose. The array
constructor filled them with ``endog0``/``x0``/``instr0`` unconditionally -- its own comment said "the array
constructor leaves them positional placeholders" -- even when the caller passed real names through ``param_names``.

MEASURED before the fix, with ``param_names=["const", "x", "w"]``::

    Endogenous: endog0
    Exogenous:  x0 x1 instr0

and after::

    Endogenous: w
    Exogenous:  x instr0

``param_names`` is ordered ``[exog..., endog...]`` for the fitted vector, so the exog and endog slices come straight
off it. The EXCLUDED INSTRUMENTS are not in that vector at all, so their names cannot be recovered from it and stay
positional here; ``from_formula`` overwrites them from the frame's columns, which is why the formula path is
unaffected and is asserted separately.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frames(seed: int = 4401, n: int = 200) -> dict:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.5 * x + 0.8 * u + z * 0.6
    y = 1.0 + 0.7 * w + 0.4 * x + u
    return {"frame": pd.DataFrame({"y": y, "w": w, "x": x, "z": z})}


def _footer(text: str) -> list[str]:
    return [line for line in text.split("\n") if line.startswith(("Endogenous:", "Exogenous:"))]


def _array_fit(**kwargs):
    frame = _frames()["frame"]
    return ws.IV2SLS(
        frame["y"].to_numpy(),
        frame[["x"]].assign(const=1.0).to_numpy(),
        frame[["w"]].to_numpy(),
        frame[["z"]].to_numpy(),
        param_names=["const", "x", "w"],
        **kwargs,
    ).fit(cov_type="robust")


def test_the_endogenous_line_names_the_caller_variable() -> None:
    """THE FIX. It printed `endog0` before."""

    footer = _footer(str(_array_fit().summary()))
    assert "Endogenous: w" in footer


def test_the_exogenous_line_uses_the_caller_names() -> None:
    footer = _footer(str(_array_fit().summary()))
    line = next(entry for entry in footer if entry.startswith("Exogenous:"))
    assert "x" in line.split()
    assert "x0" not in line
    assert "x1" not in line


def test_the_constant_is_not_named_in_the_footer() -> None:
    """Stata omits `_cons` there -- "Exogenous:  x z", not "Exogenous:  _cons x z"."""

    footer = _footer(str(_array_fit().summary()))
    line = next(entry for entry in footer if entry.startswith("Exogenous:"))
    assert "const" not in line.split()


def test_the_spacing_matches_stata() -> None:
    """One space after `Endogenous:` and TWO after `Exogenous:`, so the variable lists line up."""

    footer = _footer(str(_array_fit().summary()))
    endog = next(entry for entry in footer if entry.startswith("Endogenous:"))
    exog = next(entry for entry in footer if entry.startswith("Exogenous:"))
    assert endog.startswith("Endogenous: ")
    assert not endog.startswith("Endogenous:  ")
    assert exog.startswith("Exogenous:  ")


def test_placeholder_names_are_still_used_when_no_names_are_given() -> None:
    """The fallback has to survive: a bare array fit has no variable names to report, and inventing them from
    nothing would be worse than positional placeholders."""

    frame = _frames()["frame"]
    result = ws.IV2SLS(
        frame["y"].to_numpy(),
        frame[["x"]].assign(const=1.0).to_numpy(),
        frame[["w"]].to_numpy(),
        frame[["z"]].to_numpy(),
    ).fit(cov_type="robust")
    footer = _footer(str(result.summary()))
    assert any("endog" in entry for entry in footer)


def test_the_formula_path_still_names_everything() -> None:
    """`from_formula` fills all three blocks from the frame's columns, including the instruments -- which the
    param_names route cannot reach. Asserted so the array-constructor change cannot regress it."""

    frame = _frames()["frame"]
    result = ws.IV2SLS.from_formula("y ~ 1 + x + [w ~ z]", frame).fit(cov_type="robust")
    footer = _footer(str(result.summary()))
    assert "Endogenous: w" in footer
    exog_line = next(entry for entry in footer if entry.startswith("Exogenous:"))
    assert "x" in exog_line.split()
    assert "z" in exog_line.split()


def test_the_estimates_are_unchanged_by_the_naming() -> None:
    """Naming is presentation: the coefficients must be identical either way."""

    named = np.asarray(_array_fit().params, dtype=float)
    frame = _frames()["frame"]
    unnamed = np.asarray(
        ws.IV2SLS(
            frame["y"].to_numpy(),
            frame[["x"]].assign(const=1.0).to_numpy(),
            frame[["w"]].to_numpy(),
            frame[["z"]].to_numpy(),
        )
        .fit(cov_type="robust")
        .params,
        dtype=float,
    )
    np.testing.assert_allclose(named, unnamed, rtol=0.0, atol=0.0)
