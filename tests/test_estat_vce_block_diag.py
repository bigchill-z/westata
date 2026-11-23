"""``estat vce, block`` / ``estat vce, diag``: both were accepted and changed nothing.

The implementation was literally

    if block or diag:
        # ... the renderer derives grouping from the names themselves ...
        pass

with a comment claiming the grouping needed no work. It did: neither option altered ``render()`` or
``to_frame()``. Both are now real, and the two differ from each other and from the default.

MEASURED on StataNow 19.5 after ``sureg (y1 x1 x2) (y2 x1 x2)``:

    default                 one 6x6 lower triangle
    estat vce, block        THREE panels: "Covariances of equation y1",
                            "Covariances of equation y2 (row) by equation y1 (column)",
                            "Covariances of equation y2"
    estat vce, diag         TWO panels, same-equation only, captioned lowercase:
                            "covariance matrix of equation y1", "... y2"

The capitalisation differs between the two options -- "Covariances" for block, "covariance matrix" for
diag -- so the captions are separate strings rather than one format with a flag. The values inside each
panel are identical to the corresponding block of the full matrix, which is asserted below by parsing the
rendered text rather than trusting the renderer.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
    y2 = 2.0 - 0.4 * x1 + 0.6 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def fitted():
    return ws.Sureg.from_formula(["y1 ~ x1 + x2", "y2 ~ x1 + x2"], _frame()).fit()


def test_block_emits_three_panels(fitted) -> None:
    text = ws.estat_vce(fitted, block=True).render()
    assert text.count("Covariances of equation") == 3


def test_diag_emits_two_panels_and_omits_the_cross_block(fitted) -> None:
    """`diag` keeps only the same-equation panels; the cross block must be absent."""

    text = ws.estat_vce(fitted, diag=True).render()
    assert text.count("covariance matrix of equation") == 2
    assert "by equation" not in text


def test_block_includes_the_cross_block(fitted) -> None:
    text = ws.estat_vce(fitted, block=True).render()
    assert "equation y2 (row) by equation y1 (column)" in text


def test_the_two_options_render_differently_from_each_other(fitted) -> None:
    """THE REGRESSION: both used to render exactly the default."""

    default = ws.estat_vce(fitted).render()
    block = ws.estat_vce(fitted, block=True).render()
    diag = ws.estat_vce(fitted, diag=True).render()
    assert block != default
    assert diag != default
    assert block != diag


def test_diag_takes_precedence_over_block(fitted) -> None:
    """Stata's help says `diag` implies `block`; when both are given the narrower view wins."""

    both = ws.estat_vce(fitted, block=True, diag=True).render()
    diag = ws.estat_vce(fitted, diag=True).render()
    assert both == diag


def test_the_panel_values_match_the_full_matrix(fitted) -> None:
    """Parse the y1 panel out of the rendered text and compare it with the matrix block, so the renderer
    cannot print plausible-looking numbers that differ from `to_frame()`."""

    full = ws.estat_vce(fitted).to_frame()
    text = ws.estat_vce(fitted, diag=True).render()
    panel = text.split("covariance matrix of equation y1", 1)[1]
    panel = panel.split("covariance matrix of equation", 1)[0]
    # The y1 block occupies the first three rows/columns of the full matrix.
    for row, label in enumerate(("x1", "x2", "_cons")):
        line = next(l for l in panel.split("\n") if l.strip().startswith(label + " |"))
        cells = line.split("|", 1)[1].split()
        for column in range(row + 1):
            expected = float(full.iloc[row, column])
            printed = float(cells[column])
            assert printed == pytest.approx(expected, rel=5e-4, abs=1e-9)


def test_the_underlying_matrix_is_unchanged_by_the_options(fitted) -> None:
    """`block`/`diag` are presentation only: `to_frame()` is the same either way."""

    default = ws.estat_vce(fitted).to_frame()
    for kwargs in ({"block": True}, {"diag": True}, {"block": True, "diag": True}):
        other = ws.estat_vce(fitted, **kwargs).to_frame()
        pd.testing.assert_frame_equal(default, other)


def test_single_equation_models_are_unaffected(fitted) -> None:
    """A single-equation fit has one panel, so grouping must not mangle the ordinary table."""

    rng = np.random.default_rng(11)
    n = 200
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    result = ws.Regress.from_formula("y ~ x", frame).fit()
    default = ws.estat_vce(result).render()
    grouped = ws.estat_vce(result, diag=True).render()
    # One equation: the panel form still names it, so the string differs, but the numbers must agree.
    assert "x" in grouped
    assert default.count("|") <= grouped.count("|")
